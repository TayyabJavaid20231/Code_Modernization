/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "distribution.h"

#include <cstdlib>

using namespace nscouette;

static Complex coefficient(size_t component, size_t mode, size_t radial)
{
    return {double(component * 10000 + mode * 100 + radial), -double(mode * 20 + radial)};
}

int main(int argc, char **argv)
{
    int provided;
    if (MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided) != MPI_SUCCESS) return EXIT_FAILURE;
    Communicator mpi(MPI_COMM_WORLD);
    if (mpi.any(provided < MPI_THREAD_FUNNELED)) {
        MPI_Finalize();
        return EXIT_FAILURE;
    }

    bool failed = false;
    {
        Kokkos::ScopeGuard guard(argc, argv);
        const Grid grid{.m_z=14, .m_f=70, .n_r=17};
        const grid_parameters params{.m_r=17, .m_th=4, .m_z0=7, .k_th0=1.5, .k_z0=2.2};
        auto plan = Distribution::create(mpi, grid);
        Fields fields, root;
        if (!plan || ns_local_fields_init(fields, params, grid, plan->mode.begin, plan->mode.count) != 0 ||
            (mpi.rank == ROOT && ns_fields_init(root, params, grid) != 0)) failed = true;

        if (!mpi.any(failed)) {
            const size_t nr = plan->nr, modes = plan->modes;
            constexpr size_t band = NSCOUETTE_STENCIL_POINTS, half = band / 2;
            std::vector<double> derivative(nr * band);
            for (size_t r = 0; r < nr; ++r) {
                derivative[r * band + half] = 2.0;
                derivative[r * band + half - 1] = 1.0;
                derivative[r * band + half + 1] = -1.0;
            }
            if (mpi.rank == ROOT) {
                for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c)
                    for (size_t k = 0; k < modes; ++k)
                        for (size_t r = 0; r < nr; ++r)
                            root.u.component[c][k * nr + r] = coefficient(c, k, r);
            }
            plan->scatter(root, fields);
            plan->to_planes(fields, derivative);
            for (size_t r = 0; r < plan->plane.count; ++r) {
                const size_t global_r = plan->plane.begin + r;
                for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
                    for (size_t k = 0; k < modes; ++k) {
                        auto u = coefficient(c, k, global_r);
                        auto dr = 2.0 * u;
                        if (global_r > 0) dr -= coefficient(c, k, global_r - 1);
                        if (global_r + 1 < nr) dr += coefficient(c, k, global_r + 1);
                        const size_t index = (r * 2 * VELOCITY_COMPONENTS + c) * modes + k;
                        failed |= plan->velocity_planes(index) != u ||
                                  plan->velocity_planes(index + VELOCITY_COMPONENTS * modes) != dr;
                        plan->nonlinear_planes((r * VELOCITY_COMPONENTS + c) * modes + k) = -u;
                    }
                }
            }
            plan->to_modes(fields);
            for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c)
                for (size_t k = 0; k < fields.modes; ++k)
                    for (size_t r = 0; r < nr; ++r)
                        failed |= fields.nonlinear.component[c][k * nr + r] != -coefficient(c, fields.mode_begin + k, r);
            plan->gather(fields, root, true, true);
            if (mpi.rank == ROOT) {
                for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c)
                    for (size_t k = 0; k < modes; ++k)
                        for (size_t r = 0; r < nr; ++r)
                            failed |= root.nonlinear.component[c][k * nr + r] != -coefficient(c, k, r);
            }
        } else {
            failed = true;
        }

        // Check coverage and mapping independently of the exchange implementation.
        size_t mode_end = 0, plane_end = 0;
        for (int p = 0; p < mpi.size; ++p) {
            const auto m = partition(grid.m_f, p, mpi.size), r = partition(grid.n_r, p, mpi.size);
            failed |= m.begin != mode_end || r.begin != plane_end;
            mode_end += m.count;
            plane_end += r.count;
        }
        failed |= mode_end != (size_t)grid.m_f || plane_end != (size_t)grid.n_r;
        if (failed) std::fprintf(stderr, "rank %d failed distribution checks\n", mpi.rank);
        failed = mpi.any(failed);
        if (!failed && mpi.rank == ROOT) std::printf("PASS exact ownership and packets on %d ranks\n", mpi.size);
    }
    const int finalized = MPI_Finalize();
    return !failed && finalized == MPI_SUCCESS ? EXIT_SUCCESS : EXIT_FAILURE;
}
