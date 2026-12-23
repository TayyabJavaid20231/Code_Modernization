/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "initial.h"
#include "nonlinear.h"
#include "nscouette.h"

#include <cmath>
#include <cstdlib>

using namespace nscouette;

static void write_state(const Fields &fields, const Velocity &velocity, bool pressure)
{
    for (const auto &component : velocity.component)
        for (auto v : component) std::printf("%.17g %.17g\n", v.real(), v.imag());
    if (pressure)
        for (auto p : fields.pressure) std::printf("%.17g %.17g\n", p.real(), p.imag());
}

static bool setup(Configuration &config, Grid &grid)
{
    return read_configuration(*stdin, config) == RunStatus::ok &&
           nscouette_grid_init(config.run.grid, grid, nullptr) == GridStatus::ok;
}

#ifdef NSCOUETTE_SERIAL_REFERENCE
int main()
{
    Configuration config;
    Grid grid;
    Fields fields;
    if (!setup(config, grid) || ns_fields_init(fields, config.run.grid, grid) != 0 ||
        ns_initial_flow(config, grid, fields) != 0) return EXIT_FAILURE;
    write_state(fields, fields.u, false);
    auto step = TimeStepper::create(grid, fields);
    auto nonlinear = ns_nonlinear_create(grid);
    if (!step || !nonlinear || step->prepare(grid, fields, config.run.init_dt) != 0) return EXIT_FAILURE;
    for (bool predictor : {true, false}) {
        double cfl, correction;
        if (ns_nonlinear_evaluate(*nonlinear, config, grid, fields, step->dr(), &cfl, nullptr, 0) != 0)
            return EXIT_FAILURE;
        std::printf("%.17g\n", cfl);
        write_state(fields, fields.nonlinear, false);
        if (step->velocity(config, grid, fields, predictor, correction) != 0) return EXIT_FAILURE;
        std::printf("%.17g\n", correction);
        write_state(fields, fields.u, true);
    }
    return EXIT_SUCCESS;
}
#else
static bool verify(const Communicator &mpi)
{
    const bool root = mpi.rank == ROOT;
    Configuration config;
    Grid grid;
    // The test input uses an analytic grid. Broadcast configuration, then construct the same grid on all ranks.
    if (mpi.any(root && !setup(config, grid))) return false;
    mpi.broadcast(config);
    if (mpi.any(!root && nscouette_grid_init(config.run.grid, grid, nullptr) != GridStatus::ok)) return false;
    auto plan = Distribution::create(mpi, grid);
    Fields global, local;
    if (mpi.any(!plan || ns_local_fields_init(local, config.run.grid, grid, plan->mode.begin, plan->mode.count) != 0 ||
        (root && (ns_fields_init(global, config.run.grid, grid) != 0 || ns_initial_flow(config, grid, global) != 0))))
        return false;
    plan->scatter(global, local);
    if (root) write_state(global, global.u, false);
    auto step = TimeStepper::create(grid, local);
    auto nonlinear = Nonlinear::create(grid, plan->plane.count);
    if (mpi.any(!step || !nonlinear || step->prepare(grid, local, config.run.init_dt) != 0)) return false;
    for (bool predictor : {true, false}) {
        double cfl, local_cfl;
        ProbeValues values{};
        plan->to_planes(local, step->dr());
        if (mpi.any(nonlinear->evaluate(config, grid, *plan, &local_cfl, nullptr, values) != 0)) return false;
        mpi.check(MPI_Reduce(&local_cfl, &cfl, 1, MPI_DOUBLE, MPI_MIN, ROOT, mpi.handle), "reduce test CFL");
        plan->to_modes(local);
        plan->gather(local, global, false, true);
        if (root) {
            std::printf("%.17g\n", cfl);
            write_state(global, global.nonlinear, false);
        }
        std::array<double, 2> local_norms{}, norms{};
        if (mpi.any(step->velocity(config, grid, local, predictor, local_norms) != 0)) return false;
        mpi.check(MPI_Reduce(local_norms.data(), norms.data(), norms.size(), MPI_DOUBLE, MPI_MAX,
                             ROOT, mpi.handle), "reduce test correction");
        plan->gather(local, global, true);
        if (root) {
            std::printf("%.17g\n", norms[0] == 0 ? 0 : std::sqrt(norms[1] / norms[0]));
            write_state(global, global.u, true);
        }
    }
    return true;
}

int main(int argc, char **argv)
{
    int threading;
    if (MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &threading) != MPI_SUCCESS) return EXIT_FAILURE;
    bool ok = false;
    {
        const Communicator mpi(MPI_COMM_WORLD);
        Kokkos::ScopeGuard guard(argc, argv);
        if (!mpi.any(threading < MPI_THREAD_FUNNELED)) ok = verify(mpi);
    }
    return MPI_Finalize() == MPI_SUCCESS && ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
#endif
