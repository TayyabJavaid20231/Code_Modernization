/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "distribution.h"

#include <climits>
#include <cstdlib>
#include <limits>
#include <stdexcept>

namespace nscouette {

Communicator::Communicator(MPI_Comm comm) : handle(comm)
{
    check(MPI_Comm_rank(handle, &rank), "query rank");
    check(MPI_Comm_size(handle, &size), "query communicator size");
}

void Communicator::check(int status, const char *operation) const
{
    if (status == MPI_SUCCESS) return;
    char error[MPI_MAX_ERROR_STRING]{};
    int length = 0;
    if (MPI_Error_string(status, error, &length) != MPI_SUCCESS) length = 0;
    std::fprintf(stderr, "nsCouette rank %d: MPI could not %s (%d %.*s)\n",
                 rank, operation, status, length, error);
    MPI_Abort(handle, status);
    std::abort();
}

bool Communicator::any(bool failed) const
{
    int local = failed, global = 0;
    check(MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MAX, handle), "share phase status");
    return global != 0;
}

Block partition(size_t extent, int rank, int size)
{
    const size_t q = extent / size, r = extent % size, k = rank;
    return {k * q + std::min(k, r), q + (k < r)};
}

Distribution::Distribution(const Communicator &communicator, const Grid &grid)
    : mpi(communicator), nr(grid.n_r), modes(grid.m_f),
      mode(partition(modes, mpi.rank, mpi.size)), plane(partition(nr, mpi.rank, mpi.size))
{
    if (modes < (size_t)mpi.size || nr < (size_t)mpi.size)
        throw std::invalid_argument("rank count exceeds the radial or spectral extent");

    if (static_cast<uint64_t>(nr) * modes > INT_MAX / 2)
        throw std::length_error("global spectral field exceeds MPI count or displacement limit");

    // MPI counts are numbers of doubles. std::complex<double> supports access as pairs.
    static_assert(sizeof(Complex) == 2 * sizeof(double));
    constexpr size_t doubles_per_value = 2;
    constexpr size_t velocity_slots = 2 * VELOCITY_COMPONENTS;
    auto append = [](Counts &layout, uint64_t count, uint64_t offset) {
        if (offset > INT_MAX || count > INT_MAX - offset)
            throw std::length_error("MPI count or displacement exceeds INT_MAX");
        layout.counts.push_back(static_cast<int>(count));
        layout.offsets.push_back(static_cast<int>(offset));
    };

    for (int p = 0; p < mpi.size; ++p) {
        auto m = partition(modes, p, mpi.size), r = partition(nr, p, mpi.size);
        mode_blocks_.push_back(m);
        plane_blocks_.push_back(r);
        append(field_, m.count * nr * doubles_per_value, m.begin * nr * doubles_per_value);
        append(energy_, m.count, m.begin);
        uint64_t send_scale = mode.count * velocity_slots * doubles_per_value;
        uint64_t recv_scale = plane.count * velocity_slots * doubles_per_value;
        append(forward_send_, send_scale * r.count, send_scale * r.begin);
        append(forward_receive_, recv_scale * m.count, recv_scale * m.begin);
        append(reverse_send_, recv_scale * m.count / 2, recv_scale * m.begin / 2);
        append(reverse_receive_, send_scale * r.count / 2, send_scale * r.begin / 2);
    }

    send_ = HostView<Complex>("MPI send", std::max(mode.count * nr * velocity_slots,
                                        plane.count * modes * VELOCITY_COMPONENTS));
    receive_ = HostView<Complex>("MPI receive", std::max(plane.count * modes * velocity_slots,
                                           mode.count * nr * VELOCITY_COMPONENTS));
    velocity_planes = HostView<Complex>("plane velocity and derivative", plane.count * modes * velocity_slots);
    nonlinear_planes = HostView<Complex>("plane advection", plane.count * modes * VELOCITY_COMPONENTS);
}

std::unique_ptr<Distribution> Distribution::create(const Communicator &mpi, const Grid &grid) try
{
    return std::unique_ptr<Distribution>(new Distribution(mpi, grid));
} catch (const std::exception &error) {
    std::fprintf(stderr, "nsCouette rank %d: create distribution: %s\n", mpi.rank, error.what());
    return {};
}

void Distribution::scatter(const Fields &global, Fields &local) const
{
    auto scatter_one = [&](const auto &source, auto &destination) {
        mpi.check(MPI_Scatterv(source.data(), field_.counts.data(), field_.offsets.data(), MPI_DOUBLE,
                             destination.data(), field_.counts[mpi.rank], MPI_DOUBLE, ROOT, mpi.handle),
                  "scatter spectral coefficients");
    };
    for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) scatter_one(global.u.component[c], local.u.component[c]);
    scatter_one(global.pressure, local.pressure);
    auto scatter_wavenumbers = [&](const auto &source, auto &destination) {
        mpi.check(MPI_Scatterv(source.data(), energy_.counts.data(), energy_.offsets.data(), MPI_DOUBLE,
                               destination.data(), energy_.counts[mpi.rank], MPI_DOUBLE, ROOT, mpi.handle),
                  "scatter wavenumbers");
    };
    scatter_wavenumbers(global.k_th, local.k_th);
    scatter_wavenumbers(global.k_z, local.k_z);
}

void Distribution::gather(const Fields &local, Fields &global, bool pressure, bool advection) const
{
    auto gather_one = [&](const auto &source, auto &destination) {
        mpi.check(MPI_Gatherv(source.data(), field_.counts[mpi.rank], MPI_DOUBLE,
                            destination.data(), field_.counts.data(), field_.offsets.data(), MPI_DOUBLE,
                            ROOT, mpi.handle), "gather spectral coefficients");
    };
    for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) gather_one(local.u.component[c], global.u.component[c]);
    if (pressure) {
        gather_one(local.pressure, global.pressure);
        gather_energy(local.k_th.data(), global.k_th.data());
        gather_energy(local.k_z.data(), global.k_z.data());
    }
    if (advection) {
        for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c)
            gather_one(local.nonlinear.component[c], global.nonlinear.component[c]);
    }
}

void Distribution::gather_energy(const double *local, double *global) const
{
    mpi.check(MPI_Gatherv(local, energy_.counts[mpi.rank], MPI_DOUBLE, global,
                         energy_.counts.data(), energy_.offsets.data(), MPI_DOUBLE, ROOT, mpi.handle),
              "gather mode energies");
}

void Distribution::exchange(const Counts &send, const Counts &receive)
{
    const double start = MPI_Wtime();
    mpi.check(MPI_Alltoallv(send_.data(), send.counts.data(), send.offsets.data(), MPI_DOUBLE,
                            receive_.data(), receive.counts.data(), receive.offsets.data(), MPI_DOUBLE,
                            mpi.handle), "transpose spectral data");
    exchange_seconds += MPI_Wtime() - start;
    remote_bytes += (send.offsets.back() + send.counts.back() - send.counts[mpi.rank]) * (double)sizeof(double);
}

void Distribution::to_planes(const Fields &fields, std::span<const double> derivative)
{
    constexpr size_t components = VELOCITY_COMPONENTS, slots = 2 * components;
    constexpr size_t band = NSCOUETTE_STENCIL_POINTS, half = band / 2;
    const double start = MPI_Wtime();
    Kokkos::parallel_for("spectral derivative and plane pack", HostRange(0, fields.count), [&](size_t index) {
        const size_t m = index / nr, r = index % nr;
        // Each peer block has the same width, including uneven radial partitions.
        const size_t packet = r * slots * mode.count + m;
        const size_t first = r < half ? 0 : r - half, last = std::min(nr - 1, r + half);
        for (size_t c = 0; c < components; ++c) {
            const auto *u = fields.u.component[c].data() + m * nr;
            Complex dr = 0.0;
            for (size_t j = first; j <= last; ++j) dr += derivative[j * band + half + r - j] * u[j];
            send_(packet + c * mode.count) = u[r];
            send_(packet + (c + components) * mode.count) = dr;
        }
    });
    HostExecution().fence("plane packets ready for MPI");
    packing_seconds += MPI_Wtime() - start;
    exchange(forward_send_, forward_receive_);
    const double unpack = MPI_Wtime();
    Kokkos::parallel_for("unpack radial planes", HostRange(0, plane.count * slots), [&](size_t row) {
        for (int p = 0; p < mpi.size; ++p) {
            const auto [begin, count] = mode_blocks_[p];
            const size_t offset = forward_receive_.offsets[p] / 2 + row * count;
            std::copy_n(receive_.data() + offset, count, velocity_planes.data() + row * modes + begin);
        }
    });
    HostExecution().fence("radial planes ready for FFTW");
    packing_seconds += MPI_Wtime() - unpack;
}

void Distribution::to_modes(Fields &fields)
{
    constexpr size_t components = VELOCITY_COMPONENTS;
    const double start = MPI_Wtime();
    Kokkos::parallel_for("pack nonlinear modes", HostRange(0, modes * components), [&](size_t row) {
        const size_t m = row / components, c = row % components;
        const size_t offset = row * plane.count;
        for (size_t r = 0; r < plane.count; ++r)
            send_(offset + r) = nonlinear_planes((r * components + c) * modes + m);
    });
    HostExecution().fence("mode packets ready for MPI");
    packing_seconds += MPI_Wtime() - start;
    exchange(reverse_send_, reverse_receive_);
    const double unpack = MPI_Wtime();
    Kokkos::parallel_for("unpack nonlinear modes", HostRange(0, mode.count * components), [&](size_t row) {
        const size_t m = row / components, c = row % components;
        for (int p = 0; p < mpi.size; ++p) {
            const auto [begin, count] = plane_blocks_[p];
            const size_t offset = reverse_receive_.offsets[p] / 2 + row * count;
            std::copy_n(receive_.data() + offset, count, fields.nonlinear.component[c].data() + m * nr + begin);
        }
    });
    HostExecution().fence("nonlinear modes ready for solve");
    packing_seconds += MPI_Wtime() - unpack;
}

} // namespace nscouette
