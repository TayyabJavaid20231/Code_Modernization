/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_DISTRIBUTION_H
#define NSCOUETTE_DISTRIBUTION_H

#include "fields.h"
#include "parallel.h"

#include <mpi.h>
#include <memory>
#include <type_traits>

namespace nscouette {

inline constexpr int ROOT = 0;

struct Communicator {
    explicit Communicator(MPI_Comm comm);
    void check(int status, const char *operation) const;
    [[nodiscard]] bool any(bool failed) const;
    template<class T> void broadcast(T &values) const
    {
        static_assert(std::is_trivially_copyable_v<T>);
        check(MPI_Bcast(&values, sizeof(T), MPI_BYTE, ROOT, handle), "broadcast metadata");
    }
    MPI_Comm handle;
    int rank{}, size{};
};

struct Block {
    size_t begin{}, count{};
};

Block partition(size_t extent, int rank, int size);

struct Distribution {
    [[nodiscard]] static std::unique_ptr<Distribution> create(const Communicator &, const Grid &);

    void scatter(const Fields &global, Fields &local) const;
    void gather(const Fields &local, Fields &global, bool pressure, bool advection = false) const;
    void gather_energy(const double *local, double *global) const;
    void to_planes(const Fields &, std::span<const double> derivative);
    void to_modes(Fields &);

    const Communicator mpi;
    const size_t nr, modes;
    const Block mode, plane;
    HostView<Complex> velocity_planes; // [local radial][u_r,u_th,u_z,dr_u_r,dr_u_th,dr_u_z][global mode]
    HostView<Complex> nonlinear_planes; // [local radial][component][global mode]
    double packing_seconds{}, exchange_seconds{};
    double remote_bytes{};

private:
    Distribution(const Communicator &mpi, const Grid &grid);
    struct Counts {
        std::vector<int> counts, offsets;
    };
    void exchange(const Counts &send, const Counts &receive);
    std::vector<Block> mode_blocks_, plane_blocks_;
    Counts field_, energy_, forward_send_, forward_receive_, reverse_send_, reverse_receive_;
    HostView<Complex> send_, receive_;
};

} // namespace nscouette
#endif
