/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_PARALLEL_H
#define NSCOUETTE_PARALLEL_H

#include <Kokkos_Core.hpp>
#include <algorithm>

namespace nscouette {

// FFTW and LAPACK consume host buffers.
using HostExecution = Kokkos::DefaultHostExecutionSpace;
using HostRange = Kokkos::RangePolicy<HostExecution, Kokkos::IndexType<std::size_t>>;
template<class T>
using HostView = Kokkos::View<T *, Kokkos::HostSpace>;

inline std::size_t host_workers(std::size_t items)
{
    return std::min(items, static_cast<std::size_t>(HostExecution().concurrency()));
}

} // namespace nscouette
#endif
