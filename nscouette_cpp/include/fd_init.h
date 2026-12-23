/*
 * Part of nsCouette, translated from mod_fdInit.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See ../../nscouette/License.txt.
 */

#ifndef NSCOUETTE_FD_INIT_H
#define NSCOUETTE_FD_INIT_H

#include <cstddef>
#include <cstdint>
#include <span>

namespace nscouette {

enum class FdStatus {
    ok,
    invalid_argument,
    size_overflow,
    out_of_memory
};

/*
 * m is stencil length minus one (even, >= 4). n is grid length minus one
 * (>= m). x has n+1 finite coordinates, distinct within each stencil.
 * As in Fortran, coordinates must be scaled to keep the arithmetic finite.
 *
 * All indices are zero-based. The caller owns the buffers, which must be
 * mutually disjoint. The matrices are column-major:
 *
 *   mw_dx, mw_dxx: n+1 columns of band_ld doubles, band_ld >= m+1.
 *     Weight at operator row i and grid column j is stored at
 *     (m/2 + i - j) + j * band_ld when |i-j| <= m/2.
 *   dr1, dr2: m/2+1 columns of wall_ld doubles, wall_ld >= m/2+1.
 *     w[node + order * wall_ld] is a wall stencil's derivative weight.
 *     dr1 uses the first m/2+1 nodes, dr2 the last, both in grid order.
 *   intrdr: n+1 contiguous weights for integration with measure r dr.
 *
 * Padding and x are preserved. On a non-OK return no outputs are written.
 */
[[nodiscard]] FdStatus fd_matrix(std::int32_t m, std::int32_t n,
                                  std::span<const double> x, std::span<double> mw_dx,
                                  std::span<double> mw_dxx, std::size_t band_ld,
                                  std::span<double> dr1, std::span<double> dr2,
                                  std::size_t wall_ld, std::span<double> intrdr);

} // namespace nscouette

#endif
