/*
 * Part of nsCouette, translated from mod_fdInit.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See ../../nscouette/License.txt for the license and warranty terms.
 */

#include "fd_init.h"

#include <algorithm>
#include <cmath>
#include <new>
#include <stdexcept>
#include <vector>

namespace nscouette {

/* Lagrange finite-difference recurrence from fd_Weigths. */
static void fd_weights(double x0, const double *x, size_t points,
                       size_t order, double *weights, size_t ld)
{
    for (size_t k = 0; k <= order; ++k) {
        for (size_t j = 0; j < points; ++j) {
            weights[j + k * ld] = 0.0;
        }
    }

    double previous_product = 1.0;
    double offset = x[0] - x0;
    weights[0] = 1.0;
    for (size_t i = 1; i < points; ++i) {
        size_t max_order = std::min(i, order);
        double product = 1.0;
        double previous_offset = offset;
        offset = x[i] - x0;
        for (size_t j = 0; j < i; ++j) {
            double spacing = x[i] - x[j];
            product *= spacing;

            /* Form the new row before updating weights for the last old node. */
            if (j == i - 1) {
                for (size_t k = max_order; k > 0; --k) {
                    weights[i + k * ld] = previous_product *
                        ((double)k * weights[j + (k - 1) * ld] -
                         previous_offset * weights[j + k * ld]) / product;
                }
                weights[i] = -previous_product * previous_offset * weights[j] /
                             product;
            }

            for (size_t k = max_order; k > 0; --k) {
                weights[j + k * ld] = (offset * weights[j + k * ld] -
                    (double)k * weights[j + (k - 1) * ld]) / spacing;
            }
            weights[j] = offset * weights[j] / spacing;
        }
        previous_product = product;
    }
}

FdStatus fd_matrix(std::int32_t m, std::int32_t n,
                                  std::span<const double> x, std::span<double> mw_dx,
                                  std::span<double> mw_dxx, std::size_t band_ld,
                                  std::span<double> dr1, std::span<double> dr2,
                                  std::size_t wall_ld, std::span<double> intrdr)
{
    if (m < 4 || m % 2 != 0 || n < m) {
        return FdStatus::invalid_argument;
    }

    const size_t max_elements = SIZE_MAX / sizeof(double);
    if ((uintmax_t)n >= max_elements) {
        return FdStatus::size_overflow;
    }

    const size_t points = (size_t)n + 1;
    const size_t stencil = (size_t)m + 1;
    const size_t width = (size_t)m / 2;
    const size_t wall_points = width + 1;
    if (band_ld < stencil || wall_ld < wall_points) {
        return FdStatus::invalid_argument;
    }
    if (band_ld > max_elements / points || wall_ld > max_elements / wall_points) {
        return FdStatus::size_overflow;
    }

    if (x.size() < points || mw_dx.size() < band_ld * points ||
        mw_dxx.size() < band_ld * points || dr1.size() < wall_ld * wall_points ||
        dr2.size() < wall_ld * wall_points || intrdr.size() < points) {
        return FdStatus::invalid_argument;
    }

    /* A pair up to m indices apart can share a stencil. */
    for (size_t i = 0; i < points; ++i) {
        if (!std::isfinite(x[i])) {
            return FdStatus::invalid_argument;
        }
        for (size_t j = i - std::min(i, stencil - 1); j < i; ++j) {
            if (x[i] == x[j]) {
                return FdStatus::invalid_argument;
            }
        }
    }

    /* band_ld * points bounds stencil squared, including its byte size. */
    std::vector<double> weights;
    try {
        weights.resize(stencil * stencil);
    } catch (const std::length_error &) {
        return FdStatus::size_overflow;
    } catch (const std::bad_alloc &) {
        return FdStatus::out_of_memory;
    }

    for (size_t j = 0; j < points; ++j) {
        for (size_t row = 0; row < stencil; ++row) {
            mw_dx[row + j * band_ld] = 0.0;
            mw_dxx[row + j * band_ld] = 0.0;
        }
        intrdr[j] = 0.0;
    }

    for (size_t i = 0; i < points; ++i) {
        size_t left = i - std::min(i, width);
        size_t right = i + std::min(points - 1 - i, width);
        size_t count = right - left + 1;
        fd_weights(x[i], x.data() + left, count, 2, weights.data(), count);

        for (size_t node = 0; node < count; ++node) {
            size_t band_row = width + (i - left) - node;
            size_t entry = band_row + (left + node) * band_ld;
            mw_dx[entry] = weights[node + count];
            mw_dxx[entry] = weights[node + 2 * count];
        }
    }

    fd_weights(x[0], x.data(), wall_points, width, dr1.data(), wall_ld);
    fd_weights(x[points - 1], x.data() + points - wall_points, wall_points,
               width, dr2.data(), wall_ld);

    /* Integrate local interpolants over the intervals to either side. */
    for (size_t i = 0; i < points; ++i) {
        size_t left = i - std::min(i, width);
        size_t right = i + std::min(points - 1 - i, width);
        size_t count = right - left + 1;
        double forward = x[i + (i < points - 1)] - x[i];
        double backward = x[i - (i > 0)] - x[i];
        double e1 = 1.0;
        double e2 = 1.0;
        fd_weights(x[i], x.data() + left, count, count - 1, weights.data(), count);
        for (size_t k = 0; k < count; ++k) {
            e1 = e1 * forward / (double)(k + 1);
            e2 = e2 * backward / (double)(k + 1);
            for (size_t node = 0; node < count; ++node) {
                intrdr[left + node] += 0.5 * (e1 - e2) *
                    weights[node + k * count] * x[i];
            }
        }
    }

    return FdStatus::ok;
}

} // namespace nscouette
