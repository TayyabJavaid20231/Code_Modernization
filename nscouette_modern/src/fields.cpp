/*
 * Part of nsCouette, translated from mod_vars.f90 and the serial layouts.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "fields.h"

#include <cstdint>
#include <new>
#include <stdexcept>
#include <utility>

namespace nscouette {

int ns_velocity_alloc(Velocity &u, size_t count)
{
    if (count == 0 || count > std::vector<Complex>{}.max_size()) return -1;

    Velocity next;
    try {
        for (auto &component : next.component) component.resize(count);
    } catch (const std::bad_alloc &) {
        return -1;
    }
    u = std::move(next);
    return 0;
}

void ns_mode_wavenumbers(size_t m_th, size_t m_z, double k_th0, double k_z0,
                         std::span<double> k_th, std::span<double> k_z)
{
    for (size_t z = 0; z < m_z; ++z) {
        double axial_mode = z <= m_z / 2 ? (double)z : -(double)(m_z - z);
        for (size_t th = 0; th <= m_th; ++th) {
            size_t mode = th + (m_th + 1) * z;
            k_th[mode] = (double)th * k_th0;
            k_z[mode] = axial_mode * k_z0;
        }
    }
}

void ns_transpose(size_t rows, size_t cols, std::span<const Complex> in, std::span<Complex> out)
{
    for (size_t row = 0; row < rows; ++row) {
        for (size_t col = 0; col < cols; ++col) {
            out[col + row * cols] = in[row + col * rows];
        }
    }
}

int ns_fields_init(Fields &fields, const grid_parameters &params,
                   const Grid &grid)
{
    return ns_local_fields_init(fields, params, grid, 0, static_cast<size_t>(grid.m_f));
}

int ns_local_fields_init(Fields &fields, const grid_parameters &params, const Grid &grid,
                         size_t mode_begin, size_t mode_count)
{
    if (grid.n_r <= 0 || grid.m_f <= 0 || grid.m_z <= 0 || params.m_th <= 0 ||
        (uint64_t)grid.m_f != ((uint64_t)params.m_th + 1) * (uint64_t)grid.m_z ||
        mode_count == 0 || mode_begin > (size_t)grid.m_f ||
        mode_count > (size_t)grid.m_f - mode_begin ||
        (uint64_t)mode_count * (uint64_t)grid.n_r > SIZE_MAX / sizeof(Complex)) {
        return -1;
    }

    Fields next = {.nr = (size_t)grid.n_r, .modes = mode_count, .mode_begin = mode_begin};
    next.count = next.nr * next.modes;
    if (ns_velocity_alloc(next.u, next.count) != 0 ||
        ns_velocity_alloc(next.nonlinear, next.count) != 0) return -1;

    try {
        next.pressure.resize(next.count);
        next.k_th.resize(next.modes);
        next.k_z.resize(next.modes);
    } catch (const std::length_error &) {
        return -1;
    } catch (const std::bad_alloc &) {
        return -1;
    }
    const size_t width = (size_t)params.m_th + 1, nz = (size_t)grid.m_z;
    for (size_t k = 0; k < mode_count; ++k) {
        size_t mode = mode_begin + k, z = mode / width;
        double axial_mode = z <= nz / 2 ? (double)z : -(double)(nz - z);
        next.k_th[k] = (double)(mode % width) * params.k_th0;
        next.k_z[k] = axial_mode * params.k_z0;
    }
    fields = std::move(next);
    return 0;
}

} // namespace nscouette
