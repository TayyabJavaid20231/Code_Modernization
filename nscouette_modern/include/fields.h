/*
 * Part of nsCouette, translated from mod_vars.f90 and the serial layouts.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef NSCOUETTE_FIELDS_H
#define NSCOUETTE_FIELDS_H

#include "params.h"

#include <array>
#include <cstddef>

namespace nscouette {

enum velocity_component { VELOCITY_R, VELOCITY_TH, VELOCITY_Z, VELOCITY_COMPONENTS };

struct Velocity {
    std::array<std::vector<Complex>, VELOCITY_COMPONENTS> component{};
};

struct Fields {
    size_t nr{}, modes{}, count{}, mode_begin{};
    Velocity u{}, nonlinear{};
    std::vector<Complex> pressure{};
    std::vector<double> k_th{}, k_z{};
};

[[nodiscard]] int ns_velocity_alloc(Velocity &u, size_t count);
// Replaces the storage on success and preserves it on failure.
[[nodiscard]] int ns_fields_init(Fields &fields, const grid_parameters &params, const Grid &grid);
[[nodiscard]] int ns_local_fields_init(Fields &fields, const grid_parameters &params,
                                      const Grid &grid, size_t mode_begin, size_t mode_count);

/* Mode-major columns with unit radial stride: radial + mode * nr.
 * Within each mode index, azimuthal frequency varies fastest.
 */
void ns_mode_wavenumbers(size_t m_th, size_t m_z, double k_th0, double k_z0,
                         std::span<double> k_th, std::span<double> k_z);
/* Disjoint, compact column-major arrays: rows x cols to cols x rows. */
void ns_transpose(size_t rows, size_t cols, std::span<const Complex> in, std::span<Complex> out);

} // namespace nscouette

#endif
