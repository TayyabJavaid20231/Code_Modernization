/*
 * Part of nsCouette, translated from mod_params.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See ../../nscouette/License.txt.
 */

#ifndef NSCOUETTE_PARAMS_H
#define NSCOUETTE_PARAMS_H

#include <cstdint>
#include <cstdio>
#include <array>
#include <complex>
#include <span>
#include <vector>

namespace nscouette {

using Complex = std::complex<double>;

inline constexpr int NSCOUETTE_STENCIL_POINTS = 9;
inline constexpr int NSCOUETTE_PROBE_COUNT = 6;
inline constexpr int NSCOUETTE_FFT_THREADS = 1;
inline constexpr double nscouette_pi = 3.14159265358979323846264338327950288;
inline constexpr double nscouette_epsilon = 1e-10;
inline constexpr double nscouette_d_implicit = 0.51;
inline constexpr double nscouette_tolerance_dterr = 5e-5;
inline constexpr Complex nscouette_ii{0.0, 1.0};
inline constexpr bool nscouette_ifpad = true;
extern const char nscouette_git_id[], nscouette_arch_id[], nscouette_cmp_flgs[];

struct grid_parameters {
    int32_t m_r{}, m_th{}, m_z0{};
    double k_th0{}, k_z0{}, eta{}, alpha{};
};

struct runtime_parameters {
    struct grid_parameters grid{};
    double gap{}, gra{}, nu{};
    double courant{}, maxdt{}, init_dt{};
    bool variable_dt{};
    int32_t print_time_screen{}, numsteps{};
    int32_t dn_coeff{}, dn_ke{}, dn_vel{}, dn_nu{}, dn_hdf5{}, dn_prbs{};
    std::array<double, NSCOUETTE_PROBE_COUNT> prl_r{};
    std::array<double, NSCOUETTE_PROBE_COUNT> prl_th{};
    std::array<double, NSCOUETTE_PROBE_COUNT> prl_z{};
};

extern const struct runtime_parameters nscouette_defaults;

struct Grid {
    int32_t m_z{}, m_f{}, n_r{}, n_th{}, n_z{}, n_f{};
    double len_r{}, len_th{}, len_z{}, r_i{}, r_o{};
    std::vector<double> r{}, th{}, z{};
};

enum class GridStatus {
    ok,
    alpha_out_of_range,
    radial_record_count,
    invalid_argument,
    size_overflow,
    out_of_memory,
    radial_io,
    radial_format
};

/*
 * Start with a zero-initialized grid. On success it owns r[n_r], th[n_th]
 * and z[n_z], indexed from zero. Reinitialization releases the old arrays
 * after the new grid is ready. A failure leaves the old grid intact.
 *
 * A negative alpha reads radial_distribution.in in the current directory
 * using the C numeric locale. Pass stdout for the original nlines diagnostic,
 * a different stream to redirect it, or nullptr to omit it.
 */
[[nodiscard]] GridStatus nscouette_grid_init(const grid_parameters &params,
                                              Grid &grid, FILE *diagnostics);
/* Read an existing checkpoint's radial file as a list of count reals. */
[[nodiscard]] GridStatus nscouette_read_old_radial_grid(std::span<double> r);

} // namespace nscouette

#endif
