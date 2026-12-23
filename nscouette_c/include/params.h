/*
 * Part of nsCouette, translated from mod_params.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See ../../nscouette/License.txt.
 */

#ifndef NSCOUETTE_PARAMS_H
#define NSCOUETTE_PARAMS_H

#include <complex.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>

enum {
    NSCOUETTE_STENCIL_POINTS = 9,
    NSCOUETTE_PROBE_COUNT = 6,
    NSCOUETTE_FFT_THREADS = 1
};

extern const double nscouette_pi, nscouette_epsilon;
extern const double nscouette_d_implicit, nscouette_tolerance_dterr;
extern const double complex nscouette_ii;
extern const bool nscouette_ifpad;
extern const char nscouette_git_id[], nscouette_arch_id[], nscouette_cmp_flgs[];

struct grid_parameters {
    int32_t m_r, m_th, m_z0;
    double k_th0, k_z0, eta, alpha;
};

struct runtime_parameters {
    struct grid_parameters grid;
    double gap, gra, nu;
    double courant, maxdt, init_dt;
    bool variable_dt;
    int32_t print_time_screen, numsteps;
    int32_t dn_coeff, dn_ke, dn_vel, dn_nu, dn_hdf5, dn_prbs;
    double prl_r[NSCOUETTE_PROBE_COUNT];
    double prl_th[NSCOUETTE_PROBE_COUNT];
    double prl_z[NSCOUETTE_PROBE_COUNT];
};

extern const struct runtime_parameters nscouette_defaults;

struct nscouette_grid {
    int32_t m_z, m_f, n_r, n_th, n_z, n_f;
    double len_r, len_th, len_z, r_i, r_o;
    double *r, *th, *z;
};

enum grid_status {
    GRID_OK,
    GRID_ALPHA_OUT_OF_RANGE,
    GRID_RADIAL_RECORD_COUNT,
    GRID_INVALID_ARGUMENT,
    GRID_SIZE_OVERFLOW,
    GRID_OUT_OF_MEMORY,
    GRID_RADIAL_IO,
    GRID_RADIAL_FORMAT
};

/*
 * Start with a zero-initialized grid. On success it owns r[n_r], th[n_th]
 * and z[n_z], indexed from zero. Reinitialization releases the old arrays
 * after the new grid is ready. A failure leaves the old grid intact.
 *
 * A negative alpha reads radial_distribution.in in the current directory
 * using the C numeric locale. Pass stdout for the original nlines diagnostic,
 * a different stream to redirect it, or NULL to omit it.
 */
enum grid_status nscouette_grid_init(const struct grid_parameters *params,
                                   struct nscouette_grid *grid, FILE *diagnostics);
void nscouette_grid_destroy(struct nscouette_grid *grid);
/* Read an existing checkpoint's radial file as a list of count reals. */
enum grid_status nscouette_read_old_radial_grid(double *r, size_t count);

#endif
