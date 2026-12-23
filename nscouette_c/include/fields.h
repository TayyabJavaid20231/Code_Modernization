/*
 * Part of nsCouette, translated from mod_vars.f90 and the serial layouts.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef NSCOUETTE_FIELDS_H
#define NSCOUETTE_FIELDS_H

#include "params.h"

#include <complex.h>
#include <stddef.h>

enum velocity_component { VELOCITY_R, VELOCITY_TH, VELOCITY_Z, VELOCITY_COMPONENTS };

struct ns_velocity {
    double complex *component[VELOCITY_COMPONENTS];
};

struct ns_fields {
    size_t nr, modes, count;
    struct ns_velocity u, nonlinear;
    double complex *pressure;
    double *k_th, *k_z;
};

/* A zero-initialized owner can be freed after a failed allocation. */
int ns_velocity_alloc(struct ns_velocity *u, size_t count);
void ns_velocity_free(struct ns_velocity *u);
int ns_fields_init(struct ns_fields *fields, const struct grid_parameters *params,
                   const struct nscouette_grid *grid);
void ns_fields_free(struct ns_fields *fields);

/* Mode-major columns with unit radial stride: radial + mode * nr.
 * Within each mode index, azimuthal frequency varies fastest.
 */
void ns_mode_wavenumbers(size_t m_th, size_t m_z, double k_th0, double k_z0,
                         double *k_th, double *k_z);
/* Disjoint, compact column-major arrays: rows x cols to cols x rows. */
void ns_transpose(size_t rows, size_t cols, const double complex *in, double complex *out);

#endif
