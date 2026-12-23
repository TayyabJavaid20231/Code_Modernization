/*
 * Part of nsCouette, translated from mod_vars.f90 and the serial layouts.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "fields.h"

#include <stdint.h>
#include <stdlib.h>

int ns_velocity_alloc(struct ns_velocity *u, size_t count)
{
    if (count == 0 || count > SIZE_MAX / sizeof(double complex)) {
        return -1;
    }
    struct ns_velocity next = {0};
    for (size_t component = 0; component < VELOCITY_COMPONENTS; ++component) {
        next.component[component] = calloc(count, sizeof(double complex));
        if (!next.component[component]) {
            ns_velocity_free(&next);
            return -1;
        }
    }
    ns_velocity_free(u);
    *u = next;
    return 0;
}

void ns_velocity_free(struct ns_velocity *u)
{
    for (size_t component = 0; component < VELOCITY_COMPONENTS; ++component) {
        free(u->component[component]);
        u->component[component] = NULL;
    }
}

void ns_mode_wavenumbers(size_t m_th, size_t m_z, double k_th0, double k_z0,
                         double *k_th, double *k_z)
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

void ns_transpose(size_t rows, size_t cols, const double complex *in, double complex *out)
{
    for (size_t row = 0; row < rows; ++row) {
        for (size_t col = 0; col < cols; ++col) {
            out[col + row * cols] = in[row + col * rows];
        }
    }
}

int ns_fields_init(struct ns_fields *fields, const struct grid_parameters *params,
                   const struct nscouette_grid *grid)
{
    if (grid->n_r <= 0 || grid->m_f <= 0 || grid->m_z <= 0 || params->m_th <= 0 ||
        (uint64_t)grid->m_f != ((uint64_t)params->m_th + 1) * (uint64_t)grid->m_z ||
        (uint64_t)grid->m_f * (uint64_t)grid->n_r > SIZE_MAX / sizeof(double complex)) {
        return -1;
    }

    struct ns_fields next = {.nr = (size_t)grid->n_r, .modes = (size_t)grid->m_f};
    next.count = next.nr * next.modes;
    if (ns_velocity_alloc(&next.u, next.count) != 0 ||
        ns_velocity_alloc(&next.nonlinear, next.count) != 0) {
        ns_fields_free(&next);
        return -1;
    }
    next.pressure = calloc(next.count, sizeof(*next.pressure));
    next.k_th = malloc(next.modes * sizeof(*next.k_th));
    next.k_z = malloc(next.modes * sizeof(*next.k_z));
    if (!next.pressure || !next.k_th || !next.k_z) {
        ns_fields_free(&next);
        return -1;
    }
    ns_mode_wavenumbers((size_t)params->m_th, (size_t)grid->m_z,
                        params->k_th0, params->k_z0, next.k_th, next.k_z);
    ns_fields_free(fields);
    *fields = next;
    return 0;
}

void ns_fields_free(struct ns_fields *fields)
{
    ns_velocity_free(&fields->u);
    ns_velocity_free(&fields->nonlinear);
    free(fields->pressure);
    free(fields->k_th);
    free(fields->k_z);
    *fields = (struct ns_fields){0};
}
