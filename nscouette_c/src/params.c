/*
 * Part of nsCouette, translated from mod_params.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See ../../nscouette/License.txt.
 */

#include "params.h"

#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef GIT_REV
#define GIT_REV "undef"
#endif
#ifndef ARCH_ID
#define ARCH_ID "undef"
#endif
#ifndef CMP_OPTS
#define CMP_OPTS "undef"
#endif

const double nscouette_pi = 3.14159265358979323846264338327950288;
const double nscouette_epsilon = 1e-10;
const double nscouette_d_implicit = 0.51;
const double nscouette_tolerance_dterr = 5e-5;
const double complex nscouette_ii = I;
const bool nscouette_ifpad = true;
const char nscouette_git_id[] = GIT_REV;
const char nscouette_arch_id[] = ARCH_ID;
const char nscouette_cmp_flgs[] = CMP_OPTS;

const struct runtime_parameters nscouette_defaults = {
    .grid = {.alpha = 0.0},
    .courant = 0.25,
    .maxdt = 0.01,
    .init_dt = 1e-4,
    .variable_dt = true,
    .print_time_screen = 250,
    .numsteps = 10000,
    .dn_coeff = 1000000,
    .dn_ke = 50,
    .dn_vel = 50,
    .dn_nu = 50,
    .dn_hdf5 = 1000000,
    .dn_prbs = 10,
    .prl_r = {0.1, 0.2, 0.3, 0.5, 0.7, 0.9},
};

void nscouette_grid_destroy(struct nscouette_grid *grid)
{
    free(grid->r);
    free(grid->th);
    free(grid->z);
    *grid = (struct nscouette_grid){0};
}

static bool radial_space(int c)
{
    return c == ' ' || c == '\t' || c == '\r' || c == '\n';
}

/* Fortran list-directed reals allow D exponents and an exponent sign alone. */
static bool parse_radial_value(char *token, uintmax_t *repeat, double *value)
{
    *repeat = 1;
    char *star = strchr(token, '*');
    if (star) {
        *star = '\0';
        if (star == token || token + strspn(token, "0123456789") != star) {
            return false;
        }
        errno = 0;
        *repeat = strtoumax(token, NULL, 10);
        if (*repeat == 0 || errno == ERANGE) {
            return false;
        }
        token = star + 1;
    }

    size_t len = strspn(token, "0123456789.+-EeDd");
    if (len == 0 || token[len] != '\0') {
        return false;
    }
    char *exponent = strpbrk(token, "EeDd");
    if (exponent) {
        *exponent = 'e';
    } else {
        exponent = strpbrk(token + 1, "+-");
        if (exponent) {
            memmove(exponent + 1, exponent, strlen(exponent) + 1);
            *exponent = 'e';
        }
    }
    char *end;
    *value = strtod(token, &end);
    return end != token && *end == '\0' && isfinite(*value);
}

static enum grid_status read_radial_values(FILE *file, double *r, size_t count)
{
    char *token = NULL;
    size_t capacity = 0;
    size_t i = 0;
    int c = fgetc(file);
    enum grid_status status = GRID_OK;

    while (i < count) {
        bool comma_allowed = i > 0;
        for (;;) {
            if (radial_space(c)) {
                c = fgetc(file);
            } else if (c == ',' && comma_allowed) {
                comma_allowed = false;
                c = fgetc(file);
            } else {
                break;
            }
        }

        size_t len = 0;
        while (c != EOF && c != ',' && c != '/' && !radial_space(c)) {
            if (len + 2 >= capacity) {
                if (capacity > SIZE_MAX / 2) {
                    status = GRID_SIZE_OVERFLOW;
                    break;
                }
                size_t new_capacity = capacity ? 2 * capacity : 32;
                char *new_token = realloc(token, new_capacity);
                if (!new_token) {
                    status = GRID_OUT_OF_MEMORY;
                    break;
                }
                token = new_token;
                capacity = new_capacity;
            }
            token[len++] = (char)c;
            c = fgetc(file);
        }
        if (status != GRID_OK) {
            break;
        }
        if (ferror(file)) {
            status = GRID_RADIAL_IO;
            break;
        }
        if (len == 0 || memchr(token, '\0', len)) {
            status = GRID_RADIAL_FORMAT;
            break;
        }
        token[len] = '\0';

        uintmax_t repeat;
        double value;
        if (!parse_radial_value(token, &repeat, &value)) {
            status = GRID_RADIAL_FORMAT;
            break;
        }
        while (repeat > 0 && i < count) {
            r[i++] = value;
            --repeat;
        }
    }
    free(token);
    return status;
}

static enum grid_status read_radial_grid(double *r, size_t count, FILE *diagnostics)
{
    FILE *file = fopen("radial_distribution.in", "r");
    if (!file) {
        return GRID_RADIAL_IO;
    }

    /* The original checks physical records before reading list-directed data. */
    uintmax_t records = 0;
    int last = '\n';
    int c;
    while ((c = fgetc(file)) != EOF) {
        records += last == '\n';
        last = c;
    }
    enum grid_status status;
    if (ferror(file) ||
        (diagnostics && fprintf(diagnostics, " nlines%12" PRIuMAX "\n", records) < 0)) {
        status = GRID_RADIAL_IO;
    } else if (records != count) {
        status = GRID_RADIAL_RECORD_COUNT;
    } else if (fseek(file, 0, SEEK_SET) != 0) {
        status = GRID_RADIAL_IO;
    } else {
        status = read_radial_values(file, r, count);
    }
    if (fclose(file) != 0 && status == GRID_OK) {
        status = GRID_RADIAL_IO;
    }
    return status;
}

enum grid_status nscouette_read_old_radial_grid(double *r, size_t count)
{
    FILE *file = fopen("radial_distribution_old.in", "r");
    if (!file) return GRID_RADIAL_IO;
    enum grid_status status = read_radial_values(file, r, count);
    if (fclose(file) != 0 && status == GRID_OK) status = GRID_RADIAL_IO;
    return status;
}

enum grid_status nscouette_grid_init(const struct grid_parameters *params,
                                   struct nscouette_grid *grid, FILE *diagnostics)
{
    if (!params || !grid || params->m_r < 2 || params->m_th < 1 || params->m_z0 < 1 ||
        !isfinite(params->alpha) || !isfinite(params->eta) ||
        params->eta < 0.0 || params->eta >= 1.0 ||
        !isfinite(params->k_th0) || params->k_th0 == 0.0 ||
        !isfinite(params->k_z0) || params->k_z0 == 0.0) {
        return GRID_INVALID_ARGUMENT;
    }
    if (params->alpha > 1.0) {
        return GRID_ALPHA_OUT_OF_RANGE;
    }

    const uint64_t n_th = 2 * (uint64_t)params->m_th;
    const uint64_t n_z = 2 * (uint64_t)params->m_z0;
    const uint64_t n_f = n_th * n_z;
    const uint64_t m_f = ((uint64_t)params->m_th + 1) * n_z;
    const size_t max_points = SIZE_MAX / sizeof(double);
    if (n_f > INT32_MAX || m_f > INT32_MAX ||
        (uint32_t)params->m_r > max_points || n_th > max_points || n_z > max_points) {
        return GRID_SIZE_OVERFLOW;
    }

    struct nscouette_grid next = {
        .m_z = (int32_t)n_z, .m_f = (int32_t)m_f,
        .n_r = params->m_r, .n_th = (int32_t)n_th, .n_z = (int32_t)n_z, .n_f = (int32_t)n_f,
        .len_r = 1.0, .len_th = 2.0 * nscouette_pi / params->k_th0,
        .len_z = 2.0 * nscouette_pi / params->k_z0,
        .r_i = params->eta / (1.0 - params->eta), .r_o = 1.0 / (1.0 - params->eta),
    };
    if (!isfinite((next.n_th - 1) * next.len_th) ||
        !isfinite((next.n_z - 1) * next.len_z)) {
        return GRID_INVALID_ARGUMENT;
    }

    next.r = malloc((size_t)next.n_r * sizeof(*next.r));
    next.th = malloc((size_t)next.n_th * sizeof(*next.th));
    next.z = malloc((size_t)next.n_z * sizeof(*next.z));
    if (!next.r || !next.th || !next.z) {
        nscouette_grid_destroy(&next);
        return GRID_OUT_OF_MEMORY;
    }

    if (params->alpha < 0.0) {
        enum grid_status status = read_radial_grid(next.r, (size_t)next.n_r, diagnostics);
        if (status != GRID_OK) {
            nscouette_grid_destroy(&next);
            return status;
        }
    } else {
        double center = (next.r_i + next.r_o) / 2.0;
        double scale = 2.0 * asin(params->alpha);
        for (int32_t i = 0; i < next.n_r; ++i) {
            double node = cos(nscouette_pi * i / (next.n_r - 1));
            next.r[i] = params->alpha == 0.0 ? center - node / 2.0
                : center + asin(-params->alpha * node) / scale;
        }
    }
    /* Preserve the original multiply-then-divide order. */
    for (int32_t i = 0; i < next.n_th; ++i) {
        next.th[i] = i * next.len_th / next.n_th;
    }
    for (int32_t i = 0; i < next.n_z; ++i) {
        next.z[i] = i * next.len_z / next.n_z;
    }
    nscouette_grid_destroy(grid);
    *grid = next;
    return GRID_OK;
}
