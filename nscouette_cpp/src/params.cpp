/*
 * Part of nsCouette, translated from mod_params.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See ../../nscouette/License.txt.
 */

#include "params.h"
#include "file.h"

#include <algorithm>
#include <cerrno>
#include <cinttypes>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <new>
#include <stdexcept>
#include <utility>

#ifndef GIT_REV
#define GIT_REV "undef"
#endif
#ifndef ARCH_ID
#define ARCH_ID "undef"
#endif
#ifndef CMP_OPTS
#define CMP_OPTS "undef"
#endif


namespace nscouette {
const char nscouette_git_id[] = GIT_REV;
const char nscouette_arch_id[] = ARCH_ID;
const char nscouette_cmp_flgs[] = CMP_OPTS;

const struct runtime_parameters nscouette_defaults = {
    .grid = {},
    .gap = 0.0, .gra = 0.0, .nu = 0.0,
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
    .prl_th = {}, .prl_z = {},
};

static constexpr bool radial_space(int c)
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
        *repeat = strtoumax(token, nullptr, 10);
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
    return end != token && *end == '\0' && std::isfinite(*value);
}

static GridStatus read_radial_values(FILE *file, std::span<double> r)
{
    std::vector<char> token;
    const size_t count = r.size();
    size_t i = 0;
    int c = fgetc(file);
    GridStatus status = GridStatus::ok;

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
            if (len + 2 >= token.size()) {
                try {
                    if (token.size() > token.max_size() / 2) {
                        status = GridStatus::size_overflow;
                        break;
                    }
                    token.resize(token.empty() ? 32 : 2 * token.size());
                } catch (const std::length_error &) {
                    status = GridStatus::size_overflow;
                    break;
                } catch (const std::bad_alloc &) {
                    status = GridStatus::out_of_memory;
                    break;
                }
            }
            token[len++] = (char)c;
            c = fgetc(file);
        }
        if (status != GridStatus::ok) {
            break;
        }
        if (ferror(file)) {
            status = GridStatus::radial_io;
            break;
        }
        if (len == 0 || memchr(token.data(), '\0', len)) {
            status = GridStatus::radial_format;
            break;
        }
        token[len] = '\0';

        uintmax_t repeat;
        double value;
        if (!parse_radial_value(token.data(), &repeat, &value)) {
            status = GridStatus::radial_format;
            break;
        }
        while (repeat > 0 && i < count) {
            r[i++] = value;
            --repeat;
        }
    }
    return status;
}

static GridStatus read_radial_grid(std::span<double> r, FILE *diagnostics)
{
    File file{fopen("radial_distribution.in", "r")};
    if (!file) {
        return GridStatus::radial_io;
    }

    /* The original checks physical records before reading list-directed data. */
    uintmax_t records = 0;
    int last = '\n';
    int c;
    while ((c = fgetc(file.get())) != EOF) {
        records += last == '\n';
        last = c;
    }
    GridStatus status;
    if (ferror(file.get()) ||
        (diagnostics && fprintf(diagnostics, " nlines%12" PRIuMAX "\n", records) < 0)) {
        status = GridStatus::radial_io;
    } else if (records != r.size()) {
        status = GridStatus::radial_record_count;
    } else if (fseek(file.get(), 0, SEEK_SET) != 0) {
        status = GridStatus::radial_io;
    } else {
        status = read_radial_values(file.get(), r);
    }
    if (close_file(file) != 0 && status == GridStatus::ok) {
        status = GridStatus::radial_io;
    }
    return status;
}

GridStatus nscouette_read_old_radial_grid(std::span<double> r)
{
    File file{fopen("radial_distribution_old.in", "r")};
    if (!file) return GridStatus::radial_io;
    GridStatus status = read_radial_values(file.get(), r);
    if (close_file(file) != 0 && status == GridStatus::ok) status = GridStatus::radial_io;
    return status;
}

GridStatus nscouette_grid_init(const struct grid_parameters &params,
                                   Grid &grid, FILE *diagnostics)
{
    if (params.m_r < 2 || params.m_th < 1 || params.m_z0 < 1 ||
        !std::isfinite(params.alpha) || !std::isfinite(params.eta) ||
        params.eta < 0.0 || params.eta >= 1.0 ||
        !std::isfinite(params.k_th0) || params.k_th0 == 0.0 ||
        !std::isfinite(params.k_z0) || params.k_z0 == 0.0) {
        return GridStatus::invalid_argument;
    }
    if (params.alpha > 1.0) {
        return GridStatus::alpha_out_of_range;
    }

    const uint64_t n_th = 2 * (uint64_t)params.m_th;
    const uint64_t n_z = 2 * (uint64_t)params.m_z0;
    const uint64_t n_f = n_th * n_z;
    const uint64_t m_f = ((uint64_t)params.m_th + 1) * n_z;
    const size_t max_points = SIZE_MAX / sizeof(double);
    if (n_f > INT32_MAX || m_f > INT32_MAX ||
        std::max({static_cast<uint64_t>(params.m_r), n_th, n_z}) > max_points) {
        return GridStatus::size_overflow;
    }

    Grid next = {
        .m_z = (int32_t)n_z, .m_f = (int32_t)m_f,
        .n_r = params.m_r, .n_th = (int32_t)n_th, .n_z = (int32_t)n_z, .n_f = (int32_t)n_f,
        .len_r = 1.0, .len_th = 2.0 * nscouette_pi / params.k_th0,
        .len_z = 2.0 * nscouette_pi / params.k_z0,
        .r_i = params.eta / (1.0 - params.eta), .r_o = 1.0 / (1.0 - params.eta),
    };
    if (!std::isfinite((next.n_th - 1) * next.len_th) ||
        !std::isfinite((next.n_z - 1) * next.len_z)) {
        return GridStatus::invalid_argument;
    }

    try {
        next.r.resize(next.n_r);
        next.th.resize(next.n_th);
        next.z.resize(next.n_z);
    } catch (const std::length_error &) {
        return GridStatus::size_overflow;
    } catch (const std::bad_alloc &) {
        return GridStatus::out_of_memory;
    }

    if (params.alpha < 0.0) {
        GridStatus status = read_radial_grid(next.r, diagnostics);
        if (status != GridStatus::ok) {
            return status;
        }
    } else {
        double center = (next.r_i + next.r_o) / 2.0;
        double scale = 2.0 * std::asin(params.alpha);
        for (int32_t i = 0; i < next.n_r; ++i) {
            double node = std::cos(nscouette_pi * i / (next.n_r - 1));
            next.r[i] = params.alpha == 0.0 ? center - node / 2.0
                : center + std::asin(-params.alpha * node) / scale;
        }
    }
    /* Preserve the original multiply-then-divide order. */
    for (int32_t i = 0; i < next.n_th; ++i) {
        next.th[i] = i * next.len_th / next.n_th;
    }
    for (int32_t i = 0; i < next.n_z; ++i) {
        next.z[i] = i * next.len_z / next.n_z;
    }
    grid = std::move(next);
    return GridStatus::ok;
}

} // namespace nscouette
