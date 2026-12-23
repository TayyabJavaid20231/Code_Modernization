/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_inOut.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "diagnostics.h"
#include "initial.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

enum { KE_MODE, KE_TH, KE_Z, KE_TOTAL, TORQUE, DIAGNOSTIC_FILES };

struct probe {
    FILE *file;
    size_t r, sample;
};

struct ns_diagnostics {
    FILE *files[DIAGNOSTIC_FILES];
    struct probe probes[NSCOUETTE_PROBE_COUNT];
    double *energy;
};

/* Preserve the 25-column Fortran diagnostic format with a three-digit exponent. */
static void es25(FILE *out, double value)
{
    if (!isfinite(value)) {
        fprintf(out, "%25s", isnan(value) ? "NaN" : (value < 0.0 ? "-Infinity" : "Infinity"));
        return;
    }
    char text[32], result[48];
    snprintf(text, sizeof(text), "%.13E", value);
    char *exp = strchr(text, 'E');
    int exponent = atoi(exp + 1);
    *exp = '\0';
    snprintf(result, sizeof(result), "%sE%+04d", text, exponent);
    fprintf(out, "%25s", result);
}

static int finish_row(FILE *file)
{
    return fputc('\n', file) == EOF || ferror(file) ? -1 : 0;
}

int ns_diagnostics_close(struct ns_diagnostics *out)
{
    int status = 0;
    if (!out) return status;
    for (size_t i = 0; i < DIAGNOSTIC_FILES; ++i) {
        if (out->files[i] && fclose(out->files[i]) != 0) status = -1;
    }
    for (size_t i = 0; i < NSCOUETTE_PROBE_COUNT; ++i) {
        if (out->probes[i].file && fclose(out->probes[i].file) != 0) status = -1;
    }
    free(out->energy);
    free(out);
    return status;
}

struct ns_diagnostics *ns_diagnostics_open(const struct ns_control *config,
                                           const struct nscouette_grid *grid)
{
    struct ns_diagnostics *out = calloc(1, sizeof(*out));
    if (!out) return NULL;
    out->energy = malloc((size_t)grid->m_f * sizeof(*out->energy));
    if (!out->energy) goto fail;
    const char *names[] = {"ke_mode", "ke_th", "ke_z", "ke_total", "torque"};
    const char *mode = config->restart == 1 ? "a" : "w";
    for (size_t i = 0; i < DIAGNOSTIC_FILES; ++i) {
        out->files[i] = fopen(names[i], mode);
        if (!out->files[i]) goto fail;
    }

    struct ns_control printed = *config;
    size_t nx = (size_t)grid->n_th * 3 / 2, nz = (size_t)grid->n_z * 3 / 2;
    for (size_t i = 0; i < NSCOUETTE_PROBE_COUNT; ++i) {
        double r = grid->r_i + config->run.prl_r[i];
        double th = grid->len_th * config->run.prl_th[i];
        double z = grid->len_z * config->run.prl_z[i];
        printed.run.prl_r[i] = r;
        printed.run.prl_th[i] = th;
        printed.run.prl_z[i] = z;
        size_t ir = 0;
        for (size_t j = 1; j < (size_t)grid->n_r; ++j) {
            if (fabs(grid->r[j] - r) < fabs(grid->r[ir] - r)) ir = j;
        }
        size_t ith = (size_t)(th / grid->len_th * (double)(nx - 1));
        size_t iz = (size_t)(z / grid->len_z * (double)(nz - 1));
        char path[24];
        snprintf(path, sizeof(path), "probe%02zu.dat", i + 1);
        FILE *file = fopen(path, mode);
        if (!file) goto fail;
        out->probes[i] = (struct probe){.file = file, .r = ir, .sample = ith + nx * iz};
        if (config->restart != 1 &&
            fprintf(file, "# Time series data from probe %02zu on rank 00000\n"
                          "# Radial location n_r = %05zu n_rp = %04zu r =%23.15E\n"
                          "# Azimuthal location n_th = %05zu th =%23.15E\n"
                          "# Axial location n_z = %05zu z =%23.15E\n"
                          "# Time, u_r, u_th, u_z \n",
                    i + 1, ir + 1, ir + 1, grid->r[ir], ith + 1, th, iz + 1, z) < 0) goto fail;
    }
    FILE *settings = fopen("parameters.out", "w");
    if (!settings) goto fail;
    int status = ns_write_control(settings, &printed);
    if (fclose(settings) != 0 || status != 0) goto fail;
    return out;

fail:
    ns_diagnostics_close(out);
    return NULL;
}

int ns_diagnostics_probe(struct ns_diagnostics *out, size_t radial, double time,
                         const double *ur, const double *uth, const double *uz)
{
    for (size_t i = 0; i < NSCOUETTE_PROBE_COUNT; ++i) {
        const struct probe *probe = &out->probes[i];
        if (radial == probe->r) {
            es25(probe->file, time);
            es25(probe->file, ur[probe->sample]);
            es25(probe->file, uth[probe->sample]);
            es25(probe->file, uz[probe->sample]);
            if (finish_row(probe->file) != 0) return -1;
        }
    }
    return 0;
}

static double norm_squared(double complex value)
{
    return creal(value) * creal(value) + cimag(value) * cimag(value);
}

int ns_diagnostics_energy(struct ns_diagnostics *out, const struct ns_control *config,
                          const struct nscouette_grid *grid, const struct ns_fields *fields,
                          const struct ns_step *step, double time)
{
    size_t width = (size_t)config->run.grid.m_th + 1;
    size_t nz = (size_t)grid->m_z;
    const double *integral = ns_step_integration_row(step);
    double eta = config->run.grid.eta;
    for (size_t mode = 0; mode < fields->modes; ++mode) {
        double energy = 0.0;
        for (size_t i = 1; i < fields->nr; ++i) {
            size_t index = i + mode * fields->nr;
            double complex uth = fields->u.component[VELOCITY_TH][index];
            if (mode == 0) uth -= ns_couette_velocity(config, grid->r[i]);
            double density = norm_squared(fields->u.component[VELOCITY_R][index]) +
                norm_squared(uth) + norm_squared(fields->u.component[VELOCITY_Z][index]);
            energy += integral[i] * (density * grid->r[i] * (1.0 - eta) / (1.0 + eta));
        }
        out->energy[mode] = energy;
    }

    es25(out->files[KE_MODE], time);
    es25(out->files[KE_MODE], out->energy[width]);
    es25(out->files[KE_MODE], out->energy[width + 1]);
    es25(out->files[KE_TH], time);
    for (size_t th = 0; th < width; ++th) {
        double sum = 0.0;
        for (size_t z = 0; z < nz; ++z) sum += out->energy[z * width + th];
        es25(out->files[KE_TH], sum);
    }
    es25(out->files[KE_Z], time);
    double total = 0.0;
    for (size_t z = 0; z < nz; ++z) {
        double sum = 0.0;
        for (size_t th = 0; th < width; ++th) sum += out->energy[z * width + th];
        double energy = 2.0 * sum - out->energy[z * width];
        total += energy;
        if (z <= nz / 2) es25(out->files[KE_Z], energy);
    }
    es25(out->files[KE_TOTAL], time);
    es25(out->files[KE_TOTAL], total);
    for (size_t i = KE_MODE; i <= KE_TOTAL; ++i) {
        if (finish_row(out->files[i]) != 0) return -1;
    }
    return 0;
}

int ns_diagnostics_torque(struct ns_diagnostics *out, const struct ns_control *config,
                          const struct nscouette_grid *grid, const struct ns_fields *fields,
                          const struct ns_step *step, double time)
{
    const size_t band = NSCOUETTE_STENCIL_POINTS;
    size_t last = fields->nr - 1, half = band / 2;
    const double *dr = ns_step_dr(step);
    const double complex *u = fields->u.component[VELOCITY_TH];
    double inner = 0.0, outer = 0.0;
    for (size_t i = 0; i <= half; ++i) {
        inner += dr[i * band + half - i] * creal(u[i]);
        outer += dr[(last - i) * band + half + i] * creal(u[last - i]);
    }
    inner -= creal(u[0]) / grid->r[0];
    outer -= creal(u[last]) / grid->r[last];
    double b = ns_couette_b(config);
    FILE *file = out->files[TORQUE];
    es25(file, time);
    es25(file, inner / (-2.0 * b / (grid->r[0] * grid->r[0])));
    es25(file, outer / (-2.0 * b / (grid->r[last] * grid->r[last])));
    es25(file, sqrt(fabs(inner)) / 2.0);
    es25(file, sqrt(fabs(outer)) / 2.0);
    return finish_row(file);
}
