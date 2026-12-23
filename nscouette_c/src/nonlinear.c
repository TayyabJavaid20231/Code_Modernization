/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_nonlinear.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "nonlinear.h"
#include "fft.h"
#include "snapshot.h"

#include <math.h>
#include <stdlib.h>

struct ns_nonlinear {
    struct nscouette_fft *fft;
    double *plane;
    double complex *spectra;
};

struct ns_nonlinear *ns_nonlinear_create(const struct nscouette_grid *grid)
{
    struct ns_nonlinear *work = calloc(1, sizeof(*work));
    if (!work) return NULL;
    if (nscouette_fft_init(&work->fft, grid->n_th, grid->n_z, true) != FFT_OK) {
        ns_nonlinear_destroy(work);
        return NULL;
    }
    const struct nscouette_fft_shape *s = nscouette_fft_get_shape(work->fft);
    if (s->sample_count <= SIZE_MAX / 7 / sizeof(*work->plane) &&
        s->spectrum_count <= SIZE_MAX / 2 / sizeof(*work->spectra)) {
        work->plane = malloc(7 * s->sample_count * sizeof(*work->plane));
        work->spectra = malloc(2 * s->spectrum_count * sizeof(*work->spectra));
    }
    if (!work->plane || !work->spectra) {
        ns_nonlinear_destroy(work);
        return NULL;
    }
    return work;
}

void ns_nonlinear_destroy(struct ns_nonlinear *work)
{
    if (!work) return;
    nscouette_fft_destroy(&work->fft);
    free(work->plane);
    free(work->spectra);
    free(work);
}

int ns_nonlinear_snapshot(struct ns_nonlinear *work, const struct ns_control *config,
                          const struct nscouette_grid *grid, const struct ns_fields *fields,
                          int32_t step, double time)
{
    return ns_snapshot_write(work->fft, config, grid, fields, step, time);
}

static void radial_plane(const struct ns_fields *fields, const double complex *velocity,
                         size_t i, const double *derivative, double complex *spectrum)
{
    size_t band = NSCOUETTE_STENCIL_POINTS, half = band / 2;
    size_t first = i < half ? 0 : i - half;
    size_t last = fields->nr - 1 - i < half ? fields->nr - 1 : i + half;
    for (size_t mode = 0; mode < fields->modes; ++mode) {
        double complex sum = 0.0;
        for (size_t j = first; j <= last; ++j) {
            sum += derivative[j * band + half + i - j] * velocity[j + mode * fields->nr];
        }
        spectrum[mode] = sum;
    }
}

int ns_nonlinear_evaluate(struct ns_nonlinear *work, const struct ns_control *config,
                          const struct nscouette_grid *grid, struct ns_fields *fields,
                          const double *radial_derivative, double *cfl,
                          struct ns_diagnostics *probes, double time)
{
    const struct nscouette_fft_shape *shape = nscouette_fft_get_shape(work->fft);
    size_t samples = shape->sample_count;
    double *ur = work->plane, *uth = ur + samples, *uz = uth + samples;
    double *dr = uz + samples, *dth = dr + samples, *dz = dth + samples, *out = dz + samples;
    double *physical[] = {ur, uth, uz};
    double complex *spectrum = work->spectra, *radial = spectrum + fields->modes;
    double cfl_min = 1e99;
    for (size_t i = 0; i < fields->nr; ++i) {
        for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
            for (size_t k = 0; k < fields->modes; ++k) {
                spectrum[k] = fields->u.component[c][i + k * fields->nr];
            }
            if (nscouette_fft_backward(work->fft, spectrum, physical[c]) != FFT_OK) return -1;
        }
        if (probes && ns_diagnostics_probe(probes, i, time, ur, uth, uz) != 0) return -1;
        double r = grid->r[i];
        if (cfl) {
            double distance = i ? grid->r[i] - grid->r[i - 1] : grid->r[1] - grid->r[0];
            if (i + 1 < fields->nr) distance = fmin(distance, grid->r[i + 1] - grid->r[i]);
            double intervals[] = {distance, grid->len_th / shape->sample_nx * r,
                                  grid->len_z / shape->sample_ny};
            for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
                double maximum = 0.0;
                for (size_t j = 0; j < samples; ++j) maximum = fmax(maximum, fabs(physical[c][j]));
                if (maximum != 0.0) cfl_min = fmin(cfl_min, intervals[c] / maximum);
            }
        }
        for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
            const double complex *velocity = fields->u.component[c];
            for (size_t k = 0; k < fields->modes; ++k) spectrum[k] = velocity[i + k * fields->nr];
            radial_plane(fields, velocity, i, radial_derivative, radial);
            if (nscouette_fft_backward(work->fft, radial, dr) != FFT_OK ||
                nscouette_fft_deriv_x(work->fft, config->run.grid.k_th0, spectrum, dth) != FFT_OK ||
                nscouette_fft_deriv_y(work->fft, config->run.grid.k_z0, spectrum, dz) != FFT_OK) return -1;
            for (size_t j = 0; j < samples; ++j) {
                double angular = uth[j] / r;
                out[j] = ur[j] * dr[j] + angular * dth[j] + uz[j] * dz[j];
                if (c == VELOCITY_R) out[j] -= uth[j] * angular;
                if (c == VELOCITY_TH) out[j] += ur[j] * angular;
            }
            if (nscouette_fft_forward(work->fft, out, spectrum) != FFT_OK) return -1;
            for (size_t k = 0; k < fields->modes; ++k) {
                fields->nonlinear.component[c][i + k * fields->nr] = -spectrum[k];
            }
        }
    }
    if (cfl) *cfl = cfl_min;
    return 0;
}
