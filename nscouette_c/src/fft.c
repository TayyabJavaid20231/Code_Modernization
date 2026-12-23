/*
 * Part of nsCouette, translated from mod_fftw.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See ../../nscouette/License.txt.
 */

#include "fft.h"

#include <fftw3.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

struct nscouette_fft {
    struct nscouette_fft_shape shape;
    size_t spectrum_width, work_width, work_count;
    double scale;
    bool padded;
    double *real_work;
    fftw_complex *complex_work;
    fftw_plan forward, backward;
};

void nscouette_fft_destroy(struct nscouette_fft **fft)
{
    if (!fft || !*fft) {
        return;
    }
    struct nscouette_fft *ctx = *fft;
    if (ctx->forward) {
        fftw_destroy_plan(ctx->forward);
    }
    if (ctx->backward) {
        fftw_destroy_plan(ctx->backward);
    }
    fftw_free(ctx->real_work);
    fftw_free(ctx->complex_work);
    free(ctx);
    *fft = NULL;
}

enum fft_status nscouette_fft_init(struct nscouette_fft **fft,
                                 int32_t nx, int32_t ny, bool padded)
{
    if (!fft || nx < 1 || ny < 1 || (padded && ny % 2 != 0)) {
        return FFT_INVALID_ARGUMENT;
    }

    uint64_t sample_nx = padded ? 3 * (uint64_t)nx / 2 : (uint64_t)nx;
    uint64_t sample_ny = padded ? 3 * (uint64_t)ny / 2 : (uint64_t)ny;
    if (sample_nx > INT_MAX || sample_nx > INT32_MAX ||
        sample_ny > INT_MAX || sample_ny > INT32_MAX) {
        return FFT_SIZE_OVERFLOW;
    }
    uint64_t sample_count = sample_nx * sample_ny;
    uint64_t work_count = (sample_nx / 2 + 1) * sample_ny;
    if (sample_count > INT32_MAX || sample_count > SIZE_MAX / sizeof(double) ||
        work_count > SIZE_MAX / sizeof(fftw_complex)) {
        return FFT_SIZE_OVERFLOW;
    }

    struct nscouette_fft *next = malloc(sizeof(*next));
    if (!next) {
        return FFT_OUT_OF_MEMORY;
    }
    *next = (struct nscouette_fft){
        .shape = {
            .nx = nx, .ny = ny, .sample_nx = (int32_t)sample_nx, .sample_ny = (int32_t)sample_ny,
            .sample_count = (size_t)sample_count, .spectrum_count = ((size_t)nx / 2 + 1) * (size_t)ny,
        },
        .spectrum_width = (size_t)nx / 2 + 1,
        .work_width = (size_t)sample_nx / 2 + 1,
        .work_count = (size_t)work_count,
        .scale = 1.0 / (double)sample_count,
        .padded = padded,
    };
    next->real_work = fftw_alloc_real(next->shape.sample_count);
    next->complex_work = fftw_alloc_complex(next->work_count);
    if (!next->real_work || !next->complex_work) {
        nscouette_fft_destroy(&next);
        return FFT_OUT_OF_MEMORY;
    }

    /* FFTW's C interface takes the slow dimension first. */
    next->forward = fftw_plan_dft_r2c_2d((int)sample_ny, (int)sample_nx,
                                        next->real_work, next->complex_work, FFTW_PATIENT);
    next->backward = fftw_plan_dft_c2r_2d((int)sample_ny, (int)sample_nx,
                                         next->complex_work, next->real_work, FFTW_PATIENT);
    if (!next->forward || !next->backward) {
        nscouette_fft_destroy(&next);
        return FFT_PLAN_FAILED;
    }

    nscouette_fft_destroy(fft);
    *fft = next;
    return FFT_OK;
}

const struct nscouette_fft_shape *nscouette_fft_get_shape(const struct nscouette_fft *fft)
{
    return &fft->shape;
}

/* Positive ky starts at zero. Negative ky stays at the end of the array. */
static size_t work_row(const struct nscouette_fft *fft, int32_t y)
{
    int32_t work_y = y > fft->shape.ny / 2 ? y + (fft->shape.sample_ny - fft->shape.ny) : y;
    return (size_t)work_y * fft->work_width;
}

static void zero_nyquist(double complex *spectrum, size_t width, int32_t ny)
{
    for (int32_t y = 0; y < ny; ++y) {
        spectrum[(size_t)y * width + width - 1] = 0.0;
    }
    for (size_t x = 0; x < width; ++x) {
        spectrum[(size_t)(ny / 2) * width + x] = 0.0;
    }
}

enum fft_status nscouette_fft_forward(struct nscouette_fft *fft,
                                    const double *samples, double complex *spectrum)
{
    if (!fft || !samples || !spectrum) {
        return FFT_INVALID_ARGUMENT;
    }
    memcpy(fft->real_work, samples, fft->shape.sample_count * sizeof(*samples));
    fftw_execute(fft->forward);

    for (int32_t y = 0; y < fft->shape.ny; ++y) {
        const double complex *row = fft->complex_work + work_row(fft, y);
        double complex *out = spectrum + (size_t)y * fft->spectrum_width;
        for (size_t x = 0; x < fft->spectrum_width; ++x) {
            out[x] = fft->scale * row[x];
        }
    }
    if (!fft->padded) {
        zero_nyquist(spectrum, fft->spectrum_width, fft->shape.ny);
    }
    return FFT_OK;
}

static void load_spectrum(struct nscouette_fft *fft, const double complex *spectrum)
{
    if (fft->padded) {
        for (size_t i = 0; i < fft->work_count; ++i) {
            fft->complex_work[i] = 0.0;
        }
    }
    for (int32_t y = 0; y < fft->shape.ny; ++y) {
        memcpy(fft->complex_work + work_row(fft, y),
               spectrum + (size_t)y * fft->spectrum_width,
               fft->spectrum_width * sizeof(*spectrum));
    }
}

static void inverse(struct nscouette_fft *fft, double *samples)
{
    fftw_execute(fft->backward);
    memcpy(samples, fft->real_work, fft->shape.sample_count * sizeof(*samples));
}

enum fft_status nscouette_fft_backward(struct nscouette_fft *fft,
                                     const double complex *spectrum, double *samples)
{
    if (!fft || !spectrum || !samples) {
        return FFT_INVALID_ARGUMENT;
    }
    load_spectrum(fft, spectrum);
    if (!fft->padded) {
        zero_nyquist(fft->complex_work, fft->work_width, fft->shape.ny);
    }
    inverse(fft, samples);
    return FFT_OK;
}

static enum fft_status derivative(struct nscouette_fft *fft, double k, bool along_y,
                                  const double complex *spectrum, double *samples)
{
    if (!fft || !spectrum || !samples || !isfinite(k)) {
        return FFT_INVALID_ARGUMENT;
    }
    load_spectrum(fft, spectrum);
    const int32_t ny = fft->shape.ny;
    const size_t last_x = fft->spectrum_width - 1;
    for (int32_t y = 0; y < ny; ++y) {
        double complex *row = fft->complex_work + work_row(fft, y);
        if (y == ny / 2) {
            for (size_t x = 0; x <= last_x; ++x) {
                row[x] = 0.0;
            }
        } else {
            int32_t mode_y = y > ny / 2 ? y - ny : y;
            for (size_t x = 0; x < last_x; ++x) {
                double mode = along_y ? (double)mode_y : (double)x;
                row[x] *= I * (mode * k);
            }
            row[last_x] = 0.0;
        }
    }
    inverse(fft, samples);
    return FFT_OK;
}

enum fft_status nscouette_fft_deriv_x(struct nscouette_fft *fft, double k_x,
                                    const double complex *spectrum, double *samples)
{
    return derivative(fft, k_x, false, spectrum, samples);
}

enum fft_status nscouette_fft_deriv_y(struct nscouette_fft *fft, double k_y,
                                    const double complex *spectrum, double *samples)
{
    return derivative(fft, k_y, true, spectrum, samples);
}
