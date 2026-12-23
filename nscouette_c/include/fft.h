/*
 * Part of nsCouette, translated from mod_fftw.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See ../../nscouette/License.txt.
 */

#ifndef NSCOUETTE_FFT_H
#define NSCOUETTE_FFT_H

#include <complex.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

struct nscouette_fft;

struct nscouette_fft_shape {
    int32_t nx, ny;
    int32_t sample_nx, sample_ny;
    size_t sample_count, spectrum_count;
};

enum fft_status {
    FFT_OK,
    FFT_INVALID_ARGUMENT,
    FFT_SIZE_OVERFLOW,
    FFT_OUT_OF_MEMORY,
    FFT_PLAN_FAILED
};

/*
 * Start with *fft == NULL. On success *fft owns the serial FFTW plans and
 * workspace, replacing any previous context. On error *fft is unchanged.
 * A padded transform requires even ny. The solver supplies even nx and ny.
 */
enum fft_status nscouette_fft_init(struct nscouette_fft **fft,
                                 int32_t nx, int32_t ny, bool padded);
/* Destroy a context and reset the caller's pointer to NULL. */
void nscouette_fft_destroy(struct nscouette_fft **fft);

/* A borrowed view valid until the context is replaced or destroyed. */
const struct nscouette_fft_shape *nscouette_fft_get_shape(const struct nscouette_fft *fft);

/*
 * Physical samples are double[sample_count] at x + y * sample_nx.
 * Coefficients are double complex[spectrum_count] at kx + ky * (nx/2+1).
 * A caller owns both disjoint buffers. Transforms preserve the input buffer
 * and reuse context workspace. Use a context from one execution at a time.
 * The forward transform divides by sample_count. The inverse is unscaled.
 * Unpadded transforms and both derivatives clear the base-grid Nyquist
 * column and row, including when a derivative uses a padded inverse.
 */
enum fft_status nscouette_fft_forward(struct nscouette_fft *fft,
                                    const double *samples, double complex *spectrum);
enum fft_status nscouette_fft_backward(struct nscouette_fft *fft,
                                     const double complex *spectrum, double *samples);
enum fft_status nscouette_fft_deriv_x(struct nscouette_fft *fft, double k_x,
                                    const double complex *spectrum, double *samples);
enum fft_status nscouette_fft_deriv_y(struct nscouette_fft *fft, double k_y,
                                    const double complex *spectrum, double *samples);

#endif
