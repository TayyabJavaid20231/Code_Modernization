/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "fft.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void fft_reference(int32_t nx, int32_t ny, int32_t padded, double k_x, double k_y,
                   const double *samples, const double complex *spectrum,
                   double complex *forward, double *inverse, double *dx, double *dy);

enum { MAX_SAMPLES = 180, MAX_SPECTRUM = 50 };

static bool near(double c, double f)
{
    return isfinite(c) && isfinite(f) &&
        fabs(c - f) <= 256 * DBL_EPSILON * fmax(1.0, fabs(f));
}

static bool compare(const char *name, const double *c, const double *f, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        if (!near(c[i], f[i])) {
            fprintf(stderr, "%s[%zu]: C %.17g, Fortran %.17g\n", name, i, c[i], f[i]);
            return false;
        }
    }
    return true;
}

static bool compare_case(struct nscouette_fft **fft, const char *name,
                         int32_t nx, int32_t ny, bool padded)
{
    int32_t sample_nx = padded ? 3 * nx / 2 : nx;
    int32_t sample_ny = padded ? 3 * ny / 2 : ny;
    size_t width = (size_t)nx / 2 + 1;
    size_t sample_count = (size_t)sample_nx * (size_t)sample_ny;
    size_t spectrum_count = width * (size_t)ny;
    const double k_x = 1.25, k_y = -0.75;
    double in[MAX_SAMPLES], original_in[MAX_SAMPLES], out[MAX_SAMPLES], ref_out[MAX_SAMPLES];
    double dx[MAX_SAMPLES], dy[MAX_SAMPLES], ref_dx[MAX_SAMPLES], ref_dy[MAX_SAMPLES];
    double complex f[MAX_SPECTRUM] = {0};
    double complex original_f[MAX_SPECTRUM], out_hat[MAX_SPECTRUM], ref_hat[MAX_SPECTRUM];

    if (nscouette_fft_init(fft, nx, ny, padded) != FFT_OK) {
        fprintf(stderr, "%s: could not plan transforms\n", name);
        return false;
    }
    const struct nscouette_fft_shape *shape = nscouette_fft_get_shape(*fft);
    if (shape->nx != nx || shape->ny != ny || shape->sample_nx != sample_nx ||
        shape->sample_ny != sample_ny || shape->sample_count != sample_count ||
        shape->spectrum_count != spectrum_count) {
        fprintf(stderr, "%s: wrong plan dimensions\n", name);
        return false;
    }

    /* A nonsymmetric real field also exercises the truncated high modes. */
    for (size_t i = 0; i < sample_count; ++i) {
        in[i] = sin(0.7 * (double)i) + 0.125 * (double)(i % 7);
    }
    f[0] = 0.5;
    if (nx > 1) {
        /* A base Nyquist coefficient survives padded inversion only. */
        f[width - 1] = -0.125;
    }
    if (nx > 3 && ny > 3) {
        f[1 + (ny / 2) * width] = 0.25 + 0.125 * I;
        f[1 + (ny - 1) * width] = 0.125 - 0.5 * I;
        f[1 + width] = -0.25 + 0.125 * I;
    }
    memcpy(original_in, in, sample_count * sizeof(*in));
    memcpy(original_f, f, spectrum_count * sizeof(*f));

    fft_reference(nx, ny, padded, k_x, k_y, in, f, ref_hat, ref_out, ref_dx, ref_dy);
    if (nscouette_fft_forward(*fft, in, out_hat) != FFT_OK ||
        nscouette_fft_backward(*fft, f, out) != FFT_OK ||
        nscouette_fft_deriv_x(*fft, k_x, f, dx) != FFT_OK ||
        nscouette_fft_deriv_y(*fft, k_y, f, dy) != FFT_OK ||
        memcmp(original_in, in, sample_count * sizeof(*in)) != 0 ||
        memcmp(original_f, f, spectrum_count * sizeof(*f)) != 0) {
        fprintf(stderr, "%s: a transform failed or changed its input\n", name);
        return false;
    }

    for (size_t i = 0; i < spectrum_count; ++i) {
        if (!near(creal(out_hat[i]), creal(ref_hat[i])) ||
            !near(cimag(out_hat[i]), cimag(ref_hat[i]))) {
            fprintf(stderr, "%s: forward coefficient differs at index %zu\n", name, i);
            return false;
        }
    }
    if (!compare("inverse", out, ref_out, sample_count) ||
        !compare("x derivative", dx, ref_dx, sample_count) ||
        !compare("y derivative", dy, ref_dy, sample_count)) {
        fprintf(stderr, "Transform case failed: %s\n", name);
        return false;
    }
    puts(name);
    return true;
}

static bool check_signed_mode(struct nscouette_fft *fft)
{
    const struct nscouette_fft_shape *shape = nscouette_fft_get_shape(fft);
    const double tau = 2.0 * acos(-1.0);
    double complex f[MAX_SPECTRUM] = {0};
    double dx[MAX_SAMPLES], dy[MAX_SAMPLES];
    f[1 + (size_t)(shape->ny - 1) * ((size_t)shape->nx / 2 + 1)] = 0.5;
    if (nscouette_fft_deriv_x(fft, 2.0, f, dx) != FFT_OK ||
        nscouette_fft_deriv_y(fft, 3.0, f, dy) != FFT_OK) {
        return false;
    }
    for (int32_t y = 0; y < shape->sample_ny; ++y) {
        for (int32_t x = 0; x < shape->sample_nx; ++x) {
            size_t i = (size_t)y * (size_t)shape->sample_nx + (size_t)x;
            double arg = tau * ((double)x / shape->sample_nx - (double)y / shape->sample_ny);
            if (!near(dx[i], -2.0 * sin(arg)) || !near(dy[i], 3.0 * sin(arg))) {
                fprintf(stderr, "Signed mode derivative differs at (%d,%d)\n", (int)x, (int)y);
                return false;
            }
        }
    }
    puts("PASS analytic derivative of a negative axial mode");
    return true;
}

static bool check_errors(struct nscouette_fft **fft)
{
    const struct nscouette_fft *previous = *fft;
    double sample = 1.0;
    const double complex coefficient = 1.0;
    if (nscouette_fft_init(fft, 0, 6, false) != FFT_INVALID_ARGUMENT ||
        nscouette_fft_init(fft, 4, 5, true) != FFT_INVALID_ARGUMENT ||
        nscouette_fft_init(fft, INT32_MAX, 2, true) != FFT_SIZE_OVERFLOW ||
        nscouette_fft_init(fft, 65536, 65536, false) != FFT_SIZE_OVERFLOW ||
        nscouette_fft_forward(*fft, &sample, NULL) != FFT_INVALID_ARGUMENT ||
        nscouette_fft_backward(*fft, NULL, &sample) != FFT_INVALID_ARGUMENT ||
        nscouette_fft_deriv_x(*fft, NAN, &coefficient, &sample) != FFT_INVALID_ARGUMENT ||
        *fft != previous || sample != 1.0) {
        fputs("Expected a status error with preserved plan and output\n", stderr);
        return false;
    }
    puts("PASS C argument errors preserve plan and output");
    return true;
}

int main(void)
{
    struct nscouette_fft *fft = NULL;
    bool ok = compare_case(&fft, "PASS minimum unpadded transform", 1, 1, false) &&
        compare_case(&fft, "PASS minimum padded solver transform", 2, 2, true) &&
        compare_case(&fft, "PASS rectangular unpadded transform", 8, 6, false) &&
        compare_case(&fft, "PASS odd unpadded dimensions", 5, 7, false) &&
        compare_case(&fft, "PASS padded transform with an odd base width", 5, 6, true) &&
        compare_case(&fft, "PASS padded transform with even logical dimensions", 8, 8, true) &&
        compare_case(&fft, "PASS padded transform with odd logical dimensions", 6, 10, true) &&
        check_signed_mode(fft) && check_errors(&fft);
    nscouette_fft_destroy(&fft);
    nscouette_fft_destroy(&fft);
    return ok && fft == NULL ? EXIT_SUCCESS : EXIT_FAILURE;
}
