/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "fft.h"

#include <algorithm>
#include <float.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

using namespace nscouette;
using Complex = std::complex<double>;
constexpr Complex nscouette_ii{0, 1};

extern "C" void fft_reference(int32_t nx, int32_t ny, int32_t padded, double k_x, double k_y,
                   const double *samples, const Complex *spectrum,
                   Complex *forward, double *inverse, double *dx, double *dy);

enum { MAX_SAMPLES = 180, MAX_SPECTRUM = 50 };

static bool near(double c, double f)
{
    return std::isfinite(c) && std::isfinite(f) &&
        std::fabs(c - f) <= 256 * DBL_EPSILON * std::fmax(1.0, std::fabs(f));
}

static bool compare(const char *name, const double *c, const double *f, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        if (!near(c[i], f[i])) {
            fprintf(stderr, "%s[%zu]: C++ %.17g, reference %.17g\n", name, i, c[i], f[i]);
            return false;
        }
    }
    return true;
}

static bool compare_case(Fft &fft, const char *name,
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
    Complex f[MAX_SPECTRUM] = {0};
    Complex original_f[MAX_SPECTRUM], out_hat[MAX_SPECTRUM], ref_hat[MAX_SPECTRUM];

    if (fft.init(nx, ny, padded) != FftStatus::ok) {
        fprintf(stderr, "%s: could not plan transforms\n", name);
        return false;
    }
    const FftShape *shape = fft.shape();
    if (shape->nx != nx || shape->ny != ny || shape->sample_nx != sample_nx ||
        shape->sample_ny != sample_ny || shape->sample_count != sample_count ||
        shape->spectrum_count != spectrum_count) {
        fprintf(stderr, "%s: wrong plan dimensions\n", name);
        return false;
    }

    /* A nonsymmetric real field also exercises the truncated high modes. */
    for (size_t i = 0; i < sample_count; ++i) {
        in[i] = std::sin(0.7 * (double)i) + 0.125 * (double)(i % 7);
    }
    f[0] = 0.5;
    if (nx > 1) {
        /* A base Nyquist coefficient survives padded inversion only. */
        f[width - 1] = -0.125;
    }
    if (nx > 3 && ny > 3) {
        f[1 + (ny / 2) * width] = 0.25 + 0.125 * nscouette_ii;
        f[1 + (ny - 1) * width] = 0.125 - 0.5 * nscouette_ii;
        f[1 + width] = -0.25 + 0.125 * nscouette_ii;
    }
    memcpy(original_in, in, sample_count * sizeof(*in));
    memcpy(original_f, f, spectrum_count * sizeof(*f));

    fft_reference(nx, ny, padded, k_x, k_y, in, f, ref_hat, ref_out, ref_dx, ref_dy);
    if (fft.forward(in, out_hat) != FftStatus::ok ||
        fft.backward(f, out) != FftStatus::ok ||
        fft.deriv_x(k_x, f, dx) != FftStatus::ok ||
        fft.deriv_y(k_y, f, dy) != FftStatus::ok ||
        memcmp(original_in, in, sample_count * sizeof(*in)) != 0 ||
        memcmp(original_f, f, spectrum_count * sizeof(*f)) != 0) {
        fprintf(stderr, "%s: a transform failed or changed its input\n", name);
        return false;
    }

    for (size_t i = 0; i < spectrum_count; ++i) {
        if (!near(std::real(out_hat[i]), std::real(ref_hat[i])) ||
            !near(std::imag(out_hat[i]), std::imag(ref_hat[i]))) {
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

static bool check_signed_mode(Fft &fft)
{
    const FftShape *shape = fft.shape();
    const double tau = 2.0 * std::acos(-1.0);
    Complex f[MAX_SPECTRUM] = {0};
    double dx[MAX_SAMPLES], dy[MAX_SAMPLES];
    f[1 + (size_t)(shape->ny - 1) * ((size_t)shape->nx / 2 + 1)] = 0.5;
    if (fft.deriv_x(2.0, f, dx) != FftStatus::ok ||
        fft.deriv_y(3.0, f, dy) != FftStatus::ok) {
        return false;
    }
    for (int32_t y = 0; y < shape->sample_ny; ++y) {
        for (int32_t x = 0; x < shape->sample_nx; ++x) {
            size_t i = (size_t)y * (size_t)shape->sample_nx + (size_t)x;
            double arg = tau * ((double)x / shape->sample_nx - (double)y / shape->sample_ny);
            if (!near(dx[i], -2.0 * std::sin(arg)) || !near(dy[i], 3.0 * std::sin(arg))) {
                fprintf(stderr, "Signed mode derivative differs at (%d,%d)\n", (int)x, (int)y);
                return false;
            }
        }
    }
    puts("PASS analytic derivative of a negative axial mode");
    return true;
}

static bool check_errors(Fft &fft)
{
    const auto *previous = fft.shape();
    double sample = 1.0;
    Complex coefficient = 1.0;
    double samples[MAX_SAMPLES];
    std::fill_n(samples, MAX_SAMPLES, 1.0);
    const Complex spectrum[MAX_SPECTRUM]{};
    const auto unchanged = [&] {
        return std::all_of(std::begin(samples), std::end(samples), [](double x) { return x == 1.0; });
    };
    if (fft.init(0, 6, false) != FftStatus::invalid_argument ||
        fft.init(4, 5, true) != FftStatus::invalid_argument ||
        fft.init(INT32_MAX, 2, true) != FftStatus::size_overflow ||
        fft.init(65536, 65536, false) != FftStatus::size_overflow ||
        fft.forward(std::span(&sample, 1), {}) != FftStatus::invalid_argument ||
        fft.backward({}, std::span(&sample, 1)) != FftStatus::invalid_argument ||
        fft.deriv_x(NAN, spectrum, samples) != FftStatus::invalid_argument ||
        fft.forward(samples, std::span(&coefficient, 1)) != FftStatus::invalid_argument ||
        fft.shape() != previous || sample != 1.0 || coefficient != Complex{1.0} || !unchanged()) {
        fputs("Expected a status error with preserved plan and output\n", stderr);
        return false;
    }
    puts("PASS C++ argument errors preserve plan and output");
    return true;
}

int main(void)
{
    Fft fft;
    if (fft.shape() || fft.backward({}, {}) != FftStatus::invalid_argument) return EXIT_FAILURE;
    bool ok = compare_case(fft, "PASS minimum unpadded transform", 1, 1, false) &&
        compare_case(fft, "PASS minimum padded solver transform", 2, 2, true) &&
        compare_case(fft, "PASS rectangular unpadded transform", 8, 6, false) &&
        compare_case(fft, "PASS odd unpadded dimensions", 5, 7, false) &&
        compare_case(fft, "PASS padded transform with an odd base width", 5, 6, true) &&
        compare_case(fft, "PASS padded transform with even logical dimensions", 8, 8, true) &&
        compare_case(fft, "PASS padded transform with odd logical dimensions", 6, 10, true) &&
        check_signed_mode(fft) && check_errors(fft);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
