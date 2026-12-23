/*
 * Part of nsCouette, translated from mod_fftw.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See ../../nscouette/License.txt.
 */

#ifndef NSCOUETTE_FFT_H
#define NSCOUETTE_FFT_H

#include <complex>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>

namespace nscouette {

struct FftShape {
    std::int32_t nx, ny;
    std::int32_t sample_nx, sample_ny;
    std::size_t sample_count, spectrum_count;
};

enum class FftStatus {
    ok,
    invalid_argument,
    size_overflow,
    out_of_memory,
    plan_failed
};

class Fft {
public:
    Fft() noexcept;
    ~Fft();
    Fft(const Fft &) = delete;
    Fft &operator=(const Fft &) = delete;

    // Failure preserves the current plans, buffers, and shape.
    [[nodiscard]] FftStatus init(std::int32_t nx, std::int32_t ny, bool padded);
    // Null before initialization. A successful init invalidates this borrow.
    [[nodiscard]] const FftShape *shape() const noexcept;

    // Samples are x + y * sample_nx. Spectra are kx + ky * (nx/2+1).
    // Pass disjoint buffers. Input and output tails remain intact.
    // Forward divides by sample_count. Inverse is unscaled.
    // Calls on one context must be serialized.
    [[nodiscard]] FftStatus forward(std::span<const double>, std::span<std::complex<double>>);
    [[nodiscard]] FftStatus backward(std::span<const std::complex<double>>, std::span<double>);
    [[nodiscard]] FftStatus deriv_x(double k, std::span<const std::complex<double>>, std::span<double>);
    [[nodiscard]] FftStatus deriv_y(double k, std::span<const std::complex<double>>, std::span<double>);

private:
    struct Workspace;
    std::unique_ptr<Workspace> work_;

    FftStatus derivative(double k, bool along_y, std::span<const std::complex<double>>,
                         std::span<double>);
};

} // namespace nscouette

#endif
