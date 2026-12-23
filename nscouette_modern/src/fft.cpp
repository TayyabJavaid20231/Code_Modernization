/*
 * Part of nsCouette, translated from mod_fftw.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See ../../nscouette/License.txt.
 */

#include "fft.h"

#include <fftw3.h>
#include <climits>
#include <cmath>
#include <algorithm>
#include <new>
#include <type_traits>
#include <utility>

namespace nscouette {

using Complex = std::complex<double>;

namespace {
struct FftwFree {
    void operator()(void *buffer) const noexcept { fftw_free(buffer); }
};
struct PlanDestroy {
    void operator()(fftw_plan plan) const noexcept { fftw_destroy_plan(plan); }
};
} // namespace

struct Fft::Workspace {
    FftShape shape{};
    size_t spectrum_width{}, work_width{}, work_count{};
    double scale{};
    bool padded{};
    std::unique_ptr<double, FftwFree> real_work;
    std::unique_ptr<fftw_complex, FftwFree> complex_work;

    // Reverse member destruction releases the plans before their buffers.
    std::unique_ptr<std::remove_pointer_t<fftw_plan>, PlanDestroy> forward, backward;

    size_t work_row(int32_t y) const;
    void load_spectrum(std::span<const Complex> spectrum);
    void inverse(std::span<double> samples);
};

Fft::Fft() noexcept = default;
Fft::~Fft() = default;

FftStatus Fft::init(int32_t nx, int32_t ny, bool padded)
{
    if (nx < 1 || ny < 1 || (padded && ny % 2 != 0)) {
        return FftStatus::invalid_argument;
    }

    uint64_t sample_nx = padded ? 3 * (uint64_t)nx / 2 : (uint64_t)nx;
    uint64_t sample_ny = padded ? 3 * (uint64_t)ny / 2 : (uint64_t)ny;
    if (sample_nx > INT_MAX || sample_nx > INT32_MAX ||
        sample_ny > INT_MAX || sample_ny > INT32_MAX) {
        return FftStatus::size_overflow;
    }
    uint64_t sample_count = sample_nx * sample_ny;
    uint64_t work_count = (sample_nx / 2 + 1) * sample_ny;
    if (sample_count > INT32_MAX || sample_count > SIZE_MAX / sizeof(double) ||
        work_count > SIZE_MAX / sizeof(fftw_complex)) {
        return FftStatus::size_overflow;
    }

    auto next = std::unique_ptr<Workspace>{new (std::nothrow) Workspace};
    if (!next) return FftStatus::out_of_memory;

    next->shape = {
        .nx = nx, .ny = ny, .sample_nx = (int32_t)sample_nx, .sample_ny = (int32_t)sample_ny,
        .sample_count = (size_t)sample_count, .spectrum_count = ((size_t)nx / 2 + 1) * (size_t)ny,
    };
    next->spectrum_width = (size_t)nx / 2 + 1;
    next->work_width = (size_t)sample_nx / 2 + 1;
    next->work_count = (size_t)work_count;
    next->scale = 1.0 / (double)sample_count;
    next->padded = padded;
    next->real_work.reset(fftw_alloc_real(next->shape.sample_count));
    next->complex_work.reset(fftw_alloc_complex(next->work_count));
    if (!next->real_work || !next->complex_work) return FftStatus::out_of_memory;

    // FFTW takes the slow dimension first.
    next->forward.reset(fftw_plan_dft_r2c_2d((int)sample_ny, (int)sample_nx,
                         next->real_work.get(), next->complex_work.get(), FFTW_PATIENT));
    next->backward.reset(fftw_plan_dft_c2r_2d((int)sample_ny, (int)sample_nx,
                          next->complex_work.get(), next->real_work.get(), FFTW_PATIENT));
    if (!next->forward || !next->backward) return FftStatus::plan_failed;

    work_ = std::move(next);
    return FftStatus::ok;
}

const FftShape *Fft::shape() const noexcept
{
    return work_ ? &work_->shape : nullptr;
}

/* Positive ky starts at zero. Negative ky stays at the end of the array. */
size_t Fft::Workspace::work_row(int32_t y) const
{
    int32_t work_y = y > shape.ny / 2 ? y + (shape.sample_ny - shape.ny) : y;
    return (size_t)work_y * work_width;
}

template<class Zero>
static void zero_nyquist(size_t width, int32_t ny, Zero zero)
{
    for (int32_t y = 0; y < ny; ++y) {
        zero((size_t)y * width + width - 1);
    }
    for (size_t x = 0; x < width; ++x) {
        zero((size_t)(ny / 2) * width + x);
    }
}

FftStatus Fft::forward(std::span<const double> samples, std::span<Complex> spectrum)
{
    if (!work_ || samples.size() < work_->shape.sample_count ||
        spectrum.size() < work_->shape.spectrum_count) {
        return FftStatus::invalid_argument;
    }
    const auto &fft = *work_;
    std::copy_n(samples.begin(), fft.shape.sample_count, fft.real_work.get());
    fftw_execute(fft.forward.get());

    for (int32_t y = 0; y < fft.shape.ny; ++y) {
        const auto *row = fft.complex_work.get() + fft.work_row(y);
        auto out = spectrum.subspan((size_t)y * fft.spectrum_width);
        for (size_t x = 0; x < fft.spectrum_width; ++x) {
            out[x] = fft.scale * Complex{row[x][0], row[x][1]};
        }
    }
    if (!fft.padded) {
        zero_nyquist(fft.spectrum_width, fft.shape.ny, [&](size_t i) { spectrum[i] = 0.0; });
    }
    return FftStatus::ok;
}

void Fft::Workspace::load_spectrum(std::span<const Complex> spectrum)
{
    auto *coefficients = complex_work.get();
    if (padded) {
        for (size_t i = 0; i < work_count; ++i) {
            coefficients[i][0] = coefficients[i][1] = 0.0;
        }
    }
    for (int32_t y = 0; y < shape.ny; ++y) {
        auto *row = coefficients + work_row(y);
        auto in = spectrum.subspan((size_t)y * spectrum_width);
        for (size_t x = 0; x < spectrum_width; ++x) {
            row[x][0] = in[x].real();
            row[x][1] = in[x].imag();
        }
    }
}

void Fft::Workspace::inverse(std::span<double> samples)
{
    fftw_execute(backward.get());
    std::copy_n(real_work.get(), shape.sample_count, samples.begin());
}

FftStatus Fft::backward(std::span<const Complex> spectrum, std::span<double> samples)
{
    if (!work_ || samples.size() < work_->shape.sample_count ||
        spectrum.size() < work_->shape.spectrum_count) {
        return FftStatus::invalid_argument;
    }
    auto &fft = *work_;
    fft.load_spectrum(spectrum);
    if (!fft.padded) {
        auto *coefficients = fft.complex_work.get();
        zero_nyquist(fft.work_width, fft.shape.ny, [&](size_t i) {
            coefficients[i][0] = coefficients[i][1] = 0.0;
        });
    }
    fft.inverse(samples);
    return FftStatus::ok;
}

FftStatus Fft::derivative(double k, bool along_y, std::span<const Complex> spectrum,
                          std::span<double> samples)
{
    if (!work_ || samples.size() < work_->shape.sample_count ||
        spectrum.size() < work_->shape.spectrum_count || !std::isfinite(k)) {
        return FftStatus::invalid_argument;
    }
    auto &fft = *work_;
    fft.load_spectrum(spectrum);
    const int32_t ny = fft.shape.ny;
    const size_t last_x = fft.spectrum_width - 1;
    for (int32_t y = 0; y < ny; ++y) {
        auto *row = fft.complex_work.get() + fft.work_row(y);
        if (y == ny / 2) {
            for (size_t x = 0; x <= last_x; ++x) {
                row[x][0] = row[x][1] = 0.0;
            }
        } else {
            int32_t mode_y = y > ny / 2 ? y - ny : y;
            for (size_t x = 0; x < last_x; ++x) {
                double mode = along_y ? (double)mode_y : (double)x;
                Complex coefficient{row[x][0], row[x][1]};
                coefficient *= Complex{0.0, mode * k};
                row[x][0] = coefficient.real();
                row[x][1] = coefficient.imag();
            }
            row[last_x][0] = row[last_x][1] = 0.0;
        }
    }
    fft.inverse(samples);
    return FftStatus::ok;
}

FftStatus Fft::deriv_x(double k, std::span<const Complex> spectrum, std::span<double> samples)
{
    return derivative(k, false, spectrum, samples);
}

FftStatus Fft::deriv_y(double k, std::span<const Complex> spectrum, std::span<double> samples)
{
    return derivative(k, true, spectrum, samples);
}

} // namespace nscouette
