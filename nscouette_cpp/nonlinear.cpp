/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_nonlinear.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "nonlinear.h"
#include "fft.h"
#include "snapshot.h"

#include <cmath>
#include <new>
#include <stdexcept>

namespace nscouette {

std::unique_ptr<ns_nonlinear> ns_nonlinear_create(const Grid &grid) try
{
    auto work = std::make_unique<ns_nonlinear>();
    if (work->fft.init(grid.n_th, grid.n_z, true) != FftStatus::ok) return {};

    const auto &shape = *work->fft.shape();
    if (shape.sample_count > work->plane.max_size() / 7 ||
        shape.spectrum_count > work->spectra.max_size() / 2) return {};
    work->plane.resize(7 * shape.sample_count);
    work->spectra.resize(2 * shape.spectrum_count);
    return work;
} catch (const std::bad_alloc &) {
    return {};
}

int ns_nonlinear_snapshot(struct ns_nonlinear &work, const struct ns_control &config,
                          const Grid &grid, const Fields &fields,
                          int32_t step, double time)
{
    return ns_snapshot_write(work.fft, config, grid, fields, step, time);
}

static void radial_plane(const Fields &fields, std::span<const Complex> velocity,
                         size_t i, std::span<const double> derivative, std::span<Complex> spectrum)
{
    size_t band = NSCOUETTE_STENCIL_POINTS, half = band / 2;
    size_t first = i < half ? 0 : i - half;
    size_t last = fields.nr - 1 - i < half ? fields.nr - 1 : i + half;
    for (size_t mode = 0; mode < fields.modes; ++mode) {
        Complex sum = 0.0;
        for (size_t j = first; j <= last; ++j) {
            sum += derivative[j * band + half + i - j] * velocity[j + mode * fields.nr];
        }
        spectrum[mode] = sum;
    }
}

int ns_nonlinear_evaluate(struct ns_nonlinear &work, const struct ns_control &config,
                          const Grid &grid, Fields &fields,
                          std::span<const double> radial_derivative, double *cfl,
                          struct ns_diagnostics *probes, double time)
{
    const auto &shape = *work.fft.shape();
    const size_t samples = shape.sample_count, modes = shape.spectrum_count;
    auto plane = std::span(work.plane);
    auto ur = plane.subspan(0, samples), uth = plane.subspan(samples, samples);
    auto uz = plane.subspan(2 * samples, samples), dr = plane.subspan(3 * samples, samples);
    auto dth = plane.subspan(4 * samples, samples), dz = plane.subspan(5 * samples, samples);
    auto out = plane.subspan(6 * samples, samples);
    const std::array physical{ur, uth, uz};
    auto spectrum = std::span(work.spectra).first(modes);
    auto radial = std::span(work.spectra).subspan(modes, modes);
    double cfl_min = 1e99;
    for (size_t i = 0; i < fields.nr; ++i) {
        for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
            for (size_t k = 0; k < fields.modes; ++k) {
                spectrum[k] = fields.u.component[c][i + k * fields.nr];
            }
            if (work.fft.backward(spectrum, physical[c]) != FftStatus::ok) return -1;
        }
        if (probes && ns_diagnostics_probe(*probes, i, time, ur, uth, uz) != 0) return -1;
        double r = grid.r[i];
        if (cfl) {
            double distance = i ? grid.r[i] - grid.r[i - 1] : grid.r[1] - grid.r[0];
            if (i + 1 < fields.nr) distance = std::fmin(distance, grid.r[i + 1] - grid.r[i]);
            const std::array intervals = {distance, grid.len_th / shape.sample_nx * r,
                                  grid.len_z / shape.sample_ny};
            for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
                double maximum = 0.0;
                for (size_t j = 0; j < samples; ++j) maximum = std::fmax(maximum, std::fabs(physical[c][j]));
                if (maximum != 0.0) cfl_min = std::fmin(cfl_min, intervals[c] / maximum);
            }
        }
        for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
            const auto &velocity = fields.u.component[c];
            for (size_t k = 0; k < fields.modes; ++k) spectrum[k] = velocity[i + k * fields.nr];
            radial_plane(fields, velocity, i, radial_derivative, radial);
            if (work.fft.backward(radial, dr) != FftStatus::ok ||
                work.fft.deriv_x(config.run.grid.k_th0, spectrum, dth) != FftStatus::ok ||
                work.fft.deriv_y(config.run.grid.k_z0, spectrum, dz) != FftStatus::ok) return -1;
            for (size_t j = 0; j < samples; ++j) {
                double angular = uth[j] / r;
                out[j] = ur[j] * dr[j] + angular * dth[j] + uz[j] * dz[j];
                if (c == VELOCITY_R) out[j] -= uth[j] * angular;
                if (c == VELOCITY_TH) out[j] += ur[j] * angular;
            }
            if (work.fft.forward(out, spectrum) != FftStatus::ok) return -1;
            for (size_t k = 0; k < fields.modes; ++k) {
                fields.nonlinear.component[c][i + k * fields.nr] = -spectrum[k];
            }
        }
    }
    if (cfl) *cfl = cfl_min;
    return 0;
}

} // namespace nscouette
