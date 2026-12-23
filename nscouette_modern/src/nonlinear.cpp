/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_nonlinear.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "nonlinear.h"

#include <cmath>

namespace nscouette {

std::unique_ptr<Nonlinear> Nonlinear::create(const Grid &grid, size_t planes) try
{
    auto nonlinear = std::make_unique<Nonlinear>();
    const size_t count = host_workers(planes);
    nonlinear->workers_.reserve(count);
    // FFTW planners are serialized here. Each worker exclusively executes its own plans.
    for (size_t i = 0; i < count; ++i) {
        auto work = std::make_unique<Workspace>();
        if (work->fft.init(grid.n_th, grid.n_z, true) != FftStatus::ok) return {};
        work->samples = HostView<double>("FFT plane scratch", 7 * work->fft.shape()->sample_count);
        nonlinear->workers_.push_back(std::move(work));
    }
    return nonlinear;
} catch (const std::exception &error) {
    std::fprintf(stderr, "nsCouette: allocate FFT workspace: %s\n", error.what());
    return {};
}

int Nonlinear::evaluate_plane(Workspace &work, const ns_control &config, const Grid &grid,
                              std::span<const Complex> velocity, std::span<Complex> advection,
                              size_t radial, double *cfl, const ProbeLocations *locations,
                              ProbeValues &values)
{
    const auto &shape = *work.fft.shape();
    const size_t samples = shape.sample_count, modes = shape.spectrum_count;
    const auto plane = std::span(work.samples.data(), work.samples.extent(0));
    const auto ur = plane.subspan(0, samples), uth = plane.subspan(samples, samples);
    const auto uz = plane.subspan(2 * samples, samples), dr = plane.subspan(3 * samples, samples);
    const auto dth = plane.subspan(4 * samples, samples), dz = plane.subspan(5 * samples, samples);
    const auto out = plane.subspan(6 * samples, samples);
    const std::array physical{ur, uth, uz};
    const double r = grid.r[radial];

    for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
        if (work.fft.backward(velocity.subspan(c * modes, modes), physical[c]) != FftStatus::ok)
            return -1;
    }
    if (locations) {
        for (size_t p = 0; p < locations->size(); ++p) {
            const auto [probe_radial, sample] = (*locations)[p];
            if (radial == probe_radial) {
                for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c)
                    values[p * VELOCITY_COMPONENTS + c] = physical[c][sample];
            }
        }
    }
    if (cfl) {
        double distance = radial ? r - grid.r[radial - 1] : grid.r[1] - r;
        if (radial + 1 < grid.r.size()) distance = std::fmin(distance, grid.r[radial + 1] - r);
        const std::array intervals = {distance, grid.len_th / shape.sample_nx * r, grid.len_z / shape.sample_ny};
        for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
            double maximum = 0.0;
            for (double value : physical[c]) maximum = std::fmax(maximum, std::fabs(value));
            if (maximum != 0.0) *cfl = std::fmin(*cfl, intervals[c] / maximum);
        }
    }

    for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
        const auto spectrum = velocity.subspan(c * modes, modes);
        const auto derivative = velocity.subspan((c + VELOCITY_COMPONENTS) * modes, modes);
        if (work.fft.backward(derivative, dr) != FftStatus::ok ||
            work.fft.deriv_x(config.run.grid.k_th0, spectrum, dth) != FftStatus::ok ||
            work.fft.deriv_y(config.run.grid.k_z0, spectrum, dz) != FftStatus::ok) return -1;
        for (size_t j = 0; j < samples; ++j) {
            double angular = uth[j] / r;
            out[j] = ur[j] * dr[j] + angular * dth[j] + uz[j] * dz[j];
            if (c == VELOCITY_R) out[j] -= uth[j] * angular;
            if (c == VELOCITY_TH) out[j] += ur[j] * angular;
        }
        const auto result = advection.subspan(c * modes, modes);
        if (work.fft.forward(out, result) != FftStatus::ok) return -1;
        for (auto &value : result) value = -value;
    }
    return 0;
}

int Nonlinear::evaluate(const ns_control &config, const Grid &grid, Distribution &distribution,
                        double *cfl, const ProbeLocations *locations, ProbeValues &values)
{
    const size_t output_width = VELOCITY_COMPONENTS * distribution.modes;
    const size_t input_width = 2 * output_width, workers = workers_.size();
    int failed;
    double minimum;
    Kokkos::parallel_reduce("radial plane FFT and advection", HostRange(0, workers),
        [&](size_t worker, int &failure, double &local_minimum) {
            double cfl_min = 1e99;
            auto &work = *workers_[worker];
            for (size_t r = worker; r < distribution.plane.count; r += workers) {
                const auto *input = distribution.velocity_planes.data() + r * input_width;
                auto *output = distribution.nonlinear_planes.data() + r * output_width;
                if (evaluate_plane(work, config, grid, {input, input_width}, {output, output_width},
                                   distribution.plane.begin + r, cfl ? &cfl_min : nullptr, locations, values) != 0) {
                    failure = 1;
                    break;
                }
            }
            local_minimum = std::fmin(local_minimum, cfl_min);
        }, Kokkos::Max<int>(failed), Kokkos::Min<double>(minimum));
    if (failed > 0) return -1;
    if (cfl) *cfl = minimum;
    return 0;
}

} // namespace nscouette
