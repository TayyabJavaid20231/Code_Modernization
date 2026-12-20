/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_inOut.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "diagnostics.h"
#include "initial.h"

#include <cmath>
#include <cstdlib>
#include <new>
#include <cstring>

namespace nscouette {

enum { KE_MODE, KE_TH, KE_Z, KE_TOTAL, TORQUE };

/* Preserve the 25-column Fortran diagnostic format with a three-digit exponent. */
static void es25(FILE *out, double value)
{
    if (!std::isfinite(value)) {
        fprintf(out, "%25s", std::isnan(value) ? "NaN" : (value < 0.0 ? "-Infinity" : "Infinity"));
        return;
    }
    std::array<char, 32> text;
    std::array<char, 48> result;
    snprintf(text.data(), text.size(), "%.13E", value);

    char *exp = std::strchr(text.data(), 'E');
    int exponent = atoi(exp + 1);
    *exp = '\0';
    snprintf(result.data(), result.size(), "%sE%+04d", text.data(), exponent);
    fprintf(out, "%25s", result.data());
}

static int finish_row(FILE *file)
{
    return fputc('\n', file) == EOF || ferror(file) ? -1 : 0;
}

int ns_diagnostics_close(ns_diagnostics &out)
{
    int status = 0;
    for (auto &file : out.files) {
        if (close_file(file) != 0) status = -1;
    }
    for (auto &p : out.probes) {
        if (close_file(p.file) != 0) status = -1;
    }
    return status;
}

std::unique_ptr<ns_diagnostics> ns_diagnostics_open(const ns_control &config,
                                                     const Grid &grid) try
{
    auto out = std::make_unique<ns_diagnostics>();
    out->energy.resize(grid.m_f);
    constexpr std::array names = {"ke_mode", "ke_th", "ke_z", "ke_total", "torque"};
    const char *mode = config.restart == 1 ? "a" : "w";
    for (size_t i = 0; i < DIAGNOSTIC_FILES; ++i) {
        out->files[i].reset(fopen(names[i], mode));
        if (!out->files[i]) return {};
    }

    struct ns_control printed = config;
    size_t nx = (size_t)grid.n_th * 3 / 2, nz = (size_t)grid.n_z * 3 / 2;
    for (size_t i = 0; i < NSCOUETTE_PROBE_COUNT; ++i) {
        double r = grid.r_i + config.run.prl_r[i];
        double th = grid.len_th * config.run.prl_th[i];
        double z = grid.len_z * config.run.prl_z[i];
        printed.run.prl_r[i] = r;
        printed.run.prl_th[i] = th;
        printed.run.prl_z[i] = z;
        size_t ir = 0;
        for (size_t j = 1; j < (size_t)grid.n_r; ++j) {
            if (std::fabs(grid.r[j] - r) < std::fabs(grid.r[ir] - r)) ir = j;
        }
        size_t ith = (size_t)(th / grid.len_th * (double)(nx - 1));
        size_t iz = (size_t)(z / grid.len_z * (double)(nz - 1));
        char path[24];
        snprintf(path, sizeof(path), "probe%02zu.dat", i + 1);
        auto &file = out->probes[i].file;
        file.reset(fopen(path, mode));
        if (!file) return {};
        out->probes[i].radial = ir;
        out->probes[i].sample = ith + nx * iz;
        if (config.restart != 1 &&
            fprintf(file.get(), "# Time series data from probe %02zu on rank 00000\n"
                          "# Radial location n_r = %05zu n_rp = %04zu r =%23.15E\n"
                          "# Azimuthal location n_th = %05zu th =%23.15E\n"
                          "# Axial location n_z = %05zu z =%23.15E\n"
                          "# Time, u_r, u_th, u_z \n",
                    i + 1, ir + 1, ir + 1, grid.r[ir], ith + 1, th, iz + 1, z) < 0) return {};
    }
    File settings{fopen("parameters.out", "w")};
    if (!settings) return {};
    int status = ns_write_control(settings.get(), printed);
    if (close_file(settings) != 0 || status != 0) return {};
    return out;
} catch (const std::bad_alloc &) {
    return {};
}

int ns_diagnostics_probe(struct ns_diagnostics &out, size_t radial, double time,
                         std::span<const double> ur, std::span<const double> uth, std::span<const double> uz)
{
    for (size_t i = 0; i < NSCOUETTE_PROBE_COUNT; ++i) {
        const struct probe *probe = &out.probes[i];
        if (radial == probe->radial) {
            es25(probe->file.get(), time);
            es25(probe->file.get(), ur[probe->sample]);
            es25(probe->file.get(), uth[probe->sample]);
            es25(probe->file.get(), uz[probe->sample]);
            if (finish_row(probe->file.get()) != 0) return -1;
        }
    }
    return 0;
}

static double norm_squared(Complex value)
{
    return std::real(value) * std::real(value) + std::imag(value) * std::imag(value);
}

int ns_diagnostics_energy(struct ns_diagnostics &out, const struct ns_control &config,
                          const Grid &grid, const Fields &fields,
                          const TimeStepper &step, double time)
{
    size_t width = (size_t)config.run.grid.m_th + 1;
    size_t nz = (size_t)grid.m_z;
    const auto integral = step.integration_row();
    double eta = config.run.grid.eta;
    for (size_t mode = 0; mode < fields.modes; ++mode) {
        double energy = 0.0;
        for (size_t i = 1; i < fields.nr; ++i) {
            size_t index = i + mode * fields.nr;
            Complex uth = fields.u.component[VELOCITY_TH][index];
            if (mode == 0) uth -= ns_couette_velocity(config, grid.r[i]);
            double density = norm_squared(fields.u.component[VELOCITY_R][index]) +
                norm_squared(uth) + norm_squared(fields.u.component[VELOCITY_Z][index]);
            energy += integral[i] * (density * grid.r[i] * (1.0 - eta) / (1.0 + eta));
        }
        out.energy[mode] = energy;
    }

    es25(out.files[KE_MODE].get(), time);
    es25(out.files[KE_MODE].get(), out.energy[width]);
    es25(out.files[KE_MODE].get(), out.energy[width + 1]);
    es25(out.files[KE_TH].get(), time);
    for (size_t th = 0; th < width; ++th) {
        double sum = 0.0;
        for (size_t z = 0; z < nz; ++z) sum += out.energy[z * width + th];
        es25(out.files[KE_TH].get(), sum);
    }
    es25(out.files[KE_Z].get(), time);
    double total = 0.0;
    for (size_t z = 0; z < nz; ++z) {
        double sum = 0.0;
        for (size_t th = 0; th < width; ++th) sum += out.energy[z * width + th];
        double energy = 2.0 * sum - out.energy[z * width];
        total += energy;
        if (z <= nz / 2) es25(out.files[KE_Z].get(), energy);
    }
    es25(out.files[KE_TOTAL].get(), time);
    es25(out.files[KE_TOTAL].get(), total);
    for (size_t i = KE_MODE; i <= KE_TOTAL; ++i) {
        if (finish_row(out.files[i].get()) != 0) return -1;
    }
    return 0;
}

int ns_diagnostics_torque(struct ns_diagnostics &out, const struct ns_control &config,
                          const Grid &grid, const Fields &fields,
                          const TimeStepper &step, double time)
{
    const size_t band = NSCOUETTE_STENCIL_POINTS;
    size_t last = fields.nr - 1, half = band / 2;
    const auto dr = step.dr();
    const auto &u = fields.u.component[VELOCITY_TH];
    double inner = 0.0, outer = 0.0;
    for (size_t i = 0; i <= half; ++i) {
        inner += dr[i * band + half - i] * std::real(u[i]);
        outer += dr[(last - i) * band + half + i] * std::real(u[last - i]);
    }
    inner -= std::real(u[0]) / grid.r[0];
    outer -= std::real(u[last]) / grid.r[last];
    double b = ns_couette_b(config);
    FILE *file = out.files[TORQUE].get();
    es25(file, time);
    es25(file, inner / (-2.0 * b / (grid.r[0] * grid.r[0])));
    es25(file, outer / (-2.0 * b / (grid.r[last] * grid.r[last])));
    es25(file, std::sqrt(std::fabs(inner)) / 2.0);
    es25(file, std::sqrt(std::fabs(outer)) / 2.0);
    return finish_row(file);
}

} // namespace nscouette
