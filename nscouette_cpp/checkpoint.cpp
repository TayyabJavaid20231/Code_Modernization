/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_inOut.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "checkpoint.h"
#include "file.h"

#include <cinttypes>
#include <cmath>
#include <new>
#include <stdexcept>
#include <cstring>

namespace nscouette {

static constexpr size_t COEFFICIENT_DOUBLES = 10;
static constexpr int PATH_LEN = 96;
using CoefficientRecord = std::array<double, COEFFICIENT_DOUBLES>;
static_assert(sizeof(CoefficientRecord) == COEFFICIENT_DOUBLES * sizeof(double));

static int coefficient_path(std::array<char, PATH_LEN> &path, const char *base, int32_t step)
{
    if (!base[0] || strchr(base, '/') || strchr(base, '\\') || step < 0 || step > 99999999) {
        return -1;
    }
    int size = snprintf(path.data(), path.size(), "coeff_%s.%08" PRId32, base, step);
    return size < 0 || size >= PATH_LEN ? -1 : 0;
}

static int close_output(File &file, const char *temporary, const char *path)
{
    int failed = ferror(file.get());
    if (close_file(file) != 0) failed = 1;
    if (!failed && rename(temporary, path) == 0) return 0;
    remove(temporary);
    return -1;
}

static int publish_metadata(const char *path, const struct ns_restart &record,
                            const struct ns_control *config)
{
    std::array<char, PATH_LEN + 8> temporary{};
    snprintf(temporary.data(), temporary.size(), "%s.tmp", path);
    File out{fopen(temporary.data(), "w")};
    if (!out) return -1;
    const int status = ns_write_restart(out.get(), record);
    if (status != 0) {
        (void)close_file(out);
        remove(temporary.data());
        return -1;
    }
    if (config) {
        fprintf(out.get(), "&parameters_info\n k_th0_ifile=%.17g, k_z0_ifile=%.17g, eta_ifile=%.17g,\n"
                     " git_ifile=\"%s\", arch_ifile=\"%s\", cmp_ifile=\"%s\",\n /\n",
                config->run.grid.k_th0, config->run.grid.k_z0, config->run.grid.eta,
                nscouette_git_id, nscouette_arch_id, nscouette_cmp_flgs);
    }
    return close_output(out, temporary.data(), path);
}

int ns_save_checkpoint(const struct ns_control &config, const Grid &grid,
                       const Fields &fields, int32_t step, double time, double dt,
                       bool final)
{
    std::array<char, PATH_LEN> path{};
    std::array<char, PATH_LEN + 8> temporary{};
    std::array<char, PATH_LEN + 8> metadata{};
    if (coefficient_path(path, config.fbase_ic.data(), step) != 0) return -1;
    snprintf(temporary.data(), temporary.size(), "%s.tmp", path.data());
    File out{fopen(temporary.data(), "wb")};
    if (!out) return -1;
    for (size_t mode = 0; mode < fields.modes; ++mode) {
        for (size_t ir = 0; ir < fields.nr; ++ir) {
            size_t i = ir + mode * fields.nr;
            Complex ur = fields.u.component[VELOCITY_R][i];
            Complex uth = fields.u.component[VELOCITY_TH][i];
            Complex uz = fields.u.component[VELOCITY_Z][i];
            Complex pressure = fields.pressure[i];
            const CoefficientRecord values = {std::real(ur), std::imag(ur), std::real(uth), std::imag(uth), std::real(uz),
                std::imag(uz), std::real(pressure), std::imag(pressure), fields.k_th[mode], fields.k_z[mode]};
            if (fwrite(values.data(), sizeof(double), COEFFICIENT_DOUBLES, out.get()) != COEFFICIENT_DOUBLES) {
                (void)close_file(out);
                remove(temporary.data());
                return -1;
            }
        }
    }
    if (close_output(out, temporary.data(), path.data()) != 0) return -1;
    struct ns_restart record = {
        .i_time = step, .m_r_ifile = grid.n_r, .m_th_ifile = config.run.grid.m_th, .m_z_ifile = grid.m_z,
        .time = time, .dt = dt, .alpha_ifile = config.run.grid.alpha, .fbase_ic = config.fbase_ic,
    };
    snprintf(metadata.data(), metadata.size(), "%s.info", path.data());
    if (publish_metadata(metadata.data(), record, &config) != 0 ||
        (final && publish_metadata("restart", record, nullptr) != 0)) return -1;
    printf(" written coeff file to disk: %s\n", path.data());
    return 0;
}

struct interpolation {
    size_t left, count;
    std::array<double, NSCOUETTE_STENCIL_POINTS> weight;
};

static int radial_weights(const struct ns_restart &record, const Grid &grid,
                          std::span<interpolation> weights)
{
    const size_t n = (size_t)record.m_r_ifile;
    const size_t half = NSCOUETTE_STENCIL_POINTS / 2;
    std::vector<double> r(n);
    double alpha = record.alpha_ifile;
    if (alpha < 0.0) {
        if (nscouette_read_old_radial_grid(r) != GridStatus::ok) {

            return -1;
        }
    } else {
        double center = (grid.r_i + grid.r_o) / 2.0;
        for (size_t i = 0; i < n; ++i) {
            double c = std::cos(nscouette_pi * (double)i / (double)(n - 1));
            r[i] = alpha == 0.0 ? center - c / 2.0 : center + std::asin(-alpha * c) / (2.0 * std::asin(alpha));
        }
    }
    for (size_t i = 1; i < n; ++i) {
        if (!(r[i] > r[i - 1])) {

            return -1;
        }
    }
    for (size_t i = 0; i < (size_t)grid.n_r; ++i) {
        double target = grid.r[i];
        size_t center = 0;
        while (center + 1 < n && r[center] < target - 1e-8) ++center;
        size_t left = center < half ? 0 : center - half;
        size_t right = n - 1 - center < half ? n - 1 : center + half;
        weights[i].left = left;
        weights[i].count = right - left + 1;
        for (size_t j = left; j <= right; ++j) {
            double weight = 1.0;
            for (size_t k = left; k <= right; ++k) {
                if (k != j) weight *= (target - r[k]) / (r[j] - r[k]);
            }
            weights[i].weight[j - left] = weight;
        }
    }

    return 0;
}

/* Find the new column corresponding to an on-disk mode. Preserve the
 * original truncation rules for the Nyquist rows during a resolution change.
 */
static bool remap_mode(size_t th, size_t z, size_t old_th, size_t old_z,
                       size_t new_th, size_t new_z, size_t &mode)
{
    if (th > new_th || (old_th > new_th && old_z == new_z && th == new_th)) return false;
    if (new_z != old_z) {
        size_t extent = (new_z < old_z ? new_z : old_z) / 2;
        if (z <= old_z / 2) {
            if (z > extent || (z == extent && new_th == old_th)) return false;
        } else {
            size_t negative = old_z - z;
            if (negative >= extent) return false;
            z = new_z - negative;
        }
    }
    mode = th + (new_th + 1) * z;
    return true;
}

static bool read_mode(FILE *file, std::span<CoefficientRecord> values)
{
    if (fread(values.data(), sizeof(CoefficientRecord), values.size(), file) != values.size()) return false;
    for (size_t i = 0; i < values.size(); ++i) {
        for (size_t d = 0; d < COEFFICIENT_DOUBLES; ++d) {
            if (!std::isfinite(values[i][d])) return false;
        }
        if (values[i][8] != values[0][8] || values[i][9] != values[0][9]) return false;
    }
    return true;
}

int ns_load_checkpoint(struct ns_control &config, const Grid &grid,
                       Fields &fields, struct ns_restart &record) try
{
    File meta{fopen("restart", "r")};
    if (!meta) return -1;
    int parse = ns_read_restart(meta.get(), record);
    if (close_file(meta) != 0 || parse != 0 || record.m_r_ifile < 2 || record.m_th_ifile < 1 ||
        record.m_z_ifile < 2 || record.m_z_ifile % 2 != 0 || record.alpha_ifile > 1.0 ||
        !(record.dt > 0) || record.time < 0) return -1;
    std::array<char, PATH_LEN> path{};
    if (coefficient_path(path, record.fbase_ic.data(), record.i_time) != 0) return -1;
    File file{fopen(path.data(), "rb")};
    if (!file) return -1;

    size_t old_nr = (size_t)record.m_r_ifile, old_th = (size_t)record.m_th_ifile;
    size_t old_z = (size_t)record.m_z_ifile, new_z = (size_t)grid.m_z, new_th = (size_t)config.run.grid.m_th;
    bool same_modes = old_th == new_th && old_z == new_z;
    bool same_dimensions = same_modes && old_nr == fields.nr;
    bool interpolate = old_nr != fields.nr ||
        (same_modes && record.alpha_ifile != config.run.grid.alpha);
    std::vector<CoefficientRecord> values(old_nr);
    std::vector<interpolation> weights;
    if (interpolate) {
        weights.resize(fields.nr);
        if (radial_weights(record, grid, weights) != 0) return -1;
    }

    for (size_t z = 0; z < old_z; ++z) {
        for (size_t th = 0; th <= old_th; ++th) {
            size_t mode;
            if (!read_mode(file.get(), values)) return -1;
            if (!remap_mode(th, z, old_th, old_z, new_th, new_z, mode)) continue;
            if (same_dimensions) {
                fields.k_th[mode] = values[0][8];
                fields.k_z[mode] = values[0][9];
            }
            for (size_t i = 0; i < fields.nr; ++i) {
                size_t index = i + mode * fields.nr;
                for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
                    Complex result = 0.0;
                    if (interpolate) {
                        for (size_t j = 0; j < weights[i].count; ++j) {
                            const double *v = values[weights[i].left + j].data() + 2 * c;
                            result += weights[i].weight[j] * Complex{v[0], v[1]};
                        }
                    } else {
                        result = Complex{values[i][2 * c], values[i][2 * c + 1]};
                    }
                    fields.u.component[c][index] = result;
                }
                if (same_dimensions) fields.pressure[index] = Complex{values[i][6], values[i][7]};
            }
        }
    }
    if (close_file(file) != 0) return -1;
    config.fbase_ic = record.fbase_ic;
    printf(" restarting from %s\n", path.data());
    if (!same_dimensions) {
        puts("Resolution of the restart file differs from the specified resolution!");
        puts("Remap the initial condition (parameters_restart -> parameters_grid):");
        printf("m_r  %05" PRId32 " -> %05" PRId32 "\n", record.m_r_ifile, grid.n_r);
        printf("m_th %05" PRId32 " -> %05" PRId32 "\n", record.m_th_ifile, config.run.grid.m_th);
        printf("m_z0 %05" PRId32 " -> %05" PRId32 "\n", record.m_z_ifile / 2, config.run.grid.m_z0);
    }
    return 0;
} catch (const std::length_error &) {
    return -1;
} catch (const std::bad_alloc &) {
    return -1;
}

} // namespace nscouette
