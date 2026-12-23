/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_inOut.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "initial.h"
#include "fft.h"

#include <math.h>
#include <stdlib.h>

double ns_couette_b(const struct ns_control *config)
{
    double eta = config->run.grid.eta;
    return eta * (config->re_i - eta * config->re_o) / ((1.0 - eta) * (1.0 - eta * eta));
}

double ns_couette_velocity(const struct ns_control *config, double r)
{
    double eta = config->run.grid.eta;
    double a = (config->re_o - eta * config->re_i) / (1.0 + eta);
    return a * r + ns_couette_b(config) / r;
}

int ns_initial_flow(const struct ns_control *config, const struct nscouette_grid *grid,
                    struct ns_fields *fields)
{
    struct nscouette_fft *fft = NULL;
    if (nscouette_fft_init(&fft, grid->n_th, grid->n_z, false) != FFT_OK) {
        return -1;
    }
    double *samples = malloc((size_t)grid->n_f * sizeof(*samples));
    double complex *spectrum = malloc(fields->modes * sizeof(*spectrum));
    if (!samples || !spectrum) {
        free(samples);
        free(spectrum);
        nscouette_fft_destroy(&fft);
        return -1;
    }

    double eta = config->run.grid.eta;
    double reamp = fabs(config->re_i - config->re_o);
    if (reamp == 0.0) reamp = config->re_i;
    int status = 0;
    for (size_t ir = 0; ir < fields->nr && status == 0; ++ir) {
        double r = grid->r[ir];
        double pr = (r - grid->r_i) * (r - grid->r_o);
        double prr = pr * pr;
        double prth = -pr * (5.0 * r * r - 3.0 * (grid->r_i + grid->r_o) * r +
                             grid->r_i * grid->r_o);
        double prz = prth / r;
        for (size_t component = 0; component < VELOCITY_COMPONENTS; ++component) {
            double base = component == VELOCITY_TH && config->ic_tcbf
                ? ns_couette_velocity(config, r) : 0.0;
            for (int32_t z = 0; z < grid->n_z; ++z) {
                double zz = grid->len_z / (grid->n_z - 1) * z;
                for (int32_t th = 0; th < grid->n_th; ++th) {
                    double tt = grid->len_th / (grid->n_th - 1) * th;
                    double perturbation = 0.0;
                    for (size_t l = 0; config->ic_pert && l < NS_PERTURBATIONS; ++l) {
                        double amp = fabs(config->ic_p[0][l]);
                        double p_th = trunc(fabs(config->ic_p[1][l]));
                        double p_z = trunc(fabs(config->ic_p[2][l]));
                        if (amp == 0.0 || (p_th == 0.0 && p_z == 0.0)) continue;
                        double k_th = config->run.grid.k_th0 * p_th;
                        double k_z = config->run.grid.k_z0 * p_z;
                        amp *= reamp * (p_z == 0.0 ? config->run.grid.k_th0 : config->run.grid.k_z0) / eta;
                        double phase = k_th * tt + k_z * zz;
                        if (component == VELOCITY_R) perturbation += amp * prr * cos(phase);
                        if (component == VELOCITY_TH && p_z == 0.0) {
                            perturbation += amp * prth * sin(phase) / k_th;
                        }
                        if (component == VELOCITY_Z && p_z != 0.0) {
                            perturbation += amp * prz * sin(phase) / k_z;
                        }
                    }
                    samples[(size_t)th + (size_t)z * (size_t)grid->n_th] = base + perturbation;
                }
            }
            if (nscouette_fft_forward(fft, samples, spectrum) != FFT_OK) {
                status = -1;
                break;
            }
            for (size_t mode = 0; mode < fields->modes; ++mode) {
                fields->u.component[component][ir + mode * fields->nr] = spectrum[mode];
            }
        }
    }
    free(samples);
    free(spectrum);
    nscouette_fft_destroy(&fft);
    return status;
}
