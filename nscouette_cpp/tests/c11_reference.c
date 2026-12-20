/* SPDX-License-Identifier: GPL-3.0-or-later
 * Test-only adapters with the same argument layouts as the Fortran oracles.
 */
#include "fft.h"
#include "initial.h"
#include "nonlinear.h"

#include <string.h>
#include <stdlib.h>

static void check(int success)
{
    if (!success) {
        fputs("C11 reference operation failed\n", stderr);
        exit(EXIT_FAILURE);
    }
}

void params_defaults_reference(int32_t *settings, double *values, char ids[3][64])
{
    const struct runtime_parameters *d = &nscouette_defaults;
    const int32_t defaults[] = {
        NSCOUETTE_STENCIL_POINTS, NSCOUETTE_PROBE_COUNT, NSCOUETTE_FFT_THREADS,
        nscouette_ifpad, d->variable_dt, d->print_time_screen, d->numsteps,
        d->dn_coeff, d->dn_ke, d->dn_vel, d->dn_nu, d->dn_hdf5, d->dn_prbs,
    };
    const double reals[] = {
        d->grid.alpha, d->gap, d->gra, d->nu, d->courant, d->maxdt, d->init_dt,
        nscouette_pi, nscouette_epsilon, nscouette_d_implicit, nscouette_tolerance_dterr,
        creal(nscouette_ii), cimag(nscouette_ii),
    };
    memcpy(settings, defaults, sizeof(defaults));
    memcpy(values, reals, sizeof(reals));
    memcpy(values + 13, d->prl_r, sizeof(d->prl_r));
    memcpy(values + 19, d->prl_th, sizeof(d->prl_th));
    snprintf(ids[0], 64, "%s", nscouette_git_id);
    snprintf(ids[1], 64, "%s", nscouette_arch_id);
    snprintf(ids[2], 64, "%s", nscouette_cmp_flgs);
}

void params_grid_reference(const int32_t *input, const double *values, int32_t *dims,
                           double *domain, double *r, double *th, double *z, int32_t *status)
{
    const struct grid_parameters params = {
        input[0], input[1], input[2], values[0], values[1], values[2], values[3],
    };
    struct nscouette_grid grid = {0};
    *status = nscouette_grid_init(&params, &grid, NULL);
    if (*status == GRID_OK) {
        const int32_t sizes[] = {grid.m_z, grid.m_f, grid.n_r, grid.n_th, grid.n_z, grid.n_f};
        const double lengths[] = {grid.len_r, grid.len_th, grid.len_z, grid.r_i, grid.r_o};
        memcpy(dims, sizes, sizeof(sizes));
        memcpy(domain, lengths, sizeof(lengths));
        memcpy(r, grid.r, (size_t)grid.n_r * sizeof(*r));
        memcpy(th, grid.th, (size_t)grid.n_th * sizeof(*th));
        memcpy(z, grid.z, (size_t)grid.n_z * sizeof(*z));
    }
    nscouette_grid_destroy(&grid);
}

void fft_reference(int32_t nx, int32_t ny, int32_t padded, double k_x, double k_y,
                   const double *samples, const double complex *spectrum,
                   double complex *forward, double *inverse, double *dx, double *dy)
{
    struct nscouette_fft *fft = NULL;
    check(nscouette_fft_init(&fft, nx, ny, padded) == FFT_OK);
    check(nscouette_fft_forward(fft, samples, forward) == FFT_OK);
    check(nscouette_fft_backward(fft, spectrum, inverse) == FFT_OK);
    check(nscouette_fft_deriv_x(fft, k_x, spectrum, dx) == FFT_OK);
    check(nscouette_fft_deriv_y(fft, k_y, spectrum, dy) == FFT_OK);
    nscouette_fft_destroy(&fft);
}

void fields_reference(int32_t nr, int32_t nth, int32_t nz, double kth, double kz,
                      double complex *waves, const double complex *input,
                      double complex *output)
{
    const struct grid_parameters params = {.m_th = nth, .k_th0 = kth, .k_z0 = kz};
    const struct nscouette_grid grid = {.n_r = nr, .m_f = (nth + 1) * nz, .m_z = nz};
    struct ns_fields fields = {0};
    check(ns_fields_init(&fields, &params, &grid) == 0);
    ns_transpose(nr, fields.modes, input, output);
    for (size_t i = 0; i < fields.count; ++i) {
        size_t mode = i % fields.modes;
        waves[i] = fields.k_th[mode] + I * fields.k_z[mode];
    }
    ns_fields_free(&fields);
}

enum { NR = 13, MODES = 24, COUNT = NR * MODES };

void solver_units_reference(double complex initial[][COUNT], double complex adv[][COUNT],
                            double complex prediction[][COUNT], double complex *pressure,
                            double *cfl)
{
    struct ns_control config = {.run = nscouette_defaults, .re_i = 200.0, .re_o = -200.0,
                                .ic_tcbf = true, .ic_pert = true};
    config.run.grid = (struct grid_parameters){NR, 3, 3, 6.0, 2.6179938779914944, 0.868, 0.0};
    config.ic_p[0][0] = 0.04;
    config.ic_p[2][0] = 1.0;
    config.ic_p[0][1] = 0.006;
    config.ic_p[1][1] = 1.0;
    struct nscouette_grid grid = {0};
    struct ns_fields fields = {0};
    check(nscouette_grid_init(&config.run.grid, &grid, NULL) == GRID_OK);
    check(ns_fields_init(&fields, &config.run.grid, &grid) == 0 && fields.count == COUNT);
    check(ns_initial_flow(&config, &grid, &fields) == 0);
    for (size_t i = 0; i < VELOCITY_COMPONENTS; ++i) {
        memcpy(initial[i], fields.u.component[i], sizeof(initial[i]));
    }
    struct ns_step *step = ns_step_create(&grid, &fields);
    struct ns_nonlinear *nonlinear = ns_nonlinear_create(&grid);
    check(step && nonlinear && ns_step_prepare(step, &grid, &fields, 1.11e-5) == 0);
    check(ns_nonlinear_evaluate(nonlinear, &config, &grid, &fields, ns_step_dr(step), cfl, NULL, 0.0) == 0);
    for (size_t i = 0; i < VELOCITY_COMPONENTS; ++i) {
        memcpy(adv[i], fields.nonlinear.component[i], sizeof(adv[i]));
    }
    double correction;
    check(ns_step_velocity(step, &config, &grid, &fields, true, &correction) == 0);
    for (size_t i = 0; i < VELOCITY_COMPONENTS; ++i) {
        memcpy(prediction[i], fields.u.component[i], sizeof(prediction[i]));
    }
    memcpy(pressure, fields.pressure, COUNT * sizeof(*pressure));
    ns_nonlinear_destroy(nonlinear);
    ns_step_destroy(step);
    ns_fields_free(&fields);
    nscouette_grid_destroy(&grid);
}
