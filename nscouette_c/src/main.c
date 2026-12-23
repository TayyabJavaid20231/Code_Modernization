/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from nsCouette.f90 and the standard time-step controls.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "checkpoint.h"
#include "initial.h"
#include "nonlinear.h"

#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>

static double seconds(void)
{
    struct timespec now;
    if (timespec_get(&now, TIME_UTC) != TIME_UTC) return NAN;
    return (double)now.tv_sec + (double)now.tv_nsec * 1e-9;
}

static bool due(int32_t step, int32_t interval)
{
    return interval > 0 && step % interval == 0;
}

static bool valid_control(const struct ns_control *config)
{
    const struct runtime_parameters *p = &config->run;
    if (p->grid.m_r < NSCOUETTE_STENCIL_POINTS || !(p->grid.eta > 0.0) ||
        !(p->grid.k_th0 > 0.0) || !(p->grid.k_z0 > 0.0) || p->numsteps < 0 ||
        !(p->init_dt > 0.0) || !(p->maxdt > 0.0) || !(p->courant > 0.0) ||
        config->restart < 0 || config->restart > 2 || config->runtime < 0) return false;
    for (size_t i = 0; i < NSCOUETTE_PROBE_COUNT; ++i) {
        if (p->prl_th[i] < 0.0 || p->prl_th[i] > 1.0 ||
            p->prl_z[i] < 0.0 || p->prl_z[i] > 1.0) return false;
    }
    return true;
}

static bool update_dt(const struct ns_control *config, int32_t step, double cfl,
                      double correction_dt, int *growth_wait, double *dt)
{
    double difference = fmax(fabs(config->re_i - config->re_o), 1.0);
    double next = fmin(*dt * 1.11, config->run.maxdt / difference);
    if (step == 1 && correction_dt == 0.0) next = fmin(next, cfl * 0.1);
    if (cfl > 0.0) next = fmin(next, cfl * config->run.courant);
    if (correction_dt > 0.0) next = fmin(next, correction_dt * 0.95);
    if (*growth_wait >= 0) --*growth_wait;
    if (next < *dt * 0.95 || (*growth_wait < 0 && next > *dt * 1.10)) {
        if (next > *dt * 1.10) *growth_wait = 100;
        *dt = next;
        return true;
    }
    return false;
}

static int correct(const struct ns_control *config, const struct nscouette_grid *grid,
                   struct ns_fields *fields, struct ns_step *step, struct ns_nonlinear *nonlinear,
                   int32_t index, double time, double dt, double *correction_dt)
{
    double last = 1e99;
    double scale = fmax(fabs(config->re_i - config->re_o), 1.0);
    for (int iter = 1; iter <= 11; ++iter) {
        double correction;
        if (ns_nonlinear_evaluate(nonlinear, config, grid, fields, ns_step_dr(step), NULL, NULL, time) != 0 ||
            ns_step_velocity(step, config, grid, fields, false, &correction) != 0) {
            fputs("Corrector could not compute a finite velocity\n", stderr);
            return -1;
        }
        if (iter == 1) {
            *correction_dt = correction == 0.0 ? 0.0 : dt * sqrt(nscouette_tolerance_dterr * scale / correction);
        }
        if (dt < 1e-9 && index > 30) {
            fputs("check_convergence: Decreasing time step (dt --> 0)!\n", stderr);
            return -1;
        }
        if (iter > 10) {
            fputs("check_convergence: Too many corrector iterations!\n", stderr);
            return -1;
        }
        if (correction > last) {
            puts(" check_convergence: Increasing error norm!");
            double limit = 2.0 * nscouette_tolerance_dterr * scale;
            if (correction > limit) return -1;
            if (correction < limit) *correction_dt = dt / (10.0 * config->run.courant);
            return 0;
        }
        if (correction <= nscouette_tolerance_dterr) {
            if (due(index, config->run.print_time_screen)) {
                printf("  step=%12" PRId32 "  dt=%25.16E", index, dt);
                if (!config->run.variable_dt) printf("  its=%12d", iter);
                putchar('\n');
            }
            return 0;
        }
        last = correction;
    }
    return -1;
}

int main(void)
{
    struct ns_control config;
    struct nscouette_grid grid = {0};
    struct ns_fields fields = {0};
    struct ns_step *step = NULL;
    struct ns_nonlinear *nonlinear = NULL;
    struct ns_diagnostics *diagnostics = NULL;
    const char *failure = "read input";
    double start = seconds();
    int status = EXIT_FAILURE;
    double time = 0.0;
    int32_t first = 1;
    if (!isfinite(start) || ns_read_control(stdin, &config) != 0 || !valid_control(&config)) goto done;
    printf("Run nsCouette (Build %s) in serial\n", nscouette_git_id);
    double dt = config.run.init_dt;
    failure = "initialize the grid";
    if (nscouette_grid_init(&config.run.grid, &grid, stdout) != GRID_OK) goto done;
    for (size_t i = 0; i < (size_t)grid.n_r; ++i) {
        if (grid.r[i] <= 0.0 || (i > 0 && grid.r[i] <= grid.r[i - 1])) goto done;
    }
    failure = "allocate the solver fields";
    if (ns_fields_init(&fields, &config.run.grid, &grid) != 0) goto done;
    if (config.restart == 0) {
        failure = "initialize the flow";
        if (ns_initial_flow(&config, &grid, &fields) != 0) goto done;
    } else {
        struct ns_restart record;
        failure = "read the checkpoint";
        if (ns_load_checkpoint(&config, &grid, &fields, &record) != 0) goto done;
        if (config.restart == 1) {
            time = record.time;
            first = record.i_time + 1;
        }
        if (config.run.variable_dt) {
            dt = record.dt;
            printf("Variable timestep size with initial dt = %23.15E read from restart file\n", dt);
        } else {
            printf("Constant user-specified timestep size set to dt = init_dt = %23.15E\n", dt);
        }
    }
    failure = "validate the time-step range";
    if ((int64_t)first + config.run.numsteps > INT32_MAX) goto done;
    int32_t last = first - 1;
    failure = "initialize the FFT workspace";
    nonlinear = ns_nonlinear_create(&grid);
    if (!nonlinear) goto done;
    failure = "assemble the radial operators and factors";
    step = ns_step_create(&grid, &fields);
    if (!step || ns_step_prepare(step, &grid, &fields, dt) != 0) goto done;
    failure = "open diagnostic output files";
    diagnostics = ns_diagnostics_open(&config, &grid);
    if (!diagnostics) goto done;

    int growth_wait = 0;
    double correction_dt = 0.0, time_in_steps = 0.0;
    for (int32_t index = first; index < first + config.run.numsteps; ++index) {
        double start_step = seconds(), cfl, predictor_error;
        struct ns_diagnostics *probes = due(index, config.run.dn_prbs) ? diagnostics : NULL;
        failure = "write the field snapshot";
        if (due(index, config.run.dn_hdf5) &&
            ns_nonlinear_snapshot(nonlinear, &config, &grid, &fields, index, time) != 0) goto done;
        failure = "compute the nonlinear terms or write probe output";
        if (ns_nonlinear_evaluate(nonlinear, &config, &grid, &fields, ns_step_dr(step),
                                  config.run.variable_dt ? &cfl : NULL, probes, time) != 0) goto done;
        failure = "refactor the radial operators after a time-step change";
        if (config.run.variable_dt && update_dt(&config, index, cfl, correction_dt, &growth_wait, &dt) &&
            ns_step_prepare(step, &grid, &fields, dt) != 0) goto done;
        failure = "advance the predictor and corrector";
        if (ns_step_velocity(step, &config, &grid, &fields, true, &predictor_error) != 0 ||
            correct(&config, &grid, &fields, step, nonlinear, index, time, dt, &correction_dt) != 0) goto done;
        time += dt;
        last = index;
        time_in_steps += seconds() - start_step;
        failure = "write time-step output";
        if (due(index, config.run.dn_coeff) &&
            ns_save_checkpoint(&config, &grid, &fields, index, time, dt, false) != 0) goto done;
        if (due(index, config.run.dn_ke) &&
            ns_diagnostics_energy(diagnostics, &config, &grid, &fields, step, time) != 0) goto done;
        if (due(index, config.run.dn_nu) &&
            ns_diagnostics_torque(diagnostics, &config, &grid, &fields, step, time) != 0) goto done;
        double elapsed = seconds() - start;
        if (elapsed > config.runtime - 2.0 * elapsed / (double)(index - first + 1)) {
            printf("*** wall clock time limit reached. Terminating job after %.0f s ***\n", trunc(elapsed));
            break;
        }
    }
    failure = "write final checkpoint and restart metadata";
    if (config.run.dn_coeff > 0 &&
        ns_save_checkpoint(&config, &grid, &fields, last, time, dt, true) != 0) goto done;
    printf("Total number of computed timesteps: %08" PRId32 "\n", last - first + 1);
    printf("Total elapsed WCT since start up: %8.2fs\n", seconds() - start);
    if (last >= first) {
        printf("Average elapsed WCT per time step w/o coeff io: %.4fs\n", time_in_steps / (last - first + 1));
    }
    status = EXIT_SUCCESS;
done:
    if (status != EXIT_SUCCESS) fprintf(stderr, "nsCouette failed to %s\n", failure);
    if (ns_diagnostics_close(diagnostics) != 0) {
        fputs("nsCouette failed to close diagnostic output files\n", stderr);
        status = EXIT_FAILURE;
    }
    ns_step_destroy(step);
    ns_nonlinear_destroy(nonlinear);
    ns_fields_free(&fields);
    nscouette_grid_destroy(&grid);
    return status;
}
