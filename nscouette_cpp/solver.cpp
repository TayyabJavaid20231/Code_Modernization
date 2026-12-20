/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from nsCouette.f90 and the standard time-step controls.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "nscouette.h"
#include "checkpoint.h"
#include "initial.h"
#include "nonlinear.h"

#include <cinttypes>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <algorithm>
#include <utility>

namespace nscouette {

static double seconds(void)
{
    struct timespec now;
    if (timespec_get(&now, TIME_UTC) != TIME_UTC) return NAN;
    return (double)now.tv_sec + (double)now.tv_nsec * 1e-9;
}

static constexpr bool due(int32_t step, int32_t interval)
{
    return interval > 0 && step % interval == 0;
}

static bool valid_control(const struct ns_control &config)
{
    const auto &p = config.run;
    if (p.grid.m_r < NSCOUETTE_STENCIL_POINTS || !(p.grid.eta > 0.0) ||
        !(p.grid.k_th0 > 0.0) || !(p.grid.k_z0 > 0.0) || p.numsteps < 0 ||
        !(p.init_dt > 0.0) || !(p.maxdt > 0.0) || !(p.courant > 0.0) ||
        config.restart < 0 || config.restart > 2 || config.runtime < 0) return false;
    if (!std::isfinite(config.re_i) || !std::isfinite(config.re_o) ||
        !std::isfinite(p.init_dt) || !std::isfinite(p.maxdt) || !std::isfinite(p.courant) ||
        std::find(config.fbase_ic.begin(), config.fbase_ic.end(), '\0') == config.fbase_ic.end()) return false;
    for (const auto &row : config.ic_p) {
        for (const double value : row) if (!std::isfinite(value)) return false;
    }
    for (size_t i = 0; i < NSCOUETTE_PROBE_COUNT; ++i) {
        if (!std::isfinite(p.prl_r[i]) || !std::isfinite(p.prl_th[i]) || !std::isfinite(p.prl_z[i]) ||
            p.prl_th[i] < 0.0 || p.prl_th[i] > 1.0 ||
            p.prl_z[i] < 0.0 || p.prl_z[i] > 1.0) return false;
    }
    return true;
}

static bool update_dt(const struct ns_control &config, int32_t step, double cfl,
                      double correction_dt, int *growth_wait, double *dt)
{
    double difference = std::fmax(std::fabs(config.re_i - config.re_o), 1.0);
    double next = std::fmin(*dt * 1.11, config.run.maxdt / difference);
    if (step == 1 && correction_dt == 0.0) next = std::fmin(next, cfl * 0.1);
    if (cfl > 0.0) next = std::fmin(next, cfl * config.run.courant);
    if (correction_dt > 0.0) next = std::fmin(next, correction_dt * 0.95);
    if (*growth_wait >= 0) --*growth_wait;
    if (next < *dt * 0.95 || (*growth_wait < 0 && next > *dt * 1.10)) {
        if (next > *dt * 1.10) *growth_wait = 100;
        *dt = next;
        return true;
    }
    return false;
}

static int correct(const struct ns_control &config, const Grid &grid,
                   Fields &fields, TimeStepper &step, struct ns_nonlinear &nonlinear,
                   int32_t index, double time, double dt, double *correction_dt)
{
    double last = 1e99;
    double scale = std::fmax(std::fabs(config.re_i - config.re_o), 1.0);
    for (int iter = 1; iter <= 11; ++iter) {
        double correction;
        if (ns_nonlinear_evaluate(nonlinear, config, grid, fields, step.dr(), nullptr, nullptr, time) != 0 ||
            step.velocity(config, grid, fields, false, correction) != 0) {
            fputs("Corrector could not compute a finite velocity\n", stderr);
            return -1;
        }
        if (iter == 1) {
            *correction_dt = correction == 0.0 ? 0.0 : dt * std::sqrt(nscouette_tolerance_dterr * scale / correction);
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
            if (correction < limit) *correction_dt = dt / (10.0 * config.run.courant);
            return 0;
        }
        if (correction <= nscouette_tolerance_dterr) {
            if (due(index, config.run.print_time_screen)) {
                printf("  step=%12" PRId32 "  dt=%25.16E", index, dt);
                if (!config.run.variable_dt) printf("  its=%12d", iter);
                putchar('\n');
            }
            return 0;
        }
        last = correction;
    }
    return -1;
}

RunStatus read_configuration(std::FILE &input, Configuration &configuration)
{
    Configuration parsed;
    if (ns_read_control(&input, parsed) != 0 || !valid_control(parsed)) return RunStatus::invalid_input;
    configuration = parsed;
    return RunStatus::ok;
}

static RunResult run_from(Configuration config, double start)
{
    RunResult result;
    auto &grid = result.grid;
    auto &fields = result.fields;
    std::unique_ptr<TimeStepper> step;
    std::unique_ptr<ns_nonlinear> nonlinear;
    std::unique_ptr<ns_diagnostics> diagnostics;
    const char *failure = "read input";
    double time = 0.0, dt = config.run.init_dt;
    int32_t first = 1, last = 0;
    int growth_wait = 0;
    double correction_dt = 0.0, time_in_steps = 0.0;

    printf("Run nsCouette (Build %s) in serial\n", nscouette_git_id);
    failure = "initialize the grid";
    if (nscouette_grid_init(config.run.grid, grid, stdout) != GridStatus::ok) goto done;
    for (size_t i = 0; i < (size_t)grid.n_r; ++i) {
        if (grid.r[i] <= 0.0 || (i > 0 && grid.r[i] <= grid.r[i - 1])) goto done;
    }
    failure = "allocate the solver fields";
    if (ns_fields_init(fields, config.run.grid, grid) != 0) goto done;
    if (config.restart == 0) {
        failure = "initialize the flow";
        if (ns_initial_flow(config, grid, fields) != 0) goto done;
    } else {
        struct ns_restart record;
        failure = "read the checkpoint";
        if (ns_load_checkpoint(config, grid, fields, record) != 0) goto done;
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
    last = first - 1;
    failure = "initialize the FFT workspace";
    nonlinear = ns_nonlinear_create(grid);
    if (!nonlinear) goto done;
    failure = "assemble the radial operators and factors";
    step = TimeStepper::create(grid, fields);
    if (!step || step->prepare(grid, fields, dt) != 0) goto done;
    failure = "open diagnostic output files";
    diagnostics = ns_diagnostics_open(config, grid);
    if (!diagnostics) goto done;

    for (int32_t index = first; index < first + config.run.numsteps; ++index) {
        double start_step = seconds(), cfl, predictor_error;
        struct ns_diagnostics *probes = due(index, config.run.dn_prbs) ? diagnostics.get() : nullptr;
        failure = "write the field snapshot";
        if (due(index, config.run.dn_hdf5) &&
            ns_nonlinear_snapshot(*nonlinear, config, grid, fields, index, time) != 0) goto done;
        failure = "compute the nonlinear terms or write probe output";
        if (ns_nonlinear_evaluate(*nonlinear, config, grid, fields, step->dr(),
                                  config.run.variable_dt ? &cfl : nullptr, probes, time) != 0) goto done;
        failure = "refactor the radial operators after a time-step change";
        if (config.run.variable_dt && update_dt(config, index, cfl, correction_dt, &growth_wait, &dt) &&
            step->prepare(grid, fields, dt) != 0) goto done;
        failure = "advance the predictor and corrector";
        if (step->velocity(config, grid, fields, true, predictor_error) != 0 ||
            correct(config, grid, fields, *step, *nonlinear, index, time, dt, &correction_dt) != 0) goto done;
        time += dt;
        last = index;
        time_in_steps += seconds() - start_step;
        failure = "write time-step output";
        if (due(index, config.run.dn_coeff) &&
            ns_save_checkpoint(config, grid, fields, index, time, dt, false) != 0) goto done;
        if (due(index, config.run.dn_ke) &&
            ns_diagnostics_energy(*diagnostics, config, grid, fields, *step, time) != 0) goto done;
        if (due(index, config.run.dn_nu) &&
            ns_diagnostics_torque(*diagnostics, config, grid, fields, *step, time) != 0) goto done;
        double elapsed = seconds() - start;
        if (elapsed > config.runtime - 2.0 * elapsed / (double)(index - first + 1)) {
            printf("*** wall clock time limit reached. Terminating job after %.0f s ***\n", std::trunc(elapsed));
            break;
        }
    }
    failure = "write final checkpoint and restart metadata";
    if (config.run.dn_coeff > 0 &&
        ns_save_checkpoint(config, grid, fields, last, time, dt, true) != 0) goto done;
    printf("Total number of computed timesteps: %08" PRId32 "\n", last - first + 1);
    printf("Total elapsed WCT since start up: %8.2fs\n", seconds() - start);
    if (last >= first) {
        printf("Average elapsed WCT per time step w/o coeff io: %.4fs\n", time_in_steps / (last - first + 1));
    }
    failure = nullptr;
done:
    if (failure) {
        result.status = RunStatus::solver_error;
        result.failure = failure;
    }
    if (diagnostics && ns_diagnostics_close(*diagnostics) != 0) {
        if (failure) {
            fputs("nsCouette failed to close diagnostic output files\n", stderr);
        } else {
            result.status = RunStatus::diagnostics_close_error;
            result.failure = "close diagnostic output files";
        }
    }
    if (result.status == RunStatus::ok) {
        result.last_step = last;
        result.steps_computed = last - first + 1;
        result.time = time;
        result.dt = dt;
    } else {
        result.grid = {};
        result.fields = {};
    }
    return result;
}

RunResult run(Configuration configuration)
{
    const double start = seconds();
    if (!std::isfinite(start) || !valid_control(configuration)) {
        return {.status = RunStatus::invalid_input, .failure = "read input", .grid = {}, .fields = {}};
    }
    return run_from(configuration, start);
}

RunResult run(std::FILE &input)
{
    const double start = seconds();
    Configuration configuration;
    if (!std::isfinite(start) || read_configuration(input, configuration) != RunStatus::ok) {
        return {.status = RunStatus::invalid_input, .failure = "read input", .grid = {}, .fields = {}};
    }
    return run_from(configuration, start);
}

} // namespace nscouette
