/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from nsCouette.f90 and the standard time-step controls.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "nscouette.h"
#include "checkpoint.h"
#include "initial.h"
#include "nonlinear.h"
#include "snapshot.h"

#include <cinttypes>
#include <cmath>
#include <cstdlib>
#include <new>
#include <algorithm>
#include <utility>

namespace nscouette {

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

struct Timings {
    double factors{}, nonlinear{}, advance{}, reductions{}, output{};
};

static int evaluate(Nonlinear &nonlinear, Distribution &distribution, const ns_control &config,
                    const Grid &grid, Fields &fields, const TimeStepper &step, double *cfl,
                    const ProbeLocations *locations, ns_diagnostics *diagnostics, double time,
                    Timings &timings)
{
    const auto &mpi = distribution.mpi;
    distribution.to_planes(fields, step.dr());
    ProbeValues partial{};
    double local_cfl;
    double start = MPI_Wtime();
    const int status = nonlinear.evaluate(config, grid, distribution, cfl ? &local_cfl : nullptr,
                                          locations, partial);
    timings.nonlinear += MPI_Wtime() - start;
    start = MPI_Wtime();
    if (mpi.any(status != 0)) return -1;
    if (cfl) {
        mpi.check(MPI_Allreduce(&local_cfl, cfl, 1, MPI_DOUBLE, MPI_MIN, mpi.handle), "reduce the CFL limit");
    }
    if (locations) {
        ProbeValues values{};
        mpi.check(MPI_Reduce(partial.data(), values.data(), values.size(), MPI_DOUBLE, MPI_SUM,
                             ROOT, mpi.handle), "collect probe samples");
        if (mpi.any(mpi.rank == ROOT && ns_diagnostics_probe(*diagnostics, values, time) != 0))
            return -1;
    }
    timings.reductions += MPI_Wtime() - start;
    distribution.to_modes(fields);
    return 0;
}

static int advance(const Communicator &mpi, const ns_control &config, const Grid &grid,
                   Fields &fields, TimeStepper &step, bool predictor, double &correction,
                   Timings &timings)
{
    std::array<double, 2> maxima{};
    double start = MPI_Wtime();
    int status = step.velocity(config, grid, fields, predictor, maxima);
    timings.advance += MPI_Wtime() - start;
    const std::array local{(double)(status != 0), maxima[0], maxima[1]};
    std::array<double, local.size()> global{};
    start = MPI_Wtime();
    mpi.check(MPI_Allreduce(local.data(), global.data(), local.size(), MPI_DOUBLE, MPI_MAX, mpi.handle),
              "reduce correction norms and solve status");
    timings.reductions += MPI_Wtime() - start;
    if (global[0] != 0) return -1;
    correction = global[1] == 0.0 ? 0.0 : std::sqrt(global[2] / global[1]);
    return std::isfinite(correction) ? 0 : -1;
}

static int correct(const struct ns_control &config, const Grid &grid,
                   Fields &fields, TimeStepper &step, Nonlinear &nonlinear, Distribution &distribution,
                   int32_t index, double time, double dt, double *correction_dt, Timings &timings)
{
    const bool root = distribution.mpi.rank == ROOT;
    double last = 1e99;
    double scale = std::fmax(std::fabs(config.re_i - config.re_o), 1.0);
    for (int iter = 1; iter <= 11; ++iter) {
        double correction;
        if (evaluate(nonlinear, distribution, config, grid, fields, step, nullptr, nullptr,
                     nullptr, time, timings) != 0 ||
            advance(distribution.mpi, config, grid, fields, step, false, correction, timings) != 0) {
            if (root) fputs("Corrector could not compute a finite velocity\n", stderr);
            return -1;
        }
        if (iter == 1) {
            *correction_dt = correction == 0.0 ? 0.0 : dt * std::sqrt(nscouette_tolerance_dterr * scale / correction);
        }
        if (dt < 1e-9 && index > 30) {
            if (root) fputs("check_convergence: Decreasing time step (dt --> 0)!\n", stderr);
            return -1;
        }
        if (iter > 10) {
            if (root) fputs("check_convergence: Too many corrector iterations!\n", stderr);
            return -1;
        }
        if (correction > last) {
            if (root) puts(" check_convergence: Increasing error norm!");
            double limit = 2.0 * nscouette_tolerance_dterr * scale;
            if (correction > limit) return -1;
            if (correction < limit) *correction_dt = dt / (10.0 * config.run.courant);
            return 0;
        }
        if (correction <= nscouette_tolerance_dterr) {
            if (root && due(index, config.run.print_time_screen)) {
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

static bool init_grid(const Communicator &mpi, const Configuration &config, Grid &grid)
{
    const bool root = mpi.rank == ROOT;
    if (mpi.any(root && nscouette_grid_init(config.run.grid, grid, stdout) != GridStatus::ok))
        return false;
    std::array dims{grid.m_z, grid.m_f, grid.n_r, grid.n_th, grid.n_z, grid.n_f};
    std::array geometry{grid.len_r, grid.len_th, grid.len_z, grid.r_i, grid.r_o};
    mpi.broadcast(dims);
    mpi.broadcast(geometry);
    bool failed = false;
    if (!root) {
        const auto [m_z, m_f, n_r, n_th, n_z, n_f] = dims;
        const auto [len_r, len_th, len_z, r_i, r_o] = geometry;
        grid = {.m_z=m_z, .m_f=m_f, .n_r=n_r, .n_th=n_th, .n_z=n_z, .n_f=n_f,
                .len_r=len_r, .len_th=len_th, .len_z=len_z, .r_i=r_i, .r_o=r_o, .r={}, .th={}, .z={}};
        try {
            grid.r.resize(grid.n_r);
            grid.th.resize(grid.n_th);
            grid.z.resize(grid.n_z);
        } catch (const std::exception &) {
            failed = true;
        }
    }
    if (mpi.any(failed)) return false;
    for (auto *coordinates : {&grid.r, &grid.th, &grid.z}) {
        mpi.check(MPI_Bcast(coordinates->data(), coordinates->size(), MPI_DOUBLE, ROOT, mpi.handle),
                  "broadcast grid coordinates");
    }
    for (size_t i = 0; i < grid.r.size(); ++i) {
        if (grid.r[i] <= 0.0 || (i > 0 && grid.r[i] <= grid.r[i - 1])) return false;
    }
    return true;
}

static bool allocate_global(const Communicator &mpi, const Configuration &config,
                            const Grid &grid, Fields &global)
{
    return !mpi.any(mpi.rank == ROOT && global.count == 0 &&
                    ns_fields_init(global, config.run.grid, grid) != 0);
}

static RunResult run_from(Configuration config, const Communicator &mpi) try
{
    const double start = MPI_Wtime();
    const bool root = mpi.rank == ROOT;
    RunResult result;
    Grid &grid = result.grid;
    Fields local, global;
    std::unique_ptr<Distribution> distribution;
    std::unique_ptr<TimeStepper> step;
    std::unique_ptr<Nonlinear> nonlinear;
    std::unique_ptr<ns_diagnostics> diagnostics;
    Fft snapshot_fft;
    ProbeLocations locations;
    HostView<double> energies;
    ns_restart record{};
    const char *failure = "initialize the grid";
    double time = 0.0, dt = config.run.init_dt, correction_dt = 0.0;
    int32_t first = 1, last = 0;
    int growth_wait = 0;
    Timings timings;

    if (root) printf("Run nsCouette (Build %s) with %d MPI rank(s) and %d Kokkos host thread(s) on root\n",
                     nscouette_git_id, mpi.size, HostExecution().concurrency());
    if (!init_grid(mpi, config, grid)) goto done;

    failure = "create the MPI decomposition or allocate its workspace";
    distribution = Distribution::create(mpi, grid);
    if (mpi.any(!distribution)) goto done;
    failure = "allocate the solver fields";
    if (mpi.any(ns_local_fields_init(local, config.run.grid, grid, distribution->mode.begin,
                                    distribution->mode.count) != 0) ||
        !allocate_global(mpi, config, grid, global)) goto done;

    if (config.restart == 0) {
        failure = "initialize the flow";
        if (mpi.any(root && ns_initial_flow(config, grid, global) != 0)) goto done;
    } else {
        failure = "read the checkpoint";
        if (mpi.any(root && ns_load_checkpoint(config, grid, global, record) != 0)) goto done;
        mpi.broadcast(record);
        mpi.broadcast(config.fbase_ic);
        if (config.restart == 1) {
            time = record.time;
            first = record.i_time + 1;
        }
        if (config.run.variable_dt) {
            dt = record.dt;
            if (root) printf("Variable timestep size with initial dt = %23.15E read from restart file\n", dt);
        } else if (root) {
            printf("Constant user-specified timestep size set to dt = init_dt = %23.15E\n", dt);
        }
    }
    distribution->scatter(global, local);
    global = {};
    failure = "validate the time-step range";
    if ((int64_t)first + config.run.numsteps > INT32_MAX) goto done;
    last = first - 1;

    failure = "initialize the FFT workspace";
    nonlinear = Nonlinear::create(grid, distribution->plane.count);
    if (mpi.any(!nonlinear)) goto done;
    failure = "assemble the radial operators and factors";
    {
        const double phase = MPI_Wtime();
        step = TimeStepper::create(grid, local);
        if (mpi.any(!step || step->prepare(grid, local, dt) != 0)) goto done;
        timings.factors += MPI_Wtime() - phase;
    }

    failure = "open diagnostic output files or allocate diagnostic workspace";
    if (root) diagnostics = ns_diagnostics_open(config, grid);
    if (mpi.any(root && !diagnostics)) goto done;
    locations = ns_probe_locations(config, grid);
    if (config.run.dn_ke > 0) {
        bool allocation_failed = false;
        try {
            energies = HostView<double>("local mode energies", local.modes);
        } catch (const std::exception &) {
            allocation_failed = true;
        }
        if (mpi.any(allocation_failed)) goto done;
    }

    for (int32_t index = first; index < first + config.run.numsteps; ++index) {
        double cfl, predictor_error;
#ifdef HDF5IO
        if (due(index, config.run.dn_hdf5)) {
            const double phase = MPI_Wtime();
            failure = "write the field snapshot";
            if (!allocate_global(mpi, config, grid, global)) goto done;
            if (mpi.any(root && !snapshot_fft.shape() &&
                        snapshot_fft.init(grid.n_th, grid.n_z, true) != FftStatus::ok)) goto done;
            distribution->gather(local, global, true);
            if (mpi.any(root && ns_snapshot_write(snapshot_fft, config, grid, global, index, time) != 0))
                goto done;
            global = {};
            timings.output += MPI_Wtime() - phase;
        }
#endif
        failure = "compute the nonlinear terms or write probe output";
        if (evaluate(*nonlinear, *distribution, config, grid, local, *step,
                     config.run.variable_dt ? &cfl : nullptr,
                     due(index, config.run.dn_prbs) ? &locations : nullptr, diagnostics.get(),
                     time, timings) != 0) goto done;
        failure = "refactor the radial operators after a time-step change";
        if (config.run.variable_dt && update_dt(config, index, cfl, correction_dt, &growth_wait, &dt)) {
            const double phase = MPI_Wtime();
            if (mpi.any(step->prepare(grid, local, dt) != 0)) goto done;
            timings.factors += MPI_Wtime() - phase;
        }
        failure = "advance the predictor and corrector";
        if (advance(mpi, config, grid, local, *step, true, predictor_error, timings) != 0 ||
            correct(config, grid, local, *step, *nonlinear, *distribution, index, time, dt,
                    &correction_dt, timings) != 0) goto done;
        time += dt;
        last = index;

        const double output_start = MPI_Wtime();
        failure = "write time-step output";
        if (due(index, config.run.dn_coeff)) {
            if (!allocate_global(mpi, config, grid, global)) goto done;
            distribution->gather(local, global, true);
            if (mpi.any(root && ns_save_checkpoint(config, grid, global, index, time, dt, false) != 0))
                goto done;
            global = {};
        }
        if (due(index, config.run.dn_ke)) {
            ns_mode_energy(config, grid, local, *step, {energies.data(), energies.extent(0)});
            distribution->gather_energy(energies.data(), root ? diagnostics->energy.data() : nullptr);
            if (mpi.any(root && ns_diagnostics_energy(*diagnostics, config, grid, time) != 0))
                goto done;
        }
        if (due(index, config.run.dn_nu) &&
            mpi.any(root && ns_diagnostics_torque(*diagnostics, config, grid, local, *step, time) != 0))
            goto done;
        timings.output += MPI_Wtime() - output_start;

        bool stop = false;
        if (root) {
            double elapsed = MPI_Wtime() - start;
            stop = elapsed > config.runtime - 2.0 * elapsed / (double)(index - first + 1);
            if (stop) printf("*** wall clock time limit reached. Terminating job after %.0f s ***\n",
                             std::trunc(elapsed));
        }
        mpi.broadcast(stop);
        if (stop) break;
    }

    failure = "gather final fields or write final checkpoint and restart metadata";
    {
        const double phase = MPI_Wtime();
        if (!allocate_global(mpi, config, grid, global)) goto done;
        distribution->gather(local, global, true, true);
        if (config.run.dn_coeff > 0 &&
            mpi.any(root && ns_save_checkpoint(config, grid, global, last, time, dt, true) != 0))
            goto done;
        timings.output += MPI_Wtime() - phase;
    }

    {
        const std::array phases{timings.factors, timings.nonlinear, timings.advance,
            distribution->packing_seconds, distribution->exchange_seconds, timings.reductions,
            timings.output, MPI_Wtime() - start};
        std::array<double, phases.size()> maxima{};
        double remote_bytes = 0.0;
        mpi.check(MPI_Reduce(phases.data(), maxima.data(), phases.size(), MPI_DOUBLE, MPI_MAX,
                             ROOT, mpi.handle), "report slowest-rank phase times");
        mpi.check(MPI_Reduce(&distribution->remote_bytes, &remote_bytes, 1, MPI_DOUBLE, MPI_SUM,
                             ROOT, mpi.handle), "report transpose payload");
        if (root) {
            printf("Total number of computed timesteps: %08" PRId32 "\n", last - first + 1);
            printf("Max rank time (s): factors=%.6f nonlinear=%.6f advance=%.6f pack=%.6f "
                   "transpose=%.6f reductions=%.6f output=%.6f elapsed=%.6f\n",
                   maxima[0], maxima[1], maxima[2], maxima[3], maxima[4], maxima[5], maxima[6], maxima[7]);
            printf("Transpose payload to other ranks: %.0f bytes\n", remote_bytes);
        }
    }
    failure = nullptr;
done:
    const bool close_failed = diagnostics && ns_diagnostics_close(*diagnostics) != 0;
    if (mpi.any(close_failed)) {
        if (root && failure) fputs("nsCouette failed to close diagnostic output files\n", stderr);
        if (!failure) {
            result.status = RunStatus::diagnostics_close_error;
            failure = "close diagnostic output files";
        }
    }
    if (failure) {
        if (result.status == RunStatus::ok) result.status = RunStatus::solver_error;
        result.failure = failure;
        result.grid = {};
    } else {
        result.last_step = last;
        result.steps_computed = last - first + 1;
        result.time = time;
        result.dt = dt;
        result.fields = root ? std::move(global) : std::move(local);
    }
    return result;
} catch (const std::exception &error) {
    // Unexpected exceptions can strand peers inside a collective.
    std::fprintf(stderr, "nsCouette rank %d: unexpected solver failure: %s\n", mpi.rank, error.what());
    MPI_Abort(mpi.handle, EXIT_FAILURE);
    std::abort();
}

static RunResult run_collective(Configuration configuration, FILE *input, MPI_Comm communicator)
{
    int initialized = 0, finalized = 0;
    MPI_Initialized(&initialized);
    MPI_Finalized(&finalized);
    if (!initialized || finalized || !Kokkos::is_initialized() || communicator == MPI_COMM_NULL) {
        return {.status = RunStatus::invalid_input, .failure = "initialize MPI and Kokkos",
                .grid = {}, .fields = {}};
    }
    Communicator mpi(communicator);
    int intercommunicator = 0, threading = MPI_THREAD_SINGLE;
    mpi.check(MPI_Comm_test_inter(mpi.handle, &intercommunicator), "check communicator type");
    mpi.check(MPI_Query_thread(&threading), "check MPI threading support");
    if (intercommunicator || mpi.any(threading < MPI_THREAD_FUNNELED)) {
        return {.status = RunStatus::invalid_input, .failure = "use an intracommunicator with MPI_THREAD_FUNNELED",
                .grid = {}, .fields = {}};
    }
    if (mpi.any(mpi.rank == ROOT && (input ? read_configuration(*input, configuration) != RunStatus::ok
                                        : !valid_control(configuration)))) {
        return {.status = RunStatus::invalid_input, .failure = "read input", .grid = {}, .fields = {}};
    }
    mpi.broadcast(configuration);
    return run_from(configuration, mpi);
}

RunResult run(Configuration configuration, MPI_Comm communicator)
{
    return run_collective(configuration, nullptr, communicator);
}

RunResult run(std::FILE &input, MPI_Comm communicator)
{
    return run_collective({}, &input, communicator);
}

} // namespace nscouette
