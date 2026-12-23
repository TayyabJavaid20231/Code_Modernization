/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_H
#define NSCOUETTE_H

#include "control.h"
#include "fields.h"
#include <mpi.h>

namespace nscouette {

using Configuration = ns_control;

enum class RunStatus { ok, invalid_input, solver_error, diagnostics_close_error };

struct RunResult {
    RunStatus status{RunStatus::ok};
    // Points to static storage when the run reports a failure.
    const char *failure{};
    std::int32_t last_step{};
    std::int32_t steps_computed{};
    double time{}, dt{};
    Grid grid;
    Fields fields;
};

// Reads the original namelists without taking ownership of the stream.
// On failure the supplied configuration is unchanged.
[[nodiscard]] RunStatus read_configuration(std::FILE &input, Configuration &configuration);

// Collective over an intracommunicator. Initialize Kokkos and MPI with at least
// MPI_THREAD_FUNNELED and call from the MPI initialization thread. Rank zero
// supplies the configuration or reads the stream, and owns all files. Use the
// C numeric locale and serialize calls within a process (FFTW planning and I/O).
// Success returns the grid on every rank, full Fields on rank zero, and locally
// owned Fields on other ranks. mode_begin gives the starting global mode index.
// The result owns its storage. On failure files written by earlier phases may remain.
[[nodiscard]] RunResult run(Configuration configuration, MPI_Comm communicator = MPI_COMM_WORLD);
[[nodiscard]] RunResult run(std::FILE &input, MPI_Comm communicator = MPI_COMM_WORLD);

} // namespace nscouette

#endif
