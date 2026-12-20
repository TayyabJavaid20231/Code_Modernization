/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_H
#define NSCOUETTE_H

#include "control.h"
#include "fields.h"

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

// Runs in the current directory and writes the original diagnostics, checkpoints,
// and enabled snapshots. Serialize runs in the same process, including use of
// the stdio streams, current directory, and FFTW planner. Uses the C numeric locale.
// Failures return a status and operation description. Files written before a failure
// may remain. On success the result owns the grid and final spectral arrays.
// Views of those arrays are valid until their storage is replaced or destroyed.
[[nodiscard]] RunResult run(Configuration configuration);
[[nodiscard]] RunResult run(std::FILE &input);

} // namespace nscouette

#endif
