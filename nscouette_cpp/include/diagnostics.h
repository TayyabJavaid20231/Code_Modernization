/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_DIAGNOSTICS_H
#define NSCOUETTE_DIAGNOSTICS_H

#include "step.h"
#include "file.h"

namespace nscouette {

struct probe {
    File file;
    size_t radial{}, sample{};
};

inline constexpr int DIAGNOSTIC_FILES = 5;
struct ns_diagnostics {
    std::array<File, DIAGNOSTIC_FILES> files;
    std::array<probe, NSCOUETTE_PROBE_COUNT> probes;
    std::vector<double> energy;
};

[[nodiscard]] std::unique_ptr<ns_diagnostics> ns_diagnostics_open(const struct ns_control &config,
                                           const Grid &grid);
[[nodiscard]] int ns_diagnostics_close(ns_diagnostics &diagnostics);
[[nodiscard]] int ns_diagnostics_probe(ns_diagnostics &diagnostics, size_t radial, double time,
                         std::span<const double> ur, std::span<const double> uth, std::span<const double> uz);
[[nodiscard]] int ns_diagnostics_energy(ns_diagnostics &diagnostics, const struct ns_control &config,
                          const Grid &grid, const Fields &fields,
                          const TimeStepper &step, double time);
[[nodiscard]] int ns_diagnostics_torque(ns_diagnostics &diagnostics, const struct ns_control &config,
                          const Grid &grid, const Fields &fields,
                          const TimeStepper &step, double time);

} // namespace nscouette

#endif
