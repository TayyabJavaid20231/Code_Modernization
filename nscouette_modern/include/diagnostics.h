/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_DIAGNOSTICS_H
#define NSCOUETTE_DIAGNOSTICS_H

#include "step.h"
#include "file.h"

namespace nscouette {

struct ProbeLocation {
    size_t radial{}, sample{};
};
using ProbeLocations = std::array<ProbeLocation, NSCOUETTE_PROBE_COUNT>;
using ProbeValues = std::array<double, NSCOUETTE_PROBE_COUNT * VELOCITY_COMPONENTS>;
ProbeLocations ns_probe_locations(const ns_control &, const Grid &);

inline constexpr int DIAGNOSTIC_FILES = 5;
struct ns_diagnostics {
    std::array<File, DIAGNOSTIC_FILES> files;
    std::array<File, NSCOUETTE_PROBE_COUNT> probes;
    std::vector<double> energy;
};

[[nodiscard]] std::unique_ptr<ns_diagnostics> ns_diagnostics_open(const struct ns_control &config,
                                           const Grid &grid);
[[nodiscard]] int ns_diagnostics_close(ns_diagnostics &diagnostics);
[[nodiscard]] int ns_diagnostics_probe(ns_diagnostics &, const ProbeValues &, double time);
void ns_mode_energy(const ns_control &, const Grid &, const Fields &, const TimeStepper &,
                    std::span<double> energy_by_mode);
[[nodiscard]] int ns_diagnostics_energy(ns_diagnostics &, const ns_control &, const Grid &, double time);
[[nodiscard]] int ns_diagnostics_torque(ns_diagnostics &diagnostics, const struct ns_control &config,
                          const Grid &grid, const Fields &fields,
                          const TimeStepper &step, double time);

} // namespace nscouette

#endif
