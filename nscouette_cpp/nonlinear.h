/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_NONLINEAR_H
#define NSCOUETTE_NONLINEAR_H

#include "diagnostics.h"
#include "fft.h"

namespace nscouette {

struct ns_nonlinear {
    Fft fft;
    std::vector<double> plane;
    std::vector<Complex> spectra;
};
[[nodiscard]] std::unique_ptr<ns_nonlinear> ns_nonlinear_create(const Grid &grid);
[[nodiscard]] int ns_nonlinear_evaluate(struct ns_nonlinear &work, const struct ns_control &config,
                          const Grid &grid, Fields &fields,
                          std::span<const double> radial_derivative, double *cfl,
                          struct ns_diagnostics *probes, double time);
[[nodiscard]] int ns_nonlinear_snapshot(struct ns_nonlinear &work, const struct ns_control &config,
                          const Grid &grid, const Fields &fields,
                          int32_t step, double time);

} // namespace nscouette

#endif
