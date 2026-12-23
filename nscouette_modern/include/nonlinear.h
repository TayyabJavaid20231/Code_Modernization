/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_NONLINEAR_H
#define NSCOUETTE_NONLINEAR_H

#include "diagnostics.h"
#include "distribution.h"
#include "fft.h"

namespace nscouette {

class Nonlinear {
public:
    [[nodiscard]] static std::unique_ptr<Nonlinear> create(const Grid &, size_t planes);
    [[nodiscard]] int evaluate(const ns_control &, const Grid &, Distribution &,
                               double *cfl, const ProbeLocations *, ProbeValues &);
private:
    struct Workspace {
        Fft fft;
        HostView<double> samples;
    };
    std::vector<std::unique_ptr<Workspace>> workers_;
    static int evaluate_plane(Workspace &, const ns_control &, const Grid &,
                              std::span<const Complex> velocity, std::span<Complex> advection,
                              size_t radial, double *cfl, const ProbeLocations *, ProbeValues &);
};

} // namespace nscouette
#endif
