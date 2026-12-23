/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_STEP_H
#define NSCOUETTE_STEP_H

#include "control.h"
#include "fields.h"
#include "parallel.h"

#include <memory>

namespace nscouette {

class TimeStepper {
public:
    [[nodiscard]] static std::unique_ptr<TimeStepper> create(const Grid &, const Fields &);
    TimeStepper(const TimeStepper &) = delete;
    TimeStepper &operator=(const TimeStepper &) = delete;

    // Rejected dt and allocation failure preserve the current factors. A failed
    // factorization requires a successful prepare before advancing again.
    [[nodiscard]] int prepare(const Grid &, const Fields &, double dt);
    [[nodiscard]] int velocity(const ns_control &, const Grid &, Fields &,
                               bool predictor, std::array<double, 2> &maxima);

    // The operator and integration row are stable for the lifetime of the stepper.
    [[nodiscard]] std::span<const double> dr() const noexcept { return d1_; }
    [[nodiscard]] std::span<const double> integration_row() const noexcept { return integration_row_; }

private:
    TimeStepper() = default;
    static constexpr int BAND = NSCOUETTE_STENCIL_POINTS, WIDTH = BAND / 2, WALL = WIDTH + 1;
    static constexpr int LU_BAND = 3 * WIDTH + 1;
    enum System { U_PLUS, U_MINUS, U_AXIAL, P_SOLVE, SOLVE_COUNT };
    static constexpr int BOUNDARY_CONDITIONS = 8, INFLUENCE_FUNCTIONS = 12;

    int setup_radial(std::span<const double> r);
    struct Scratch {
        HostView<Complex> complex;
        HostView<double> real;
        HostView<double> laplacian, band;
    };
    int solve(size_t mode, System system, std::span<const Complex> rhs, std::span<Complex> out,
              Scratch &);
    int influence(size_t mode, std::span<const double> r, double kth, double kz, Scratch &);
    int prepare_mode(const Grid &, const Fields &, double dt, size_t mode, Scratch &);
    int velocity_mode(const ns_control &, const Grid &, Fields &, bool predictor, size_t mode,
                      Scratch &, double &max_u, double &max_delta);
    void eval_bc(std::span<const double> r, double kth, double kz,
                 std::span<const Complex> plus, std::span<const Complex> minus,
                 std::span<const Complex> axial, std::array<Complex, BOUNDARY_CONDITIONS> &b) const;
    void correct_boundary(size_t mode, std::span<const double> r, double kth, double kz,
                          std::span<Complex> plus, std::span<Complex> minus, std::span<Complex> axial);

    size_t nr_{}, count_{};
    std::vector<double> d1_, d2_, integration_row_;
    std::array<std::array<double, WALL * WALL>, 2> wall_{};
    std::array<std::vector<double>, SOLVE_COUNT> lu_;
    std::array<std::vector<double>, P_SOLVE> rhs_;
    std::vector<double> influence_, functions_;
    std::array<std::vector<int>, SOLVE_COUNT> pivots_;
    std::vector<Scratch> workers_;
    Velocity old_, old_nonlinear_;
    bool pressure_ready_{}, factors_ready_{};
};

void ns_band_apply(size_t n, std::span<const double> band,
                   std::span<const Complex> x, std::span<Complex> out);

} // namespace nscouette

#endif
