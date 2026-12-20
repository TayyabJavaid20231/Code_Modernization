/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "initial.h"
#include "nonlinear.h"

#include <cmath>
#include <cstdlib>

enum { NR = 13, MODES = 24, COUNT = NR * MODES };

using namespace nscouette;

extern "C" void solver_units_reference(Complex initial[][COUNT], Complex nonlinear[][COUNT],
                            Complex prediction[][COUNT], Complex *pressure,
                            double *cfl);

static bool near(double a, double b, double tolerance)
{
    return std::isfinite(a) && std::isfinite(b) && std::fabs(a - b) <= tolerance * std::fmax(1.0, std::fabs(b));
}

static bool compare(const char *label, std::span<const Complex> a, std::span<const Complex> b, double tolerance)
{
    for (size_t i = 0; i < COUNT; ++i) {
        if (!near(std::real(a[i]), std::real(b[i]), tolerance) || !near(std::imag(a[i]), std::imag(b[i]), tolerance)) {
            fprintf(stderr, "%s[%zu] C++ (%g,%g), reference (%g,%g)\n",
                    label, i, std::real(a[i]), std::imag(a[i]), std::real(b[i]), std::imag(b[i]));
            return false;
        }
    }
    return true;
}

int main(void)
{
    ns_control config{};
    config.run = nscouette_defaults;
    config.re_i = 200.0;
    config.re_o = -200.0;
    config.ic_tcbf = config.ic_pert = true;
    config.run.grid = grid_parameters{NR, 3, 3, 6.0, 2.6179938779914944, 0.868, 0.0};
    config.ic_p[0][0] = 0.04;
    config.ic_p[2][0] = 1.0;
    config.ic_p[0][1] = 0.006;
    config.ic_p[1][1] = 1.0;

    Fields fields{};
    Grid grid{};
    std::unique_ptr<TimeStepper> step;
    std::unique_ptr<ns_nonlinear> nonlinear;
    const double dt = 1.11e-5;
    Complex initial[3][COUNT], adv[3][COUNT], prediction[3][COUNT], pressure[COUNT];
    double cfl, ref_cfl, change;
    bool ok = false;
    solver_units_reference(initial, adv, prediction, pressure, &ref_cfl);
    if (nscouette_grid_init(config.run.grid, grid, nullptr) != GridStatus::ok ||
        ns_fields_init(fields, config.run.grid, grid) != 0 ||
        ns_initial_flow(config, grid, fields) != 0) goto done;
    for (size_t i = 0; i < VELOCITY_COMPONENTS; ++i) {
        if (!compare("initial velocity", fields.u.component[i], initial[i], 2e-12)) goto done;
    }
    puts("PASS initial perturbation and base flow");
    step = TimeStepper::create(grid, fields);
    nonlinear = ns_nonlinear_create(grid);
    if (!step || !nonlinear || step->prepare(grid, fields, dt) != 0 ||
        step->prepare(grid, fields, 0.0) == 0 ||
        ns_nonlinear_evaluate(*nonlinear, config, grid, fields, step->dr(), &cfl, nullptr, 0.0) != 0) goto done;
    for (size_t i = 0; i < VELOCITY_COMPONENTS; ++i) {
        if (!compare("nonlinear term", fields.nonlinear.component[i], adv[i], 2e-11)) goto done;
    }
    if (!near(cfl, ref_cfl, 2e-12)) {
        fprintf(stderr, "CFL C++ %.17g, reference %.17g\n", cfl, ref_cfl);
        goto done;
    }
    puts("PASS nonlinear terms and CFL");
    if (step->velocity(config, grid, fields, true, change) != 0 ||
        !compare("predictor pressure", fields.pressure, pressure, 2e-9)) goto done;
    for (size_t i = 0; i < VELOCITY_COMPONENTS; ++i) {
        if (!compare("predictor velocity", fields.u.component[i], prediction[i], 2e-12)) goto done;
    }
    puts("PASS time-step setup, pressure solve and predictor velocity");
    ok = true;
done:
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
