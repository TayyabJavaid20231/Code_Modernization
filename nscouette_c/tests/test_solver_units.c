/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "initial.h"
#include "nonlinear.h"

#include <math.h>
#include <stdlib.h>

enum { NR = 13, MODES = 24, COUNT = NR * MODES };

void solver_units_reference(double complex initial[][COUNT], double complex nonlinear[][COUNT],
                            double complex prediction[][COUNT], double complex *pressure,
                            double *cfl);

static bool near(double a, double b, double tolerance)
{
    return isfinite(a) && isfinite(b) && fabs(a - b) <= tolerance * fmax(1.0, fabs(b));
}

static bool compare(const char *label, const double complex *a, const double complex *b, double tolerance)
{
    for (size_t i = 0; i < COUNT; ++i) {
        if (!near(creal(a[i]), creal(b[i]), tolerance) || !near(cimag(a[i]), cimag(b[i]), tolerance)) {
            fprintf(stderr, "%s[%zu] C (%g,%g), Fortran (%g,%g)\n",
                    label, i, creal(a[i]), cimag(a[i]), creal(b[i]), cimag(b[i]));
            return false;
        }
    }
    return true;
}

int main(void)
{
    struct ns_control config = {.run = nscouette_defaults, .re_i = 200.0, .re_o = -200.0,
                                .ic_tcbf = true, .ic_pert = true};
    config.run.grid = (struct grid_parameters){NR, 3, 3, 6.0, 2.6179938779914944, 0.868, 0.0};
    config.ic_p[0][0] = 0.04;
    config.ic_p[2][0] = 1.0;
    config.ic_p[0][1] = 0.006;
    config.ic_p[1][1] = 1.0;

    struct ns_fields fields = {0};
    struct nscouette_grid grid = {0};
    struct ns_step *step = NULL;
    struct ns_nonlinear *nonlinear = NULL;
    const double dt = 1.11e-5;
    double complex initial[3][COUNT], adv[3][COUNT], prediction[3][COUNT], pressure[COUNT];
    double cfl, ref_cfl, change;
    bool ok = false;
    solver_units_reference(initial, adv, prediction, pressure, &ref_cfl);
    if (nscouette_grid_init(&config.run.grid, &grid, NULL) != GRID_OK ||
        ns_fields_init(&fields, &config.run.grid, &grid) != 0 ||
        ns_initial_flow(&config, &grid, &fields) != 0) goto done;
    for (size_t i = 0; i < VELOCITY_COMPONENTS; ++i) {
        if (!compare("initial velocity", fields.u.component[i], initial[i], 2e-12)) goto done;
    }
    puts("PASS initial perturbation and base flow");
    step = ns_step_create(&grid, &fields);
    nonlinear = ns_nonlinear_create(&grid);
    if (!step || !nonlinear || ns_step_prepare(step, &grid, &fields, dt) != 0 ||
        ns_nonlinear_evaluate(nonlinear, &config, &grid, &fields, ns_step_dr(step), &cfl, NULL, 0.0) != 0) goto done;
    for (size_t i = 0; i < VELOCITY_COMPONENTS; ++i) {
        if (!compare("nonlinear term", fields.nonlinear.component[i], adv[i], 2e-11)) goto done;
    }
    if (!near(cfl, ref_cfl, 2e-12)) {
        fprintf(stderr, "CFL C %.17g, Fortran %.17g\n", cfl, ref_cfl);
        goto done;
    }
    puts("PASS nonlinear terms and CFL");
    if (ns_step_velocity(step, &config, &grid, &fields, true, &change) != 0 ||
        !compare("predictor pressure", fields.pressure, pressure, 2e-9)) goto done;
    for (size_t i = 0; i < VELOCITY_COMPONENTS; ++i) {
        if (!compare("predictor velocity", fields.u.component[i], prediction[i], 2e-12)) goto done;
    }
    puts("PASS time-step setup, pressure solve and predictor velocity");
    ok = true;
done:
    ns_nonlinear_destroy(nonlinear);
    ns_step_destroy(step);
    ns_fields_free(&fields);
    nscouette_grid_destroy(&grid);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
