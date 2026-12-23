/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "fd_init.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void fd_matrix_reference(int32_t m, int32_t n, const double *x,
                         double *mw_dx, double *mw_dxx,
                         double *dr1, double *dr2, double *intrdr);

enum { MAX_POINTS = 33, MAX_BAND_LD = 12, MAX_WALL_LD = 7 };
static const double sentinel = -12345.0;

static void fill(double *a, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        a[i] = sentinel;
    }
}

static int compare(const char *name, const double *actual, size_t ld,
                   const double *expected, size_t rows, size_t cols)
{
    for (size_t j = 0; j < cols; ++j) {
        for (size_t i = 0; i < rows; ++i) {
            double a = actual[i + j * ld];
            double e = expected[i + j * rows];
            double tolerance = 64 * DBL_EPSILON * fmax(1.0, fabs(e));
            if (!isfinite(a) || !isfinite(e) || fabs(a - e) > tolerance) {
                fprintf(stderr, "%s[%zu,%zu] C %.17g, Fortran %.17g\n", name, i, j, a, e);
                return 0;
            }
        }
        for (size_t i = rows; i < ld; ++i) {
            if (actual[i + j * ld] != sentinel) {
                fprintf(stderr, "%s padding at [%zu,%zu] was modified\n", name, i, j);
                return 0;
            }
        }
    }
    return 1;
}

static int compare_grid(const char *name, int32_t m, int32_t n,
                        const double *grid, size_t band_ld, size_t wall_ld)
{
    const size_t points = (size_t)n + 1;
    const size_t band_rows = (size_t)m + 1;
    const size_t wall_rows = (size_t)m / 2 + 1;
    double x[MAX_POINTS];
    double dx[MAX_BAND_LD * MAX_POINTS], dxx[MAX_BAND_LD * MAX_POINTS];
    double dr1[MAX_WALL_LD * MAX_WALL_LD], dr2[MAX_WALL_LD * MAX_WALL_LD];
    double integration[MAX_POINTS];
    double ref_dx[MAX_BAND_LD * MAX_POINTS], ref_dxx[MAX_BAND_LD * MAX_POINTS];
    double ref_dr1[MAX_WALL_LD * MAX_WALL_LD], ref_dr2[MAX_WALL_LD * MAX_WALL_LD];
    double ref_integration[MAX_POINTS];

    memcpy(x, grid, points * sizeof(*x));
    fill(dx, band_ld * points);
    fill(dxx, band_ld * points);
    fill(dr1, wall_ld * wall_rows);
    fill(dr2, wall_ld * wall_rows);
    fill(integration, points);
    fd_matrix_reference(m, n, grid, ref_dx, ref_dxx, ref_dr1, ref_dr2,
                        ref_integration);

    enum fd_status status = fd_matrix(m, n, x, dx, dxx, band_ld,
                                      dr1, dr2, wall_ld, integration);
    if (status != FD_OK || memcmp(x, grid, points * sizeof(*x)) != 0) {
        fprintf(stderr, "%s failed (status %d or modified grid)\n", name, status);
        return 0;
    }
    if (!compare("first derivative", dx, band_ld, ref_dx, band_rows, points) ||
        !compare("second derivative", dxx, band_ld, ref_dxx, band_rows, points) ||
        !compare("inner wall", dr1, wall_ld, ref_dr1, wall_rows, wall_rows) ||
        !compare("outer wall", dr2, wall_ld, ref_dr2, wall_rows, wall_rows) ||
        !compare("integration", integration, points, ref_integration, points, 1)) {
        fprintf(stderr, "Grid case failed: %s\n", name);
        return 0;
    }

    printf("PASS %s\n", name);
    return 1;
}

static int check_invalid_inputs(void)
{
    const double grid[] = {1, 1.25, 1.5, 1.75, 2};
    const double duplicate[] = {1, 1.25, 1.5, 1.75, 1.25};
    const double nonfinite[] = {1, 1.25, NAN, 1.75, 2};
    const struct {
        const char *name;
        int32_t m;
        int32_t n;
        const double *x;
        size_t band_ld;
        size_t wall_ld;
        enum fd_status expected;
    } cases[] = {
        {"three-point stencil", 2, 4, grid, 5, 3, FD_INVALID_ARGUMENT},
        {"even stencil length", 3, 4, grid, 5, 3, FD_INVALID_ARGUMENT},
        {"short grid", 4, 3, grid, 5, 3, FD_INVALID_ARGUMENT},
        {"negative grid bound", 4, -1, grid, 5, 3, FD_INVALID_ARGUMENT},
        {"missing grid", 4, 4, NULL, 5, 3, FD_INVALID_ARGUMENT},
        {"short band stride", 4, 4, grid, 4, 3, FD_INVALID_ARGUMENT},
        {"short wall stride", 4, 4, grid, 5, 2, FD_INVALID_ARGUMENT},
        {"overflowing band size", 4, 4, grid, SIZE_MAX, 3, FD_SIZE_OVERFLOW},
        {"overflowing wall size", 4, 4, grid, 5, SIZE_MAX, FD_SIZE_OVERFLOW},
        {"duplicate coordinates", 4, 4, duplicate, 5, 3, FD_INVALID_ARGUMENT},
        {"nonfinite coordinate", 4, 4, nonfinite, 5, 3, FD_INVALID_ARGUMENT},
    };
    double dx[25], dxx[25], dr1[9], dr2[9], integration[5];
    double *outputs[] = {dx, dxx, dr1, dr2, integration};
    const size_t sizes[] = {25, 25, 9, 9, 5};

    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        for (size_t j = 0; j < sizeof(sizes) / sizeof(sizes[0]); ++j) {
            fill(outputs[j], sizes[j]);
        }
        enum fd_status status = fd_matrix(cases[i].m, cases[i].n, cases[i].x,
            dx, dxx, cases[i].band_ld, dr1, dr2, cases[i].wall_ld, integration);
        if (status != cases[i].expected) {
            fprintf(stderr, "%s returned status %d, expected %d\n",
                    cases[i].name, status, cases[i].expected);
            return 0;
        }
        for (size_t j = 0; j < sizeof(sizes) / sizeof(sizes[0]); ++j) {
            for (size_t k = 0; k < sizes[j]; ++k) {
                if (outputs[j][k] != sentinel) {
                    fprintf(stderr, "%s modified an output on failure\n", cases[i].name);
                    return 0;
                }
            }
        }
    }
    puts("PASS C argument errors preserve outputs");
    return 1;
}

int main(void)
{
    const double minimum[] = {1, 1.25, 1.5, 1.75, 2};
    const double nonuniform[] = {1, 1.05, 1.12, 1.23, 1.4, 1.61, 1.78, 1.92, 2};
    const double decreasing[] = {2, 1.9, 1.75, 1.7, 1.5, 1.35, 1.12, 1.03, 1};
    double chebyshev[MAX_POINTS];

    for (size_t i = 0; i < MAX_POINTS; ++i) {
        chebyshev[i] = 1.5 - cos(acos(-1.0) * (double)i / (MAX_POINTS - 1)) / 2;
    }

    if (!compare_grid("minimum grid and stencil", 4, 4, minimum, 5, 3) ||
        !compare_grid("nonuniform, minimum grid for default stencil", 8, 8,
                      nonuniform, 9, 5) ||
        !compare_grid("decreasing grid with padded matrices", 4, 8, decreasing, 7, 5) ||
        !compare_grid("Chebyshev grid with padded matrices and default stencil",
                      8, MAX_POINTS - 1, chebyshev, MAX_BAND_LD, MAX_WALL_LD) ||
        !check_invalid_inputs()) {
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
