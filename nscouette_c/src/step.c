/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_timeStep.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "step.h"
#include "fd_init.h"

#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* LP64 LAPACK interface. The trailing argument gives the length of TRANS. */
extern void dgbtrf_(const int *, const int *, const int *, const int *,
                    double *, const int *, int *, int *);
extern void dgbtrs_(const char *, const int *, const int *, const int *, const int *,
                    const double *, const int *, const int *, double *, const int *, int *, size_t);
extern void dgetrf_(const int *, const int *, double *, const int *, int *, int *);
extern void dgetri_(const int *, double *, const int *, const int *, double *, const int *, int *);

enum {
    BAND = NSCOUETTE_STENCIL_POINTS, WIDTH = BAND / 2, WALL = WIDTH + 1,
    LU_BAND = 3 * WIDTH + 1
};
enum { U_PLUS, U_MINUS, U_AXIAL, P_SOLVE, SOLVE_COUNT };
enum { BOUNDARY_CONDITIONS = 8, INFLUENCE_FUNCTIONS = 12 };

struct ns_step {
    size_t nr, count;
    double *d1, *d2, *integration_row;
    double wall[2][WALL * WALL];
    double *lu[SOLVE_COUNT], *rhs[P_SOLVE], *influence, *functions;
    int *pivots[SOLVE_COUNT];
    double *solve_work;
    double complex *work;
    struct ns_velocity old, old_nonlinear;
    bool pressure_ready;
};

static void *array_alloc(size_t count, size_t columns, size_t element_size)
{
    if (count > SIZE_MAX / columns / element_size) return NULL;
    return calloc(count * columns, element_size);
}

void ns_band_apply(size_t n, const double *band, const double complex *x, double complex *out)
{
    for (size_t i = 0; i < n; ++i) out[i] = 0.0;
    for (size_t j = 0; j < n; ++j) {
        size_t first = j < WIDTH ? 0 : j - WIDTH;
        size_t last = n - 1 - j < WIDTH ? n - 1 : j + WIDTH;
        for (size_t i = first; i <= last; ++i) {
            double a = band[j * BAND + i + WIDTH - j];
            out[i] += a * x[j];
        }
    }
}

static int factor(size_t n, const double *band, double *lu, int *pivots)
{
    for (size_t col = 0; col < n; ++col) {
        memcpy(lu + col * LU_BAND + WIDTH, band + col * BAND, BAND * sizeof(*band));
    }
    const int size = (int)n, width = WIDTH, ld = LU_BAND;
    int info;
    dgbtrf_(&size, &size, &width, &width, lu, &ld, pivots, &info);
    return info;
}

static int solve_real(size_t n, char transpose, int rhs, const double *lu,
                      const int *pivots, double *work)
{
    const int size = (int)n, width = WIDTH, ld = LU_BAND;
    int info;
    dgbtrs_(&transpose, &size, &width, &width, &rhs, lu, &ld, pivots, work, &size, &info, 1);
    return info;
}

static int solve(struct ns_step *step, size_t mode, int system,
                 const double complex *rhs, double complex *out)
{
    size_t n = step->nr;
    double *buf = step->solve_work;
    for (size_t i = 0; i < n; ++i) {
        buf[i] = creal(rhs[i]);
        buf[i + n] = cimag(rhs[i]);
    }
    int info = solve_real(n, 'N', 2, step->lu[system] + mode * n * LU_BAND,
                          step->pivots[system] + mode * n, buf);
    if (info != 0) return info;
    for (size_t i = 0; i < n; ++i) out[i] = buf[i] + I * buf[i + n];
    return 0;
}

static void band_boundary(double *band, size_t n, const double *derivative, bool outer_dirichlet)
{
    for (size_t i = 0; i <= WIDTH; ++i) {
        size_t left = i * BAND + WIDTH - i;
        size_t right = (n - 1 - i) * BAND + WIDTH + i;
        band[left] = derivative ? derivative[left] : (i == 0 ? 1.0 : 0.0);
        band[right] = outer_dirichlet ? (i == 0 ? 1.0 : 0.0) : derivative[right];
    }
}

static int setup_radial(struct ns_step *step, const double *r)
{
    size_t n = step->nr;
    double *band = array_alloc(n, BAND, sizeof(*band));
    double *lu = array_alloc(n, LU_BAND, sizeof(*lu));
    int *pivots = array_alloc(n, 1, sizeof(*pivots));
    int result = -1;
    if (band && lu && pivots &&
        fd_matrix(BAND - 1, (int32_t)n - 1, r, step->d1, step->d2, BAND,
                  step->wall[0], step->wall[1], WALL, step->integration_row) == FD_OK) {
        memcpy(band, step->d1, n * BAND * sizeof(*band));
        for (size_t i = 0; i <= WIDTH; ++i) band[i * BAND + WIDTH - i] = 0.0;
        band[WIDTH] = 1.0;
        memset(step->integration_row, 0, n * sizeof(*step->integration_row));
        step->integration_row[n - 1] = 1.0;
        if (factor(n, band, lu, pivots) == 0) {
            result = solve_real(n, 'T', 1, lu, pivots, step->integration_row);
        }
    }
    free(pivots);
    free(lu);
    free(band);
    return result;
}

struct ns_step *ns_step_create(const struct nscouette_grid *grid, const struct ns_fields *fields)
{
    if (fields->nr < BAND || fields->nr > INT_MAX) return NULL;
    struct ns_step *step = calloc(1, sizeof(*step));
    if (!step) return NULL;
    step->nr = fields->nr;
    step->count = fields->count;
    step->d1 = array_alloc(step->nr, BAND, sizeof(double));
    step->d2 = array_alloc(step->nr, BAND, sizeof(double));
    step->integration_row = array_alloc(step->nr, 1, sizeof(double));
    step->solve_work = array_alloc(step->nr, 2, sizeof(double));
    step->work = array_alloc(step->nr, 11, sizeof(double complex));
    step->functions = array_alloc(step->count, INFLUENCE_FUNCTIONS, sizeof(double));
    step->influence = array_alloc(fields->modes, BOUNDARY_CONDITIONS * BOUNDARY_CONDITIONS, sizeof(double));
    if (!step->d1 || !step->d2 || !step->integration_row || !step->solve_work ||
        !step->work || !step->functions || !step->influence) goto fail;
    for (size_t c = 0; c < SOLVE_COUNT; ++c) {
        step->lu[c] = array_alloc(step->count, LU_BAND, sizeof(double));
        step->pivots[c] = array_alloc(step->count, 1, sizeof(int));
        if (!step->lu[c] || !step->pivots[c]) goto fail;
    }
    for (size_t c = 0; c < P_SOLVE; ++c) {
        step->rhs[c] = array_alloc(step->count, BAND, sizeof(double));
        if (!step->rhs[c]) goto fail;
    }
    if (ns_velocity_alloc(&step->old, step->count) != 0 ||
        ns_velocity_alloc(&step->old_nonlinear, step->count) != 0 ||
        setup_radial(step, grid->r) != 0) goto fail;
    return step;

fail:
    ns_step_destroy(step);
    return NULL;
}

void ns_step_destroy(struct ns_step *step)
{
    if (!step) return;
    for (size_t c = 0; c < SOLVE_COUNT; ++c) {
        free(step->lu[c]);
        free(step->pivots[c]);
    }
    for (size_t c = 0; c < P_SOLVE; ++c) free(step->rhs[c]);
    ns_velocity_free(&step->old);
    ns_velocity_free(&step->old_nonlinear);
    free(step->d1);
    free(step->d2);
    free(step->integration_row);
    free(step->solve_work);
    free(step->work);
    free(step->functions);
    free(step->influence);
    free(step);
}

static bool mean_mode(double k_th, double k_z)
{
    return fabs(k_th) <= nscouette_epsilon && fabs(k_z) <= nscouette_epsilon;
}

/* Boundary values and divergence in the decoupled velocity representation. */
static void eval_bc(const struct ns_step *step, const double *r, double kth, double kz,
                    const double complex *plus, const double complex *minus,
                    const double complex *axial, double complex b[BOUNDARY_CONDITIONS])
{
    for (size_t wall = 0; wall < 2; ++wall) {
        size_t start = wall ? step->nr - WALL : 0;
        size_t edge = wall ? step->nr - 1 : 0;
        double complex grad = 0.0;
        for (size_t j = 0; j < WALL; ++j) {
            grad += step->wall[wall][WALL + j] * (plus[start + j] + minus[start + j]);
        }
        double d = 1.0 / r[edge];
        double complex ur = 0.5 * (plus[edge] + minus[edge]);
        double complex uth = -0.5 * I * (plus[edge] - minus[edge]);
        b[wall] = plus[edge];
        b[wall + 2] = minus[edge];
        b[wall + 4] = I * axial[edge];
        b[wall + 6] = ur * d + 0.5 * grad + I * (d * kth * uth + kz * axial[edge]);
    }
}

static int influence(struct ns_step *step, size_t mode, const double *r, double kth, double kz)
{
    size_t n = step->nr;
    double complex *one = step->work, *plus = one + n, *minus = plus + n;
    double complex *axial = minus + n, *x = axial + n;
    double complex *dp = x + n, *zero = dp + n;
    double *functions = step->functions + mode * n * INFLUENCE_FUNCTIONS;
    double *matrix = step->influence + mode * BOUNDARY_CONDITIONS * BOUNDARY_CONDITIONS;
    memset(one, 0, 7 * n * sizeof(*one));

    for (size_t wall = 0; wall < 2; ++wall) {
        size_t edge = wall ? n - 1 : 0;
        for (size_t c = 0; c < P_SOLVE; ++c) {
            one[edge] = c == U_AXIAL ? I : 1.0;
            if (solve(step, mode, (int)c, one, x) != 0) return -1;
            one[edge] = 0.0;
            for (size_t i = 0; i < n; ++i) {
                functions[(wall * 6 + c) * n + i] = c == U_AXIAL ? cimag(x[i]) : creal(x[i]);
            }
            double complex b[BOUNDARY_CONDITIONS];
            eval_bc(step, r, kth, kz, c == U_PLUS ? x : zero,
                    c == U_MINUS ? x : zero, c == U_AXIAL ? x : zero, b);
            for (size_t i = 0; i < BOUNDARY_CONDITIONS; ++i) {
                matrix[(wall * 4 + c) * BOUNDARY_CONDITIONS + i] = creal(b[i]);
            }
        }
    }

    for (size_t wall = 0; wall < 2; ++wall) {
        one[wall ? n - 1 : 0] = -1.0;
        if (solve(step, mode, P_SOLVE, one, x) != 0) return -1;
        ns_band_apply(n, step->d1, x, dp);
        for (size_t i = 0; i < n; ++i) {
            double complex angular = I * kth / r[i] * x[i];
            plus[i] = dp[i] + I * angular;
            minus[i] = dp[i] - I * angular;
            axial[i] = I * kz * x[i];
            functions[(wall * 6 + 3) * n + i] = creal(plus[i]);
            functions[(wall * 6 + 4) * n + i] = creal(minus[i]);
            functions[(wall * 6 + 5) * n + i] = cimag(axial[i]);
        }
        /* The original outer solve retains the inner pressure gradient
         * across the interior after clearing its inner boundary value.
         */
        memcpy(one, dp, n * sizeof(*one));
        one[0] = 0.0;
        double complex b[BOUNDARY_CONDITIONS];
        eval_bc(step, r, kth, kz, plus, minus, axial, b);
        for (size_t i = 0; i < BOUNDARY_CONDITIONS; ++i) {
            matrix[(wall * 4 + 3) * BOUNDARY_CONDITIONS + i] = creal(b[i]);
        }
    }

    const int count = BOUNDARY_CONDITIONS;
    double work[BOUNDARY_CONDITIONS];
    int pivots[BOUNDARY_CONDITIONS], info;
    dgetrf_(&count, &count, matrix, &count, pivots, &info);
    if (info == 0) dgetri_(&count, matrix, &count, pivots, work, &count, &info);
    return info;
}

int ns_step_prepare(struct ns_step *step, const struct nscouette_grid *grid,
                    const struct ns_fields *fields, double dt)
{
    if (!(dt > 0) || !isfinite(1.0 / dt)) return -1;
    size_t n = step->nr;
    double *lap = array_alloc(n, BAND, sizeof(*lap));
    double *band = array_alloc(n, BAND, sizeof(*band));
    int status = -1;
    if (!lap || !band) goto done;
    for (size_t mode = 0; mode < fields->modes; ++mode) {
        double kth = fields->k_th[mode], kz = fields->k_z[mode];
        for (size_t j = 0; j < n; ++j) {
            for (size_t row = 0; row < BAND; ++row) {
                size_t entry = j * BAND + row;
                lap[entry] = row + j >= WIDTH && row + j - WIDTH < n
                    ? step->d1[entry] / grid->r[row + j - WIDTH] + step->d2[entry] : 0.0;
            }
            double th = kth / grid->r[j];
            lap[j * BAND + WIDTH] -= th * th + kz * kz;
        }
        bool mean = mean_mode(kth, kz);
        if (!step->pressure_ready) {
            memcpy(band, lap, n * BAND * sizeof(*band));
            band_boundary(band, n, step->d1, mean);
            if (factor(n, band, step->lu[P_SOLVE] + mode * n * LU_BAND,
                       step->pivots[P_SOLVE] + mode * n) != 0) goto done;
        }

        for (size_t c = 0; c < P_SOLVE; ++c) {
            double *rhs = step->rhs[c] + mode * n * BAND;
            for (size_t j = 0; j < n; ++j) {
                double r = grid->r[j];
                for (size_t row = 0; row < BAND; ++row) {
                    size_t entry = j * BAND + row;
                    double value = lap[entry];
                    if (row == WIDTH && c == U_PLUS) value -= (1.0 + 2.0 * kth) / (r * r);
                    if (row == WIDTH && c == U_MINUS) value += (-1.0 + 2.0 * kth) / (r * r);
                    rhs[entry] = (1.0 - nscouette_d_implicit) * value;
                    band[entry] = -nscouette_d_implicit * value;
                    if (row == WIDTH) {
                        rhs[entry] += 1.0 / dt;
                        band[entry] += 1.0 / dt;
                    }
                }
            }
            band_boundary(band, n, NULL, true);
            if (factor(n, band, step->lu[c] + mode * n * LU_BAND,
                       step->pivots[c] + mode * n) != 0) goto done;
        }
        if (!mean && influence(step, mode, grid->r, kth, kz) != 0) goto done;
    }
    step->pressure_ready = true;
    status = 0;

done:
    free(lap);
    free(band);
    return status;
}

static double norm_squared(double complex value)
{
    return creal(value) * creal(value) + cimag(value) * cimag(value);
}

static void correct_boundary(struct ns_step *step, size_t mode, const double *r,
                             double kth, double kz, double complex *plus,
                             double complex *minus, double complex *axial)
{
    size_t n = step->nr;
    const double *matrix = step->influence + mode * BOUNDARY_CONDITIONS * BOUNDARY_CONDITIONS;
    const double *f = step->functions + mode * n * INFLUENCE_FUNCTIONS;
    double complex b[BOUNDARY_CONDITIONS], a[BOUNDARY_CONDITIONS] = {0};
    eval_bc(step, r, kth, kz, plus, minus, axial, b);
    for (size_t col = 0; col < BOUNDARY_CONDITIONS; ++col) {
        for (size_t row = 0; row < BOUNDARY_CONDITIONS; ++row) {
            a[row] += matrix[col * BOUNDARY_CONDITIONS + row] * b[col];
        }
    }
    for (size_t wall = 0; wall < 2; ++wall) {
        size_t j = 4 * wall;
        const double *u = f + 6 * wall * n;
        for (size_t i = 0; i < n; ++i) {
            plus[i] -= a[j] * u[i] + a[j + 3] * u[3 * n + i];
            minus[i] -= a[j + 1] * u[n + i] + a[j + 3] * u[4 * n + i];
            axial[i] -= I * (a[j + 2] * u[2 * n + i] + a[j + 3] * u[5 * n + i]);
        }
    }
}

int ns_step_velocity(struct ns_step *step, const struct ns_control *config,
                     const struct nscouette_grid *grid, struct ns_fields *fields,
                     bool predictor, double *correction)
{
    size_t n = step->nr;
    if (!step->pressure_ready) return -1;
    if (predictor) {
        for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
            memcpy(step->old.component[c], fields->u.component[c], step->count * sizeof(double complex));
            memcpy(step->old_nonlinear.component[c], fields->nonlinear.component[c],
                   step->count * sizeof(double complex));
        }
    }
    double complex *plus = step->work, *minus = plus + n, *axial = minus + n;
    double complex *rp = axial + n, *rm = rp + n, *rz = rm + n;
    double complex *rr = rz + n, *rth = rr + n, *dp = rth + n, *b = dp + n;
    double max_u = 0.0, max_delta = 0.0;
    for (size_t mode = 0; mode < fields->modes; ++mode) {
        size_t offset = mode * n;
        double kth = fields->k_th[mode], kz = fields->k_z[mode];
        bool mean = mean_mode(kth, kz);
        const double complex *old_r = step->old.component[VELOCITY_R] + offset;
        const double complex *old_th = step->old.component[VELOCITY_TH] + offset;
        const double complex *old_z = step->old.component[VELOCITY_Z] + offset;
        for (size_t i = 0; i < n; ++i) {
            plus[i] = old_r[i] + I * old_th[i];
            minus[i] = old_r[i] - I * old_th[i];
        }
        ns_band_apply(n, step->rhs[U_PLUS] + offset * BAND, plus, rp);
        ns_band_apply(n, step->rhs[U_MINUS] + offset * BAND, minus, rm);
        ns_band_apply(n, step->rhs[U_AXIAL] + offset * BAND, old_z, rz);
        for (size_t i = 0; i < n; ++i) {
            double complex adv[VELOCITY_COMPONENTS];
            for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
                double complex *current = &fields->nonlinear.component[c][offset + i];
                if (!predictor) {
                    *current = nscouette_d_implicit * *current +
                        (1 - nscouette_d_implicit) * step->old_nonlinear.component[c][offset + i];
                }
                adv[c] = *current;
            }
            rp[i] += (adv[VELOCITY_R] + I * adv[VELOCITY_TH]);
            rm[i] += (adv[VELOCITY_R] - I * adv[VELOCITY_TH]);
            rz[i] += adv[VELOCITY_Z];
            rr[i] = 0.5 * (rp[i] + rm[i]);
            rth[i] = -0.5 * I * (rp[i] - rm[i]);
        }
        ns_band_apply(n, step->d1, rr, dp);
        b[0] = b[n - 1] = 0.0;
        for (size_t i = 1; i + 1 < n; ++i) {
            b[i] = dp[i] + rr[i] / grid->r[i] + I * kth * rth[i] / grid->r[i] + I * kz * rz[i];
        }
        double complex *pressure = fields->pressure + offset;
        if (mean) {
            memset(pressure, 0, n * sizeof(*pressure));
        } else if (solve(step, mode, P_SOLVE, b, pressure) != 0) {
            return -1;
        }
        ns_band_apply(n, step->d1, pressure, dp);
        for (size_t i = 0; i < n; ++i) {
            rp[i] = rp[i] - dp[i] + kth * pressure[i] / grid->r[i];
            rm[i] = rm[i] - dp[i] - kth * pressure[i] / grid->r[i];
            rz[i] -= I * kz * pressure[i];
        }
        rp[0] = mean ? I * config->re_i : 0.0;
        rp[n - 1] = mean ? I * config->re_o : 0.0;
        rm[0] = -rp[0];
        rm[n - 1] = -rp[n - 1];
        rz[0] = rz[n - 1] = 0.0;
        if (solve(step, mode, U_PLUS, rp, plus) != 0 || solve(step, mode, U_MINUS, rm, minus) != 0 ||
            solve(step, mode, U_AXIAL, rz, axial) != 0) return -1;
        if (!mean) correct_boundary(step, mode, grid->r, kth, kz, plus, minus, axial);
        for (size_t i = 0; i < n; ++i) {
            double complex u[] = {0.5 * (plus[i] + minus[i]), -0.5 * I * (plus[i] - minus[i]), axial[i]};
            if (mode == 0) {
                u[VELOCITY_R] = 0.0;
                u[VELOCITY_TH] = creal(u[VELOCITY_TH]);
                u[VELOCITY_Z] = creal(u[VELOCITY_Z]);
            }
            for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
                double complex *current = &fields->u.component[c][offset + i];
                double squared = norm_squared(u[c]);
                if (!isfinite(squared)) return -1;
                max_u = fmax(max_u, squared);
                max_delta = fmax(max_delta, norm_squared(u[c] - *current));
                *current = u[c];
            }
        }
    }
    *correction = max_u == 0.0 ? 0.0 : sqrt(max_delta / max_u);
    return isfinite(*correction) ? 0 : -1;
}

const double *ns_step_dr(const struct ns_step *step) { return step->d1; }
const double *ns_step_integration_row(const struct ns_step *step) { return step->integration_row; }
