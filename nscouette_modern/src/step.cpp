/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_timeStep.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "step.h"
#include "fd_init.h"

#include <climits>
#include <cmath>
#include <algorithm>
#include <new>
#include <stdexcept>
#include <cstring>

namespace nscouette {

/* LP64 LAPACK interface. The trailing argument gives the length of TRANS. */
extern "C" void dgbtrf_(const int *, const int *, const int *, const int *,
                    double *, const int *, int *, int *);
extern "C" void dgbtrs_(const char *, const int *, const int *, const int *, const int *,
                    const double *, const int *, const int *, double *, const int *, int *, size_t);
extern "C" void dgetrf_(const int *, const int *, double *, const int *, int *, int *);
extern "C" void dgetri_(const int *, double *, const int *, const int *, double *, const int *, int *);

static_assert(sizeof(int) == 4, "The solver links with LP64 LAPACK");
static constexpr int BAND = NSCOUETTE_STENCIL_POINTS, WIDTH = BAND / 2;
static constexpr int LU_BAND = 3 * WIDTH + 1;

template<class T>
static void resize_columns(std::vector<T> &storage, size_t rows, size_t columns)
{
    if (rows > storage.max_size() / columns) throw std::length_error("solver matrix size");
    storage.resize(rows * columns);
}

void ns_band_apply(size_t n, std::span<const double> band, std::span<const Complex> x, std::span<Complex> out)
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

int TimeStepper::solve(size_t mode, System system,
                       std::span<const Complex> rhs, std::span<Complex> out, Scratch &work)
{
    size_t n = nr_;
    double *buf = work.real.data();
    for (size_t i = 0; i < n; ++i) {
        buf[i] = std::real(rhs[i]);
        buf[i + n] = std::imag(rhs[i]);
    }
    int info = solve_real(n, 'N', 2, lu_[system].data() + mode * n * LU_BAND,
                          pivots_[system].data() + mode * n, buf);
    if (info != 0) return info;
    for (size_t i = 0; i < n; ++i) out[i] = Complex{buf[i], buf[i + n]};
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

int TimeStepper::setup_radial(std::span<const double> r)
{
    const size_t n = nr_;
    std::vector<double> band(d1_.size()), lu;
    resize_columns(lu, n, LU_BAND);
    std::vector<int> pivots(n);
    if (fd_matrix(BAND - 1, (int32_t)n - 1, r, d1_, d2_, BAND,
                  wall_[0], wall_[1], WALL, integration_row_) != FdStatus::ok) return -1;

    std::copy(d1_.begin(), d1_.end(), band.begin());
    for (size_t i = 0; i <= WIDTH; ++i) band[i * BAND + WIDTH - i] = 0.0;
    band[WIDTH] = 1.0;
    std::fill(integration_row_.begin(), integration_row_.end(), 0.0);
    integration_row_[n - 1] = 1.0;
    if (factor(n, band.data(), lu.data(), pivots.data()) != 0) return -1;
    return solve_real(n, 'T', 1, lu.data(), pivots.data(), integration_row_.data());
}

std::unique_ptr<TimeStepper> TimeStepper::create(const Grid &grid, const Fields &fields)
{
    if (fields.nr < BAND || fields.nr > INT_MAX) return {};

    try {
        auto step = std::unique_ptr<TimeStepper>{new TimeStepper};
        step->nr_ = fields.nr;
        step->count_ = fields.count;
        resize_columns(step->d1_, step->nr_, BAND);
        resize_columns(step->d2_, step->nr_, BAND);
        step->integration_row_.resize(step->nr_);
        step->workers_.resize(host_workers(fields.modes));
        for (auto &work : step->workers_) {
            work.complex = HostView<Complex>("mode complex scratch", 10 * step->nr_);
            work.real = HostView<double>("LAPACK RHS scratch", 2 * step->nr_);
            work.laplacian = HostView<double>("Laplacian scratch", BAND * step->nr_);
            work.band = HostView<double>("band scratch", BAND * step->nr_);
        }
        resize_columns(step->functions_, step->count_, INFLUENCE_FUNCTIONS);
        resize_columns(step->influence_, fields.modes, BOUNDARY_CONDITIONS * BOUNDARY_CONDITIONS);
        for (size_t c = 0; c < SOLVE_COUNT; ++c) {
            resize_columns(step->lu_[c], step->count_, LU_BAND);
            step->pivots_[c].resize(step->count_);
        }
        for (auto &rhs : step->rhs_) resize_columns(rhs, step->count_, BAND);
        if (ns_velocity_alloc(step->old_, step->count_) != 0 ||
            ns_velocity_alloc(step->old_nonlinear_, step->count_) != 0 ||
            step->setup_radial(grid.r) != 0) return {};
        return step;
    } catch (const std::exception &error) {
        std::fprintf(stderr, "nsCouette: allocate time stepper: %s\n", error.what());
        return {};
    }
}

static bool mean_mode(double k_th, double k_z)
{
    return std::fabs(k_th) <= nscouette_epsilon && std::fabs(k_z) <= nscouette_epsilon;
}

/* Boundary values and divergence in the decoupled velocity representation. */
void TimeStepper::eval_bc(std::span<const double> r, double kth, double kz,
                          std::span<const Complex> plus, std::span<const Complex> minus,
                          std::span<const Complex> axial, std::array<Complex, BOUNDARY_CONDITIONS> &b) const
{
    for (size_t wall = 0; wall < 2; ++wall) {
        size_t start = wall ? nr_ - WALL : 0;
        size_t edge = wall ? nr_ - 1 : 0;
        Complex grad = 0.0;
        for (size_t j = 0; j < WALL; ++j) {
            grad += wall_[wall][WALL + j] * (plus[start + j] + minus[start + j]);
        }
        double d = 1.0 / r[edge];
        Complex ur = 0.5 * (plus[edge] + minus[edge]);
        Complex uth = -0.5 * nscouette_ii * (plus[edge] - minus[edge]);
        b[wall] = plus[edge];
        b[wall + 2] = minus[edge];
        b[wall + 4] = nscouette_ii * axial[edge];
        b[wall + 6] = ur * d + 0.5 * grad + nscouette_ii * (d * kth * uth + kz * axial[edge]);
    }
}

int TimeStepper::influence(size_t mode, std::span<const double> r, double kth, double kz, Scratch &work)
{
    size_t n = nr_;
    auto scratch = std::span(work.complex.data(), work.complex.extent(0));
    auto one = scratch.subspan(0, n), plus = scratch.subspan(n, n), minus = scratch.subspan(2 * n, n);
    auto axial = scratch.subspan(3 * n, n), x = scratch.subspan(4 * n, n);
    auto dp = scratch.subspan(5 * n, n), zero = scratch.subspan(6 * n, n);
    double *functions = functions_.data() + mode * n * INFLUENCE_FUNCTIONS;
    double *matrix = influence_.data() + mode * BOUNDARY_CONDITIONS * BOUNDARY_CONDITIONS;
    std::fill_n(scratch.begin(), 7 * n, Complex{});

    for (size_t wall = 0; wall < 2; ++wall) {
        size_t edge = wall ? n - 1 : 0;
        for (size_t c = 0; c < P_SOLVE; ++c) {
            one[edge] = c == U_AXIAL ? nscouette_ii : Complex{1.0};
            if (solve(mode, static_cast<System>(c), one, x, work) != 0) return -1;
            one[edge] = 0.0;
            for (size_t i = 0; i < n; ++i) {
                functions[(wall * 6 + c) * n + i] = c == U_AXIAL ? std::imag(x[i]) : std::real(x[i]);
            }
            std::array<Complex, BOUNDARY_CONDITIONS> b;
            eval_bc(r, kth, kz, c == U_PLUS ? x : zero,
                    c == U_MINUS ? x : zero, c == U_AXIAL ? x : zero, b);
            for (size_t i = 0; i < BOUNDARY_CONDITIONS; ++i) {
                matrix[(wall * 4 + c) * BOUNDARY_CONDITIONS + i] = std::real(b[i]);
            }
        }
    }

    for (size_t wall = 0; wall < 2; ++wall) {
        one[wall ? n - 1 : 0] = -1.0;
        if (solve(mode, P_SOLVE, one, x, work) != 0) return -1;
        ns_band_apply(n, d1_, x, dp);
        for (size_t i = 0; i < n; ++i) {
            Complex angular = nscouette_ii * kth / r[i] * x[i];
            plus[i] = dp[i] + nscouette_ii * angular;
            minus[i] = dp[i] - nscouette_ii * angular;
            axial[i] = nscouette_ii * kz * x[i];
            functions[(wall * 6 + 3) * n + i] = std::real(plus[i]);
            functions[(wall * 6 + 4) * n + i] = std::real(minus[i]);
            functions[(wall * 6 + 5) * n + i] = std::imag(axial[i]);
        }
        /* The original outer solve retains the inner pressure gradient
         * across the interior after clearing its inner boundary value.
         */
        std::copy(dp.begin(), dp.end(), one.begin());
        one[0] = 0.0;
        std::array<Complex, BOUNDARY_CONDITIONS> b;
        eval_bc(r, kth, kz, plus, minus, axial, b);
        for (size_t i = 0; i < BOUNDARY_CONDITIONS; ++i) {
            matrix[(wall * 4 + 3) * BOUNDARY_CONDITIONS + i] = std::real(b[i]);
        }
    }

    const int count = BOUNDARY_CONDITIONS;
    std::array<double, BOUNDARY_CONDITIONS> inverse_work;
    std::array<int, BOUNDARY_CONDITIONS> pivots;
    int info;
    dgetrf_(&count, &count, matrix, &count, pivots.data(), &info);
    if (info == 0) dgetri_(&count, matrix, &count, pivots.data(), inverse_work.data(), &count, &info);
    return info;
}

int TimeStepper::prepare_mode(const Grid &grid, const Fields &fields, double dt, size_t mode, Scratch &work)
{
    size_t n = nr_;
    auto lap = std::span(work.laplacian.data(), work.laplacian.extent(0));
    auto band = std::span(work.band.data(), work.band.extent(0));
    double kth = fields.k_th[mode], kz = fields.k_z[mode];
    for (size_t j = 0; j < n; ++j) {
        for (size_t row = 0; row < BAND; ++row) {
            size_t entry = j * BAND + row;
            lap[entry] = row + j >= WIDTH && row + j - WIDTH < n
                ? d1_[entry] / grid.r[row + j - WIDTH] + d2_[entry] : 0.0;
        }
        double th = kth / grid.r[j];
        lap[j * BAND + WIDTH] -= th * th + kz * kz;
    }
    bool mean = mean_mode(kth, kz);
    if (!pressure_ready_) {
        std::copy(lap.begin(), lap.end(), band.begin());
        band_boundary(band.data(), n, d1_.data(), mean);
        if (factor(n, band.data(), lu_[P_SOLVE].data() + mode * n * LU_BAND,
                   pivots_[P_SOLVE].data() + mode * n) != 0) return -1;
    }

    for (size_t c = 0; c < P_SOLVE; ++c) {
        double *rhs = rhs_[c].data() + mode * n * BAND;
        for (size_t j = 0; j < n; ++j) {
            double r = grid.r[j];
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
        band_boundary(band.data(), n, nullptr, true);
        if (factor(n, band.data(), lu_[c].data() + mode * n * LU_BAND,
                   pivots_[c].data() + mode * n) != 0) return -1;
    }
    if (!mean && influence(mode, grid.r, kth, kz, work) != 0) return -1;
    return 0;
}

int TimeStepper::prepare(const Grid &grid, const Fields &fields, double dt)
{
    if (!(dt > 0) || !std::isfinite(1.0 / dt)) return -1;
    factors_ready_ = false;
    int failed;
    const size_t workers = workers_.size();
    Kokkos::parallel_reduce("factor radial systems", HostRange(0, workers),
        [&](size_t worker, int &failure) {
            for (size_t mode = worker; mode < fields.modes; mode += workers) {
                if (prepare_mode(grid, fields, dt, mode, workers_[worker]) != 0) {
                    failure = 1;
                    break;
                }
            }
        }, Kokkos::Max<int>(failed));
    if (failed > 0) return -1;
    pressure_ready_ = factors_ready_ = true;
    return 0;
}

static double norm_squared(Complex value)
{
    return std::real(value) * std::real(value) + std::imag(value) * std::imag(value);
}

void TimeStepper::correct_boundary(size_t mode, std::span<const double> r,
                                    double kth, double kz, std::span<Complex> plus,
                                    std::span<Complex> minus, std::span<Complex> axial)
{
    size_t n = nr_;
    const double *matrix = influence_.data() + mode * BOUNDARY_CONDITIONS * BOUNDARY_CONDITIONS;
    const double *f = functions_.data() + mode * n * INFLUENCE_FUNCTIONS;
    std::array<Complex, BOUNDARY_CONDITIONS> b, a{};
    eval_bc(r, kth, kz, plus, minus, axial, b);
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
            axial[i] -= nscouette_ii * (a[j + 2] * u[2 * n + i] + a[j + 3] * u[5 * n + i]);
        }
    }
}

int TimeStepper::velocity_mode(const ns_control &config, const Grid &grid, Fields &fields,
                              bool predictor, size_t mode, Scratch &work, double &max_u, double &max_delta)
{
    size_t n = nr_;
    if (predictor) {
        const size_t offset = mode * n;
        for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
            std::copy_n(fields.u.component[c].data() + offset, n, old_.component[c].data() + offset);
            std::copy_n(fields.nonlinear.component[c].data() + offset, n, old_nonlinear_.component[c].data() + offset);
        }
    }
    auto scratch = std::span(work.complex.data(), work.complex.extent(0));
    auto plus = scratch.subspan(0, n), minus = scratch.subspan(n, n), axial = scratch.subspan(2 * n, n);
    auto rp = scratch.subspan(3 * n, n), rm = scratch.subspan(4 * n, n), rz = scratch.subspan(5 * n, n);
    auto rr = scratch.subspan(6 * n, n), rth = scratch.subspan(7 * n, n);
    auto dp = scratch.subspan(8 * n, n), b = scratch.subspan(9 * n, n);
    size_t offset = mode * n;
    double kth = fields.k_th[mode], kz = fields.k_z[mode];
    bool mean = mean_mode(kth, kz);
    auto old_r = std::span(old_.component[VELOCITY_R]).subspan(offset, n);
    auto old_th = std::span(old_.component[VELOCITY_TH]).subspan(offset, n);
    auto old_z = std::span(old_.component[VELOCITY_Z]).subspan(offset, n);
    for (size_t i = 0; i < n; ++i) {
        plus[i] = old_r[i] + nscouette_ii * old_th[i];
        minus[i] = old_r[i] - nscouette_ii * old_th[i];
    }
    ns_band_apply(n, std::span(rhs_[U_PLUS]).subspan(offset * BAND, n * BAND), plus, rp);
    ns_band_apply(n, std::span(rhs_[U_MINUS]).subspan(offset * BAND, n * BAND), minus, rm);
    ns_band_apply(n, std::span(rhs_[U_AXIAL]).subspan(offset * BAND, n * BAND), old_z, rz);
    for (size_t i = 0; i < n; ++i) {
        std::array<Complex, VELOCITY_COMPONENTS> adv;
        for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
            Complex *current = &fields.nonlinear.component[c][offset + i];
            if (!predictor) {
                *current = nscouette_d_implicit * *current +
                    (1 - nscouette_d_implicit) * old_nonlinear_.component[c][offset + i];
            }
            adv[c] = *current;
        }
        rp[i] += (adv[VELOCITY_R] + nscouette_ii * adv[VELOCITY_TH]);
        rm[i] += (adv[VELOCITY_R] - nscouette_ii * adv[VELOCITY_TH]);
        rz[i] += adv[VELOCITY_Z];
        rr[i] = 0.5 * (rp[i] + rm[i]);
        rth[i] = -0.5 * nscouette_ii * (rp[i] - rm[i]);
    }
    ns_band_apply(n, d1_, rr, dp);
    b[0] = b[n - 1] = 0.0;
    for (size_t i = 1; i + 1 < n; ++i) {
        b[i] = dp[i] + rr[i] / grid.r[i] + nscouette_ii * kth * rth[i] / grid.r[i] + nscouette_ii * kz * rz[i];
    }
    auto pressure = std::span(fields.pressure).subspan(offset, n);
    if (mean) {
        std::fill(pressure.begin(), pressure.end(), Complex{});
    } else if (solve(mode, P_SOLVE, b, pressure, work) != 0) {
        return -1;
    }
    ns_band_apply(n, d1_, pressure, dp);
    for (size_t i = 0; i < n; ++i) {
        rp[i] = rp[i] - dp[i] + kth * pressure[i] / grid.r[i];
        rm[i] = rm[i] - dp[i] - kth * pressure[i] / grid.r[i];
        rz[i] -= nscouette_ii * kz * pressure[i];
    }
    rp[0] = mean ? nscouette_ii * config.re_i : 0.0;
    rp[n - 1] = mean ? nscouette_ii * config.re_o : 0.0;
    rm[0] = -rp[0];
    rm[n - 1] = -rp[n - 1];
    rz[0] = rz[n - 1] = 0.0;
    if (solve(mode, U_PLUS, rp, plus, work) != 0 || solve(mode, U_MINUS, rm, minus, work) != 0 ||
        solve(mode, U_AXIAL, rz, axial, work) != 0) return -1;
    if (!mean) correct_boundary(mode, grid.r, kth, kz, plus, minus, axial);
    for (size_t i = 0; i < n; ++i) {
        std::array<Complex, VELOCITY_COMPONENTS> u = {0.5 * (plus[i] + minus[i]), -0.5 * nscouette_ii * (plus[i] - minus[i]), axial[i]};
        if (fields.mode_begin + mode == 0) {
            u[VELOCITY_R] = 0.0;
            u[VELOCITY_TH] = std::real(u[VELOCITY_TH]);
            u[VELOCITY_Z] = std::real(u[VELOCITY_Z]);
        }
        for (size_t c = 0; c < VELOCITY_COMPONENTS; ++c) {
            Complex *current = &fields.u.component[c][offset + i];
            double squared = norm_squared(u[c]);
            if (!std::isfinite(squared)) return -1;
            max_u = std::fmax(max_u, squared);
            max_delta = std::fmax(max_delta, norm_squared(u[c] - *current));
            *current = u[c];
        }
    }
    return 0;
}

int TimeStepper::velocity(const ns_control &config, const Grid &grid, Fields &fields,
                          bool predictor, std::array<double, 2> &maxima)
{
    if (!factors_ready_) return -1;
    const size_t workers = workers_.size();
    int failed;
    Kokkos::parallel_reduce("advance radial systems", HostRange(0, workers),
        [&](size_t worker, int &failure, double &u, double &delta) {
            double max_u = 0.0, max_delta = 0.0;
            for (size_t mode = worker; mode < fields.modes; mode += workers) {
                if (velocity_mode(config, grid, fields, predictor, mode, workers_[worker], max_u, max_delta) != 0) {
                    failure = 1;
                    break;
                }
            }
            u = std::fmax(u, max_u);
            delta = std::fmax(delta, max_delta);
        }, Kokkos::Max<int>(failed), Kokkos::Max<double>(maxima[0]), Kokkos::Max<double>(maxima[1]));
    return failed > 0 ? -1 : 0;
}

} // namespace nscouette
