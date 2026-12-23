/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "params.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

void params_defaults_reference(int32_t *settings, double *values, char ids[3][64]);
void params_grid_reference(const int32_t *input, const double *values, int32_t *dims,
                           double *domain, double *r, double *th, double *z, int32_t *status);

static bool compare_values(const char *name, const double *c, const double *f, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        double tolerance = 64 * DBL_EPSILON * fmax(1.0, fabs(f[i]));
        if (!isfinite(c[i]) || !isfinite(f[i]) || fabs(c[i] - f[i]) > tolerance) {
            fprintf(stderr, "%s[%zu] C %.17g, Fortran %.17g\n", name, i, c[i], f[i]);
            return false;
        }
    }
    return true;
}

static bool check_defaults(void)
{
    const struct runtime_parameters *d = &nscouette_defaults;
    const int32_t settings[] = {
        NSCOUETTE_STENCIL_POINTS, NSCOUETTE_PROBE_COUNT, NSCOUETTE_FFT_THREADS,
        nscouette_ifpad, d->variable_dt, d->print_time_screen, d->numsteps,
        d->dn_coeff, d->dn_ke, d->dn_vel, d->dn_nu, d->dn_hdf5, d->dn_prbs,
    };
    double values[31] = {
        d->grid.alpha, d->gap, d->gra, d->nu, d->courant, d->maxdt, d->init_dt,
        nscouette_pi, nscouette_epsilon, nscouette_d_implicit, nscouette_tolerance_dterr,
        creal(nscouette_ii), cimag(nscouette_ii),
    };
    memcpy(values + 13, d->prl_r, sizeof(d->prl_r));
    memcpy(values + 19, d->prl_th, sizeof(d->prl_th));
    memcpy(values + 25, d->prl_z, sizeof(d->prl_z));

    int32_t ref_settings[13];
    double ref_values[31];
    char ref_ids[3][64];
    params_defaults_reference(ref_settings, ref_values, ref_ids);
    for (size_t i = 0; i < sizeof(settings) / sizeof(settings[0]); ++i) {
        if (settings[i] != ref_settings[i]) {
            fprintf(stderr, "Integer or logical default differs at index %zu\n", i);
            return false;
        }
    }
    if (strcmp(nscouette_git_id, ref_ids[0]) || strcmp(nscouette_arch_id, ref_ids[1]) ||
        strcmp(nscouette_cmp_flgs, ref_ids[2]) ||
        !compare_values("real defaults", values, ref_values, 31)) {
        fputs("Build identifiers or real defaults differ\n", stderr);
        return false;
    }
    puts("PASS runtime defaults and constants");
    return true;
}

static bool write_radial_file(const char *text)
{
    FILE *file = fopen("radial_distribution.in", "w");
    if (!file) {
        perror("create radial test file");
        return false;
    }
    int written = fputs(text, file);
    if (fclose(file) != 0 || written == EOF) {
        perror("write radial test file");
        return false;
    }
    return true;
}

static bool compare_grid(const char *name, struct grid_parameters input,
                         enum grid_status expected, struct nscouette_grid *grid)
{
    const int32_t modes[] = {input.m_r, input.m_th, input.m_z0};
    const double values[] = {input.k_th0, input.k_z0, input.eta, input.alpha};
    int32_t dims[6], ref_status;
    double domain[5], r[33], th[32], z[32];
    params_grid_reference(modes, values, dims, domain, r, th, z, &ref_status);

    const struct nscouette_grid prior = *grid;
    enum grid_status status = nscouette_grid_init(&input, grid, stdout);
    if (status != expected || (int32_t)status != ref_status) {
        fprintf(stderr, "%s: C status %d, Fortran status %d, expected %d\n",
                name, status, (int)ref_status, expected);
        return false;
    }
    if (status == GRID_OK) {
        const int32_t actual[] = {grid->m_z, grid->m_f, grid->n_r, grid->n_th, grid->n_z, grid->n_f};
        const double lengths[] = {grid->len_r, grid->len_th, grid->len_z, grid->r_i, grid->r_o};
        if (memcmp(actual, dims, sizeof(actual)) != 0 ||
            !compare_values("domain", lengths, domain, 5) ||
            !compare_values("radial grid", grid->r, r, (size_t)grid->n_r) ||
            !compare_values("azimuthal grid", grid->th, th, (size_t)grid->n_th) ||
            !compare_values("axial grid", grid->z, z, (size_t)grid->n_z)) {
            fprintf(stderr, "Grid comparison failed for %s\n", name);
            return false;
        }
    } else if (grid->r != prior.r || grid->th != prior.th || grid->z != prior.z ||
               grid->n_r != prior.n_r || grid->n_th != prior.n_th || grid->n_z != prior.n_z) {
        fprintf(stderr, "%s modified the previous grid on failure\n", name);
        return false;
    }
    printf("PASS %s\n", name);
    return true;
}

static bool check_c_errors(struct grid_parameters input, struct nscouette_grid *grid)
{
    double *prior_r = grid->r;
    int32_t prior_n_r = grid->n_r;
    double first_r = grid->r[0];
    if (nscouette_grid_init(&input, grid, NULL) != GRID_RADIAL_IO ||
        !write_radial_file("1\n2\n3\n4\n5\n6\n7\n8\ninvalid\n") ||
        nscouette_grid_init(&input, grid, NULL) != GRID_RADIAL_FORMAT ||
        !write_radial_file("1,,2\n3\n4\n5\n6\n7\n8\n9\n10\n") ||
        nscouette_grid_init(&input, grid, NULL) != GRID_RADIAL_FORMAT) {
        fputs("Expected radial file errors\n", stderr);
        return false;
    }
    input.m_r = 1;
    if (nscouette_grid_init(&input, grid, NULL) != GRID_INVALID_ARGUMENT) {
        fputs("Expected invalid dimension status\n", stderr);
        return false;
    }
    input.m_r = 9;
    input.m_th = INT32_MAX;
    if (nscouette_grid_init(&input, grid, NULL) != GRID_SIZE_OVERFLOW ||
        grid->r != prior_r || grid->n_r != prior_n_r || grid->r[0] != first_r) {
        fputs("Expected overflow status and preserved grid\n", stderr);
        return false;
    }
    puts("PASS C errors preserve the initialized grid");
    return true;
}

int main(void)
{
    struct nscouette_grid grid = {0};
    struct grid_parameters minimal = {2, 1, 1, 2.0, 1.25, 0.5, 0.0};
    struct grid_parameters input = {33, 6, 8, 2.0, 1.25, 0.81, 0.0};
    bool ok = check_defaults() &&
        compare_grid("minimum Chebyshev grid", minimal, GRID_OK, &grid) &&
        compare_grid("Chebyshev grid", input, GRID_OK, &grid);

    input.alpha = 0.75;
    ok = ok && compare_grid("asin-stretched grid", input, GRID_OK, &grid);
    input.alpha = 1.0;
    ok = ok && compare_grid("uniform grid", input, GRID_OK, &grid);
    input.alpha = 1.001;
    ok = ok && compare_grid("alpha above one", input, GRID_ALPHA_OUT_OF_RANGE, &grid);

    input.m_r = 9;
    input.alpha = -1.0;
    ok = ok && check_c_errors(input, &grid) &&
        write_radial_file("1.0\n1.03D+0\n1.1\n1.2\n1.3\n1.5\n1.7\n1.85\n2.0") &&
        compare_grid("radial file without final newline", input, GRID_OK, &grid) &&
        write_radial_file("1.0, 1.03d+0\n\n2*1.1\n1.3, 15-1\n\n1.7\n1.85\n2.0\n\n") &&
        compare_grid("list-directed radial file", input, GRID_OK, &grid) &&
        write_radial_file("1.0\n1.1\n") &&
        compare_grid("radial record count mismatch", input, GRID_RADIAL_RECORD_COUNT, &grid);

    nscouette_grid_destroy(&grid);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
