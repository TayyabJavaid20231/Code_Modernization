/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "fields.h"

#include <stdlib.h>

void fields_reference(int32_t nr, int32_t nth, int32_t nz, double kth, double kz,
                      double complex *waves, const double complex *input,
                      double complex *output);

int main(void)
{
    enum { NR = 9, NTH = 3, NZ = 6, MODES = (NTH + 1) * NZ, SIZE = NR * MODES };
    struct ns_fields fields = {0};
    struct grid_parameters params = {.m_th = NTH, .k_th0 = 0.75, .k_z0 = 1.25};
    struct nscouette_grid grid = {.n_r = NR, .m_f = MODES, .m_z = NZ};
    if (ns_fields_init(&fields, &params, &grid) != 0 || fields.count != SIZE) {
        return EXIT_FAILURE;
    }

    double complex input[SIZE], transposed[SIZE], ref_transposed[SIZE], waves[SIZE];
    for (size_t i = 0; i < SIZE; ++i) {
        input[i] = (double)i - I * (double)(i % 7);
    }
    ns_transpose(NR, MODES, input, transposed);
    fields_reference(NR, NTH, NZ, params.k_th0, params.k_z0, waves, input, ref_transposed);

    bool ok = true;
    for (size_t i = 0; i < SIZE; ++i) {
        size_t mode = i % MODES;
        ok = ok && transposed[i] == ref_transposed[i] &&
            fields.k_th[mode] == creal(waves[i]) && fields.k_z[mode] == cimag(waves[i]);
    }
    grid.m_f--;
    ok = ok && ns_fields_init(&fields, &params, &grid) != 0 && fields.count == SIZE;
    ns_fields_free(&fields);
    puts(ok ? "PASS mode wavenumbers, local transpose and ownership" : "FAIL field layouts");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
