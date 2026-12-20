/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "fields.h"

#include <cstdlib>

using namespace nscouette;

extern "C" void fields_reference(int32_t nr, int32_t nth, int32_t nz, double kth, double kz,
                      Complex *waves, const Complex *input,
                      Complex *output);

int main(void)
{
    enum { NR = 9, NTH = 3, NZ = 6, MODES = (NTH + 1) * NZ, SIZE = NR * MODES };
    Fields fields{};
    grid_parameters params{NR, NTH, NZ / 2, 0.75, 1.25, 0.5, 0.0};
    Grid grid = {.m_z = NZ, .m_f = MODES, .n_r = NR};
    if (ns_fields_init(fields, params, grid) != 0 || fields.count != SIZE) {
        return EXIT_FAILURE;
    }

    Complex input[SIZE], transposed[SIZE], ref_transposed[SIZE], waves[SIZE];
    for (size_t i = 0; i < SIZE; ++i) {
        input[i] = (double)i - nscouette_ii * (double)(i % 7);
    }
    ns_transpose(NR, MODES, input, transposed);
    fields_reference(NR, NTH, NZ, params.k_th0, params.k_z0, waves, input, ref_transposed);

    bool ok = true;
    for (size_t i = 0; i < SIZE; ++i) {
        size_t mode = i % MODES;
        ok = ok && transposed[i] == ref_transposed[i] &&
            fields.k_th[mode] == std::real(waves[i]) && fields.k_z[mode] == std::imag(waves[i]);
    }
    const auto *prior = fields.pressure.data();
    grid.m_f--;
    ok = ok && ns_fields_init(fields, params, grid) != 0 && fields.count == SIZE &&
        fields.pressure.data() == prior;
    ++grid.m_f;
    fields.pressure[0] = 3.0;
    ok = ok && ns_fields_init(fields, params, grid) == 0 && fields.pressure[0] == Complex{};
    puts(ok ? "PASS mode wavenumbers, local transpose and ownership" : "FAIL field layouts");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
