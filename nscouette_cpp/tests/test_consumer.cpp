/* SPDX-License-Identifier: GPL-3.0-or-later */
#include <nscouette.h>

#include <cmath>
#include <cstdlib>

int main()
{
    using namespace nscouette;

    // This consumer uses the same namelist and build as the executable.
    Configuration config{};
    if (read_configuration(*stdin, config) != RunStatus::ok) return EXIT_FAILURE;
    config.run.numsteps = 2;
    config.run.variable_dt = false;
    config.run.dn_coeff = config.run.dn_hdf5 = 0;
    const auto result = run(config);
    if (result.status != RunStatus::ok) {
        std::fprintf(stderr, "Library run failed to %s\n", result.failure);
        return EXIT_FAILURE;
    }
    const auto &fields = result.fields;
    if (result.last_step != 2 || result.steps_computed != 2 ||
        result.dt != config.run.init_dt || result.time != 2 * result.dt ||
        fields.nr != static_cast<size_t>(config.run.grid.m_r) ||
        result.grid.r.size() != fields.nr || fields.count != fields.nr * fields.modes ||
        fields.u.component[VELOCITY_TH].size() != fields.count ||
        std::abs(fields.u.component[VELOCITY_TH][0].real() - config.re_i) > 2e-10 + 3e-10 * std::abs(config.re_i)) {
        std::fprintf(stderr, "Unexpected result: step=%d count=%d time=%.17g dt=%.17g nr=%zu modes=%zu\n",
                     result.last_step, result.steps_computed, result.time, result.dt, fields.nr, fields.modes);
        if (!fields.u.component[VELOCITY_TH].empty()) {
            std::fprintf(stderr, "Inner mean velocity=%.17g Re_i=%.17g\n",
                         fields.u.component[VELOCITY_TH][0].real(), config.re_i);
        }
        return EXIT_FAILURE;
    }

    config.run.numsteps = -1;
    const auto invalid = run(config);
    if (invalid.status != RunStatus::invalid_input || !invalid.failure || invalid.fields.count != 0) {
        return EXIT_FAILURE;
    }

    std::puts("PASS public configuration, execution, status and final fields");
    return EXIT_SUCCESS;
}
