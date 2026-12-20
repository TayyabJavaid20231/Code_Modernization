/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_inOut.f90 and mod_vars.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#ifndef NSCOUETTE_CONTROL_H
#define NSCOUETTE_CONTROL_H

#include "params.h"

namespace nscouette {

enum { NS_PERTURBATIONS = 6, NS_BASE_NAME = 40 };

struct ns_control {
    struct runtime_parameters run{};
    double re_i{}, re_o{}, gr{}, pr{};
    int32_t restart{}, runtime{};
    bool ic_tcbf{}, ic_temp{}, ic_pert{};
    std::array<std::array<double, NS_PERTURBATIONS>, 3> ic_p{};
    std::array<char, NS_BASE_NAME + 1> fbase_ic{};
};

struct ns_restart {
    int32_t i_time{}, m_r_ifile{}, m_th_ifile{}, m_z_ifile{};
    double time{}, dt{}, alpha_ifile{};
    std::array<char, NS_BASE_NAME + 1> fbase_ic{};
};

[[nodiscard]] int ns_read_control(FILE *in, struct ns_control &control);
[[nodiscard]] int ns_write_control(FILE *out, const struct ns_control &control);
[[nodiscard]] int ns_read_restart(FILE *in, struct ns_restart &restart);
[[nodiscard]] int ns_write_restart(FILE *out, const struct ns_restart &restart);

} // namespace nscouette

#endif
