/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_INITIAL_H
#define NSCOUETTE_INITIAL_H

#include "control.h"
#include "fields.h"

namespace nscouette {

double ns_couette_b(const struct ns_control &config);
double ns_couette_velocity(const struct ns_control &config, double r);
[[nodiscard]] int ns_initial_flow(const struct ns_control &config, const Grid &grid,
                    Fields &fields);

} // namespace nscouette

#endif
