/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_CHECKPOINT_H
#define NSCOUETTE_CHECKPOINT_H

#include "control.h"
#include "fields.h"

namespace nscouette {

[[nodiscard]] int ns_load_checkpoint(struct ns_control &config, const Grid &grid,
                       Fields &fields, struct ns_restart &record);
[[nodiscard]] int ns_save_checkpoint(const struct ns_control &config, const Grid &grid,
                       const Fields &fields, int32_t step, double time, double dt,
                       bool final);

} // namespace nscouette

#endif
