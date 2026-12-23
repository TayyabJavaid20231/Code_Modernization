/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_SNAPSHOT_H
#define NSCOUETTE_SNAPSHOT_H

#include "control.h"
#include "fft.h"
#include "fields.h"

namespace nscouette {

[[nodiscard]] int ns_snapshot_write(Fft &fft, const struct ns_control &config,
                      const Grid &grid, const Fields &fields,
                      int32_t step, double time);

} // namespace nscouette

#endif
