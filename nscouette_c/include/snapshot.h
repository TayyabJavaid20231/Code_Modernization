/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_SNAPSHOT_H
#define NSCOUETTE_SNAPSHOT_H

#include "control.h"
#include "fft.h"
#include "fields.h"

int ns_snapshot_write(struct nscouette_fft *fft, const struct ns_control *config,
                      const struct nscouette_grid *grid, const struct ns_fields *fields,
                      int32_t step, double time);

#endif
