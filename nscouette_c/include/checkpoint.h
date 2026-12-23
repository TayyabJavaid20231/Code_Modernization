/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_CHECKPOINT_H
#define NSCOUETTE_CHECKPOINT_H

#include "control.h"
#include "fields.h"

int ns_load_checkpoint(struct ns_control *config, const struct nscouette_grid *grid,
                       struct ns_fields *fields, struct ns_restart *record);
int ns_save_checkpoint(const struct ns_control *config, const struct nscouette_grid *grid,
                       const struct ns_fields *fields, int32_t step, double time, double dt,
                       bool final);

#endif
