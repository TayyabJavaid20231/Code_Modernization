/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_STEP_H
#define NSCOUETTE_STEP_H

#include "control.h"
#include "fields.h"

struct ns_step;

struct ns_step *ns_step_create(const struct nscouette_grid *grid, const struct ns_fields *fields);
void ns_step_destroy(struct ns_step *step);
int ns_step_prepare(struct ns_step *step, const struct nscouette_grid *grid,
                    const struct ns_fields *fields, double dt);
int ns_step_velocity(struct ns_step *step, const struct ns_control *config,
                     const struct nscouette_grid *grid, struct ns_fields *fields,
                     bool predictor, double *correction);
const double *ns_step_dr(const struct ns_step *step);
const double *ns_step_integration_row(const struct ns_step *step);
void ns_band_apply(size_t n, const double *band, const double complex *x, double complex *out);

#endif
