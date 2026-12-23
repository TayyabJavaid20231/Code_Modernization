/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_NONLINEAR_H
#define NSCOUETTE_NONLINEAR_H

#include "diagnostics.h"

struct ns_nonlinear;
struct ns_nonlinear *ns_nonlinear_create(const struct nscouette_grid *grid);
void ns_nonlinear_destroy(struct ns_nonlinear *work);
int ns_nonlinear_evaluate(struct ns_nonlinear *work, const struct ns_control *config,
                          const struct nscouette_grid *grid, struct ns_fields *fields,
                          const double *radial_derivative, double *cfl,
                          struct ns_diagnostics *probes, double time);
int ns_nonlinear_snapshot(struct ns_nonlinear *work, const struct ns_control *config,
                          const struct nscouette_grid *grid, const struct ns_fields *fields,
                          int32_t step, double time);

#endif
