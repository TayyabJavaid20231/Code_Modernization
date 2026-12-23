/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef NSCOUETTE_DIAGNOSTICS_H
#define NSCOUETTE_DIAGNOSTICS_H

#include "step.h"

struct ns_diagnostics;
struct ns_diagnostics *ns_diagnostics_open(const struct ns_control *config,
                                           const struct nscouette_grid *grid);
int ns_diagnostics_close(struct ns_diagnostics *diagnostics);
int ns_diagnostics_probe(struct ns_diagnostics *diagnostics, size_t radial, double time,
                         const double *ur, const double *uth, const double *uz);
int ns_diagnostics_energy(struct ns_diagnostics *diagnostics, const struct ns_control *config,
                          const struct nscouette_grid *grid, const struct ns_fields *fields,
                          const struct ns_step *step, double time);
int ns_diagnostics_torque(struct ns_diagnostics *diagnostics, const struct ns_control *config,
                          const struct nscouette_grid *grid, const struct ns_fields *fields,
                          const struct ns_step *step, double time);

#endif
