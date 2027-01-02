/***************************************************************************
 *            nc_halo_cm_prior.h
 *
 *  Fri Jan 01 22:30:00 2027
 *  Copyright  2027  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_halo_cm_prior.h
 * Copyright (C) 2027 Sandro Dias Pinto Vitenti <vitenti@uel.br>
 *
 * numcosmo is free software: you can redistribute it and/or modify it
 * under the terms of the GNU General Public License as published by the
 * Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * numcosmo is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef _NC_HALO_CM_PRIOR_H_
#define _NC_HALO_CM_PRIOR_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/ncm/fit/ncm_prior.h>
#include <numcosmo/nc/lss/halo/nc_halo_mass_summary.h>

G_BEGIN_DECLS

#define NC_TYPE_HALO_CM_PRIOR (nc_halo_cm_prior_get_type ())

G_DECLARE_FINAL_TYPE (NcHaloCMPrior, nc_halo_cm_prior, NC, HALO_CM_PRIOR, NcmPrior)

NcHaloCMPrior *nc_halo_cm_prior_new (NcHaloMassSummary * relation, const gdouble sigma_log10c);
NcHaloCMPrior *nc_halo_cm_prior_ref (NcHaloCMPrior *cmp);

void nc_halo_cm_prior_free (NcHaloCMPrior *cmp);
void nc_halo_cm_prior_clear (NcHaloCMPrior **cmp);

NcHaloMassSummary *nc_halo_cm_prior_peek_relation (NcHaloCMPrior *cmp);
gdouble nc_halo_cm_prior_get_sigma_log10c (NcHaloCMPrior *cmp);

G_END_DECLS

#endif /* _NC_HALO_CM_PRIOR_H_ */

