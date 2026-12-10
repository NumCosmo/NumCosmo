/***************************************************************************
 *            nc_halo_cm_ludlow16.h
 *
 *  Thu Dec 10 10:41:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_halo_cm_ludlow16.h
 * Copyright (C) 2026 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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
 * with this program. If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef _NC_HALO_CM_LUDLOW16_H_
#define _NC_HALO_CM_LUDLOW16_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/nc/lss/halo/nc_halo_mass_summary.h>
#include <numcosmo/nc/powspec/nc_growth_func.h>
#include <numcosmo/nc/lss/halo/nc_halo_mass_function.h>

G_BEGIN_DECLS

#define NC_TYPE_HALO_CM_LUDLOW16 (nc_halo_cm_ludlow16_get_type ())

G_DECLARE_FINAL_TYPE (NcHaloCMLudlow16, nc_halo_cm_ludlow16, NC, HALO_CM_LUDLOW16, NcHaloMassSummary)

/**
 * NcHaloCMLudlow16SParams:
 * @NC_HALO_CM_LUDLOW16_LOG10M_DELTA: halo mass $\log_{10}(M_\Delta)$
 * @NC_HALO_CM_LUDLOW16_F: progenitor mass threshold $f$, in units of the halo mass
 * @NC_HALO_CM_LUDLOW16_C: ratio $C$ of the mean density inside the scale radius to the
 * critical density at the collapse redshift
 *
 * Parameters of the concentration-mass relation.
 *
 */
typedef enum /*< enum,underscore_name=NC_HALO_CM_LUDLOW16_SPARAMS,prefix=NC_HALO_CM_LUDLOW16 >*/
{
  NC_HALO_CM_LUDLOW16_LOG10M_DELTA,
  NC_HALO_CM_LUDLOW16_F,
  NC_HALO_CM_LUDLOW16_C,
  /* < private > */
  NC_HALO_CM_LUDLOW16_SPARAM_LEN, /*< skip >*/
} NcHaloCMLudlow16SParams;

#define NC_HALO_CM_LUDLOW16_LOCAL_SPARAM_LEN (NC_HALO_CM_LUDLOW16_SPARAM_LEN - 0)

NcHaloCMLudlow16 *nc_halo_cm_ludlow16_new (const NcHaloMassSummaryMassDef mdef, const gdouble Delta, NcHaloMassFunction *mfp, NcGrowthFunc *gf);
NcHaloCMLudlow16 *nc_halo_cm_ludlow16_ref (NcHaloCMLudlow16 *hcml);

void nc_halo_cm_ludlow16_free (NcHaloCMLudlow16 *hcml);
void nc_halo_cm_ludlow16_clear (NcHaloCMLudlow16 **hcml);

#define NC_HALO_CM_LUDLOW16_DEFAULT_LOG10M_DELTA (log10 (2.0e14))
#define NC_HALO_CM_LUDLOW16_DEFAULT_F (0.02)
#define NC_HALO_CM_LUDLOW16_DEFAULT_C (650.0)
#define NC_HALO_CM_LUDLOW16_DEFAULT_PARAMS_ABSTOL (0.0)

G_END_DECLS

#endif /* _NC_HALO_CM_LUDLOW16_H_ */

