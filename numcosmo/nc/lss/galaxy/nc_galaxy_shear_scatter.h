/***************************************************************************
 *            nc_galaxy_shear_scatter.h
 *
 *  Thu Nov 26 2026
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * nc_galaxy_shear_scatter.h
 * Copyright (C) 2026 Caio Lima de Oliveira <caiolimadeoliveira@pm.me>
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

#ifndef _NC_GALAXY_SHEAR_SCATTER_H_
#define _NC_GALAXY_SHEAR_SCATTER_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/ncm/core/ncm_rng.h>
#include <numcosmo/ncm/model/ncm_model.h>
#include <numcosmo/ncm/model/ncm_mset.h>

G_BEGIN_DECLS

#define NC_TYPE_GALAXY_SHEAR_SCATTER (nc_galaxy_shear_scatter_get_type ())

G_DECLARE_FINAL_TYPE (NcGalaxyShearScatter, nc_galaxy_shear_scatter, NC, GALAXY_SHEAR_SCATTER, NcmModel)

/**
 * NcGalaxyShearScatterParams:
 * @NC_GALAXY_SHEAR_SCATTER_SIGMA: the width of the Gaussian core in reduced-shear units.
 * @NC_GALAXY_SHEAR_SCATTER_GAMMA: the half width at half maximum of the Lorentzian wings in reduced-shear units.
 *
 * Parameters of #NcGalaxyShearScatter.
 */
typedef enum /*< enum,underscore_name=NC_GALAXY_SHEAR_SCATTER_PARAMS,prefix=NC_GALAXY_SHEAR_SCATTER >*/
{
  NC_GALAXY_SHEAR_SCATTER_SIGMA = 0,
  NC_GALAXY_SHEAR_SCATTER_GAMMA,
  /* < private > */
  NC_GALAXY_SHEAR_SCATTER_SPARAM_LEN, /*< skip >*/
} NcGalaxyShearScatterParams;

#define NC_GALAXY_SHEAR_SCATTER_DEFAULT_SIGMA (0.25)
#define NC_GALAXY_SHEAR_SCATTER_DEFAULT_GAMMA (0.0)
#define NC_GALAXY_SHEAR_SCATTER_DEFAULT_PARAMS_ABSTOL (0.0)

NCM_MSET_MODEL_DECLARE_ID (nc_galaxy_shear_scatter);

NcGalaxyShearScatter *nc_galaxy_shear_scatter_new (void);
NcGalaxyShearScatter *nc_galaxy_shear_scatter_ref (NcGalaxyShearScatter *gss);
void nc_galaxy_shear_scatter_free (NcGalaxyShearScatter *gss);
void nc_galaxy_shear_scatter_clear (NcGalaxyShearScatter **gss);

void nc_galaxy_shear_scatter_set_include_noise (NcGalaxyShearScatter *gss, gboolean include_noise);
gboolean nc_galaxy_shear_scatter_get_include_noise (NcGalaxyShearScatter *gss);

gdouble nc_galaxy_shear_scatter_get_sigma (NcGalaxyShearScatter *gss);
gdouble nc_galaxy_shear_scatter_get_gamma (NcGalaxyShearScatter *gss);

gdouble nc_galaxy_shear_scatter_eval_ln_p (NcGalaxyShearScatter *gss, const gdouble delta_g, const gdouble var_g);
gdouble nc_galaxy_shear_scatter_eval_p (NcGalaxyShearScatter *gss, const gdouble delta_g, const gdouble var_g);
gdouble nc_galaxy_shear_scatter_gen (NcGalaxyShearScatter *gss, NcmRNG *rng, const gdouble var_g);

G_END_DECLS

#endif /* _NC_GALAXY_SHEAR_SCATTER_H_ */

