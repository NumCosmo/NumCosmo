/***************************************************************************
 *            nc_galaxy_shape_factor_wtg.h
 *
 *  Thu Nov 26 2026
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * nc_galaxy_shape_factor_wtg.h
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

#ifndef _NC_GALAXY_SHAPE_FACTOR_WTG_H_
#define _NC_GALAXY_SHAPE_FACTOR_WTG_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_shape_factor.h>

G_BEGIN_DECLS

#define NC_TYPE_GALAXY_SHAPE_FACTOR_WTG (nc_galaxy_shape_factor_wtg_get_type ())

G_DECLARE_FINAL_TYPE (NcGalaxyShapeFactorWtG, nc_galaxy_shape_factor_wtg, NC, GALAXY_SHAPE_FACTOR_WTG, NcGalaxyShapeFactor)

NcGalaxyShapeFactorWtG *nc_galaxy_shape_factor_wtg_new (NcGalaxyWLObsEllipConv ellip_conv, gboolean sigma_from_catalog);
NcGalaxyShapeFactorWtG *nc_galaxy_shape_factor_wtg_ref (NcGalaxyShapeFactorWtG *gsfwtg);

void nc_galaxy_shape_factor_wtg_free (NcGalaxyShapeFactorWtG *gsfwtg);
void nc_galaxy_shape_factor_wtg_clear (NcGalaxyShapeFactorWtG **gsfwtg);

gboolean nc_galaxy_shape_factor_wtg_get_sigma_from_catalog (NcGalaxyShapeFactorWtG *gsfwtg);

void nc_galaxy_shape_factor_wtg_data_set_responsivity (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data, const gdouble responsivity);
gdouble nc_galaxy_shape_factor_wtg_data_get_responsivity (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data);
void nc_galaxy_shape_factor_wtg_data_set_e_rms (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data, const gdouble e_rms);
gdouble nc_galaxy_shape_factor_wtg_data_get_e_rms (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data);
gdouble nc_galaxy_shape_factor_wtg_data_get_shear_estimate (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data, const gdouble u_1, const gdouble u_2);

#define NC_GALAXY_SHAPE_FACTOR_WTG_COL_RESPONSIVITY "responsivity"
#define NC_GALAXY_SHAPE_FACTOR_WTG_COL_E_RMS "e_rms"

G_END_DECLS

#endif /* _NC_GALAXY_SHAPE_FACTOR_WTG_H_ */

