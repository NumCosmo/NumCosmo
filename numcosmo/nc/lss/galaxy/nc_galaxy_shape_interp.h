/***************************************************************************
 *            nc_galaxy_shape_interp.h
 *
 *  Thu December 31 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_galaxy_shape_interp.h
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
 * with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef _NC_GALAXY_SHAPE_INTERP_H_
#define _NC_GALAXY_SHAPE_INTERP_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/ncm/algebra/ncm_spectral_tensor.h>

G_BEGIN_DECLS

#define NC_TYPE_GALAXY_SHAPE_INTERP (nc_galaxy_shape_interp_get_type ())

G_DECLARE_FINAL_TYPE (NcGalaxyShapeInterp, nc_galaxy_shape_interp, NC, GALAXY_SHAPE_INTERP, GObject)

NcGalaxyShapeInterp *nc_galaxy_shape_interp_new (NcmSpectralTensor * tensor, const gdouble center, const gdouble frame_cos, const gdouble frame_sin);
NcGalaxyShapeInterp *nc_galaxy_shape_interp_ref (NcGalaxyShapeInterp *gsi);
void nc_galaxy_shape_interp_free (NcGalaxyShapeInterp *gsi);
void nc_galaxy_shape_interp_clear (NcGalaxyShapeInterp **gsi);

NcmSpectralTensor *nc_galaxy_shape_interp_peek_tensor (NcGalaxyShapeInterp *gsi);
gdouble nc_galaxy_shape_interp_get_g_max (NcGalaxyShapeInterp *gsi);
guint nc_galaxy_shape_interp_get_n_pop (NcGalaxyShapeInterp *gsi);
void nc_galaxy_shape_interp_get_pop_range (NcGalaxyShapeInterp *gsi, const guint i, gdouble *lb, gdouble *ub);
gboolean nc_galaxy_shape_interp_in_range (NcGalaxyShapeInterp *gsi, const gdouble g_1, const gdouble g_2);

gdouble nc_galaxy_shape_interp_eval (NcGalaxyShapeInterp *gsi, const gdouble g_1, const gdouble g_2, GArray *pop);
void nc_galaxy_shape_interp_eval_array (NcGalaxyShapeInterp *gsi, GArray *g, GArray *pop, GArray *work, GArray **ln_P);

G_END_DECLS

#endif /* _NC_GALAXY_SHAPE_INTERP_H_ */

