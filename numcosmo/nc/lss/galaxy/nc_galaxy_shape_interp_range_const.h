/***************************************************************************
 *            nc_galaxy_shape_interp_range_const.h
 *
 *  Thu December 31 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_galaxy_shape_interp_range_const.h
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

#ifndef _NC_GALAXY_SHAPE_INTERP_RANGE_CONST_H_
#define _NC_GALAXY_SHAPE_INTERP_RANGE_CONST_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_shape_interp_range.h>

G_BEGIN_DECLS

#define NC_TYPE_GALAXY_SHAPE_INTERP_RANGE_CONST (nc_galaxy_shape_interp_range_const_get_type ())

G_DECLARE_FINAL_TYPE (NcGalaxyShapeInterpRangeConst, nc_galaxy_shape_interp_range_const, NC, GALAXY_SHAPE_INTERP_RANGE_CONST, NcGalaxyShapeInterpRange)

NcGalaxyShapeInterpRangeConst *nc_galaxy_shape_interp_range_const_new (const gdouble g_max);
NcGalaxyShapeInterpRangeConst *nc_galaxy_shape_interp_range_const_ref (NcGalaxyShapeInterpRangeConst *rconst);
void nc_galaxy_shape_interp_range_const_free (NcGalaxyShapeInterpRangeConst *rconst);
void nc_galaxy_shape_interp_range_const_clear (NcGalaxyShapeInterpRangeConst **rconst);

void nc_galaxy_shape_interp_range_const_set_g_max (NcGalaxyShapeInterpRangeConst *rconst, const gdouble g_max);
gdouble nc_galaxy_shape_interp_range_const_get_g_max (NcGalaxyShapeInterpRangeConst *rconst);

G_END_DECLS

#endif /* _NC_GALAXY_SHAPE_INTERP_RANGE_CONST_H_ */

