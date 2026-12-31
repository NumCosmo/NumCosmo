/***************************************************************************
 *            nc_galaxy_shape_interp_range.h
 *
 *  Thu December 31 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_galaxy_shape_interp_range.h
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

#ifndef _NC_GALAXY_SHAPE_INTERP_RANGE_H_
#define _NC_GALAXY_SHAPE_INTERP_RANGE_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/ncm/model/ncm_mset.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_halo_wl.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_position_factor.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_redshift_factor.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_shape_factor.h>

G_BEGIN_DECLS

#define NC_TYPE_GALAXY_SHAPE_INTERP_RANGE (nc_galaxy_shape_interp_range_get_type ())

G_DECLARE_DERIVABLE_TYPE (NcGalaxyShapeInterpRange, nc_galaxy_shape_interp_range, NC, GALAXY_SHAPE_INTERP_RANGE, GObject)

struct _NcGalaxyShapeInterpRangeClass
{
  /*< private >*/
  GObjectClass parent_class;

  void (*prepare) (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl);
  gdouble (*eval) (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl, NcGalaxyRedshiftFactor *zf, NcGalaxyPositionFactorData *pos_data, NcGalaxyRedshiftFactorData *z_data, NcGalaxyHaloWLData *h_data, NcGalaxyShapeFactorData *s_data);

  /* Padding to allow adding up to 16 more virtual functions without breaking ABI. */
  gpointer padding[16];
};

NcGalaxyShapeInterpRange *nc_galaxy_shape_interp_range_ref (NcGalaxyShapeInterpRange *range);
void nc_galaxy_shape_interp_range_free (NcGalaxyShapeInterpRange *range);
void nc_galaxy_shape_interp_range_clear (NcGalaxyShapeInterpRange **range);

void nc_galaxy_shape_interp_range_prepare (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl);
gdouble nc_galaxy_shape_interp_range_eval (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl, NcGalaxyRedshiftFactor *zf, NcGalaxyPositionFactorData *pos_data, NcGalaxyRedshiftFactorData *z_data, NcGalaxyHaloWLData *h_data, NcGalaxyShapeFactorData *s_data);

G_END_DECLS

#endif /* _NC_GALAXY_SHAPE_INTERP_RANGE_H_ */

