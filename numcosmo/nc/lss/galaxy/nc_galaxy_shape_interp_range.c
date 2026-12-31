/***************************************************************************
 *            nc_galaxy_shape_interp_range.c
 *
 *  Thu December 31 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_galaxy_shape_interp_range.c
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

/**
 * NcGalaxyShapeInterpRange:
 *
 * The range of the interpolant of $\ln P(\epsilon_\mathrm{obs} \mid g)$ of each galaxy.
 *
 * A #NcGalaxyShapeInterp covers the shears $|g| \le g_\mathrm{max}$ and a shear above it
 * is evaluated by the integral, so $g_\mathrm{max}$ changes the time of a build and of a
 * fit, not the likelihood beyond the tolerance of the interpolant. An object of this class
 * gives, for each galaxy, $g_\star$, the largest $|g|$ its interpolant must cover, shear
 * calibration included. The build of the interpolants of a catalog calls
 * nc_galaxy_shape_interp_range_prepare() once and nc_galaxy_shape_interp_range_eval() once
 * per galaxy, one call at a time, and builds each interpolant up to the smaller of
 * $g_\star$ and #NcGalaxyShapeFactorSpectral:interp-g-max. The value $+\infty$ sets no
 * bound. An object keeps no reference to the models it receives and is used by the build
 * only: a fit does not call it.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/galaxy/nc_galaxy_shape_interp_range.h"

G_DEFINE_ABSTRACT_TYPE (NcGalaxyShapeInterpRange, nc_galaxy_shape_interp_range, G_TYPE_OBJECT)

static void
nc_galaxy_shape_interp_range_init (NcGalaxyShapeInterpRange *range)
{
}

static void _nc_galaxy_shape_interp_range_prepare (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl);

/* LCOV_EXCL_START */
static gdouble
_nc_galaxy_shape_interp_range_eval (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl, NcGalaxyRedshiftFactor *zf, NcGalaxyPositionFactorData *pos_data, NcGalaxyRedshiftFactorData *z_data, NcGalaxyHaloWLData *h_data, NcGalaxyShapeFactorData *s_data)
{
  g_error ("nc_galaxy_shape_interp_range_eval: method eval not implemented by %s.", G_OBJECT_TYPE_NAME (range));

  return 0.0;
}

/* LCOV_EXCL_STOP */

static void
nc_galaxy_shape_interp_range_class_init (NcGalaxyShapeInterpRangeClass *klass)
{
  klass->prepare = &_nc_galaxy_shape_interp_range_prepare;
  klass->eval    = &_nc_galaxy_shape_interp_range_eval;
}

/* The default prepare: nothing is shared by the galaxies */
static void
_nc_galaxy_shape_interp_range_prepare (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl)
{
}

/**
 * nc_galaxy_shape_interp_range_ref:
 * @range: a #NcGalaxyShapeInterpRange
 *
 * Increases the reference count of @range.
 *
 * Returns: (transfer full): @range.
 */
NcGalaxyShapeInterpRange *
nc_galaxy_shape_interp_range_ref (NcGalaxyShapeInterpRange *range)
{
  return g_object_ref (range);
}

/**
 * nc_galaxy_shape_interp_range_free:
 * @range: a #NcGalaxyShapeInterpRange
 *
 * Decreases the reference count of @range.
 */
void
nc_galaxy_shape_interp_range_free (NcGalaxyShapeInterpRange *range)
{
  g_object_unref (range);
}

/**
 * nc_galaxy_shape_interp_range_clear:
 * @range: a #NcGalaxyShapeInterpRange
 *
 * Decreases the reference count of *@range when it is not %NULL, and sets *@range to %NULL.
 */
void
nc_galaxy_shape_interp_range_clear (NcGalaxyShapeInterpRange **range)
{
  g_clear_object (range);
}

/**
 * nc_galaxy_shape_interp_range_prepare: (virtual prepare)
 * @range: a #NcGalaxyShapeInterpRange
 * @mset: a #NcmMSet
 * @hwl: the #NcGalaxyHaloWL of the galaxies, prepared with @mset
 *
 * Once per build, computes what the galaxies share, from the models of @mset and their
 * parameter limits. No model is kept.
 */
void
nc_galaxy_shape_interp_range_prepare (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl)
{
  NC_GALAXY_SHAPE_INTERP_RANGE_GET_CLASS (range)->prepare (range, mset, hwl);
}

/**
 * nc_galaxy_shape_interp_range_eval: (virtual eval)
 * @range: a #NcGalaxyShapeInterpRange
 * @mset: the #NcmMSet of the last nc_galaxy_shape_interp_range_prepare()
 * @hwl: the #NcGalaxyHaloWL of that call
 * @zf: the #NcGalaxyRedshiftFactor of the galaxy
 * @pos_data: the position data of the galaxy
 * @z_data: the redshift data of the galaxy
 * @h_data: the halo data of the galaxy, with its radius set
 * @s_data: the shape data of the galaxy
 *
 * Computes $g_\star$ of one galaxy, the largest $|g|$ its interpolant must cover, with the
 * shear calibration of @s_data applied. Calls on the same object must not run in parallel.
 *
 * Returns: $g_\star > 0$, or $+\infty$ for no bound.
 */
gdouble
nc_galaxy_shape_interp_range_eval (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl, NcGalaxyRedshiftFactor *zf, NcGalaxyPositionFactorData *pos_data, NcGalaxyRedshiftFactorData *z_data, NcGalaxyHaloWLData *h_data, NcGalaxyShapeFactorData *s_data)
{
  return NC_GALAXY_SHAPE_INTERP_RANGE_GET_CLASS (range)->eval (range, mset, hwl, zf, pos_data, z_data, h_data, s_data);
}

