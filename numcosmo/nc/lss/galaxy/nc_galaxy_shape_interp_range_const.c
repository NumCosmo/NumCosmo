/***************************************************************************
 *            nc_galaxy_shape_interp_range_const.c
 *
 *  Thu December 31 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_galaxy_shape_interp_range_const.c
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
 * NcGalaxyShapeInterpRangeConst:
 *
 * The same range for the interpolant of every galaxy.
 *
 * A #NcGalaxyShapeInterpRange whose nc_galaxy_shape_interp_range_eval() returns
 * #NcGalaxyShapeInterpRangeConst:g-max for every galaxy.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/galaxy/nc_galaxy_shape_interp_range_const.h"

struct _NcGalaxyShapeInterpRangeConst
{
  /*< private >*/
  NcGalaxyShapeInterpRange parent_instance;
  gdouble g_max;
};

enum
{
  PROP_0,
  PROP_G_MAX,
};

G_DEFINE_TYPE (NcGalaxyShapeInterpRangeConst, nc_galaxy_shape_interp_range_const, NC_TYPE_GALAXY_SHAPE_INTERP_RANGE)

static void
nc_galaxy_shape_interp_range_const_init (NcGalaxyShapeInterpRangeConst *rconst)
{
  rconst->g_max = 0.0;
}

static void
_nc_galaxy_shape_interp_range_const_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcGalaxyShapeInterpRangeConst *rconst = NC_GALAXY_SHAPE_INTERP_RANGE_CONST (object);

  switch (prop_id)
  {
    case PROP_G_MAX:
      nc_galaxy_shape_interp_range_const_set_g_max (rconst, g_value_get_double (value));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shape_interp_range_const_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcGalaxyShapeInterpRangeConst *rconst = NC_GALAXY_SHAPE_INTERP_RANGE_CONST (object);

  switch (prop_id)
  {
    case PROP_G_MAX:
      g_value_set_double (value, nc_galaxy_shape_interp_range_const_get_g_max (rconst));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static gdouble _nc_galaxy_shape_interp_range_const_eval (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl, NcGalaxyRedshiftFactor *zf, NcGalaxyPositionFactorData *pos_data, NcGalaxyRedshiftFactorData *z_data, NcGalaxyHaloWLData *h_data, NcGalaxyShapeFactorData *s_data);

static void
nc_galaxy_shape_interp_range_const_class_init (NcGalaxyShapeInterpRangeConstClass *klass)
{
  GObjectClass *object_class                 = G_OBJECT_CLASS (klass);
  NcGalaxyShapeInterpRangeClass *range_class = NC_GALAXY_SHAPE_INTERP_RANGE_CLASS (klass);

  object_class->set_property = &_nc_galaxy_shape_interp_range_const_set_property;
  object_class->get_property = &_nc_galaxy_shape_interp_range_const_get_property;

  /**
   * NcGalaxyShapeInterpRangeConst:g-max:
   *
   * The value $g_\star$ of every galaxy.
   */
  g_object_class_install_property (object_class,
                                   PROP_G_MAX,
                                   g_param_spec_double ("g-max",
                                                        "g max",
                                                        "Largest |g| the interpolant of every galaxy must cover",
                                                        G_MINDOUBLE, G_MAXDOUBLE, 0.3,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_STRINGS));

  range_class->eval = &_nc_galaxy_shape_interp_range_const_eval;
}

static gdouble
_nc_galaxy_shape_interp_range_const_eval (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl, NcGalaxyRedshiftFactor *zf, NcGalaxyPositionFactorData *pos_data, NcGalaxyRedshiftFactorData *z_data, NcGalaxyHaloWLData *h_data, NcGalaxyShapeFactorData *s_data)
{
  NcGalaxyShapeInterpRangeConst *rconst = NC_GALAXY_SHAPE_INTERP_RANGE_CONST (range);

  return rconst->g_max;
}

/**
 * nc_galaxy_shape_interp_range_const_new:
 * @g_max: the value $g_\star > 0$ of every galaxy
 *
 * Creates a range that gives @g_max to every galaxy.
 *
 * Returns: (transfer full): a new #NcGalaxyShapeInterpRangeConst.
 */
NcGalaxyShapeInterpRangeConst *
nc_galaxy_shape_interp_range_const_new (const gdouble g_max)
{
  return g_object_new (NC_TYPE_GALAXY_SHAPE_INTERP_RANGE_CONST,
                       "g-max", g_max,
                       NULL);
}

/**
 * nc_galaxy_shape_interp_range_const_ref:
 * @rconst: a #NcGalaxyShapeInterpRangeConst
 *
 * Increases the reference count of @rconst.
 *
 * Returns: (transfer full): @rconst.
 */
NcGalaxyShapeInterpRangeConst *
nc_galaxy_shape_interp_range_const_ref (NcGalaxyShapeInterpRangeConst *rconst)
{
  return g_object_ref (rconst);
}

/**
 * nc_galaxy_shape_interp_range_const_free:
 * @rconst: a #NcGalaxyShapeInterpRangeConst
 *
 * Decreases the reference count of @rconst.
 */
void
nc_galaxy_shape_interp_range_const_free (NcGalaxyShapeInterpRangeConst *rconst)
{
  g_object_unref (rconst);
}

/**
 * nc_galaxy_shape_interp_range_const_clear:
 * @rconst: a #NcGalaxyShapeInterpRangeConst
 *
 * Decreases the reference count of *@rconst when it is not %NULL, and sets *@rconst to
 * %NULL.
 */
void
nc_galaxy_shape_interp_range_const_clear (NcGalaxyShapeInterpRangeConst **rconst)
{
  g_clear_object (rconst);
}

/**
 * nc_galaxy_shape_interp_range_const_set_g_max:
 * @rconst: a #NcGalaxyShapeInterpRangeConst
 * @g_max: the value $g_\star > 0$ of every galaxy
 *
 * Sets #NcGalaxyShapeInterpRangeConst:g-max.
 */
void
nc_galaxy_shape_interp_range_const_set_g_max (NcGalaxyShapeInterpRangeConst *rconst, const gdouble g_max)
{
  g_assert_cmpfloat (g_max, >, 0.0);

  rconst->g_max = g_max;
}

/**
 * nc_galaxy_shape_interp_range_const_get_g_max:
 * @rconst: a #NcGalaxyShapeInterpRangeConst
 *
 * Returns: #NcGalaxyShapeInterpRangeConst:g-max.
 */
gdouble
nc_galaxy_shape_interp_range_const_get_g_max (NcGalaxyShapeInterpRangeConst *rconst)
{
  return rconst->g_max;
}

