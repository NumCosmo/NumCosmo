/***************************************************************************
 *            nc_galaxy_shape_interp_range_halo.c
 *
 *  Thu December 31 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * nc_galaxy_shape_interp_range_halo.c
 * Copyright (C) 2026 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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
 * with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

/**
 * NcGalaxyShapeInterpRangeHalo:
 *
 * The range of the interpolant of each galaxy from the largest shear of a halo.
 *
 * A #NcGalaxyShapeInterpRange that gives each galaxy the largest $|g|$ of the halo of the
 * model set over the limits of its free parameters,
 * $$
 * g_\star = |1 + m| \, |g_t| + |c| ,
 * $$
 * where $m$ and $c$ are the shear calibration of the galaxy and $|g_t|$ is the reduced
 * tangential shear at the smallest projected radius of the galaxy over the limits of the
 * halo center, at the upper end of the redshift support of the galaxy, at the upper limit
 * of the mass, and at the largest value over #NcGalaxyShapeInterpRangeHalo:n-cdelta values
 * of the concentration between its limits. A parameter that is not free stays at its value.
 * The free parameters it supports are the right ascension and the declination of
 * #NcHaloPosition, `log10MDelta` and `cDelta` of #NcHaloMassSummary and those of
 * #NcGalaxyShapePop.
 *
 * At a fixed radius $|g_t|$ grows with the concentration near the halo and decreases far
 * from it, so its largest value may be between two of the values of the concentration, and
 * $g_\star$ is then below the largest $|g|$ by a small amount: a relative $6 \times 10^{-6}$
 * for 17 values between 2 and 8 in `test_nc_galaxy_shape_interp_range.c`. A shear above the
 * range of an interpolant is evaluated by the integral.
 *
 * The smallest radius and the upper limit of the mass give the largest $|g_t|$ when it
 * decreases with the radius and grows with the mass, as for the NFW and Hernquist profiles
 * while the convergence is below 1. The $|g_t|$ of an Einasto profile grows with the radius
 * below a radius of the order of 0.1 Mpc: a galaxy whose smallest radius is below it may
 * have shears above $g_\star$.
 *
 * The value is $+\infty$, no bound, in four cases: another parameter is free; the
 * convergence is not below 1 at that radius for one of the concentrations; the smallest
 * radius is zero, the galaxy being inside the limits of the center; the upper end of the
 * redshift support is not finite or not behind the lens.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/galaxy/nc_galaxy_shape_interp_range_halo.h"
#include "nc/lss/galaxy/nc_galaxy_shape_pop.h"
#include "nc/lss/halo/nc_halo_position.h"
#include "nc/lss/halo/nc_halo_density_profile.h"
#include "nc/lss/halo/nc_halo_mass_summary.h"
#include "nc/lss/wl/nc_wl_surface_mass_density.h"
#include "ncm/core/ncm_serialize.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <math.h>
#include <gsl/gsl_math.h>
#endif /* NUMCOSMO_GIR_SCAN */

struct _NcGalaxyShapeInterpRangeHalo
{
  /*< private >*/
  NcGalaxyShapeInterpRange parent_instance;
  guint n_cdelta;

  /* Set by prepare: the profile at the upper limit of the mass and the limits of the center and of cDelta */
  NcHaloDensityProfile *dp_box;
  gboolean holds;      /* only supported parameters are free */
  gboolean center_box; /* the right ascension or the declination is free */
  gdouble box_ra_c;    /* center and half width of the right ascensions, in degrees */
  gdouble box_ra_hw;
  gdouble box_dec_lo;
  gdouble box_dec_hi;
  gboolean c_box; /* cDelta is free */
  guint c_idx;
  gdouble c_lo;
  gdouble c_hi;
};

enum
{
  PROP_0,
  PROP_N_CDELTA,
};

G_DEFINE_TYPE (NcGalaxyShapeInterpRangeHalo, nc_galaxy_shape_interp_range_halo, NC_TYPE_GALAXY_SHAPE_INTERP_RANGE)

static void
nc_galaxy_shape_interp_range_halo_init (NcGalaxyShapeInterpRangeHalo *rhalo)
{
  rhalo->n_cdelta   = 0;
  rhalo->dp_box     = NULL;
  rhalo->holds      = FALSE;
  rhalo->center_box = FALSE;
  rhalo->box_ra_c   = 0.0;
  rhalo->box_ra_hw  = 0.0;
  rhalo->box_dec_lo = 0.0;
  rhalo->box_dec_hi = 0.0;
  rhalo->c_box      = FALSE;
  rhalo->c_idx      = 0;
  rhalo->c_lo       = 0.0;
  rhalo->c_hi       = 0.0;
}

static void
_nc_galaxy_shape_interp_range_halo_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcGalaxyShapeInterpRangeHalo *rhalo = NC_GALAXY_SHAPE_INTERP_RANGE_HALO (object);

  switch (prop_id)
  {
    case PROP_N_CDELTA:
      nc_galaxy_shape_interp_range_halo_set_n_cdelta (rhalo, g_value_get_uint (value));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shape_interp_range_halo_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcGalaxyShapeInterpRangeHalo *rhalo = NC_GALAXY_SHAPE_INTERP_RANGE_HALO (object);

  switch (prop_id)
  {
    case PROP_N_CDELTA:
      g_value_set_uint (value, nc_galaxy_shape_interp_range_halo_get_n_cdelta (rhalo));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shape_interp_range_halo_dispose (GObject *object)
{
  NcGalaxyShapeInterpRangeHalo *rhalo = NC_GALAXY_SHAPE_INTERP_RANGE_HALO (object);

  nc_halo_density_profile_clear (&rhalo->dp_box);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_galaxy_shape_interp_range_halo_parent_class)->dispose (object);
}

static void _nc_galaxy_shape_interp_range_halo_prepare (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl);
static gdouble _nc_galaxy_shape_interp_range_halo_eval (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl, NcGalaxyRedshiftFactor *zf, NcGalaxyPositionFactorData *pos_data, NcGalaxyRedshiftFactorData *z_data, NcGalaxyHaloWLData *h_data, NcGalaxyShapeFactorData *s_data);

static void
nc_galaxy_shape_interp_range_halo_class_init (NcGalaxyShapeInterpRangeHaloClass *klass)
{
  GObjectClass *object_class                 = G_OBJECT_CLASS (klass);
  NcGalaxyShapeInterpRangeClass *range_class = NC_GALAXY_SHAPE_INTERP_RANGE_CLASS (klass);

  object_class->set_property = &_nc_galaxy_shape_interp_range_halo_set_property;
  object_class->get_property = &_nc_galaxy_shape_interp_range_halo_get_property;
  object_class->dispose      = &_nc_galaxy_shape_interp_range_halo_dispose;

  /**
   * NcGalaxyShapeInterpRangeHalo:n-cdelta:
   *
   * The number of values of a free `cDelta` at which $|g_t|$ is evaluated: its two limits
   * and the values between them, at equal steps of $\ln c_\Delta$.
   */
  g_object_class_install_property (object_class,
                                   PROP_N_CDELTA,
                                   g_param_spec_uint ("n-cdelta",
                                                      "Number of cDelta values",
                                                      "Number of values of a free cDelta between its limits",
                                                      2, G_MAXUINT, 17,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_STRINGS));

  range_class->prepare = &_nc_galaxy_shape_interp_range_halo_prepare;
  range_class->eval    = &_nc_galaxy_shape_interp_range_halo_eval;
}

static gboolean _nc_galaxy_shape_interp_range_halo_free_params_supported (NcmMSet *mset);

/*
 * Copies the density profile of mset and sets the copy at the upper limit of a free mass,
 * and records the limits of a free halo center and of a free cDelta and whether every free
 * parameter of mset is supported. A mass summary without a parameter log10MDelta or cDelta
 * keeps the values of the copy.
 */
static void
_nc_galaxy_shape_interp_range_halo_prepare (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl)
{
  NcGalaxyShapeInterpRangeHalo *rhalo = NC_GALAXY_SHAPE_INTERP_RANGE_HALO (range);
  NcHICosmo *cosmo                    = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));
  NcmModel *hp                        = ncm_mset_peek (mset, nc_halo_position_id ());
  NcmModel *dp                        = ncm_mset_peek (mset, nc_halo_density_profile_id ());
  NcWLSurfaceMassDensity *smd         = NC_WL_SURFACE_MASS_DENSITY (ncm_mset_peek (mset, nc_wl_surface_mass_density_id ()));
  NcmSerialize *ser                   = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  GError *error                       = NULL;
  NcmModel *hms;
  guint idx;

  if ((cosmo == NULL) || (hp == NULL) || (dp == NULL) || (smd == NULL))
    g_error ("nc_galaxy_shape_interp_range_halo_prepare: the model set lacks a NcHICosmo, a NcHaloPosition, "
             "a NcHaloDensityProfile or a NcWLSurfaceMassDensity.");

  nc_wl_surface_mass_density_prepare_if_needed (smd, cosmo);

  nc_halo_density_profile_clear (&rhalo->dp_box);
  rhalo->dp_box = NC_HALO_DENSITY_PROFILE (ncm_model_dup (dp, ser));
  ncm_serialize_free (ser);

  hms          = NCM_MODEL (nc_halo_density_profile_peek_mass_summary (rhalo->dp_box));
  rhalo->holds = _nc_galaxy_shape_interp_range_halo_free_params_supported (mset);

  /* The parameters are found by name: they differ between the classes of NcHaloMassSummary */
  if (ncm_model_param_index_from_name (hms, "log10MDelta", &idx, &error) && (ncm_model_param_get_ftype (hms, idx) == NCM_PARAM_TYPE_FREE))
    ncm_model_param_set (hms, idx, ncm_model_param_get_upper_bound (hms, idx));

  g_clear_error (&error);

  rhalo->c_box = ncm_model_param_index_from_name (hms, "cDelta", &rhalo->c_idx, &error) &&
                 (ncm_model_param_get_ftype (hms, rhalo->c_idx) == NCM_PARAM_TYPE_FREE);
  g_clear_error (&error);

  if (rhalo->c_box)
  {
    rhalo->c_lo = ncm_model_param_get_lower_bound (hms, rhalo->c_idx);
    rhalo->c_hi = ncm_model_param_get_upper_bound (hms, rhalo->c_idx);

    if (!(rhalo->c_lo > 0.0) || !(rhalo->c_hi > rhalo->c_lo))
      g_error ("nc_galaxy_shape_interp_range_halo_prepare: the limits [% 22.15g, % 22.15g] of the free cDelta "
               "are not positive and increasing.", rhalo->c_lo, rhalo->c_hi);
  }

  {
    const gboolean ra_free  = (ncm_model_param_get_ftype (hp, NC_HALO_POSITION_RA) == NCM_PARAM_TYPE_FREE);
    const gboolean dec_free = (ncm_model_param_get_ftype (hp, NC_HALO_POSITION_DEC) == NCM_PARAM_TYPE_FREE);
    const gdouble ra        = ncm_model_param_get (hp, NC_HALO_POSITION_RA);
    const gdouble dec       = ncm_model_param_get (hp, NC_HALO_POSITION_DEC);
    const gdouble ra_lo     = ra_free ? ncm_model_param_get_lower_bound (hp, NC_HALO_POSITION_RA) : ra;
    const gdouble ra_hi     = ra_free ? ncm_model_param_get_upper_bound (hp, NC_HALO_POSITION_RA) : ra;
    const gdouble dec_lo    = dec_free ? ncm_model_param_get_lower_bound (hp, NC_HALO_POSITION_DEC) : dec;
    const gdouble dec_hi    = dec_free ? ncm_model_param_get_upper_bound (hp, NC_HALO_POSITION_DEC) : dec;

    rhalo->center_box = ra_free || dec_free;
    rhalo->box_ra_c   = 0.5 * (ra_lo + ra_hi);
    rhalo->box_ra_hw  = 0.5 * (ra_hi - ra_lo);
    rhalo->box_dec_lo = dec_lo;
    rhalo->box_dec_hi = dec_hi;
  }
}

/*
 * Whether every free parameter of mset is one the bound covers: the right ascension and
 * the declination of NcHaloPosition, log10MDelta and cDelta of NcHaloMassSummary, and the
 * parameters of NcGalaxyShapePop, which do not change the shear. The parameters are read
 * from the models, not from the free-parameter map, which the caller may not have prepared.
 */
static gboolean
_nc_galaxy_shape_interp_range_halo_free_params_supported (NcmMSet *mset)
{
  const guint n_models = ncm_mset_nmodels (mset);
  guint i, pid;

  for (i = 0; i < n_models; i++)
  {
    NcmModel *model = ncm_mset_peek (mset, ncm_mset_get_mid_array_pos (mset, i));
    const guint len = ncm_model_len (model);

    if (NC_IS_GALAXY_SHAPE_POP (model))
      continue;

    for (pid = 0; pid < len; pid++)
    {
      if (ncm_model_param_get_ftype (model, pid) != NCM_PARAM_TYPE_FREE)
        continue;

      if (NC_IS_HALO_POSITION (model) && ((pid == NC_HALO_POSITION_RA) || (pid == NC_HALO_POSITION_DEC)))
        continue;

      if (NC_IS_HALO_MASS_SUMMARY (model))
      {
        const gchar *name = ncm_model_param_name (model, pid);

        if ((g_strcmp0 (name, "log10MDelta") == 0) || (g_strcmp0 (name, "cDelta") == 0))
          continue;
      }

      return FALSE;
    }
  }

  return TRUE;
}

static gdouble _nc_galaxy_shape_interp_range_halo_box_min_angle (NcGalaxyShapeInterpRangeHalo *rhalo, const gdouble ra, const gdouble dec);

/*
 * The bound of |g| = |(1 + m) g_t e^{2 i phi} + c| of the galaxy, |1 + m| |g_t| + |c|, with
 * |g_t| of the profile of prepare at the smallest radius of the galaxy, at the upper end of
 * its redshift support and at the largest value over the values of cDelta. At a fixed
 * radius and concentration the convergence and the shear grow with the mass and with the
 * source redshift while the convergence is below 1, and they decrease with the radius.
 */
static gdouble
_nc_galaxy_shape_interp_range_halo_eval (NcGalaxyShapeInterpRange *range, NcmMSet *mset, NcGalaxyHaloWL *hwl, NcGalaxyRedshiftFactor *zf, NcGalaxyPositionFactorData *pos_data, NcGalaxyRedshiftFactorData *z_data, NcGalaxyHaloWLData *h_data, NcGalaxyShapeFactorData *s_data)
{
  NcGalaxyShapeInterpRangeHalo *rhalo = NC_GALAXY_SHAPE_INTERP_RANGE_HALO (range);
  NcHICosmo *cosmo                    = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));
  NcWLSurfaceMassDensity *smd         = NC_WL_SURFACE_MASS_DENSITY (ncm_mset_peek (mset, nc_wl_surface_mass_density_id ()));
  const gdouble z_cl                  = nc_wl_cluster_lens_get_z_cl (nc_galaxy_halo_wl_peek_lens (hwl));
  const guint n_c                     = rhalo->c_box ? rhalo->n_cdelta : 1;
  gdouble g_t                         = 0.0;
  gdouble z_lo, z_hi, R_min;
  guint k;

  if (!rhalo->holds)
    return GSL_POSINF;

  nc_galaxy_redshift_factor_get_integ_lim (zf, mset, z_data, &z_lo, &z_hi);

  if (!gsl_finite (z_hi) || !(z_hi > z_cl))
    return GSL_POSINF;

  if (rhalo->center_box)
    R_min = nc_galaxy_halo_wl_projected_radius (hwl, _nc_galaxy_shape_interp_range_halo_box_min_angle (rhalo, pos_data->ra, pos_data->dec));
  else
    R_min = nc_galaxy_halo_wl_data_get_radius (h_data);

  if (!(R_min > 0.0))
    return GSL_POSINF;

  for (k = 0; k < n_c; k++)
  {
    gdouble kappa, g_t_k;

    if (rhalo->c_box)
    {
      const gdouble ln_c = log (rhalo->c_lo) + (log (rhalo->c_hi) - log (rhalo->c_lo)) * k / (n_c - 1.0);
      const gdouble c    = (k == 0) ? rhalo->c_lo : ((k + 1 == n_c) ? rhalo->c_hi : exp (ln_c));

      ncm_model_param_set (NCM_MODEL (nc_halo_density_profile_peek_mass_summary (rhalo->dp_box)), rhalo->c_idx, c);
    }

    kappa = nc_wl_surface_mass_density_convergence (smd, rhalo->dp_box, cosmo, R_min, z_hi, z_cl, z_cl);
    g_t_k = fabs (nc_wl_surface_mass_density_reduced_shear (smd, rhalo->dp_box, cosmo, R_min, z_hi, z_cl, z_cl));

    if (!gsl_finite (kappa) || !gsl_finite (g_t_k) || !(kappa < 1.0))
      return GSL_POSINF;

    g_t = GSL_MAX (g_t, g_t_k);
  }

  return fabs (1.0 + s_data->m) * g_t + hypot (s_data->c1, s_data->c2);
}

/*
 * The smallest angle, in radians, between the direction (ra, dec), in degrees, and the
 * limits of the halo center. With ra inside the right ascensions of the limits (modulo 360)
 * the nearest point is on the meridian of the galaxy, at its declination clamped to the
 * limits. Otherwise it is on the nearer edge meridian, a great circle, at the declination
 * that maximizes sin (dec) sin (d) + cos (dec) cos (d) cos (Delta), Delta the difference
 * of right ascension: d = atan2 (sin (dec), cos (dec) cos (Delta)), clamped to the limits.
 */
static gdouble
_nc_galaxy_shape_interp_range_halo_box_min_angle (NcGalaxyShapeInterpRangeHalo *rhalo, const gdouble ra, const gdouble dec)
{
  const gdouble d_ra = fabs (remainder (ra - rhalo->box_ra_c, 360.0));
  const gdouble dr   = dec * M_PI / 180.0;

  if (d_ra <= rhalo->box_ra_hw)
  {
    const gdouble d = CLAMP (dec, rhalo->box_dec_lo, rhalo->box_dec_hi);

    return fabs (dec - d) * M_PI / 180.0;
  }
  else
  {
    const gdouble Delta = (d_ra - rhalo->box_ra_hw) * M_PI / 180.0;
    const gdouble d_opt = atan2 (sin (dr), cos (dr) * cos (Delta)) * 180.0 / M_PI;
    const gdouble d     = CLAMP (d_opt, rhalo->box_dec_lo, rhalo->box_dec_hi) * M_PI / 180.0;
    const gdouble h     = gsl_pow_2 (sin (0.5 * (dr - d))) + cos (dr) * cos (d) * gsl_pow_2 (sin (0.5 * Delta));

    return 2.0 * asin (GSL_MIN (1.0, sqrt (h)));
  }
}

/**
 * nc_galaxy_shape_interp_range_halo_new:
 *
 * Creates a range from the largest shear of the halo, with the default
 * #NcGalaxyShapeInterpRangeHalo:n-cdelta.
 *
 * Returns: (transfer full): a new #NcGalaxyShapeInterpRangeHalo.
 */
NcGalaxyShapeInterpRangeHalo *
nc_galaxy_shape_interp_range_halo_new (void)
{
  return g_object_new (NC_TYPE_GALAXY_SHAPE_INTERP_RANGE_HALO, NULL);
}

/**
 * nc_galaxy_shape_interp_range_halo_ref:
 * @rhalo: a #NcGalaxyShapeInterpRangeHalo
 *
 * Increases the reference count of @rhalo.
 *
 * Returns: (transfer full): @rhalo.
 */
NcGalaxyShapeInterpRangeHalo *
nc_galaxy_shape_interp_range_halo_ref (NcGalaxyShapeInterpRangeHalo *rhalo)
{
  return g_object_ref (rhalo);
}

/**
 * nc_galaxy_shape_interp_range_halo_free:
 * @rhalo: a #NcGalaxyShapeInterpRangeHalo
 *
 * Decreases the reference count of @rhalo.
 */
void
nc_galaxy_shape_interp_range_halo_free (NcGalaxyShapeInterpRangeHalo *rhalo)
{
  g_object_unref (rhalo);
}

/**
 * nc_galaxy_shape_interp_range_halo_clear:
 * @rhalo: a #NcGalaxyShapeInterpRangeHalo
 *
 * Decreases the reference count of *@rhalo when it is not %NULL, and sets *@rhalo to %NULL.
 */
void
nc_galaxy_shape_interp_range_halo_clear (NcGalaxyShapeInterpRangeHalo **rhalo)
{
  g_clear_object (rhalo);
}

/**
 * nc_galaxy_shape_interp_range_halo_set_n_cdelta:
 * @rhalo: a #NcGalaxyShapeInterpRangeHalo
 * @n_cdelta: the number of values of a free `cDelta`, at least 2
 *
 * Sets #NcGalaxyShapeInterpRangeHalo:n-cdelta.
 */
void
nc_galaxy_shape_interp_range_halo_set_n_cdelta (NcGalaxyShapeInterpRangeHalo *rhalo, const guint n_cdelta)
{
  g_assert_cmpuint (n_cdelta, >=, 2);

  rhalo->n_cdelta = n_cdelta;
}

/**
 * nc_galaxy_shape_interp_range_halo_get_n_cdelta:
 * @rhalo: a #NcGalaxyShapeInterpRangeHalo
 *
 * Returns: #NcGalaxyShapeInterpRangeHalo:n-cdelta.
 */
guint
nc_galaxy_shape_interp_range_halo_get_n_cdelta (NcGalaxyShapeInterpRangeHalo *rhalo)
{
  return rhalo->n_cdelta;
}

