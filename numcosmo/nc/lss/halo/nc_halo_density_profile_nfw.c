/***************************************************************************
 *            nc_halo_density_profile_nfw.c
 *
 *  Tue June 10 16:40:38 2014
 *  Copyright  2014
 *  <pennalima@gmail.com>
 ****************************************************************************/
/*
 * nc_halo_density_profile_nfw.c
 * Copyright (C) 2014 Mariana Penna Lima <pennalima@gmail.com>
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
/*
 * Minor contributions:
 * Sandro Dias Pinto Vitenti <vitenti@uel.br> (2026)
 * - _nc_halo_density_profile_nfw_eval_dl_fourier: closed form of the truncated Fourier transform.
 */

/**
 * NcHaloDensityProfileNFW:
 *
 * Navarro-Frenk-White (NFW) density profile.
 *
 * Implements #NcHaloDensityProfile with the dimensionless 3D density
 * \begin{equation}
 * \hat{\rho}(x) = \frac{1}{x(1 + x)^2},
 * \end{equation}
 * where $x = r/r_s$. The spherical mass, surface density, cylinder mass, and the
 * Fourier transform truncated at $r_\Delta$ all have closed forms.
 *
 * For these closed-form expressions and references, see the theoretical
 * background page:
 * <a href="../../theory/nc/lss/halo/halo_density_profile.html">Halo Density Profiles</a>.
 */

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/halo/nc_halo_density_profile_nfw.h"
#include "nc/lss/halo/nc_halo_density_profile_private.h"
#include "ncm/core/ncm_cfg.h"
#include "ncm/core/ncm_util.h"
#include "ncm/integration/ncm_integrate.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <gsl/gsl_sf_expint.h>
#endif /* NUMCOSMO_GIR_SCAN */


typedef struct _NcHaloDensityProfileNFWPrivate
{
  NcHaloMassSummary *hms;
} NcHaloDensityProfileNFWPrivate;

struct _NcHaloDensityProfileNFW
{
  /*< private > */
  NcHaloDensityProfile parent_instance;
};

G_DEFINE_TYPE_WITH_PRIVATE (NcHaloDensityProfileNFW, nc_halo_density_profile_nfw, NC_TYPE_HALO_DENSITY_PROFILE)

#define VECTOR  (NCM_MODEL (dpnfw))

enum
{
  PROP_0,
  PROP_SIZE,
};

static void
nc_halo_density_profile_nfw_init (NcHaloDensityProfileNFW *dpnfw)
{
  NcHaloDensityProfileNFWPrivate * const self = nc_halo_density_profile_nfw_get_instance_private (dpnfw);

  self->hms = NULL;
}

static void
_nc_halo_density_profile_nfw_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  /* NcHaloDensityProfileNFW *dpnfw = NC_HALO_DENSITY_PROFILE_NFW (object); */
  g_return_if_fail (NC_IS_HALO_DENSITY_PROFILE_NFW (object));

  switch (prop_id)
  {
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_density_profile_nfw_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  /* NcHaloDensityProfileNFW *dpnfw = NC_HALO_DENSITY_PROFILE_NFW (object); */
  g_return_if_fail (NC_IS_HALO_DENSITY_PROFILE_NFW (object));

  switch (prop_id)
  {
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_density_profile_nfw_finalize (GObject *object)
{
  /* Chain up : end */
  G_OBJECT_CLASS (nc_halo_density_profile_nfw_parent_class)->finalize (object);
}

static void _nc_halo_density_profile_nfw_add_submodel (NcmModel *model, NcmModel *submodel);

static gdouble _nc_halo_density_profile_nfw_eval_dl_density (NcHaloDensityProfile *dp, const gdouble x);
static gdouble _nc_halo_density_profile_nfw_eval_dl_spher_mass (NcHaloDensityProfile *dp, const gdouble x);
static gdouble _nc_halo_density_profile_nfw_eval_dl_2d_density (NcHaloDensityProfile *dp, const gdouble X);
static gdouble _nc_halo_density_profile_nfw_eval_dl_cyl_mass (NcHaloDensityProfile *dp, const gdouble X);
static gdouble _nc_halo_density_profile_nfw_eval_dl_fourier (NcHaloDensityProfile *dp, const gdouble q, const gdouble c);

static void
nc_halo_density_profile_nfw_class_init (NcHaloDensityProfileNFWClass *klass)
{
  GObjectClass *object_class          = G_OBJECT_CLASS (klass);
  NcHaloDensityProfileClass *dp_class = NC_HALO_DENSITY_PROFILE_CLASS (klass);
  NcmModelClass *model_class          = NCM_MODEL_CLASS (klass);

  model_class->set_property = &_nc_halo_density_profile_nfw_set_property;
  model_class->get_property = &_nc_halo_density_profile_nfw_get_property;
  object_class->finalize    = &_nc_halo_density_profile_nfw_finalize;

  ncm_model_class_set_name_nick (model_class, "NFW Density Profile", "NFW");
  ncm_model_class_add_params (model_class, 0, 0, PROP_SIZE);

  /* Check for errors in parameters initialization */
  ncm_model_class_check_params_info (model_class);

  model_class->add_submodel = &_nc_halo_density_profile_nfw_add_submodel;

  dp_class->eval_dl_density    = &_nc_halo_density_profile_nfw_eval_dl_density;
  dp_class->eval_dl_spher_mass = &_nc_halo_density_profile_nfw_eval_dl_spher_mass;
  dp_class->eval_dl_2d_density = &_nc_halo_density_profile_nfw_eval_dl_2d_density;
  dp_class->eval_dl_cyl_mass   = &_nc_halo_density_profile_nfw_eval_dl_cyl_mass;
  dp_class->eval_dl_fourier    = &_nc_halo_density_profile_nfw_eval_dl_fourier;
}

static void
_nc_halo_density_profile_nfw_add_submodel (NcmModel *model, NcmModel *submodel)
{
  /* Chain up : start */
  NCM_MODEL_CLASS (nc_halo_density_profile_nfw_parent_class)->add_submodel (model, submodel);
  {
    NcHaloDensityProfileNFW *dpnfw              = NC_HALO_DENSITY_PROFILE_NFW (model);
    NcHaloDensityProfileNFWPrivate * const self = nc_halo_density_profile_nfw_get_instance_private (dpnfw);

    if (ncm_model_id (submodel) == nc_halo_mass_summary_id ())
    {
      if (self->hms != NULL)
        g_error ("Halo mass summary was already defined in `%s' class.", G_OBJECT_CLASS_NAME (dpnfw));

      self->hms = NC_HALO_MASS_SUMMARY (submodel);
    }
  }
}

static gdouble
_nc_halo_density_profile_nfw_eval_dl_density (NcHaloDensityProfile *dp, const gdouble x)
{
  return 1.0 / (x * gsl_pow_2 (1.0 + x));
}

static gdouble
_nc_halo_density_profile_nfw_eval_dl_spher_mass (NcHaloDensityProfile *dp, const gdouble x)
{
  return log1p (x) - x / (1.0 + x);
}

static gdouble
_nc_halo_density_profile_nfw_eval_dl_2d_density (NcHaloDensityProfile *dp, const gdouble X)
{
  const gdouble Xm1              = X - 1.0;
  const gdouble Xp1              = X + 1.0;
  const gdouble abs_Xm1          = fabs (Xm1);
  const gdouble X2m1             = Xm1 * Xp1;
  const gdouble sqrt_abs_X2m1    = sqrt (fabs (X2m1));
  const gdouble sqrt_abs_Xm1_Xp1 = sqrt (abs_Xm1 / Xp1);

  if (abs_Xm1 < pow (GSL_DBL_EPSILON, 1.0 / 4.0))
  {
    return 2.0 * (1.0 / 3.0 + (-2.0 / 5.0 + (13.0 / 35.0 - 20.0 / 63.0 * Xm1) * Xm1) * Xm1);
  }
  else if (Xm1 < 0.0)
  {
    if (X < pow (GSL_DBL_EPSILON, 1.0 / 10.0))
    {
      const gdouble X_2     = 0.5 * X;
      const gdouble log_X_2 = log (X_2);

      return 2.0 / X2m1 * (
        (1.0        +  1.0 * log_X_2) +
        (1.0        +  2.0 * log_X_2) * X_2 * X_2 +
        (7.0 / 2.0  +  6.0 * log_X_2) * X_2 * X_2 * X_2 * X_2 +
        (37.0 / 3.0  + 20.0 * log_X_2) * X_2 * X_2 * X_2 * X_2 * X_2 * X_2 +
        (533.0 / 12.0 + 70.0 * log_X_2) * X_2 * X_2 * X_2 * X_2 * X_2 * X_2 * X_2 * X_2
      );
    }
    else
    {
      return 2.0 / X2m1 * (1.0 - 2.0 * atanh (sqrt_abs_Xm1_Xp1) / sqrt_abs_X2m1);
    }
  }
  else
  {
    return 2.0 / X2m1 * (1.0 - 2.0 * atan (sqrt_abs_Xm1_Xp1) / sqrt_abs_X2m1);
  }
}

static gdouble
_nc_halo_density_profile_nfw_eval_dl_cyl_mass (NcHaloDensityProfile *dp, const gdouble X)
{
  const gdouble Xm1              = X - 1.0;
  const gdouble Xp1              = X + 1.0;
  const gdouble abs_Xm1          = fabs (Xm1);
  const gdouble sqrt_abs_X2m1    = sqrt (abs_Xm1 * Xp1);
  const gdouble sqrt_abs_Xm1_Xp1 = sqrt (abs_Xm1 / Xp1);

  if (abs_Xm1 < pow (GSL_DBL_EPSILON, 1.0 / 4.0))
  {
    return 2.0 * (1.0 - M_LN2) + (2.0 / 3.0 + (-1.0 / 15.0 - 2.0 / 105.0 * Xm1) * Xm1) * Xm1;
  }
  else if (Xm1 < 0.0)
  {
    if (X < pow (GSL_DBL_EPSILON, 1.0 / 12.0))
    {
      const gdouble X_2    = 0.5 * X;
      const gdouble X_22   = X_2 * X_2;
      const gdouble ln_X_2 = log (X_2);

      return -2.0 * (
        (
          (1.0 + 2.0 * ln_X_2) +
          (
            (7.0 / 2.0 + 6.0 * ln_X_2) +
            (
              (37.0 / 3.0  + 20.0 * ln_X_2) +
              (
                (533.0 / 12.0 + 70.0 * ln_X_2) +
                (
                  (1627.0 / 10.0 + 252.0 * ln_X_2)
                ) * X_22
              ) * X_22
            ) * X_22
          ) * X_22
        ) * X_22
      );
    }
    else
    {
      return 2.0 * (2.0 * atanh (sqrt_abs_Xm1_Xp1) / sqrt_abs_X2m1 + log (0.5 * X));
    }
  }
  else
  {
    return 2.0 * (2.0 * atan (sqrt_abs_Xm1_Xp1) / sqrt_abs_X2m1 + log (0.5 * X));
  }
}

static gdouble
_nc_halo_density_profile_nfw_eval_dl_fourier (NcHaloDensityProfile *dp, const gdouble q, const gdouble c)
{
  /*
   * Returns J(q, c) / I(c), with J = int_0^c x^2 rho_hat j_0(q x) dx. Below
   * NC_HALO_DENSITY_PROFILE_SICI_AUX_ZMIN, J is the combination of Si and Ci; above it,
   * that combination loses a factor q of precision, and J is written with the
   * auxiliary functions A and B of nc_halo_density_profile_private.h.
   */
  const gdouble q_cp1 = q * (1.0 + c);
  gdouble J;

  if (q == 0.0)
  {
    return 1.0;
  }
  else if (q < NC_HALO_DENSITY_PROFILE_SICI_AUX_ZMIN)
  {
    const gdouble d_Si = gsl_sf_Si (q_cp1) - gsl_sf_Si (q);
    const gdouble d_Ci = gsl_sf_Ci (q_cp1) - gsl_sf_Ci (q);

    J = cos (q) * d_Ci + sin (q) * d_Si - sin (c * q) / q_cp1;
  }
  else
  {
    gdouble A_q, B_q, A_qcp1, B_qcp1;

    _nc_halo_density_profile_sici_aux_AB (q, &A_q, &B_q);
    _nc_halo_density_profile_sici_aux_AB (q_cp1, &A_qcp1, &B_qcp1);

    J = (1.0 - B_q) / (q * q) - sin (q * c) * A_qcp1 / q_cp1 - cos (q * c) * (1.0 - B_qcp1) / (q_cp1 * q_cp1);
  }

  return J / _nc_halo_density_profile_nfw_eval_dl_spher_mass (dp, c);
}

/**
 * nc_halo_density_profile_nfw_class_set_ni:
 * @num: boolean (true - numeric; false - analytic)
 *
 * This function substitutes the child methods by the parent ones if num is TRUE.
 * It enforces the computations to be performed by numerical integration.
 *
 * WARNING: this function modifies the behavior object. It should be used for testing only!
 *
 */
void
nc_halo_density_profile_nfw_class_set_ni (gboolean num)
{
  NcHaloDensityProfileClass *dp_class        = g_type_class_ref (NC_TYPE_HALO_DENSITY_PROFILE_NFW);
  NcHaloDensityProfileClass *dp_parent_class = g_type_class_peek_parent (dp_class);

  if (num)
  {
    dp_class->eval_dl_spher_mass = dp_parent_class->eval_dl_spher_mass;
    dp_class->eval_dl_2d_density = dp_parent_class->eval_dl_2d_density;
    dp_class->eval_dl_cyl_mass   = dp_parent_class->eval_dl_cyl_mass;
    dp_class->eval_dl_fourier    = dp_parent_class->eval_dl_fourier;
  }
  else
  {
    dp_class->eval_dl_spher_mass = &_nc_halo_density_profile_nfw_eval_dl_spher_mass;
    dp_class->eval_dl_2d_density = &_nc_halo_density_profile_nfw_eval_dl_2d_density;
    dp_class->eval_dl_cyl_mass   = &_nc_halo_density_profile_nfw_eval_dl_cyl_mass;
    dp_class->eval_dl_fourier    = &_nc_halo_density_profile_nfw_eval_dl_fourier;
  }

  g_type_class_unref (dp_class);
}

/**
 * nc_halo_density_profile_nfw_new:
 * @hms: a #NcHaloMassSummary
 *
 * This function returns the #NcHaloDensityProfileNFW implementation of
 * #NcHaloDensityProfile given a #NcHaloMassSummary.
 *
 * Returns: a new instance of #NcHaloDensityProfileNFW.
 */
NcHaloDensityProfileNFW *
nc_halo_density_profile_nfw_new (NcHaloMassSummary *hms)
{
  return g_object_new (NC_TYPE_HALO_DENSITY_PROFILE_NFW,
                       "mass-summary", hms,
                       NULL);
}

