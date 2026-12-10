/***************************************************************************
 *            nc_halo_density_profile_einasto.c
 *
 *  Wed July 17 12:33:27 2019
 *  Copyright  2014
 *  <pennalima@gmail.com>
 ****************************************************************************/
/*
 * nc_halo_density_profile_einasto.c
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
 * - _nc_halo_density_profile_einasto_eval_dl_fourier: the truncated Fourier transform.
 */

/**
 * NcHaloDensityProfileEinasto:
 *
 * Einasto density profile.
 *
 * Implements #NcHaloDensityProfile with the dimensionless 3D density
 * \begin{equation}
 * \hat{\rho}(x) = \exp \left[ - \frac{2}{\alpha} \left( x^\alpha - 1 \right) \right],
 * \end{equation}
 * where $x = r/r_s$ and $\alpha$ is the shape parameter
 * (#NcHaloDensityProfileEinasto:alpha) controlling how steeply the slope
 * changes with radius. The spherical mass has a closed form; the projected
 * quantities are computed numerically.
 *
 * The Fourier transform truncated at $c$ is the sum of two parts. For $q x \le 1$ the
 * Bessel function is expanded in powers of $q x$, and each term is a moment of
 * $\hat\rho$, a lower incomplete gamma function summed by its power series. For
 * $q x > 1$ the integral is computed by the #NcmSBesselIntegratorLevin of the parent
 * class.
 *
 * For the closed-form spherical mass and references, see the theoretical
 * background page:
 * <a href="../../theory/nc/lss/halo/halo_density_profile.html">Halo Density Profiles</a>.
 */

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/halo/nc_halo_density_profile_einasto.h"
#include "nc/lss/halo/nc_halo_density_profile_private.h"
#include "ncm/core/ncm_cfg.h"
#include "ncm/core/ncm_util.h"
#include "ncm/integration/ncm_integrate.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <gsl/gsl_sf_expint.h>
#include <gsl/gsl_sf_gamma.h>
#endif /* NUMCOSMO_GIR_SCAN */

/*
 * Fourier transform, part q x <= X0: number of terms of the series of j_0. With 10 terms
 * the last one is below 1 / 19! = 8e-18 of the first at q x = 1.
 */
#define NC_HALO_DENSITY_PROFILE_EINASTO_FOURIER_X0 (1.0)
#define NC_HALO_DENSITY_PROFILE_EINASTO_FOURIER_N_TERMS (10)

typedef struct _NcHaloDensityProfileEinastoPrivate
{
  NcHaloMassSummary *hms;
} NcHaloDensityProfileEinastoPrivate;

struct _NcHaloDensityProfileEinasto
{
  NcHaloDensityProfile parent_instance;
};

G_DEFINE_TYPE_WITH_PRIVATE (NcHaloDensityProfileEinasto, nc_halo_density_profile_einasto, NC_TYPE_HALO_DENSITY_PROFILE);

#define VECTOR  (NCM_MODEL (dp))
/*#define M_DELTA (ncm_model_orig_param_get (VECTOR, NC_HALO_DENSITY_PROFILE_M_DELTA)) */
/*#define C_DELTA (ncm_model_orig_param_get (VECTOR, NC_HALO_DENSITY_PROFILE_C_DELTA)) */
#define ALPHA   (ncm_model_orig_param_get (VECTOR, NC_HALO_DENSITY_PROFILE_EINASTO_ALPHA))

enum
{
  PROP_0,
  PROP_SIZE,
};

static void
nc_halo_density_profile_einasto_init (NcHaloDensityProfileEinasto *dpe)
{
  NcHaloDensityProfileEinastoPrivate * const self = nc_halo_density_profile_einasto_get_instance_private (dpe);

  self->hms = NULL;
}

static void
_nc_halo_density_profile_einasto_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  /* NcHaloDensityProfileEinasto *dpe = NC_HALO_DENSITY_PROFILE_EINASTO (object); */
  g_return_if_fail (NC_IS_HALO_DENSITY_PROFILE_EINASTO (object));

  switch (prop_id)
  {
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_density_profile_einasto_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  /* NcHaloDensityProfileEinasto *dpe = NC_HALO_DENSITY_PROFILE_EINASTO (object); */
  g_return_if_fail (NC_IS_HALO_DENSITY_PROFILE_EINASTO (object));

  switch (prop_id)
  {
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
nc_halo_density_profile_einasto_finalize (GObject *object)
{
  /* Chain up : end */
  G_OBJECT_CLASS (nc_halo_density_profile_einasto_parent_class)->finalize (object);
}

static void _nc_halo_density_profile_einasto_add_submodel (NcmModel *model, NcmModel *submodel);

static gdouble _nc_halo_density_profile_einasto_eval_dl_density (NcHaloDensityProfile *dp, const gdouble X);
static gdouble _nc_halo_density_profile_einasto_eval_dl_spher_mass (NcHaloDensityProfile *dp, const gdouble X);
static gdouble _nc_halo_density_profile_einasto_eval_dl_fourier (NcHaloDensityProfile *dp, const gdouble q, const gdouble c);

static void
nc_halo_density_profile_einasto_class_init (NcHaloDensityProfileEinastoClass *klass)
{
  GObjectClass *object_class          = G_OBJECT_CLASS (klass);
  NcHaloDensityProfileClass *dp_class = NC_HALO_DENSITY_PROFILE_CLASS (klass);
  NcmModelClass *model_class          = NCM_MODEL_CLASS (klass);

  model_class->set_property = &_nc_halo_density_profile_einasto_set_property;
  model_class->get_property = &_nc_halo_density_profile_einasto_get_property;
  object_class->finalize    = &nc_halo_density_profile_einasto_finalize;

  ncm_model_class_set_name_nick (model_class, "Einasto Density Profile", "Einasto");
  ncm_model_class_add_params (model_class, NC_HALO_DENSITY_PROFILE_EINASTO_LOCAL_SPARAM_LEN, 0, PROP_SIZE);

  /**
   * NcHaloDensityProfileEinasto:alpha:
   *
   * Defines how the profile steepens with slope.
   * Typical values range from 0.12 to 0.35 based on N-body simulations
   * (Gao et al. 2008, Dutton & Maccio 2014).
   */
  ncm_model_class_set_sparam (model_class, NC_HALO_DENSITY_PROFILE_EINASTO_ALPHA, "\\alpha", "alpha",
                              0.12,  0.35, 0.01,
                              NC_HALO_DENSITY_PROFILE_EINASTO_DEFAULT_PARAMS_ABSTOL, NC_HALO_DENSITY_PROFILE_EINASTO_DEFAULT_ALPHA,
                              NCM_PARAM_TYPE_FIXED);

  /* Check for errors in parameters initialization */
  ncm_model_class_check_params_info (model_class);

  model_class->add_submodel = &_nc_halo_density_profile_einasto_add_submodel;


  dp_class->eval_dl_density    = &_nc_halo_density_profile_einasto_eval_dl_density;
  dp_class->eval_dl_spher_mass = &_nc_halo_density_profile_einasto_eval_dl_spher_mass;
  dp_class->eval_dl_fourier    = &_nc_halo_density_profile_einasto_eval_dl_fourier;
}

static void
_nc_halo_density_profile_einasto_add_submodel (NcmModel *model, NcmModel *submodel)
{
  /* Chain up : start */
  NCM_MODEL_CLASS (nc_halo_density_profile_einasto_parent_class)->add_submodel (model, submodel);
  {
    NcHaloDensityProfileEinasto *dpe                = NC_HALO_DENSITY_PROFILE_EINASTO (model);
    NcHaloDensityProfileEinastoPrivate * const self = nc_halo_density_profile_einasto_get_instance_private (dpe);

    if (ncm_model_id (submodel) == nc_halo_mass_summary_id ())
    {
      if (self->hms != NULL)
        g_error ("Halo mass summary was already defined in `%s' class.", G_OBJECT_CLASS_NAME (dpe));

      self->hms = NC_HALO_MASS_SUMMARY (submodel);
    }
  }
}

static gdouble
_nc_halo_density_profile_einasto_eval_dl_density (NcHaloDensityProfile *dp, const gdouble x)
{
  return exp (-2.0 / ALPHA * (pow (x, ALPHA) - 1.0));
}

static gdouble
_nc_halo_density_profile_einasto_eval_dl_spher_mass (NcHaloDensityProfile *dp, const gdouble x)
{
  /*NcHaloDensityProfileEinasto *dpe                = NC_HALO_DENSITY_PROFILE_EINASTO (dp); */
  /*NcHaloDensityProfileEinastoPrivate * const self = nc_halo_density_profile_einasto_get_instance_private (dpe); */
  const gdouble gamma_3_alpha = gsl_sf_gamma (3.0 / ALPHA);
  const gdouble arg_2         = 2.0 * pow (x, ALPHA) / ALPHA;
  const gdouble gamma_inc_P   = gsl_sf_gamma_inc_P (3.0 / ALPHA, arg_2);

  return (pow (ALPHA / 2.0, 3.0 / ALPHA) * exp (2.0 / ALPHA) / ALPHA * gamma_3_alpha * gamma_inc_P);
}

/*
 * Returns S(b, z) = sum_{k >= 0} z^k / (b (b + 1) ... (b + k)), b > 0 and z >= 0: the lower
 * incomplete gamma function is gamma(b, z) = z^b exp(-z) S(b, z). Every term is positive,
 * and the terms decrease once k > z - b.
 */
static gdouble
_nc_halo_density_profile_einasto_lower_gamma_series (const gdouble b, const gdouble z)
{
  gdouble term = 1.0 / b;
  gdouble sum  = term;
  guint k;

  for (k = 1; ; k++)
  {
    term *= z / (b + k);
    sum  += term;

    if (term < GSL_DBL_EPSILON * sum)
      break;
  }

  return sum;
}

/*
 * Returns u(q, c): the integral J of x^2 rho_hat(x) j_0(q x) over [0, c], divided by the
 * spherical mass integral at c. J is the sum of two parts, split at x_s = min (X0 / q, c).
 *
 * Part [0, x_s], where q x <= X0: with j_0(q x) = sum_n (-1)^n (q x)^(2n) / (2n + 1)!,
 * J = sum_n (-1)^n q^(2n) M_n / (2n + 1)!, M_n = int_0^{x_s} x^(2 + 2n) rho_hat(x) dx. In
 * t = x^alpha the moment is a lower incomplete gamma function,
 * M_n = exp(2 / alpha) (alpha / 2)^b_n gamma(b_n, z) / alpha, with b_n = (3 + 2n) / alpha and
 * z = 2 x_s^alpha / alpha. With the series S of gamma the prefactors reduce to rho_hat:
 * q^(2n) M_n = x_s^3 rho_hat(x_s) (q x_s)^(2n) S(b_n, z) / alpha. The errors against
 * 40-digit references are printed by tests/tools/make_halo_profile_fourier_cases.py measure.
 *
 * Part [x_s, c], when x_s < c: the Levin integral of the parent class, whose panels
 * then start at q x = X0, away from x = 0 where rho_hat is not smooth.
 */
static gdouble
_nc_halo_density_profile_einasto_eval_dl_fourier (NcHaloDensityProfile *dp, const gdouble q, const gdouble c)
{
  if (q == 0.0)
  {
    return 1.0;
  }
  else
  {
    const gdouble alpha = ALPHA;
    const gdouble x_s   = GSL_MIN (NC_HALO_DENSITY_PROFILE_EINASTO_FOURIER_X0 / q, c);
    const gdouble z     = 2.0 * pow (x_s, alpha) / alpha;
    const gdouble qx_s2 = gsl_pow_2 (q * x_s);
    gdouble term_fact   = 1.0;
    gdouble head        = 0.0;
    gdouble J;
    guint n;

    for (n = 0; n < NC_HALO_DENSITY_PROFILE_EINASTO_FOURIER_N_TERMS; n++)
    {
      const gdouble term = term_fact * _nc_halo_density_profile_einasto_lower_gamma_series ((3.0 + 2.0 * n) / alpha, z);

      head += term;

      if (fabs (term) < GSL_DBL_EPSILON * fabs (head))
        break;

      term_fact *= -qx_s2 / ((2.0 * n + 2.0) * (2.0 * n + 3.0));
    }

    J = gsl_pow_3 (x_s) * exp (2.0 / alpha - z) * head / alpha;

    if (x_s < c)
      J += _nc_halo_density_profile_fourier_levin (dp, q, x_s, c);

    return J / _nc_halo_density_profile_einasto_eval_dl_spher_mass (dp, c);
  }
}

/**
 * nc_halo_density_profile_einasto_new:
 * @hms: a #NcHaloMassSummary
 *
 * This function returns the #NcHaloDensityProfileEinasto implementation of
 * #NcHaloDensityProfile given #NcHaloMassSummary.
 *
 * Returns: a new instance of #NcHaloDensityProfileEinasto.
 */
NcHaloDensityProfileEinasto *
nc_halo_density_profile_einasto_new (NcHaloMassSummary *hms)
{
  return g_object_new (NC_TYPE_HALO_DENSITY_PROFILE_EINASTO,
                       "mass-summary", hms,
                       NULL);
}

