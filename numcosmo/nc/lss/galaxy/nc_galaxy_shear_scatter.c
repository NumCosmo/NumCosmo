/***************************************************************************
 *            nc_galaxy_shear_scatter.c
 *
 *  Thu Nov 26 2026
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * nc_galaxy_shear_scatter.c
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

/**
 * NcGalaxyShearScatter:
 *
 * Scatter of a linear shear estimator about the true shear.
 *
 * The model is the distribution of the residual $\delta = \hat g_t - \mu_t$ of a galaxy's
 * tangential shear estimate $\hat g_t$ about its expected value $\mu_t$, in reduced-shear
 * units, as in the "P(z) method" of Applegate et al. (2014) (Weighing the Giants III). It is
 * a Voigt profile, the convolution of a Gaussian of variance $\sigma_t^2$ with a Lorentzian
 * of half width at half maximum $\Gamma$ (#NcGalaxyShearScatter:gamma),
 * $$V(\delta; \sigma_t, \Gamma) = \frac{\mathrm{Re}\,w(z)}{\sigma_t\sqrt{2\pi}},
 *   \qquad z = \frac{\delta + i\Gamma}{\sigma_t\sqrt{2}},$$
 * where $w$ is the Faddeeva function. At $\Gamma = 0$ it is the Gaussian of variance
 * $\sigma_t^2$, evaluated in closed form. The caller supplies $\sigma_t^2$: the square of a
 * width, #NcGalaxyShearScatter:sigma or a per-galaxy value, plus the measurement-noise
 * variance in shear units when #NcGalaxyShearScatter:include-noise is %TRUE.
 * #NcGalaxyShapeFactorWtG evaluates the likelihood with it. See the
 * <a href="../../theory/nc/lss/galaxy/wl_ellipticity.html#the-shear-estimator-likelihood-weighing-the-giants">Shear-Estimator Likelihood</a>
 * section of the theory page.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/galaxy/nc_galaxy_shear_scatter.h"
#include "external/misc/Faddeeva.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <math.h>
#include <complex.h>
#endif /* NUMCOSMO_GIR_SCAN */

struct _NcGalaxyShearScatter
{
  NcmModel parent_instance;
  gboolean include_noise;
};

enum
{
  PROP_0,
  PROP_INCLUDE_NOISE,
  PROP_LEN,
};

G_DEFINE_TYPE (NcGalaxyShearScatter, nc_galaxy_shear_scatter, NCM_TYPE_MODEL)
NCM_MSET_MODEL_REGISTER_ID (nc_galaxy_shear_scatter, NC_TYPE_GALAXY_SHEAR_SCATTER);

#define VECTOR (NCM_MODEL (gss))
#define SIGMA  (ncm_model_orig_param_get (VECTOR, NC_GALAXY_SHEAR_SCATTER_SIGMA))
#define GAMMA  (ncm_model_orig_param_get (VECTOR, NC_GALAXY_SHEAR_SCATTER_GAMMA))

static void
nc_galaxy_shear_scatter_init (NcGalaxyShearScatter *gss)
{
  gss->include_noise = TRUE;
}

static void
_nc_galaxy_shear_scatter_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcGalaxyShearScatter *gss = NC_GALAXY_SHEAR_SCATTER (object);

  g_return_if_fail (NC_IS_GALAXY_SHEAR_SCATTER (gss));

  switch (prop_id)
  {
    case PROP_INCLUDE_NOISE:
      nc_galaxy_shear_scatter_set_include_noise (gss, g_value_get_boolean (value));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shear_scatter_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcGalaxyShearScatter *gss = NC_GALAXY_SHEAR_SCATTER (object);

  g_return_if_fail (NC_IS_GALAXY_SHEAR_SCATTER (gss));

  switch (prop_id)
  {
    case PROP_INCLUDE_NOISE:
      g_value_set_boolean (value, nc_galaxy_shear_scatter_get_include_noise (gss));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shear_scatter_finalize (GObject *object)
{
  /* Chain up: end */
  G_OBJECT_CLASS (nc_galaxy_shear_scatter_parent_class)->finalize (object);
}

static void
nc_galaxy_shear_scatter_class_init (NcGalaxyShearScatterClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);
  NcmModelClass *model_class = NCM_MODEL_CLASS (klass);

  model_class->set_property = &_nc_galaxy_shear_scatter_set_property;
  model_class->get_property = &_nc_galaxy_shear_scatter_get_property;
  object_class->finalize    = &_nc_galaxy_shear_scatter_finalize;

  ncm_model_class_set_name_nick (model_class, "Shear-estimator scatter", "ShearScatter");
  ncm_model_class_add_params (model_class, NC_GALAXY_SHEAR_SCATTER_SPARAM_LEN, 0, PROP_LEN);
  ncm_mset_model_register_id (model_class, "NcGalaxyShearScatter", "Scatter of a linear shear estimator", NULL, FALSE, NCM_MSET_MODEL_MAIN);

  /**
   * NcGalaxyShearScatter:include-noise:
   *
   * Whether the per-galaxy measurement-noise variance, in shear units, is added to the
   * variance of the Gaussian core. %FALSE is the setting of Applegate et al. (2014), where
   * $\sigma$ and $\Gamma$ describe the whole scatter of the estimates.
   */
  g_object_class_install_property (object_class,
                                   PROP_INCLUDE_NOISE,
                                   g_param_spec_boolean ("include-noise",
                                                         NULL,
                                                         "Whether the measurement noise is added to the Gaussian core",
                                                         TRUE,
                                                         G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcGalaxyShearScatter:sigma:
   *
   * The width $\sigma$ of the Gaussian core, in reduced-shear units.
   */
  ncm_model_class_set_sparam (model_class, NC_GALAXY_SHEAR_SCATTER_SIGMA, "\\sigma", "sigma",
                              1.0e-3, 1.0, 1.0e-2,
                              NC_GALAXY_SHEAR_SCATTER_DEFAULT_PARAMS_ABSTOL, NC_GALAXY_SHEAR_SCATTER_DEFAULT_SIGMA,
                              NCM_PARAM_TYPE_FIXED);

  /**
   * NcGalaxyShearScatter:gamma:
   *
   * The half width at half maximum $\Gamma \ge 0$ of the Lorentzian wings, in reduced-shear
   * units; $\Gamma = 0$ is the Gaussian.
   */
  ncm_model_class_set_sparam (model_class, NC_GALAXY_SHEAR_SCATTER_GAMMA, "\\Gamma", "gamma",
                              0.0, 0.5, 1.0e-3,
                              NC_GALAXY_SHEAR_SCATTER_DEFAULT_PARAMS_ABSTOL, NC_GALAXY_SHEAR_SCATTER_DEFAULT_GAMMA,
                              NCM_PARAM_TYPE_FIXED);

  ncm_model_class_check_params_info (model_class);
}

/**
 * nc_galaxy_shear_scatter_new:
 *
 * Creates a new #NcGalaxyShearScatter with the default parameters.
 *
 * Returns: (transfer full): a new #NcGalaxyShearScatter.
 */
NcGalaxyShearScatter *
nc_galaxy_shear_scatter_new (void)
{
  return g_object_new (NC_TYPE_GALAXY_SHEAR_SCATTER, NULL);
}

/**
 * nc_galaxy_shear_scatter_ref:
 * @gss: a #NcGalaxyShearScatter
 *
 * Increases the reference count of @gss by one.
 *
 * Returns: (transfer full): @gss.
 */
NcGalaxyShearScatter *
nc_galaxy_shear_scatter_ref (NcGalaxyShearScatter *gss)
{
  return g_object_ref (gss);
}

/**
 * nc_galaxy_shear_scatter_free:
 * @gss: a #NcGalaxyShearScatter
 *
 * Decreases the reference count of @gss by one.
 */
void
nc_galaxy_shear_scatter_free (NcGalaxyShearScatter *gss)
{
  g_object_unref (gss);
}

/**
 * nc_galaxy_shear_scatter_clear:
 * @gss: a #NcGalaxyShearScatter
 *
 * Decreases the reference count of *@gss by one and sets the pointer *@gss to NULL.
 */
void
nc_galaxy_shear_scatter_clear (NcGalaxyShearScatter **gss)
{
  g_clear_object (gss);
}

/**
 * nc_galaxy_shear_scatter_set_include_noise:
 * @gss: a #NcGalaxyShearScatter
 * @include_noise: whether the measurement noise is added to the Gaussian core
 *
 * Sets #NcGalaxyShearScatter:include-noise. A change moves the state of the model, so the
 * shape factors that track it see a change.
 */
void
nc_galaxy_shear_scatter_set_include_noise (NcGalaxyShearScatter *gss, gboolean include_noise)
{
  if (gss->include_noise != include_noise)
  {
    gss->include_noise = include_noise;
    ncm_model_state_mark_outdated (NCM_MODEL (gss));
  }
}

/**
 * nc_galaxy_shear_scatter_get_include_noise:
 * @gss: a #NcGalaxyShearScatter
 *
 * Returns: #NcGalaxyShearScatter:include-noise.
 */
gboolean
nc_galaxy_shear_scatter_get_include_noise (NcGalaxyShearScatter *gss)
{
  return gss->include_noise;
}

/**
 * nc_galaxy_shear_scatter_get_sigma:
 * @gss: a #NcGalaxyShearScatter
 *
 * Returns: the width $\sigma$ of the Gaussian core (#NcGalaxyShearScatter:sigma).
 */
gdouble
nc_galaxy_shear_scatter_get_sigma (NcGalaxyShearScatter *gss)
{
  return SIGMA;
}

/**
 * nc_galaxy_shear_scatter_get_gamma:
 * @gss: a #NcGalaxyShearScatter
 *
 * Returns: the half width at half maximum $\Gamma$ of the Lorentzian wings
 *   (#NcGalaxyShearScatter:gamma).
 */
gdouble
nc_galaxy_shear_scatter_get_gamma (NcGalaxyShearScatter *gss)
{
  return GAMMA;
}

/**
 * nc_galaxy_shear_scatter_eval_ln_p:
 * @gss: a #NcGalaxyShearScatter
 * @delta_g: the residual $\delta$ of the shear estimate
 * @var_g: the variance $\sigma_t^2 > 0$ of the Gaussian core
 *
 * Evaluates the logarithm of the Voigt density $V(\delta; \sigma_t, \Gamma)$, the Gaussian
 * when $\Gamma = 0$.
 *
 * Returns: $\ln V(\delta; \sigma_t, \Gamma)$.
 */
gdouble
nc_galaxy_shear_scatter_eval_ln_p (NcGalaxyShearScatter *gss, const gdouble delta_g, const gdouble var_g)
{
  const gdouble gamma = GAMMA;

  if (gamma == 0.0)
  {
    return -0.5 * delta_g * delta_g / var_g - 0.5 * log (2.0 * M_PI * var_g);
  }
  else
  {
    const gdouble sigma_t  = sqrt (var_g);
    const complex double z = (delta_g + I * gamma) / (M_SQRT2 * sigma_t);

    /* Re w (z) > 0 for Im z > 0, and decays as the Lorentzian wing
     * Im z / (sqrt (pi) |z|^2) far from the core, so the logarithm stays finite. */
    return log (creal (Faddeeva_w (z, 0.0))) - log (M_SQRT2 * M_SQRTPI * sigma_t);
  }
}

/**
 * nc_galaxy_shear_scatter_eval_p:
 * @gss: a #NcGalaxyShearScatter
 * @delta_g: the residual $\delta$ of the shear estimate
 * @var_g: the variance $\sigma_t^2 > 0$ of the Gaussian core
 *
 * Returns: the Voigt density $V(\delta; \sigma_t, \Gamma)$, the exponential of
 *   nc_galaxy_shear_scatter_eval_ln_p().
 */
gdouble
nc_galaxy_shear_scatter_eval_p (NcGalaxyShearScatter *gss, const gdouble delta_g, const gdouble var_g)
{
  return exp (nc_galaxy_shear_scatter_eval_ln_p (gss, delta_g, var_g));
}

/**
 * nc_galaxy_shear_scatter_gen:
 * @gss: a #NcGalaxyShearScatter
 * @rng: a #NcmRNG
 * @var_g: the variance $\sigma_t^2 > 0$ of the Gaussian core
 *
 * Draws a residual $\delta$ from $V(\delta; \sigma_t, \Gamma)$: a Gaussian variable of
 * variance $\sigma_t^2$ plus, when $\Gamma > 0$, a Cauchy variable of scale $\Gamma$.
 *
 * Returns: the residual $\delta$.
 */
gdouble
nc_galaxy_shear_scatter_gen (NcGalaxyShearScatter *gss, NcmRNG *rng, const gdouble var_g)
{
  const gdouble gamma = GAMMA;
  const gdouble gauss = ncm_rng_gaussian_gen (rng, 0.0, sqrt (var_g));

  if (gamma == 0.0)
    return gauss;
  else
    return gauss + gamma * tan (M_PI * (ncm_rng_uniform01_pos_gen (rng) - 0.5));
}

