/***************************************************************************
 *            nc_halo_cm_prior.c
 *
 *  Fri Jan 01 22:30:00 2027
 *  Copyright  2027  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_halo_cm_prior.c
 * Copyright (C) 2027 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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
 * NcHaloCMPrior:
 *
 * Prior of the concentration of a halo about a concentration-mass relation.
 *
 * The concentration $c$ of a halo of mass $M$ at redshift $z$ has a lognormal distribution
 * with median $c_r(M, z)$, the concentration of the relation, and standard deviation $\sigma$
 * of $\log_{10} c$:
 * $$
 * P(c | M, z) = \frac{1}{N(M, z)} \frac{1}{\sqrt{2\pi} \sigma c \ln 10}
 * \exp\left[-\frac{(\log_{10} c - \log_{10} c_r)^2}{2\sigma^2}\right],
 * $$
 * where $N$ is the integral of the lognormal density between the limits of the parameter $c$.
 * The prior returns $-2\ln P$ (ncm_prior_is_m2lnL()), which the least-squares fits cannot
 * use. It does not test whether $c$ is between its limits.
 *
 * The #NcmMSet must have a #NcHaloCMParam, a #NcHaloPosition and a #NcHICosmo. The first gives
 * the mass, the concentration and its limits, the second gives the redshift.
 *
 * The relation is used only as the function $c_r(M, z)$: its own mass parameter has no
 * effect. An evaluation aborts when the relation has another mass definition than the
 * #NcHaloCMParam, or is not calibrated at it. Two priors with the same relation object must
 * not be evaluated concurrently.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/halo/nc_halo_cm_prior.h"
#include "nc/lss/halo/nc_halo_cm_param.h"
#include "nc/lss/halo/nc_halo_position.h"
#include "nc/background/nc_hicosmo.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <gsl/gsl_sf_erf.h>
#endif /* NUMCOSMO_GIR_SCAN */

enum
{
  PROP_0,
  PROP_RELATION,
  PROP_SIGMA_LOG10C,
};

struct _NcHaloCMPrior
{
  /*< private >*/
  NcmPrior parent_instance;
  NcHaloMassSummary *relation;
  gdouble sigma_log10c;
};

G_DEFINE_TYPE (NcHaloCMPrior, nc_halo_cm_prior, NCM_TYPE_PRIOR)

static void
nc_halo_cm_prior_init (NcHaloCMPrior *cmp)
{
  cmp->relation     = NULL;
  cmp->sigma_log10c = 0.0;
}

static void
_nc_halo_cm_prior_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcHaloCMPrior *cmp = NC_HALO_CM_PRIOR (object);

  g_return_if_fail (NC_IS_HALO_CM_PRIOR (object));

  switch (prop_id)
  {
    case PROP_RELATION:
      cmp->relation = g_value_dup_object (value);
      break;
    case PROP_SIGMA_LOG10C:
      cmp->sigma_log10c = g_value_get_double (value);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_cm_prior_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcHaloCMPrior *cmp = NC_HALO_CM_PRIOR (object);

  g_return_if_fail (NC_IS_HALO_CM_PRIOR (object));

  switch (prop_id)
  {
    case PROP_RELATION:
      g_value_set_object (value, cmp->relation);
      break;
    case PROP_SIGMA_LOG10C:
      g_value_set_double (value, cmp->sigma_log10c);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_cm_prior_constructed (GObject *object)
{
  /* Chain up : start */
  G_OBJECT_CLASS (nc_halo_cm_prior_parent_class)->constructed (object);
  {
    NcHaloCMPrior *cmp = NC_HALO_CM_PRIOR (object);

    if (cmp->relation == NULL)
      g_error ("_nc_halo_cm_prior_constructed: the prior needs a concentration-mass relation.");

    if (!(cmp->sigma_log10c > 0.0))
      g_error ("_nc_halo_cm_prior_constructed: the standard deviation of log10 of the concentration must be positive.");
  }
}

static void
_nc_halo_cm_prior_dispose (GObject *object)
{
  NcHaloCMPrior *cmp = NC_HALO_CM_PRIOR (object);

  nc_halo_mass_summary_clear (&cmp->relation);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_halo_cm_prior_parent_class)->dispose (object);
}

static void _nc_halo_cm_prior_eval (NcmMSetFunc *func, NcmMSet *mset, const gdouble *x, gdouble *res);

static void
nc_halo_cm_prior_class_init (NcHaloCMPriorClass *klass)
{
  GObjectClass *object_class   = G_OBJECT_CLASS (klass);
  NcmPriorClass *prior_class   = NCM_PRIOR_CLASS (klass);
  NcmMSetFuncClass *func_class = NCM_MSET_FUNC_CLASS (klass);

  object_class->set_property = &_nc_halo_cm_prior_set_property;
  object_class->get_property = &_nc_halo_cm_prior_get_property;
  object_class->constructed  = &_nc_halo_cm_prior_constructed;
  object_class->dispose      = &_nc_halo_cm_prior_dispose;

  /**
   * NcHaloCMPrior:relation:
   *
   * The concentration-mass relation that gives the median concentration.
   */
  g_object_class_install_property (object_class,
                                   PROP_RELATION,
                                   g_param_spec_object ("relation",
                                                        NULL,
                                                        "Concentration-mass relation",
                                                        NC_TYPE_HALO_MASS_SUMMARY,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcHaloCMPrior:sigma-log10c:
   *
   * The standard deviation of $\log_{10} c$ at fixed mass.
   */
  g_object_class_install_property (object_class,
                                   PROP_SIGMA_LOG10C,
                                   g_param_spec_double ("sigma-log10c",
                                                        NULL,
                                                        "Standard deviation of log10 of the concentration",
                                                        0.0, G_MAXDOUBLE, 0.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  prior_class->is_m2lnL = TRUE;
  func_class->eval      = &_nc_halo_cm_prior_eval;
}

/*
 * The logarithm of the probability that a standard normal variable lies in [a, b], a < b, where
 * a can be -inf and b can be inf. An interval with a negative midpoint is reflected about zero,
 * so erfc (a) and erfc (b) are not both near 2.
 */
static gdouble
_nc_halo_cm_prior_ln_prob (gdouble a, gdouble b)
{
  if (a + b < 0.0)
  {
    const gdouble t = a;

    a = -b;
    b = -t;
  }

  {
    const gdouble ln_erfc_a = gsl_finite (a) ? gsl_sf_log_erfc (a * M_SQRT1_2) : M_LN2;

    if (!gsl_finite (b))
      return ln_erfc_a - M_LN2;

    return ln_erfc_a + log (-expm1 (gsl_sf_log_erfc (b * M_SQRT1_2) - ln_erfc_a)) - M_LN2;
  }
}

static gpointer
_nc_halo_cm_prior_peek_model (NcmMSet *mset, NcmModelID mid, const gchar *name)
{
  NcmModel *model = ncm_mset_peek (mset, mid);

  if (model == NULL)
    g_error ("nc_halo_cm_prior: the model set has no %s.", name);

  return model;
}

/* Aborts unless the relation is calibrated at the mass definition of @hms */
static void
_nc_halo_cm_prior_check_mdef (NcHaloCMPrior *cmp, NcHaloMassSummary *hms)
{
  const NcHaloMassSummaryMassDef mdef = nc_halo_mass_summary_get_mdef (hms);
  const gdouble Delta                 = nc_halo_mass_summary_get_Delta (hms);
  const gboolean is_virial            = (mdef == NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL);
  NcHaloMassSummaryMassDef mdef_native;
  gdouble Delta_native;

  if ((mdef != nc_halo_mass_summary_get_mdef (cmp->relation)) ||
      (!is_virial && (Delta != nc_halo_mass_summary_get_Delta (cmp->relation))))
    g_error ("nc_halo_cm_prior: the relation and the halo have different mass definitions.");

  NC_HALO_MASS_SUMMARY_GET_CLASS (cmp->relation)->native_def (cmp->relation, mdef, Delta, &mdef_native, &Delta_native);

  if ((mdef != mdef_native) || (!is_virial && (Delta != Delta_native)))
    g_error ("nc_halo_cm_prior: %s is not calibrated at the mass definition of the halo.", G_OBJECT_TYPE_NAME (cmp->relation));
}

static void
_nc_halo_cm_prior_eval (NcmMSetFunc *func, NcmMSet *mset, const gdouble *x, gdouble *res)
{
  NcHaloCMPrior *cmp     = NC_HALO_CM_PRIOR (func);
  NcHICosmo *cosmo       = _nc_halo_cm_prior_peek_model (mset, nc_hicosmo_id (), "NcHICosmo");
  NcHaloPosition *hp     = _nc_halo_cm_prior_peek_model (mset, nc_halo_position_id (), "NcHaloPosition");
  NcHaloMassSummary *hms = _nc_halo_cm_prior_peek_model (mset, nc_halo_mass_summary_id (), "NcHaloMassSummary");
  const gdouble sigma    = cmp->sigma_log10c;

  if (!NC_IS_HALO_CM_PARAM (hms))
    g_error ("nc_halo_cm_prior: the concentration of a %s is not a parameter.", G_OBJECT_TYPE_NAME (hms));

  _nc_halo_cm_prior_check_mdef (cmp, hms);

  {
    const gdouble c      = ncm_model_orig_param_get (NCM_MODEL (hms), NC_HALO_CM_PARAM_C_DELTA);
    const gdouble c_lo   = ncm_model_orig_param_get_lower_bound (NCM_MODEL (hms), NC_HALO_CM_PARAM_C_DELTA);
    const gdouble c_hi   = ncm_model_orig_param_get_upper_bound (NCM_MODEL (hms), NC_HALO_CM_PARAM_C_DELTA);
    const gdouble M      = nc_halo_mass_summary_mass (hms);
    const gdouble z      = nc_halo_position_get_redshift (hp);
    const gdouble lg_c_r = log10 (nc_halo_mass_summary_concentration_at_mass (cmp->relation, cosmo, M, z));
    const gdouble u      = (log10 (c) - lg_c_r) / sigma;
    const gdouble u_lo   = (log10 (c_lo) - lg_c_r) / sigma;
    const gdouble u_hi   = (log10 (c_hi) - lg_c_r) / sigma;
    gdouble ln_norm;

    if (c_lo < 0.0)
      g_error ("nc_halo_cm_prior: the lower limit of the concentration, %g, is negative.", c_lo);

    ln_norm = _nc_halo_cm_prior_ln_prob (u_lo, u_hi) + log (sqrt (2.0 * M_PI) * sigma * M_LN10);

    res[0] = u * u + 2.0 * (ln_norm + log (c));
  }
}

/**
 * nc_halo_cm_prior_new:
 * @relation: a concentration-mass relation, a #NcHaloMassSummary
 * @sigma_log10c: the standard deviation of $\log_{10} c$
 *
 * Creates a prior of the concentration about @relation and keeps a reference to @relation.
 * Aborts if @sigma_log10c is not positive.
 *
 * Returns: (transfer full): a new #NcHaloCMPrior.
 */
NcHaloCMPrior *
nc_halo_cm_prior_new (NcHaloMassSummary *relation, const gdouble sigma_log10c)
{
  return g_object_new (NC_TYPE_HALO_CM_PRIOR,
                       "relation", relation,
                       "sigma-log10c", sigma_log10c,
                       NULL);
}

/**
 * nc_halo_cm_prior_ref:
 * @cmp: a #NcHaloCMPrior
 *
 * Increases the reference count of @cmp.
 *
 * Returns: (transfer full): @cmp.
 */
NcHaloCMPrior *
nc_halo_cm_prior_ref (NcHaloCMPrior *cmp)
{
  return g_object_ref (cmp);
}

/**
 * nc_halo_cm_prior_free:
 * @cmp: a #NcHaloCMPrior
 *
 * Decreases the reference count of @cmp.
 */
void
nc_halo_cm_prior_free (NcHaloCMPrior *cmp)
{
  g_object_unref (cmp);
}

/**
 * nc_halo_cm_prior_clear:
 * @cmp: a #NcHaloCMPrior
 *
 * If *@cmp is not %NULL, decreases its reference count and sets *@cmp to %NULL.
 */
void
nc_halo_cm_prior_clear (NcHaloCMPrior **cmp)
{
  g_clear_object (cmp);
}

/**
 * nc_halo_cm_prior_peek_relation:
 * @cmp: a #NcHaloCMPrior
 *
 * Returns: (transfer none): the concentration-mass relation.
 */
NcHaloMassSummary *
nc_halo_cm_prior_peek_relation (NcHaloCMPrior *cmp)
{
  return cmp->relation;
}

/**
 * nc_halo_cm_prior_get_sigma_log10c:
 * @cmp: a #NcHaloCMPrior
 *
 * Returns: the standard deviation of $\log_{10} c$.
 */
gdouble
nc_halo_cm_prior_get_sigma_log10c (NcHaloCMPrior *cmp)
{
  return cmp->sigma_log10c;
}

