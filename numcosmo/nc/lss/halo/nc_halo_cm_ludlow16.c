/***************************************************************************
 *            nc_halo_cm_ludlow16.c
 *
 *  Thu Dec 10 10:41:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_halo_cm_ludlow16.c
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
 * with this program. If not, see <http://www.gnu.org/licenses/>.
 */

/**
 * NcHaloCMLudlow16:
 *
 * Concentration-mass relation from the collapsed mass history.
 *
 * The concentration $c_{200c} (M, z)$ of a halo is computed from the linear matter
 * power spectrum, through the redshift at which the mass inside the scale radius was
 * first contained in progenitors more massive than a fraction $f$ of the halo mass. The
 * relation applies to spectra with and without a small-scale cut. Its native mass
 * definition is $200$ times the critical density; other definitions are converted from
 * it, see nc_halo_mass_summary_concentration_at_mass(). It is an error when the variance
 * of the mass function is not finite at the halo mass or at $f$ times it. The object keeps
 * the two root solvers of the relation: calls on the same object must not run
 * concurrently. See
 * <a href="../../theory/nc/lss/halo/halo_concentration.html">Halo Concentration from
 * the Collapsed Mass History</a>.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/halo/nc_halo_cm_ludlow16.h"

#include <math.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_roots.h>
#include <gsl/gsl_sf_erf.h>
#include <gsl/gsl_sf_gamma.h>

typedef struct _NcHaloCMLudlow16Private
{
  NcHaloMassFunction *mfp;
  NcGrowthFunc *gf;
  gsl_root_fsolver *c_solver;
  gsl_root_fsolver *z_solver;
} NcHaloCMLudlow16Private;

struct _NcHaloCMLudlow16
{
  NcHaloMassSummary parent_instance;
};

/* The state of one evaluation of the concentration, shared by the two root searches */
typedef struct _NcHaloCMLudlow16Eval
{
  NcHICosmo *cosmo;
  NcGrowthFunc *gf;
  gsl_root_fsolver *z_solver;
  gdouble z0;
  gdouble E2_0;
  gdouble delta_sc_D0;
  gdouble delta_sc_0;
  gdouble dsigma2;
  gdouble C;
  gdouble E2_target;
} NcHaloCMLudlow16Eval;

enum
{
  PROP_0,
  PROP_GF,
  PROP_MFP,
  PROP_LEN,
};

G_DEFINE_TYPE_WITH_PRIVATE (NcHaloCMLudlow16, nc_halo_cm_ludlow16, NC_TYPE_HALO_MASS_SUMMARY);

#define VECTOR       (NCM_MODEL (hcml))
#define LOG10M_DELTA (ncm_model_orig_param_get (VECTOR, NC_HALO_CM_LUDLOW16_LOG10M_DELTA))
#define F_PROG       (ncm_model_orig_param_get (VECTOR, NC_HALO_CM_LUDLOW16_F))
#define C_RHO        (ncm_model_orig_param_get (VECTOR, NC_HALO_CM_LUDLOW16_C))

/* Linear collapse threshold of the spherical top-hat model */
#define NC_HALO_CM_LUDLOW16_DELTA_SC (1.686)
/* Shape parameter of the Einasto profile that relates the mass inside r_-2 to M_200 */
#define NC_HALO_CM_LUDLOW16_EINASTO_ALPHA (0.18)
/* Relative tolerances of the root searches in ln c and, inside it, in ln (1 + z) */
#define NC_HALO_CM_LUDLOW16_RELTOL (1.0e-12)
#define NC_HALO_CM_LUDLOW16_Z_RELTOL (1.0e-14)
#define NC_HALO_CM_LUDLOW16_MAX_ITER (200)
/* Largest concentration and largest 1 + z of the bracket searches */
#define NC_HALO_CM_LUDLOW16_C_MAX (1.0e4)
#define NC_HALO_CM_LUDLOW16_X_MAX (1.0e6)

static void
nc_halo_cm_ludlow16_init (NcHaloCMLudlow16 *hcml)
{
  NcHaloCMLudlow16Private * const self = nc_halo_cm_ludlow16_get_instance_private (hcml);

  self->mfp      = NULL;
  self->gf       = NULL;
  self->c_solver = gsl_root_fsolver_alloc (gsl_root_fsolver_brent);
  self->z_solver = gsl_root_fsolver_alloc (gsl_root_fsolver_brent);
}

static void
_nc_halo_cm_ludlow16_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcHaloCMLudlow16 *hcml               = NC_HALO_CM_LUDLOW16 (object);
  NcHaloCMLudlow16Private * const self = nc_halo_cm_ludlow16_get_instance_private (hcml);

  g_return_if_fail (NC_IS_HALO_CM_LUDLOW16 (object));

  switch (prop_id)
  {
    case PROP_MFP:
      nc_halo_mass_function_clear (&self->mfp);
      self->mfp = g_value_dup_object (value);
      break;
    case PROP_GF:
      nc_growth_func_clear (&self->gf);
      self->gf = g_value_dup_object (value);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_cm_ludlow16_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcHaloCMLudlow16 *hcml               = NC_HALO_CM_LUDLOW16 (object);
  NcHaloCMLudlow16Private * const self = nc_halo_cm_ludlow16_get_instance_private (hcml);

  g_return_if_fail (NC_IS_HALO_CM_LUDLOW16 (object));

  switch (prop_id)
  {
    case PROP_MFP:
      g_value_set_object (value, self->mfp);
      break;
    case PROP_GF:
      g_value_set_object (value, self->gf);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_cm_ludlow16_dispose (GObject *object)
{
  NcHaloCMLudlow16 *hcml               = NC_HALO_CM_LUDLOW16 (object);
  NcHaloCMLudlow16Private * const self = nc_halo_cm_ludlow16_get_instance_private (hcml);

  nc_halo_mass_function_clear (&self->mfp);
  nc_growth_func_clear (&self->gf);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_halo_cm_ludlow16_parent_class)->dispose (object);
}

static void
_nc_halo_cm_ludlow16_finalize (GObject *object)
{
  NcHaloCMLudlow16 *hcml               = NC_HALO_CM_LUDLOW16 (object);
  NcHaloCMLudlow16Private * const self = nc_halo_cm_ludlow16_get_instance_private (hcml);

  gsl_root_fsolver_free (self->c_solver);
  gsl_root_fsolver_free (self->z_solver);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_halo_cm_ludlow16_parent_class)->finalize (object);
}

static gdouble _nc_halo_cm_ludlow16_mass (NcHaloMassSummary *hms);
static void _nc_halo_cm_ludlow16_native_def (NcHaloMassSummary *hms, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, NcHaloMassSummaryMassDef *mdef_native, gdouble *Delta_native);
static gdouble _nc_halo_cm_ludlow16_concentration_native (NcHaloMassSummary *hms, NcHICosmo *cosmo, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, const gdouble M, const gdouble z);

static void
nc_halo_cm_ludlow16_class_init (NcHaloCMLudlow16Class *klass)
{
  GObjectClass *object_class        = G_OBJECT_CLASS (klass);
  NcHaloMassSummaryClass *hms_class = NC_HALO_MASS_SUMMARY_CLASS (klass);
  NcmModelClass *model_class        = NCM_MODEL_CLASS (klass);

  model_class->set_property = &_nc_halo_cm_ludlow16_set_property;
  model_class->get_property = &_nc_halo_cm_ludlow16_get_property;
  object_class->dispose     = &_nc_halo_cm_ludlow16_dispose;
  object_class->finalize    = &_nc_halo_cm_ludlow16_finalize;

  ncm_model_class_set_name_nick (model_class, "Ludlow et al. (2016) concentration-mass relation", "CM_LUDLOW16");
  ncm_model_class_add_params (model_class, NC_HALO_CM_LUDLOW16_LOCAL_SPARAM_LEN, 0, PROP_LEN);

  /**
   * NcHaloCMLudlow16:mass-function:
   *
   * The halo mass function, which provides the variance $\sigma^2 (M)$ of the linear
   * density field.
   */
  g_object_class_install_property (object_class,
                                   PROP_MFP,
                                   g_param_spec_object ("mass-function",
                                                        NULL,
                                                        "Halo mass function",
                                                        NC_TYPE_HALO_MASS_FUNCTION,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME
                                                        | G_PARAM_STATIC_BLURB));

  /**
   * NcHaloCMLudlow16:growth-function:
   *
   * The linear growth function.
   */
  g_object_class_install_property (object_class,
                                   PROP_GF,
                                   g_param_spec_object ("growth-function",
                                                        NULL,
                                                        "Growth function",
                                                        NC_TYPE_GROWTH_FUNC,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME
                                                        | G_PARAM_STATIC_BLURB));

  /**
   * NcHaloCMLudlow16:log10MDelta:
   *
   * Base 10 logarithm of the halo mass $M_\Delta$ in solar masses, at the mass definition of
   * the summary.
   */
  ncm_model_class_set_sparam (model_class, NC_HALO_CM_LUDLOW16_LOG10M_DELTA, "\\log_{10}(M_{\\Delta})", "log10MDelta",
                              10.0, 17.0, 0.5,
                              NC_HALO_CM_LUDLOW16_DEFAULT_PARAMS_ABSTOL, NC_HALO_CM_LUDLOW16_DEFAULT_LOG10M_DELTA,
                              NCM_PARAM_TYPE_FIXED);

  /**
   * NcHaloCMLudlow16:f:
   *
   * Progenitor mass threshold $f$: the collapsed mass counts the progenitors more
   * massive than $f$ times the halo mass.
   */
  ncm_model_class_set_sparam (model_class, NC_HALO_CM_LUDLOW16_F, "f", "f",
                              1.0e-3, 0.5, 1.0e-3,
                              NC_HALO_CM_LUDLOW16_DEFAULT_PARAMS_ABSTOL, NC_HALO_CM_LUDLOW16_DEFAULT_F,
                              NCM_PARAM_TYPE_FIXED);

  /**
   * NcHaloCMLudlow16:C:
   *
   * Ratio $C$ of the mean density inside the scale radius to the critical density at
   * the collapse redshift. It is above 200 so that the smallest concentration is
   * above 1.
   */
  ncm_model_class_set_sparam (model_class, NC_HALO_CM_LUDLOW16_C, "C", "C",
                              210.0, 1.0e4, 10.0,
                              NC_HALO_CM_LUDLOW16_DEFAULT_PARAMS_ABSTOL, NC_HALO_CM_LUDLOW16_DEFAULT_C,
                              NCM_PARAM_TYPE_FIXED);

  /* Check for errors in parameters initialization */
  ncm_model_class_check_params_info (model_class);

  hms_class->mass                 = &_nc_halo_cm_ludlow16_mass;
  hms_class->native_def           = &_nc_halo_cm_ludlow16_native_def;
  hms_class->concentration_native = &_nc_halo_cm_ludlow16_concentration_native;
}

static gdouble
_nc_halo_cm_ludlow16_mass (NcHaloMassSummary *hms)
{
  NcHaloCMLudlow16 *hcml = NC_HALO_CM_LUDLOW16 (hms);

  return exp10 (LOG10M_DELTA);
}

/* Native definition: 200 times the critical density */
static void
_nc_halo_cm_ludlow16_native_def (NcHaloMassSummary *hms, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, NcHaloMassSummaryMassDef *mdef_native, gdouble *Delta_native)
{
  *mdef_native  = NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL;
  *Delta_native = 200.0;
}

static gdouble _nc_halo_cm_ludlow16_mass_ratio (const gdouble c);
static gdouble _nc_halo_cm_ludlow16_residual (gdouble lnc, gpointer params);
static gdouble _nc_halo_cm_ludlow16_collapse_redshift (NcHaloCMLudlow16Eval *ev, const gdouble E2_target);
static gdouble _nc_halo_cm_ludlow16_E2_residual (gdouble lnx, gpointer params);

/*
 * The concentration c of a halo of mass M = M_200c at redshift z: the root in ln c of
 * _nc_halo_cm_ludlow16_residual(). The bracket starts at (C / 200)^(1/3), where the
 * residual is negative, and doubles c until the residual is positive. When the variance
 * of the linear field is the same at f M and at M (a spectrum without power between the
 * two scales), the root is the smallest concentration, the c that solves
 * 200 c^3 M_-2 / M = C. A bracket that reaches NC_HALO_CM_LUDLOW16_C_MAX, a failed
 * iteration and a non-finite result are errors.
 */
static gdouble
_nc_halo_cm_ludlow16_concentration_native (NcHaloMassSummary *hms, NcHICosmo *cosmo, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, const gdouble M, const gdouble z)
{
  NcHaloCMLudlow16 *hcml               = NC_HALO_CM_LUDLOW16 (hms);
  NcHaloCMLudlow16Private * const self = nc_halo_cm_ludlow16_get_instance_private (hcml);
  const gdouble lnM                    = log (M);
  gsl_root_fsolver *c_solver           = self->c_solver;
  NcHaloCMLudlow16Eval ev;
  gsl_function F;
  gdouble sigma_f, sigma_M, lnc_lo, lnc_hi, lnc;
  gint status, iter = 0;

  if (self->mfp == NULL)
    g_error ("_nc_halo_cm_ludlow16_concentration_native: no mass function is set.");

  if (self->gf == NULL)
    g_error ("_nc_halo_cm_ludlow16_concentration_native: no growth function is set.");

  nc_halo_mass_function_prepare_if_needed (self->mfp, cosmo);
  nc_growth_func_prepare_if_needed (self->gf, cosmo);

  sigma_f = nc_halo_mass_function_sigma_lnM (self->mfp, cosmo, lnM + log (F_PROG), 0.0);
  sigma_M = nc_halo_mass_function_sigma_lnM (self->mfp, cosmo, lnM, 0.0);

  ev.cosmo       = cosmo;
  ev.gf          = self->gf;
  ev.z0          = z;
  ev.E2_0        = nc_hicosmo_E2 (cosmo, z);
  ev.delta_sc_D0 = NC_HALO_CM_LUDLOW16_DELTA_SC * nc_growth_func_eval (self->gf, cosmo, 0.0);
  ev.delta_sc_0  = ev.delta_sc_D0 / nc_growth_func_eval (self->gf, cosmo, z);
  ev.dsigma2     = sigma_f * sigma_f - sigma_M * sigma_M;
  ev.C           = C_RHO;
  ev.E2_target   = 0.0;
  ev.z_solver    = self->z_solver;

  if (!gsl_finite (ev.dsigma2))
    g_error ("_nc_halo_cm_ludlow16_concentration_native: the variance difference sigma^2 (%g M) - sigma^2 (M) = %g "
             "is not finite for M = %g and z = %g.", F_PROG, ev.dsigma2, M, z);

  F.function = &_nc_halo_cm_ludlow16_residual;
  F.params   = &ev;

  lnc_lo = log (ev.C / 200.0) / 3.0;
  lnc_hi = lnc_lo + M_LN2;

  while (TRUE)
  {
    const gdouble res = _nc_halo_cm_ludlow16_residual (lnc_hi, &ev);

    /* LCOV_EXCL_START */
    if (!gsl_finite (res))
      g_error ("_nc_halo_cm_ludlow16_concentration_native: non-finite residual at c = %g for M = %g and z = %g.",
               exp (lnc_hi), M, z);

    /* LCOV_EXCL_STOP */

    if (res > 0.0)
      break;

    lnc_lo  = lnc_hi;
    lnc_hi += M_LN2;

    if (lnc_hi > log (NC_HALO_CM_LUDLOW16_C_MAX))
      g_error ("_nc_halo_cm_ludlow16_concentration_native: no concentration below %g for M = %g and z = %g.",
               NC_HALO_CM_LUDLOW16_C_MAX, M, z);
  }

  status = gsl_root_fsolver_set (c_solver, &F, lnc_lo, lnc_hi);

  /* LCOV_EXCL_START */
  if (status != GSL_SUCCESS)
    g_error ("_nc_halo_cm_ludlow16_concentration_native: root search failed for M = %g and z = %g: %s.",
             M, z, gsl_strerror (status));

  /* LCOV_EXCL_STOP */

  do {
    status = gsl_root_fsolver_iterate (c_solver);

    if (status != GSL_SUCCESS)
      g_error ("_nc_halo_cm_ludlow16_concentration_native: root search failed for M = %g and z = %g: %s.",
               M, z, gsl_strerror (status));

    lnc_lo = gsl_root_fsolver_x_lower (c_solver);
    lnc_hi = gsl_root_fsolver_x_upper (c_solver);
    status = gsl_root_test_interval (lnc_lo, lnc_hi, 0.0, NC_HALO_CM_LUDLOW16_RELTOL);
  } while ((status == GSL_CONTINUE) && (++iter < NC_HALO_CM_LUDLOW16_MAX_ITER));

  if (status != GSL_SUCCESS)
    g_error ("_nc_halo_cm_ludlow16_concentration_native: root search did not converge for M = %g and z = %g.", M, z);

  lnc = gsl_root_fsolver_root (c_solver);

  if (!gsl_finite (lnc))
    g_error ("_nc_halo_cm_ludlow16_concentration_native: non-finite concentration for M = %g and z = %g.", M, z);

  return exp (lnc);
}

/*
 * M_-2 / M_200 = m (1) / m (c) for the Einasto profile of shape parameter
 * NC_HALO_CM_LUDLOW16_EINASTO_ALPHA, with m (x) the mass inside x r_-2, proportional to
 * the lower incomplete gamma function of (3 / alpha, 2 x^alpha / alpha).
 */
static gdouble
_nc_halo_cm_ludlow16_mass_ratio (const gdouble c)
{
  const gdouble alpha = NC_HALO_CM_LUDLOW16_EINASTO_ALPHA;
  const gdouble a     = 3.0 / alpha;

  return gsl_sf_gamma_inc_P (a, 2.0 / alpha) / gsl_sf_gamma_inc_P (a, 2.0 * pow (c, alpha) / alpha);
}

/*
 * The residual at c = exp (lnc): M_-2 / M minus the collapsed fraction at the collapse
 * redshift z_-2 that the density condition gives for that c,
 * E^2 (z_-2) = E^2 (z) 200 c^3 (M_-2 / M) / C. For c below the smallest concentration
 * that condition gives z_-2 < z, where the collapsed fraction is 1.
 */
static gdouble
_nc_halo_cm_ludlow16_residual (gdouble lnc, gpointer params)
{
  NcHaloCMLudlow16Eval *ev = (NcHaloCMLudlow16Eval *) params;
  const gdouble c          = exp (lnc);
  const gdouble mu         = _nc_halo_cm_ludlow16_mass_ratio (c);
  const gdouble E2_target  = ev->E2_0 * 200.0 * c * c * c * mu / ev->C;

  if (E2_target <= ev->E2_0)
    return mu - 1.0;

  if (ev->dsigma2 <= 0.0)
    return mu;

  {
    const gdouble z_m2     = _nc_halo_cm_ludlow16_collapse_redshift (ev, E2_target);
    const gdouble delta_sc = ev->delta_sc_D0 / nc_growth_func_eval (ev->gf, ev->cosmo, z_m2);

    return mu - gsl_sf_erfc ((delta_sc - ev->delta_sc_0) / sqrt (2.0 * ev->dsigma2));
  }
}

/*
 * The redshift z_-2 >= z at which E^2 equals E2_target: the root in ln (1 + z) of
 * _nc_halo_cm_ludlow16_E2_residual(), bracketed by doubling 1 + z. A bracket that
 * reaches NC_HALO_CM_LUDLOW16_X_MAX and a failed iteration are errors.
 */
static gdouble
_nc_halo_cm_ludlow16_collapse_redshift (NcHaloCMLudlow16Eval *ev, const gdouble E2_target)
{
  gsl_function F;
  gdouble lnx_lo = log1p (ev->z0);
  gdouble lnx_hi = lnx_lo + M_LN2;
  gint status, iter = 0;

  ev->E2_target = E2_target;
  F.function    = &_nc_halo_cm_ludlow16_E2_residual;
  F.params      = ev;

  while (TRUE)
  {
    const gdouble res = _nc_halo_cm_ludlow16_E2_residual (lnx_hi, ev);

    /* LCOV_EXCL_START */
    if (!gsl_finite (res))
      g_error ("_nc_halo_cm_ludlow16_collapse_redshift: non-finite residual at z = %g for E^2 = %g.",
               expm1 (lnx_hi), E2_target);

    /* LCOV_EXCL_STOP */

    if (res >= 0.0)
      break;

    lnx_lo  = lnx_hi;
    lnx_hi += M_LN2;

    if (lnx_hi > log (NC_HALO_CM_LUDLOW16_X_MAX))
      g_error ("_nc_halo_cm_ludlow16_collapse_redshift: no collapse redshift below %g for E^2 = %g.",
               NC_HALO_CM_LUDLOW16_X_MAX, E2_target);
  }

  status = gsl_root_fsolver_set (ev->z_solver, &F, lnx_lo, lnx_hi);

  /* LCOV_EXCL_START */
  if (status != GSL_SUCCESS)
    g_error ("_nc_halo_cm_ludlow16_collapse_redshift: root search failed for E^2 = %g: %s.",
             E2_target, gsl_strerror (status));

  /* LCOV_EXCL_STOP */

  do {
    status = gsl_root_fsolver_iterate (ev->z_solver);

    if (status != GSL_SUCCESS)
      g_error ("_nc_halo_cm_ludlow16_collapse_redshift: root search failed for E^2 = %g: %s.",
               E2_target, gsl_strerror (status));

    lnx_lo = gsl_root_fsolver_x_lower (ev->z_solver);
    lnx_hi = gsl_root_fsolver_x_upper (ev->z_solver);
    status = gsl_root_test_interval (lnx_lo, lnx_hi, 0.0, NC_HALO_CM_LUDLOW16_Z_RELTOL);
  } while ((status == GSL_CONTINUE) && (++iter < NC_HALO_CM_LUDLOW16_MAX_ITER));

  if (status != GSL_SUCCESS)
    g_error ("_nc_halo_cm_ludlow16_collapse_redshift: root search did not converge for E^2 = %g.", E2_target);

  return expm1 (gsl_root_fsolver_root (ev->z_solver));
}

static gdouble
_nc_halo_cm_ludlow16_E2_residual (gdouble lnx, gpointer params)
{
  NcHaloCMLudlow16Eval *ev = (NcHaloCMLudlow16Eval *) params;

  return nc_hicosmo_E2 (ev->cosmo, expm1 (lnx)) - ev->E2_target;
}

/**
 * nc_halo_cm_ludlow16_new:
 * @mdef: a #NcHaloMassSummaryMassDef
 * @Delta: overdensity $\Delta$ of the mass definition
 * @mfp: a #NcHaloMassFunction
 * @gf: a #NcGrowthFunc
 *
 * Creates a new #NcHaloCMLudlow16 with the mass definition @mdef and @Delta.
 *
 * Returns: (transfer full): a new #NcHaloCMLudlow16.
 */
NcHaloCMLudlow16 *
nc_halo_cm_ludlow16_new (const NcHaloMassSummaryMassDef mdef, const gdouble Delta, NcHaloMassFunction *mfp, NcGrowthFunc *gf)
{
  NcHaloCMLudlow16 *hcml = g_object_new (NC_TYPE_HALO_CM_LUDLOW16,
                                         "mass-function", mfp,
                                         "growth-function", gf,
                                         "mass-def", mdef,
                                         "Delta", Delta,
                                         NULL);

  return hcml;
}

/**
 * nc_halo_cm_ludlow16_ref:
 * @hcml: a #NcHaloCMLudlow16
 *
 * Increases the reference count of @hcml by one.
 *
 * Returns: (transfer full): @hcml.
 */
NcHaloCMLudlow16 *
nc_halo_cm_ludlow16_ref (NcHaloCMLudlow16 *hcml)
{
  return g_object_ref (hcml);
}

/**
 * nc_halo_cm_ludlow16_free:
 * @hcml: a #NcHaloCMLudlow16
 *
 * Decreases the reference count of @hcml by one.
 *
 */
void
nc_halo_cm_ludlow16_free (NcHaloCMLudlow16 *hcml)
{
  g_object_unref (hcml);
}

/**
 * nc_halo_cm_ludlow16_clear:
 * @hcml: a #NcHaloCMLudlow16
 *
 * Decreases the reference count of *@hcml by one and sets the pointer *@hcml to NULL.
 *
 */
void
nc_halo_cm_ludlow16_clear (NcHaloCMLudlow16 **hcml)
{
  g_clear_object (hcml);
}

