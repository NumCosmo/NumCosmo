/***************************************************************************
 *            nc_halo_mass_summary.c
 *
 *  Thu Oct 10 14:12:27 2024
 *  Copyright  2024  Mariana Penna-Lima
 *  <pennalima@unb.br>
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_halo_mass_summary.c
 * Copyright (C) 2024 Mariana Penna-Lima <pennalima@unb.br>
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
 * NcHaloMassSummary:
 *
 * Class describing halo mass summary.
 *
 * This class describes a halo mass summary, i.e. the mass definition of a halo,
 * mass-concentration relationship, etc.
 *
 * The mass and the concentration of a summary refer to its mass definition, the
 * properties #NcHaloMassSummary:mass-def and #NcHaloMassSummary:Delta. A
 * mass-concentration relation is calibrated at one or more mass definitions, its
 * native definitions. At any other definition the concentration is converted from a
 * native one with the mass function of the density profile that the summary is
 * attached to, see nc_halo_mass_summary_concentration_at_mass() and
 * <a href="../../theory/nc/lss/halo/halo_density_profile.html">Halo Density Profiles</a>.
 *
 * A subclass implements two class methods: `native_def`, which returns the native
 * definition that serves a requested one (the requested definition itself when it is
 * native), and `concentration_native`, the relation at a native definition.
 *
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"
#include <math.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_roots.h>
#include "nc_enum_types.h"
#include "nc/lss/halo/nc_halo_density_profile.h"
#include "nc/lss/halo/nc_halo_mass_summary.h"

typedef struct _NcHaloMassSummaryPrivate
{
  NcHaloMassSummaryMassDef mdef;
  gdouble z;
  gdouble Delta;
  gsl_root_fsolver *convert_solver;
} NcHaloMassSummaryPrivate;

enum
{
  PROP_0,
  PROP_MDEF,
  PROP_DELTA,
  PROP_SIZE,
};

G_DEFINE_TYPE_WITH_PRIVATE (NcHaloMassSummary, nc_halo_mass_summary, NCM_TYPE_MODEL);

static void
nc_halo_mass_summary_init (NcHaloMassSummary *hms)
{
  NcHaloMassSummaryPrivate * const self = nc_halo_mass_summary_get_instance_private (hms);

  self->mdef           = NC_HALO_MASS_SUMMARY_MASS_DEF_LEN;
  self->z              = 0.0;
  self->Delta          = 0.0;
  self->convert_solver = gsl_root_fsolver_alloc (gsl_root_fsolver_brent);
}

static void _nc_halo_mass_summary_set_Delta (NcHaloMassSummary *hms, const gdouble Delta);
static void _nc_halo_mass_summary_set_mdef (NcHaloMassSummary *hms, const NcHaloMassSummaryMassDef mdef);
static void _nc_halo_mass_summary_native_def (NcHaloMassSummary *hms, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, NcHaloMassSummaryMassDef *mdef_native, gdouble *Delta_native);

static void
_nc_halo_mass_summary_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcHaloMassSummary *hms = NC_HALO_MASS_SUMMARY (object);

  g_return_if_fail (NC_IS_HALO_MASS_SUMMARY (object));

  switch (prop_id)
  {
    case PROP_MDEF:
      _nc_halo_mass_summary_set_mdef (hms, g_value_get_enum (value));
      break;
    case PROP_DELTA:
      _nc_halo_mass_summary_set_Delta (hms, g_value_get_double (value));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_mass_summary_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcHaloMassSummary *hms = NC_HALO_MASS_SUMMARY (object);

  g_return_if_fail (NC_IS_HALO_MASS_SUMMARY (object));

  switch (prop_id)
  {
    case PROP_MDEF:
      g_value_set_enum (value, nc_halo_mass_summary_get_mdef (hms));
      break;
    case PROP_DELTA:
      g_value_set_double (value, nc_halo_mass_summary_get_Delta (hms));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_mass_summary_dispose (GObject *object)
{
  /* Chain up : end */
  G_OBJECT_CLASS (nc_halo_mass_summary_parent_class)->dispose (object);
}

static void
_nc_halo_mass_summary_finalize (GObject *object)
{
  NcHaloMassSummary *hms                = NC_HALO_MASS_SUMMARY (object);
  NcHaloMassSummaryPrivate * const self = nc_halo_mass_summary_get_instance_private (hms);

  gsl_root_fsolver_free (self->convert_solver);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_halo_mass_summary_parent_class)->finalize (object);
}

/* LCOV_EXCL_START */
static gdouble
_nc_halo_mass_summary_mass (NcHaloMassSummary *hms)
{
  g_error ("_nc_halo_mass_summary_mass: method not implemented.");

  return 0.0;
}

static gdouble
_nc_halo_mass_summary_concentration_native (NcHaloMassSummary *hms, NcHICosmo *cosmo, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, const gdouble M, const gdouble z)
{
  g_error ("_nc_halo_mass_summary_concentration_native: method not implemented.");

  return 0.0;
}

/* LCOV_EXCL_STOP */

NCM_MSET_MODEL_REGISTER_ID (nc_halo_mass_summary, NC_TYPE_HALO_MASS_SUMMARY)

static void
nc_halo_mass_summary_class_init (NcHaloMassSummaryClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);
  NcmModelClass *model_class = NCM_MODEL_CLASS (klass);

  model_class->set_property = &_nc_halo_mass_summary_set_property;
  model_class->get_property = &_nc_halo_mass_summary_get_property;
  object_class->dispose     = &_nc_halo_mass_summary_dispose;
  object_class->finalize    = &_nc_halo_mass_summary_finalize;

  ncm_model_class_set_name_nick (model_class, "Halo mass summary", "NcHaloMassSummary");
  ncm_model_class_add_params (model_class, 0, 0, 1);

  ncm_mset_model_register_id (model_class, "NcHaloMassSummary", "Halo mass summary.", NULL, TRUE, nc_halo_density_profile_id ());
  ncm_model_class_add_params (model_class, 0, 0, PROP_SIZE);

  ncm_model_class_check_params_info (NCM_MODEL_CLASS (klass));

  /**
   * NcHaloMassSummary:mass-def:
   *
   * Background density $\rho_\mathrm{bg}$ used in the mass definition \eqref{eq:mrr}.
   * See the enumerator #NcHaloMassSummaryMassDef for more details about the
   * background density definition.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_MDEF,
                                   g_param_spec_enum ("mass-def",
                                                      NULL,
                                                      "Mass definition",
                                                      NC_TYPE_HALO_MASS_SUMMARY_MASS_DEF, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcHaloMassSummary:Delta:
   *
   * Constant that indicates the overdensity with respect to the background density $\rho_\mathrm{bg}$.
   * See #NcHaloMassSummary:mass-def.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_DELTA,
                                   g_param_spec_double ("Delta",
                                                        NULL,
                                                        "Overdensity constant",
                                                        100.0, 3200.0, 200.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  klass->mass                 = &_nc_halo_mass_summary_mass;
  klass->native_def           = &_nc_halo_mass_summary_native_def;
  klass->concentration_native = &_nc_halo_mass_summary_concentration_native;
}

/* The default: every mass definition is native */
static void
_nc_halo_mass_summary_native_def (NcHaloMassSummary *hms, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, NcHaloMassSummaryMassDef *mdef_native, gdouble *Delta_native)
{
  *mdef_native  = mdef;
  *Delta_native = Delta;
}

static void
_nc_halo_mass_summary_set_Delta (NcHaloMassSummary *hms, const gdouble Delta)
{
  NcHaloMassSummaryPrivate * const self = nc_halo_mass_summary_get_instance_private (hms);

  self->Delta = Delta;
}

static void
_nc_halo_mass_summary_set_mdef (NcHaloMassSummary *hms, const NcHaloMassSummaryMassDef mdef)
{
  NcHaloMassSummaryPrivate * const self = nc_halo_mass_summary_get_instance_private (hms);

  self->mdef = mdef;
}

/**
 * nc_halo_mass_summary_ref:
 * @hms: a #NcHaloMassSummary
 *
 * Increase the reference of @hms by one.
 *
 * Returns: (transfer full): @hms.
 */
NcHaloMassSummary *
nc_halo_mass_summary_ref (NcHaloMassSummary *hms)
{
  return g_object_ref (hms);
}

/**
 * nc_halo_mass_summary_free:
 * @hms: a #NcHaloMassSummary
 *
 * Decrease the reference count of @hms by one.
 *
 */
void
nc_halo_mass_summary_free (NcHaloMassSummary *hms)
{
  g_object_unref (hms);
}

/**
 * nc_halo_mass_summary_clear:
 * @hms: a #NcHaloMassSummary
 *
 * Decrease the reference count of @hms by one, and sets the pointer *@hms to
 * NULL.
 *
 */
void
nc_halo_mass_summary_clear (NcHaloMassSummary **hms)
{
  g_clear_object (hms);
}

/**
 * nc_halo_mass_summary_get_Delta:
 * @hms: a #NcHaloMassSummary
 *
 * Gets the overdensity constant.
 *
 * Returns: the overdensity constant.
 */
gdouble
nc_halo_mass_summary_get_Delta (NcHaloMassSummary *hms)
{
  NcHaloMassSummaryPrivate * const self = nc_halo_mass_summary_get_instance_private (hms);

  return self->Delta;
}

/**
 * nc_halo_mass_summary_get_mdef:
 * @hms: a #NcHaloMassSummary
 *
 * Gets the mass definition.
 *
 * Returns: the mass definition.
 */
NcHaloMassSummaryMassDef
nc_halo_mass_summary_get_mdef (NcHaloMassSummary *hms)
{
  NcHaloMassSummaryPrivate * const self = nc_halo_mass_summary_get_instance_private (hms);

  return self->mdef;
}

/**
 * nc_halo_mass_summary_mass: (virtual mass)
 * @hms: a #NcHaloMassSummary
 *
 * Computes the halo mass.
 * The specific implementation is provided by the child classes.
 * In general, mass will be a parameter of the model.
 *
 * Returns: the halo mass.
 */

gdouble
nc_halo_mass_summary_mass (NcHaloMassSummary *hms)
{
  return NC_HALO_MASS_SUMMARY_GET_CLASS (hms)->mass (hms);
}

/**
 * nc_halo_mass_summary_concentration:
 * @hms: a #NcHaloMassSummary
 * @cosmo: a #NcHICosmo
 * @z: redshift
 *
 * Computes the concentration of the halo of mass nc_halo_mass_summary_mass(), that is,
 * nc_halo_mass_summary_concentration_at_mass() at that mass.
 *
 * Returns: the concentration.
 */
gdouble
nc_halo_mass_summary_concentration (NcHaloMassSummary *hms, NcHICosmo *cosmo, const gdouble z)
{
  return nc_halo_mass_summary_concentration_at_mass (hms, cosmo, nc_halo_mass_summary_mass (hms), z);
}

/**
 * NcHaloMassSummaryClass::native_def:
 * @hms: a #NcHaloMassSummary
 * @mdef: mass definition requested
 * @Delta: overdensity constant requested
 * @mdef_native: (out): native mass definition that serves the request
 * @Delta_native: (out): overdensity constant of the native definition
 *
 * Gets the native definition of the relation from which the concentration at the
 * definition (@mdef, @Delta) is obtained, which is (@mdef, @Delta) itself when that
 * definition is native. The overdensity constant is not used for
 * #NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL. The default implementation declares every
 * definition native.
 */

/**
 * NcHaloMassSummaryClass::concentration_native:
 * @hms: a #NcHaloMassSummary
 * @cosmo: a #NcHICosmo
 * @mdef: a native mass definition, as returned by the class method `native_def`
 * @Delta: overdensity constant of the native definition
 * @M: halo mass at the native definition $\left[M_\odot\right]$
 * @z: redshift
 *
 * Computes the concentration of the relation at one of its native definitions.
 *
 * Returns: the concentration at the native definition.
 */

static gdouble _nc_halo_mass_summary_threshold (NcHICosmo *cosmo, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, const gdouble z);
static gdouble _nc_halo_mass_summary_convert_residual (gdouble lnM, gpointer params);
static gdouble _nc_halo_mass_summary_checked_concentration (NcHaloMassSummary *hms, NcHICosmo *cosmo, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, const gdouble M, const gdouble z);

/* The state of one conversion from a native mass definition */
typedef struct _NcHaloMassSummaryConvert
{
  NcHaloMassSummary *hms;
  NcHICosmo *cosmo;
  NcHaloDensityProfile *dp;
  NcHaloMassSummaryMassDef mdef_native;
  gdouble Delta_native;
  gdouble z;
  gdouble ratio;
  gdouble lnM;
  gdouble c;
} NcHaloMassSummaryConvert;

/* Width in ln M of the final bracket of the native mass, a relative tolerance in the mass */
#define NC_HALO_MASS_SUMMARY_CONVERT_RELTOL (1.0e-13)
#define NC_HALO_MASS_SUMMARY_CONVERT_MAX_ITER (200)
/* Largest number of factors of 2 between the mass and the native mass */
#define NC_HALO_MASS_SUMMARY_CONVERT_MAX_STEPS (10)

/**
 * nc_halo_mass_summary_concentration_at_mass:
 * @hms: a #NcHaloMassSummary
 * @cosmo: a #NcHICosmo
 * @M: halo mass $M_\Delta$ in the mass definition of @hms $\left[M_\odot\right]$
 * @z: redshift
 *
 * Computes the concentration $c_\Delta$ of a halo of mass @M at redshift @z, in the mass
 * definition of @hms. A mass-concentration relation evaluates its relation at @M;
 * #NcHaloCMParam returns its concentration parameter for every @M. The mass of @hms,
 * nc_halo_mass_summary_mass(), is not used.
 *
 * When the relation is not calibrated at the mass definition of @hms, the concentration
 * is converted from a native definition of the relation, with the mass function of the
 * density profile that @hms is attached to. It is an error when that conversion is needed
 * and @hms is attached to no profile, and when the relation gives a native concentration
 * that is not finite and positive. The root solver of the conversion is kept by @hms:
 * calls on the same object must not run concurrently. See
 * <a href="../../theory/nc/lss/halo/halo_density_profile.html">Halo Density Profiles</a>.
 *
 * Returns: the concentration $c_\Delta(M, z)$.
 */
gdouble
nc_halo_mass_summary_concentration_at_mass (NcHaloMassSummary *hms, NcHICosmo *cosmo, const gdouble M, const gdouble z)
{
  NcHaloMassSummaryPrivate * const self = nc_halo_mass_summary_get_instance_private (hms);
  NcHaloMassSummaryClass *klass         = NC_HALO_MASS_SUMMARY_GET_CLASS (hms);
  NcHaloMassSummaryMassDef mdef_native;
  gdouble Delta_native;

  klass->native_def (hms, self->mdef, self->Delta, &mdef_native, &Delta_native);

  if ((mdef_native == self->mdef) && ((self->mdef == NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL) || (Delta_native == self->Delta)))
    return _nc_halo_mass_summary_checked_concentration (hms, cosmo, mdef_native, Delta_native, M, z);

  /*
   * The native mass M_n whose halo has the mass M at the definition of hms: the root in
   * ln M_n of _nc_halo_mass_summary_convert_residual(). The residual at M_n = M has the
   * sign of the logarithm of the density ratio with the sign reversed, so the bracket
   * moves from M by factors of 2 in one direction.
   */
  {
    NcmModel *host           = ncm_model_peek_host (NCM_MODEL (hms));
    gsl_root_fsolver *solver = self->convert_solver;
    NcHaloMassSummaryConvert conv;
    gsl_function F;
    gdouble lnM_lo, lnM_hi, res;
    gint status, iter = 0;
    guint steps = 0;

    if (host == NULL)
      g_error ("nc_halo_mass_summary_concentration_at_mass: `%s' has no relation at its mass definition and is attached to no "
               "density profile; the conversion from a native definition needs the mass function of the profile.",
               G_OBJECT_TYPE_NAME (hms));

    conv.hms          = hms;
    conv.cosmo        = cosmo;
    conv.dp           = NC_HALO_DENSITY_PROFILE (host);
    conv.mdef_native  = mdef_native;
    conv.Delta_native = Delta_native;
    conv.z            = z;
    conv.ratio        = _nc_halo_mass_summary_threshold (cosmo, self->mdef, self->Delta, z) / _nc_halo_mass_summary_threshold (cosmo, mdef_native, Delta_native, z);
    conv.lnM          = log (M);
    conv.c            = 0.0;

    lnM_lo = conv.lnM;
    lnM_hi = conv.lnM;
    res    = _nc_halo_mass_summary_convert_residual (conv.lnM, &conv);

    while (TRUE)
    {
      gdouble res_new;

      if (res == 0.0)
        return conv.c;

      if (++steps > NC_HALO_MASS_SUMMARY_CONVERT_MAX_STEPS)
        g_error ("nc_halo_mass_summary_concentration_at_mass: no native mass within a factor %g of M = %g at z = %g.",
                 exp (NC_HALO_MASS_SUMMARY_CONVERT_MAX_STEPS * M_LN2), M, z);

      if (res > 0.0)
        lnM_lo -= M_LN2;
      else
        lnM_hi += M_LN2;

      res_new = _nc_halo_mass_summary_convert_residual ((res > 0.0) ? lnM_lo : lnM_hi, &conv);

      if (res_new * res <= 0.0)
        break;

      if (res > 0.0)
        lnM_hi = lnM_lo;
      else
        lnM_lo = lnM_hi;
    }

    F.function = &_nc_halo_mass_summary_convert_residual;
    F.params   = &conv;

    status = gsl_root_fsolver_set (solver, &F, lnM_lo, lnM_hi);

    /* LCOV_EXCL_START */
    if (status != GSL_SUCCESS)
      g_error ("nc_halo_mass_summary_concentration_at_mass: root search failed for M = %g and z = %g: %s.",
               M, z, gsl_strerror (status));

    /* LCOV_EXCL_STOP */

    do {
      status = gsl_root_fsolver_iterate (solver);

      /* LCOV_EXCL_START */
      if (status != GSL_SUCCESS)
        g_error ("nc_halo_mass_summary_concentration_at_mass: root search failed for M = %g and z = %g: %s.",
                 M, z, gsl_strerror (status));

      /* LCOV_EXCL_STOP */

      lnM_lo = gsl_root_fsolver_x_lower (solver);
      lnM_hi = gsl_root_fsolver_x_upper (solver);
      status = gsl_root_test_interval (lnM_lo, lnM_hi, NC_HALO_MASS_SUMMARY_CONVERT_RELTOL, 0.0);
    } while ((status == GSL_CONTINUE) && (++iter < NC_HALO_MASS_SUMMARY_CONVERT_MAX_ITER));

    /* LCOV_EXCL_START */
    if (status != GSL_SUCCESS)
      g_error ("nc_halo_mass_summary_concentration_at_mass: root search did not converge for M = %g and z = %g.", M, z);

    /* LCOV_EXCL_STOP */

    _nc_halo_mass_summary_convert_residual (gsl_root_fsolver_root (solver), &conv);

    /* LCOV_EXCL_START */
    if (!gsl_finite (conv.c))
      g_error ("nc_halo_mass_summary_concentration_at_mass: non-finite concentration for M = %g and z = %g.", M, z);

    /* LCOV_EXCL_STOP */

    return conv.c;
  }
}

/*
 * ln M_n + ln [m (c') / m (c)] - ln M for the native mass M_n = exp (lnM): c is the native
 * concentration at M_n, c' its conversion to the definition of the summary, and m the
 * mass function of the profile, so the first two terms are the logarithm of the mass of
 * the same halo at that definition. Leaves c' in conv->c.
 */
static gdouble
_nc_halo_mass_summary_convert_residual (gdouble lnM, gpointer params)
{
  NcHaloMassSummaryConvert *conv = (NcHaloMassSummaryConvert *) params;
  const gdouble c                = _nc_halo_mass_summary_checked_concentration (conv->hms, conv->cosmo, conv->mdef_native, conv->Delta_native, exp (lnM), conv->z);

  conv->c = nc_halo_density_profile_convert_concentration (conv->dp, c, conv->ratio);

  return lnM + log (nc_halo_density_profile_eval_dl_spher_mass (conv->dp, conv->c) / nc_halo_density_profile_eval_dl_spher_mass (conv->dp, c)) - conv->lnM;
}

/* The concentration of the relation of hms at its native definition; aborts unless it is finite and positive */
static gdouble
_nc_halo_mass_summary_checked_concentration (NcHaloMassSummary *hms, NcHICosmo *cosmo, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, const gdouble M, const gdouble z)
{
  const gdouble c = NC_HALO_MASS_SUMMARY_GET_CLASS (hms)->concentration_native (hms, cosmo, mdef, Delta, M, z);

  if (!gsl_finite (c) || !(c > 0.0))
    g_error ("nc_halo_mass_summary_concentration_at_mass: `%s' gives the concentration c = %g at M = %g and z = %g; "
             "it must be finite and positive.", G_OBJECT_TYPE_NAME (hms), c, M, z);

  return c;
}

#define _VIRIAL_DELTA(x) (18.0 * M_PI * M_PI + 82.0 * (x) - 39.0 * (x) * (x))

/**
 * nc_halo_mass_summary_Delta:
 * @hms: a #NcHaloMassSummary
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * This function computes the overdensity with respect to the mass density $\Delta$.
 *
 * The virial overdensity in units of the critical density.
 * Following Colossus code (Diemer 2018) INCLUIR REF!
 * This function uses the fitting formula of Bryan & Norman 1998 INCLUIR REF!
 *
 * Returns: the value of $\Delta$.
 */
gdouble
nc_halo_mass_summary_Delta (NcHaloMassSummary *hms, NcHICosmo *cosmo, const gdouble z)
{
  NcHaloMassSummaryPrivate * const self = nc_halo_mass_summary_get_instance_private (hms);

  switch (self->mdef)
  {
    case NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN:
    case NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL:

      return self->Delta;

    case NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL:
    {
      const gdouble x = nc_hicosmo_E2Omega_m (cosmo, z) / nc_hicosmo_E2 (cosmo, z) - 1.0;

      return _VIRIAL_DELTA (x);
    }
    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */

      return 0.0; /* LCOV_EXCL_LINE */
  }
}

/**
 * nc_halo_mass_summary_rho_bg:
 * @hms: a #NcHaloMassSummary
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * This function computes the background mass density $\rho_\mathrm{bg}$ in $M_\odot\mathrm{Mpc}^{-3}$.
 *
 * Returns: the value of $\rho_\mathrm{bg}\;\left[M_\odot\mathrm{Mpc}^{-3}\right]$.
 */
gdouble
nc_halo_mass_summary_rho_bg (NcHaloMassSummary *hms, NcHICosmo *cosmo, const gdouble z)
{
  NcHaloMassSummaryPrivate * const self = nc_halo_mass_summary_get_instance_private (hms);

  switch (self->mdef)
  {
    case NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN:

      return ncm_c_crit_mass_density_h2_solar_mass_Mpc3 () * nc_hicosmo_h2 (cosmo) * nc_hicosmo_E2Omega_m (cosmo, z);

    case NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL:
    case NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL:

      return ncm_c_crit_mass_density_h2_solar_mass_Mpc3 () * nc_hicosmo_h2 (cosmo) * nc_hicosmo_E2 (cosmo, z);

    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */

      return 0.0; /* LCOV_EXCL_LINE */
  }
}

/**
 * nc_halo_mass_summary_Delta_rho_bg:
 * @hms: a #NcHaloMassSummary
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * This function computes the mass density threshold $\Delta\,\rho_bg$ in $M_\odot\mathrm{Mpc}^{-3}$.
 *
 * Returns: the value of $\Delta\,\rho_bg\;\left[M_\odot\mathrm{Mpc}^{-3}\right]$.
 */
gdouble
nc_halo_mass_summary_Delta_rho_bg (NcHaloMassSummary *hms, NcHICosmo *cosmo, const gdouble z)
{
  NcHaloMassSummaryPrivate * const self = nc_halo_mass_summary_get_instance_private (hms);

  return _nc_halo_mass_summary_threshold (cosmo, self->mdef, self->Delta, z);
}

/*
 * The density threshold of a mass definition at redshift z, in solar masses per Mpc^3:
 * Delta rho_m (z) for mean, Delta rho_crit (z) for critical and Delta_vir (z) rho_crit (z)
 * for virial, where Delta is not used.
 */
static gdouble
_nc_halo_mass_summary_threshold (NcHICosmo *cosmo, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, const gdouble z)
{
  switch (mdef)
  {
    case NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN:

      return Delta * ncm_c_crit_mass_density_h2_solar_mass_Mpc3 () * nc_hicosmo_h2 (cosmo) * nc_hicosmo_E2Omega_m (cosmo, z);

    case NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL:

      return Delta * ncm_c_crit_mass_density_h2_solar_mass_Mpc3 () * nc_hicosmo_h2 (cosmo) * nc_hicosmo_E2 (cosmo, z);

    case NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL:
    {
      const gdouble E2 = nc_hicosmo_E2 (cosmo, z);
      const gdouble x  = nc_hicosmo_E2Omega_m (cosmo, z) / E2 - 1.0;

      return _VIRIAL_DELTA (x) * ncm_c_crit_mass_density_h2_solar_mass_Mpc3 () * nc_hicosmo_h2 (cosmo) * E2;
    }
    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */

      return 0.0; /* LCOV_EXCL_LINE */
  }
}

