/***************************************************************************
 *            nc_halo_model_integrator.c
 *
 *  Thu Dec 10 12:10:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_halo_model_integrator.c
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
 * NcHaloModelIntegrator:
 *
 * Mass integrals of the halo model of the matter power spectrum.
 *
 * Computes the two-halo and one-halo integrals $I_1^1 (k, z)$ and $I_2^0 (k, z)$ over the
 * halo mass function, between a lower and an upper mass limit chosen from the tolerance.
 * The fractions of the mass and of the bias-weighted mass missing from that range are
 * added back in two parts. The tail of the mass function below the lower limit, estimated
 * from the slope of the weight in the lowest half decade, is placed in halos at the lower
 * limit. The rest of the mass is outside halos: it enters $I_1^1$ with the profile
 * transform $u = 1$ and does not enter $I_2^0$, so that $I_1^1 \to 1$ as $k \to 0$. The
 * cosmology and the halo density profile are arguments of the evaluation. One evaluation
 * runs at a time on one object.
 * See <a href="../../theory/nc/lss/halo/halo_model.html">Halo Model of the Matter Power
 * Spectrum</a>.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/halo/nc_halo_model_integrator.h"
#include "ncm/algebra/ncm_spectral.h"
#include "ncm/algebra/ncm_spectral_panels.h"
#include "ncm/algebra/ncm_spectral_panels_builder.h"
#include "ncm/core/ncm_c.h"

#include <math.h>
#include <gsl/gsl_math.h>

typedef struct _NcHaloModelIntegratorPrivate
{
  NcHaloBias *bias;
  gdouble reltol;
  /* One builder per number of rows: a builder reallocates its work space when that number changes */
  NcmSpectralPanelsBuilder *factors_builder;
  NcmSpectralPanelsBuilder *products_builder;
  GPtrArray *blocks;
  GArray *scales;
  GArray *coeffs;
  NcmSpectralPanels *factors;
  NcmSpectralPanels *products;
  GArray *cheb;
  NcmVector *fvec;
} NcHaloModelIntegratorPrivate;

struct _NcHaloModelIntegrator
{
  GObject parent_instance;
};

/* Rows of the panels of the factors that do not depend on k */
enum
{
  NC_HALO_MODEL_INTEGRATOR_ROW_W_M = 0,
  NC_HALO_MODEL_INTEGRATOR_ROW_W_B,
  NC_HALO_MODEL_INTEGRATOR_ROW_LN_C,
  NC_HALO_MODEL_INTEGRATOR_ROW_W_M_M,
  NC_HALO_MODEL_INTEGRATOR_ROW_LEN,
};

/* The sums over the blocks of one evaluation */
typedef struct _NcHaloModelIntegratorSums
{
  gdouble w_m;
  gdouble w_b;
  gdouble w_m_M;
  gdouble w_b_u;
  gdouble w_m_M_u2;
} NcHaloModelIntegratorSums;

/* The state of one evaluation, read by the two panel callbacks */
typedef struct _NcHaloModelIntegratorEval
{
  NcHaloModelIntegratorPrivate *self;
  NcHaloMassFunction *mfp;
  NcHICosmo *cosmo;
  NcHaloDensityProfile *dp;
  NcHaloMassSummary *hms;
  NcmSpectralPanels *factors;
  gdouble z;
  gdouble k;
  gdouble rho_m;
  gdouble Delta_rho_bg;
  gdouble abstol;
  gdouble scale_max;
  gdouble in_scale;
  gdouble out_scale;
  gboolean negative;
  gdouble lnM_negative;
} NcHaloModelIntegratorEval;

enum
{
  PROP_0,
  PROP_BIAS,
  PROP_RELTOL,
  PROP_LEN,
};

G_DEFINE_TYPE_WITH_PRIVATE (NcHaloModelIntegrator, nc_halo_model_integrator, G_TYPE_OBJECT);

/* Width in ln M of the blocks the mass range is extended by */
#define NC_HALO_MODEL_INTEGRATOR_BLOCK (0.5 * M_LN10)
/* The mass, in solar masses, the block grid starts from */
#define NC_HALO_MODEL_INTEGRATOR_LNM_START (13.0 * M_LN10)
/* Smallest lower mass limit, in solar masses, of the search */
#define NC_HALO_MODEL_INTEGRATOR_LNM_LOWEST (-12.0 * M_LN10)
/* Absolute tolerance of a panel in units of reltol, for functions of order one per unit ln M */
#define NC_HALO_MODEL_INTEGRATOR_ABSTOL_FACTOR (1.0e-3)

static void
nc_halo_model_integrator_init (NcHaloModelIntegrator *hmi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  self->bias             = NULL;
  self->reltol           = 0.0;
  self->factors_builder  = NULL;
  self->products_builder = NULL;
  self->blocks           = NULL;
  self->scales           = NULL;
  self->coeffs           = NULL;
  self->factors          = NULL;
  self->products         = NULL;
  self->cheb             = NULL;
  self->fvec             = NULL;
}

static void
_nc_halo_model_integrator_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcHaloModelIntegrator *hmi                = NC_HALO_MODEL_INTEGRATOR (object);
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  g_return_if_fail (NC_IS_HALO_MODEL_INTEGRATOR (object));

  switch (prop_id)
  {
    case PROP_BIAS:
      self->bias = g_value_dup_object (value);
      break;
    case PROP_RELTOL:
      nc_halo_model_integrator_set_reltol (hmi, g_value_get_double (value));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_model_integrator_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcHaloModelIntegrator *hmi                = NC_HALO_MODEL_INTEGRATOR (object);
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  g_return_if_fail (NC_IS_HALO_MODEL_INTEGRATOR (object));

  switch (prop_id)
  {
    case PROP_BIAS:
      g_value_set_object (value, self->bias);
      break;
    case PROP_RELTOL:
      g_value_set_double (value, self->reltol);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_halo_model_integrator_constructed (GObject *object)
{
  /* Chain up : start */
  G_OBJECT_CLASS (nc_halo_model_integrator_parent_class)->constructed (object);
  {
    NcHaloModelIntegrator *hmi                = NC_HALO_MODEL_INTEGRATOR (object);
    NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

    self->factors_builder  = ncm_spectral_panels_builder_new ();
    self->products_builder = ncm_spectral_panels_builder_new ();
    self->blocks           = g_ptr_array_new_with_free_func ((GDestroyNotify) ncm_spectral_panels_free);
    self->factors          = ncm_spectral_panels_new (NC_HALO_MODEL_INTEGRATOR_ROW_LEN);
    self->products         = ncm_spectral_panels_new (2);
    self->scales           = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->coeffs           = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->cheb             = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->fvec             = ncm_vector_new (NC_HALO_MODEL_INTEGRATOR_ROW_LEN);

    /* ln M is negative below one solar mass */
    ncm_spectral_panels_builder_set_min_panels_per_efold (self->factors_builder, 0.0);
    ncm_spectral_panels_builder_set_min_panels_per_efold (self->products_builder, 0.0);
  }
}

static void
_nc_halo_model_integrator_dispose (GObject *object)
{
  NcHaloModelIntegrator *hmi                = NC_HALO_MODEL_INTEGRATOR (object);
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  nc_halo_bias_clear (&self->bias);
  ncm_spectral_panels_builder_clear (&self->factors_builder);
  ncm_spectral_panels_builder_clear (&self->products_builder);
  g_clear_pointer (&self->blocks, g_ptr_array_unref);
  ncm_spectral_panels_clear (&self->factors);
  ncm_spectral_panels_clear (&self->products);
  ncm_vector_clear (&self->fvec);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_halo_model_integrator_parent_class)->dispose (object);
}

static void
_nc_halo_model_integrator_finalize (GObject *object)
{
  NcHaloModelIntegrator *hmi                = NC_HALO_MODEL_INTEGRATOR (object);
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  g_clear_pointer (&self->scales, g_array_unref);
  g_clear_pointer (&self->coeffs, g_array_unref);
  g_clear_pointer (&self->cheb, g_array_unref);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_halo_model_integrator_parent_class)->finalize (object);
}

static void
nc_halo_model_integrator_class_init (NcHaloModelIntegratorClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);

  object_class->set_property = &_nc_halo_model_integrator_set_property;
  object_class->get_property = &_nc_halo_model_integrator_get_property;
  object_class->constructed  = &_nc_halo_model_integrator_constructed;
  object_class->dispose      = &_nc_halo_model_integrator_dispose;
  object_class->finalize     = &_nc_halo_model_integrator_finalize;

  /**
   * NcHaloModelIntegrator:bias:
   *
   * The halo bias. Its mass function is the mass function of the integrals.
   */
  g_object_class_install_property (object_class,
                                   PROP_BIAS,
                                   g_param_spec_object ("bias",
                                                        NULL,
                                                        "Halo bias",
                                                        NC_TYPE_HALO_BIAS,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcHaloModelIntegrator:reltol:
   *
   * Relative tolerance of each integral: of the panel quadrature and of the two mass
   * limits.
   */
  g_object_class_install_property (object_class,
                                   PROP_RELTOL,
                                   g_param_spec_double ("reltol",
                                                        NULL,
                                                        "Relative tolerance",
                                                        GSL_DBL_EPSILON, 1.0e-1, NC_HALO_MODEL_INTEGRATOR_DEFAULT_RELTOL,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));
}

/**
 * nc_halo_model_integrator_new:
 * @bias: a #NcHaloBias
 *
 * Creates a new #NcHaloModelIntegrator for the mass function of @bias.
 *
 * Returns: (transfer full): a new #NcHaloModelIntegrator.
 */
NcHaloModelIntegrator *
nc_halo_model_integrator_new (NcHaloBias *bias)
{
  NcHaloModelIntegrator *hmi = g_object_new (NC_TYPE_HALO_MODEL_INTEGRATOR,
                                             "bias", bias,
                                             NULL);

  return hmi;
}

/**
 * nc_halo_model_integrator_ref:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Increases the reference count of @hmi by one.
 *
 * Returns: (transfer full): @hmi.
 */
NcHaloModelIntegrator *
nc_halo_model_integrator_ref (NcHaloModelIntegrator *hmi)
{
  return g_object_ref (hmi);
}

/**
 * nc_halo_model_integrator_free:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Decreases the reference count of @hmi by one.
 *
 */
void
nc_halo_model_integrator_free (NcHaloModelIntegrator *hmi)
{
  g_object_unref (hmi);
}

/**
 * nc_halo_model_integrator_clear:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Decreases the reference count of *@hmi by one and sets the pointer *@hmi to NULL.
 *
 */
void
nc_halo_model_integrator_clear (NcHaloModelIntegrator **hmi)
{
  g_clear_object (hmi);
}

/**
 * nc_halo_model_integrator_set_reltol:
 * @hmi: a #NcHaloModelIntegrator
 * @reltol: relative tolerance
 *
 * Sets the relative tolerance of each integral.
 *
 */
void
nc_halo_model_integrator_set_reltol (NcHaloModelIntegrator *hmi, const gdouble reltol)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  g_assert_cmpfloat (reltol, >, 0.0);

  self->reltol = reltol;
}

/**
 * nc_halo_model_integrator_get_reltol:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Returns: the relative tolerance of each integral.
 */
gdouble
nc_halo_model_integrator_get_reltol (NcHaloModelIntegrator *hmi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  return self->reltol;
}

/**
 * nc_halo_model_integrator_peek_bias:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Returns: (transfer none): the halo bias.
 */
NcHaloBias *
nc_halo_model_integrator_peek_bias (NcHaloModelIntegrator *hmi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  return self->bias;
}

static void _nc_halo_model_integrator_check_mass_def (NcHaloMassFunction *mfp, NcHaloMassSummary *hms);
static void _nc_halo_model_integrator_add_block (NcHaloModelIntegratorEval *ev, const guint n_blocks, const gint j, NcHaloModelIntegratorSums *sums, NcHaloModelIntegratorSums *block_sums);
static gdouble _nc_halo_model_integrator_tail (const gdouble w_a, const gdouble w_b, const gdouble dlnM, const gdouble missing);
static void _nc_halo_model_integrator_factors (gpointer user_data, guint i, gdouble lnM, NcmVector *fval);
static void _nc_halo_model_integrator_products (gpointer user_data, guint i, gdouble lnM, NcmVector *fval);
static gdouble _nc_halo_model_integrator_w_m_M (NcHaloModelIntegratorEval *ev, const gdouble lnM);
static gdouble _nc_halo_model_integrator_u (NcHaloModelIntegratorEval *ev, const gdouble lnM, const gdouble c);
static gdouble _nc_halo_model_integrator_integrate_row (NcHaloModelIntegratorPrivate * const self, NcmSpectralPanels *sp, const guint row);

/**
 * nc_halo_model_integrator_eval:
 * @hmi: a #NcHaloModelIntegrator
 * @cosmo: a #NcHICosmo
 * @dp: a #NcHaloDensityProfile
 * @z: redshift $z$
 * @k: (element-type gdouble): comoving wavenumbers $k\;\left[\mathrm{Mpc}^{-1}\right]$
 * @I_1_1: (out callee-allocates) (transfer full) (element-type gdouble): the integrals $I_1^1 (k, z)$
 * @I_2_0: (out callee-allocates) (transfer full) (element-type gdouble): the integrals $I_2^0 (k, z)\;\left[\mathrm{Mpc}^3\right]$
 * @M_min: (out) (optional): the lower mass limit, in solar masses
 * @F_m: (out) (optional): the fraction of the mass in halos above @M_min
 * @F_b: (out) (optional): the fraction of the bias-weighted mass in halos above @M_min
 *
 * Computes the two integrals at redshift @z for every wavenumber of @k, each to the
 * relative tolerance #NcHaloModelIntegrator:reltol. The concentration of each mass comes
 * from the mass summary of @dp. A C caller may pass in @I_1_1 and @I_2_0 arrays to reuse,
 * or pointers to %NULL.
 *
 * It is an error when the mass function and the mass summary of @dp use different mass
 * definitions or the friends-of-friends one, when the mass function or the bias is
 * negative in the mass range, when the halos above @M_min hold more than the total mass
 * or bias-weighted mass, and when the mass limits leave the range of the variance of
 * the mass function before the tolerance is reached.
 */
void
nc_halo_model_integrator_eval (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, NcHaloDensityProfile *dp, const gdouble z, GArray *k, GArray **I_1_1, GArray **I_2_0, gdouble *M_min, gdouble *F_m, gdouble *F_b)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);
  NcHaloMassFunction *mfp                   = nc_halo_bias_peek_mass_function (self->bias);
  NcHaloMassSummary *hms                    = nc_halo_density_profile_peek_mass_summary (dp);
  const gdouble block                       = NC_HALO_MODEL_INTEGRATOR_BLOCK;
  NcHaloModelIntegratorSums sums            = {0.0, 0.0, 0.0, 0.0, 0.0};
  NcHaloModelIntegratorSums bs;
  NcHaloModelIntegratorEval ev;
  gdouble lnM_top, lnM_min, lnM_max, u_min, c_min, tail_m, tail_b;
  guint n_up = 0, n_down = 0, n_blocks = 0;
  guint i;

  g_assert_cmpuint (k->len, >, 0);

  nc_halo_mass_function_prepare_if_needed (mfp, cosmo);
  _nc_halo_model_integrator_check_mass_def (mfp, hms);

  ev.self         = self;
  ev.mfp          = mfp;
  ev.cosmo        = cosmo;
  ev.dp           = dp;
  ev.hms          = hms;
  ev.factors      = NULL;
  ev.z            = z;
  ev.k            = 0.0;
  ev.rho_m        = nc_hicosmo_Omega_m0h2 (cosmo) * ncm_c_crit_mass_density_h2_solar_mass_Mpc3 ();
  ev.Delta_rho_bg = nc_halo_mass_summary_Delta_rho_bg (hms, cosmo, z);
  ev.abstol       = NC_HALO_MODEL_INTEGRATOR_ABSTOL_FACTOR * self->reltol;
  ev.scale_max    = 0.0;
  ev.in_scale     = 1.0;
  ev.out_scale    = 1.0;
  ev.negative     = FALSE;
  ev.lnM_negative = 0.0;

  for (i = 0; i < k->len; i++)
    ev.k = GSL_MAX (ev.k, g_array_index (k, gdouble, i));

  g_array_set_size (self->scales, 0);

  lnM_top = nc_halo_mass_function_lnR_to_lnM (mfp, cosmo, log (ncm_powspec_filter_get_r_max (nc_halo_mass_function_peek_psf (mfp))));

  /*
   * Upper limit: blocks are added above the starting mass until one block holds less
   * than reltol of the sums of w_b and of w_m M / rho_m above the starting mass.
   */
  do {
    if (NC_HALO_MODEL_INTEGRATOR_LNM_START + (n_up + 1) * block > lnM_top)
      g_error ("nc_halo_model_integrator_eval: the upper mass limit reached the largest mass of the variance, %g solar masses, before the tolerance %g.",
               exp (lnM_top), self->reltol);

    _nc_halo_model_integrator_add_block (&ev, n_blocks++, n_up, &sums, &bs);
    n_up++;
  } while ((bs.w_b > self->reltol * sums.w_b) || (bs.w_m_M > self->reltol * sums.w_m_M));

  lnM_max = NC_HALO_MODEL_INTEGRATOR_LNM_START + n_up * block;

  /*
   * Lower limit: blocks are added below the starting mass until the two truncation
   * bounds at the lower edge M_min, at the largest wavenumber, are below reltol. The
   * mass 1 - F_m and the bias-weighted mass 1 - F_b outside the halos above M_min are
   * each split in two parts. The halos below M_min hold the tail of the weight,
   * estimated from its slope in the last block, and are placed at M_min. The remainder
   * is outside halos: it enters I_1^1 with u = 1 and does not enter I_2^0. The bounds are
   * the changes that moving the tails from M_min to zero mass would make.
   */
  while (TRUE)
  {
    const gint j           = -((gint) n_down + 1);
    const gdouble lnM_b    = NC_HALO_MODEL_INTEGRATOR_LNM_START + (j + 1) * block;
    NcmSpectralPanels *bsp = NULL;
    gdouble w_m_a, w_b_a, w_m_b, w_b_b, bound_1, bound_2;

    lnM_min = NC_HALO_MODEL_INTEGRATOR_LNM_START + j * block;

    if (lnM_min < NC_HALO_MODEL_INTEGRATOR_LNM_LOWEST)
      g_error ("nc_halo_model_integrator_eval: the lower mass limit reached %g solar masses before the tolerance %g.",
               exp (NC_HALO_MODEL_INTEGRATOR_LNM_LOWEST), self->reltol);

    _nc_halo_model_integrator_add_block (&ev, n_blocks++, j, &sums, &bs);
    n_down++;

    bsp = g_ptr_array_index (self->blocks, n_blocks - 1);

    ncm_spectral_panels_eval (bsp, lnM_min, self->fvec);
    w_m_a = ncm_vector_get (self->fvec, NC_HALO_MODEL_INTEGRATOR_ROW_W_M);
    w_b_a = ncm_vector_get (self->fvec, NC_HALO_MODEL_INTEGRATOR_ROW_W_B);

    ncm_spectral_panels_eval (bsp, lnM_b, self->fvec);
    w_m_b = ncm_vector_get (self->fvec, NC_HALO_MODEL_INTEGRATOR_ROW_W_M);
    w_b_b = ncm_vector_get (self->fvec, NC_HALO_MODEL_INTEGRATOR_ROW_W_B);

    tail_m = _nc_halo_model_integrator_tail (w_m_a, w_m_b, block, 1.0 - sums.w_m);
    tail_b = _nc_halo_model_integrator_tail (w_b_a, w_b_b, block, 1.0 - sums.w_b);

    c_min   = nc_halo_mass_summary_concentration_at_mass (hms, cosmo, exp (lnM_min), z);
    u_min   = _nc_halo_model_integrator_u (&ev, lnM_min, c_min);
    bound_1 = fabs (tail_b) * (1.0 - u_min) / fabs (sums.w_b_u + tail_b * u_min + (1.0 - sums.w_b - tail_b));
    bound_2 = fabs (tail_m) * exp (lnM_min) / ev.rho_m * u_min * u_min / sums.w_m_M_u2;

    if ((bound_1 <= self->reltol) && (bound_2 <= self->reltol))
      break;
  }

  if (ev.negative)
    g_error ("nc_halo_model_integrator_eval: the mass function or the bias is negative at %g solar masses, z = %g.",
             exp (ev.lnM_negative), z);

  if ((sums.w_m > 1.0) || (sums.w_b > 1.0))
    g_error ("nc_halo_model_integrator_eval: the halos above %g solar masses hold the fraction %.15g of the mass and %.15g of the bias-weighted mass at z = %g; "
             "a fraction above 1 means that the mass function and the bias are not consistent with the mean density.",
             exp (lnM_min), sums.w_m, sums.w_b, z);

  /*
   * The panels of the factors on the whole range, from the blocks in ascending order,
   * with the row of w_m M / rho_m multiplied by the scale of its block.
   */
  ncm_spectral_panels_reset (self->factors);

  for (i = 0; i < n_blocks; i++)
  {
    const guint ib         = (i < n_down) ? (n_up + n_down - 1 - i) : (i - n_down);
    NcmSpectralPanels *bsp = g_ptr_array_index (self->blocks, ib);
    const gdouble scale    = g_array_index (self->scales, gdouble, ib);
    const guint np         = ncm_spectral_panels_get_n_panels (bsp);
    guint j;

    for (j = 0; j < np; j++)
    {
      gdouble a, b;
      guint N, l;
      const gdouble *coeffs = ncm_spectral_panels_peek_panel (bsp, j, &a, &b, &N);

      g_array_set_size (self->coeffs, 0);
      g_array_append_vals (self->coeffs, coeffs, NC_HALO_MODEL_INTEGRATOR_ROW_LEN * N);

      for (l = 0; l < N; l++)
        g_array_index (self->coeffs, gdouble, NC_HALO_MODEL_INTEGRATOR_ROW_W_M_M * N + l) *= scale;

      ncm_spectral_panels_append_data (self->factors, a, b, (gdouble *) self->coeffs->data, N, N);
    }
  }

  if (*I_1_1 == NULL)
    *I_1_1 = g_array_new (FALSE, FALSE, sizeof (gdouble));

  if (*I_2_0 == NULL)
    *I_2_0 = g_array_new (FALSE, FALSE, sizeof (gdouble));

  g_array_set_size (*I_1_1, k->len);
  g_array_set_size (*I_2_0, k->len);

  /* The one-halo integrand is divided by its integral at the largest wavenumber */
  ev.factors   = self->factors;
  ev.in_scale  = 1.0;
  ev.out_scale = sums.w_m_M_u2;

  for (i = 0; i < k->len; i++)
  {
    gdouble two_halo, one_halo;

    ev.k = g_array_index (k, gdouble, i);

    ncm_spectral_panels_builder_build (self->products_builder, &_nc_halo_model_integrator_products, &ev, lnM_min, lnM_max, NULL, NULL, NULL, self->reltol, ev.abstol, self->products);

    two_halo = _nc_halo_model_integrator_integrate_row (self, self->products, 0);
    one_halo = _nc_halo_model_integrator_integrate_row (self, self->products, 1) * ev.out_scale;
    u_min    = _nc_halo_model_integrator_u (&ev, lnM_min, c_min);

    g_array_index (*I_1_1, gdouble, i) = two_halo + tail_b * u_min + (1.0 - sums.w_b - tail_b);
    g_array_index (*I_2_0, gdouble, i) = one_halo + tail_m * exp (lnM_min) / ev.rho_m * u_min * u_min;

    if (!gsl_finite (g_array_index (*I_1_1, gdouble, i)) || !gsl_finite (g_array_index (*I_2_0, gdouble, i)))
      g_error ("nc_halo_model_integrator_eval: non-finite integral at k = %g, z = %g.", ev.k, z);
  }

  if (M_min != NULL)
    *M_min = exp (lnM_min);

  if (F_m != NULL)
    *F_m = sums.w_m;

  if (F_b != NULL)
    *F_b = sums.w_b;
}

/*
 * The mass function and the mass summary use the same mass definition: the same kind
 * and, for the mean and critical kinds, the same Delta. The friends-of-friends
 * definition has no radius r_Delta. Anything else is an error.
 */
static void
_nc_halo_model_integrator_check_mass_def (NcHaloMassFunction *mfp, NcHaloMassSummary *hms)
{
  NcMultiplicityFunc *mulf                 = nc_halo_mass_function_peek_multiplicity_function (mfp);
  const NcMultiplicityFuncMassDef mdef_mf  = nc_multiplicity_func_get_mdef (mulf);
  const NcHaloMassSummaryMassDef mdef_hms  = nc_halo_mass_summary_get_mdef (hms);
  const gchar *names_mf[]                  = {"mean", "critical", "virial", "friends-of-friends"};
  const gchar *names_hms[]                 = {"mean", "critical", "virial"};
  const NcHaloMassSummaryMassDef same_as[] = {NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL};

  g_assert_cmpint (mdef_mf, <, NC_MULTIPLICITY_FUNC_MASS_DEF_LEN);
  g_assert_cmpint (mdef_hms, <, NC_HALO_MASS_SUMMARY_MASS_DEF_LEN);

  if (mdef_mf == NC_MULTIPLICITY_FUNC_MASS_DEF_FOF)
    g_error ("nc_halo_model_integrator_eval: the mass function uses the friends-of-friends mass definition, which has no radius r_Delta.");

  if (same_as[mdef_mf] != mdef_hms)
    g_error ("nc_halo_model_integrator_eval: the mass function uses the %s mass definition and the mass summary the %s one.",
             names_mf[mdef_mf], names_hms[mdef_hms]);

  if (mdef_hms != NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL)
  {
    const gdouble Delta_mf  = nc_multiplicity_func_get_Delta (mulf);
    const gdouble Delta_hms = nc_halo_mass_summary_get_Delta (hms);

    if (Delta_mf != Delta_hms)
      g_error ("nc_halo_model_integrator_eval: the mass function uses Delta = %g (%s) and the mass summary Delta = %g (%s).",
               Delta_mf, names_mf[mdef_mf], Delta_hms, names_hms[mdef_hms]);
  }
}

/*
 * Builds the panels of the factors on the block j of the grid, the masses between
 * NC_HALO_MODEL_INTEGRATOR_LNM_START + j NC_HALO_MODEL_INTEGRATOR_BLOCK and the same with
 * j + 1, and the panels of the two products at the wavenumber ev->k on the same block. It
 * is the n_blocks-th block of the evaluation. Writes the five integrals of the block to
 * block_sums and adds them to sums; the panels of the factors are kept in self->blocks.
 * Both edges are computed from j, so that neighboring blocks share the same value.
 *
 * The row of w_m M / rho_m and the one-halo integrand are divided by the scale of the
 * block, the largest w_m M / rho_m at the block edges of the evaluation so far, kept in
 * self->scales. With rows of order one or less per unit ln M, one absolute tolerance
 * serves all of them, and a panel where the integrand is negligible is accepted without
 * resolving its relative noise.
 */
static void
_nc_halo_model_integrator_add_block (NcHaloModelIntegratorEval *ev, const guint n_blocks, const gint j, NcHaloModelIntegratorSums *sums, NcHaloModelIntegratorSums *block_sums)
{
  NcHaloModelIntegratorPrivate * const self = ev->self;
  const gdouble lnMa                        = NC_HALO_MODEL_INTEGRATOR_LNM_START + j * NC_HALO_MODEL_INTEGRATOR_BLOCK;
  const gdouble lnMb                        = NC_HALO_MODEL_INTEGRATOR_LNM_START + (j + 1) * NC_HALO_MODEL_INTEGRATOR_BLOCK;
  NcmSpectralPanels *bsp;

  if (n_blocks == self->blocks->len)
    g_ptr_array_add (self->blocks, ncm_spectral_panels_new (NC_HALO_MODEL_INTEGRATOR_ROW_LEN));

  bsp = g_ptr_array_index (self->blocks, n_blocks);

  ev->scale_max = GSL_MAX (ev->scale_max, _nc_halo_model_integrator_w_m_M (ev, lnMa));
  ev->scale_max = GSL_MAX (ev->scale_max, _nc_halo_model_integrator_w_m_M (ev, lnMb));

  if (!(ev->scale_max > 0.0) || !gsl_finite (ev->scale_max))
    g_error ("_nc_halo_model_integrator_add_block: the mass function is not positive and finite at %g and %g solar masses, z = %g.",
             exp (lnMa), exp (lnMb), ev->z);

  ev->in_scale  = ev->scale_max;
  ev->out_scale = ev->scale_max;
  g_array_append_val (self->scales, ev->scale_max);

  ncm_spectral_panels_builder_build (self->factors_builder, &_nc_halo_model_integrator_factors, ev, lnMa, lnMb, NULL, NULL, NULL, self->reltol, ev->abstol, bsp);

  ev->factors = bsp;
  ncm_spectral_panels_builder_build (self->products_builder, &_nc_halo_model_integrator_products, ev, lnMa, lnMb, NULL, NULL, NULL, self->reltol, ev->abstol, self->products);

  block_sums->w_m      = _nc_halo_model_integrator_integrate_row (self, bsp, NC_HALO_MODEL_INTEGRATOR_ROW_W_M);
  block_sums->w_b      = _nc_halo_model_integrator_integrate_row (self, bsp, NC_HALO_MODEL_INTEGRATOR_ROW_W_B);
  block_sums->w_m_M    = _nc_halo_model_integrator_integrate_row (self, bsp, NC_HALO_MODEL_INTEGRATOR_ROW_W_M_M) * ev->in_scale;
  block_sums->w_b_u    = _nc_halo_model_integrator_integrate_row (self, self->products, 0);
  block_sums->w_m_M_u2 = _nc_halo_model_integrator_integrate_row (self, self->products, 1) * ev->out_scale;

  sums->w_m      += block_sums->w_m;
  sums->w_b      += block_sums->w_b;
  sums->w_m_M    += block_sums->w_m_M;
  sums->w_b_u    += block_sums->w_b_u;
  sums->w_m_M_u2 += block_sums->w_m_M_u2;
}

/*
 * The integral below the lower edge of a weight that is w_a at that edge and w_b at the
 * upper edge of a block of width dlnM, continued as a power law of the mass: w_a / gamma
 * with gamma = ln (w_b / w_a) / dlnM, at most the missing fraction. When the weight does
 * not grow with the mass in the block the tail is the whole missing fraction.
 */
static gdouble
_nc_halo_model_integrator_tail (const gdouble w_a, const gdouble w_b, const gdouble dlnM, const gdouble missing)
{
  if ((w_a > 0.0) && (w_b > w_a))
    return GSL_MIN (w_a * dlnM / log (w_b / w_a), missing);

  return missing;
}

/*
 * The factors that do not depend on k at the mass exp (lnM): w_m = (dn/dlnM) M / rho_m,
 * w_b = w_m b, ln c and w_m M / rho_m divided by ev->in_scale. Records the first mass
 * with a negative w_m or b.
 */
static void
_nc_halo_model_integrator_factors (gpointer user_data, guint i, gdouble lnM, NcmVector *fval)
{
  NcHaloModelIntegratorEval *ev = (NcHaloModelIntegratorEval *) user_data;
  const gdouble M               = exp (lnM);
  const gdouble sigma           = nc_halo_mass_function_sigma_lnM (ev->mfp, ev->cosmo, lnM, ev->z);
  const gdouble dn_dlnM         = nc_halo_mass_function_dn_dlnM (ev->mfp, ev->cosmo, lnM, ev->z);
  const gdouble b               = nc_halo_bias_eval (ev->self->bias, ev->cosmo, sigma, lnM, ev->z);
  const gdouble c               = nc_halo_mass_summary_concentration_at_mass (ev->hms, ev->cosmo, M, ev->z);
  const gdouble w_m             = dn_dlnM * M / ev->rho_m;

  if (!ev->negative && ((w_m < 0.0) || (b < 0.0)))
  {
    ev->negative     = TRUE;
    ev->lnM_negative = lnM;
  }

  ncm_vector_set (fval, NC_HALO_MODEL_INTEGRATOR_ROW_W_M, w_m);
  ncm_vector_set (fval, NC_HALO_MODEL_INTEGRATOR_ROW_W_B, w_m * b);
  ncm_vector_set (fval, NC_HALO_MODEL_INTEGRATOR_ROW_LN_C, log (c));
  ncm_vector_set (fval, NC_HALO_MODEL_INTEGRATOR_ROW_W_M_M, w_m * M / (ev->rho_m * ev->in_scale));
}

/*
 * The integrands at the mass exp (lnM) and the wavenumber ev->k: w_b u, and
 * w_m (M / rho_m) u^2 divided by ev->out_scale. The row of w_m M / rho_m of ev->factors
 * is in units of ev->in_scale.
 */
static void
_nc_halo_model_integrator_products (gpointer user_data, guint i, gdouble lnM, NcmVector *fval)
{
  NcHaloModelIntegratorEval *ev = (NcHaloModelIntegratorEval *) user_data;
  NcmVector *fvec               = ev->self->fvec;
  gdouble u;

  ncm_spectral_panels_eval (ev->factors, lnM, fvec);

  u = _nc_halo_model_integrator_u (ev, lnM, exp (ncm_vector_get (fvec, NC_HALO_MODEL_INTEGRATOR_ROW_LN_C)));

  ncm_vector_set (fval, 0, ncm_vector_get (fvec, NC_HALO_MODEL_INTEGRATOR_ROW_W_B) * u);
  ncm_vector_set (fval, 1, ncm_vector_get (fvec, NC_HALO_MODEL_INTEGRATOR_ROW_W_M_M) * u * u * ev->in_scale / ev->out_scale);
}

/* w_m M / rho_m = (dn/dlnM) (M / rho_m)^2 at the mass exp (lnM) */
static gdouble
_nc_halo_model_integrator_w_m_M (NcHaloModelIntegratorEval *ev, const gdouble lnM)
{
  const gdouble M_rho = exp (lnM) / ev->rho_m;

  return nc_halo_mass_function_dn_dlnM (ev->mfp, ev->cosmo, lnM, ev->z) * M_rho * M_rho;
}

/*
 * The normalized transform of the profile of a halo of mass exp (lnM) and concentration
 * c at the comoving wavenumber ev->k: the radius r_Delta is physical, so the argument is
 * k (1 + z) r_Delta / c.
 */
static gdouble
_nc_halo_model_integrator_u (NcHaloModelIntegratorEval *ev, const gdouble lnM, const gdouble c)
{
  const gdouble r_Delta = cbrt (3.0 * exp (lnM) / (4.0 * M_PI * ev->Delta_rho_bg));

  return nc_halo_density_profile_eval_dl_fourier (ev->dp, ev->k * (1.0 + ev->z) * r_Delta / c, c);
}

/* The integral of the row of sp over its range */
static gdouble
_nc_halo_model_integrator_integrate_row (NcHaloModelIntegratorPrivate * const self, NcmSpectralPanels *sp, const guint row)
{
  const guint np = ncm_spectral_panels_get_n_panels (sp);
  gdouble res    = 0.0;
  guint i;

  for (i = 0; i < np; i++)
  {
    gdouble a, b;
    guint N;
    const gdouble *coeffs = ncm_spectral_panels_peek_panel (sp, i, &a, &b, &N);

    g_array_set_size (self->cheb, 0);
    g_array_append_vals (self->cheb, coeffs + row * N, N);

    res += ncm_spectral_chebyshev_integrate (self->cheb, a, b);
  }

  return res;
}

