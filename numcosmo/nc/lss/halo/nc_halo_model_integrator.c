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
 * Halo model of the matter power spectrum.
 *
 * Computes the halo model matter power spectrum
 * $P (k, z) = P_\mathrm{lin} (k, z) [I_1^1 (k, z)]^2 + I_2^0 (k, z)$, where $I_1^1$ and
 * $I_2^0$ are the two-halo and one-halo integrals over the halo mass function. The integrals
 * run between a lower and an upper mass limit chosen from the tolerance. The fractions of the
 * mass and of the bias-weighted mass missing from that range are added back in two parts.
 * The halos below the lower limit hold the tail of the mass function, the continuation of
 * the weight as a power law of the mass with its slope in the lowest half decade; their
 * terms are the integrals of that continuation. The rest of the mass is outside halos: it
 * enters $I_1^1$ with the profile transform $u = 1$ and does not enter $I_2^0$, so that
 * $I_1^1 \to 1$ as $k \to 0$.
 *
 * The components are given at construction: the linear matter power spectrum
 * $P_\mathrm{lin}$, the mass function, whose variance uses $P_\mathrm{lin}$, and the bias,
 * which uses that mass function. The cosmology and the halo density profile are arguments
 * of the computation; no model is kept. A copy made with #NcmSerialize keeps these links
 * only with %NCM_SERIALIZE_OPT_KEEP_SHARED; with other options the copied components are
 * distinct objects and the construction aborts.
 *
 * nc_halo_model_integrator_prepare() tabulates $I_1^1$ and $\ln I_2^0$ in $(\ln k, z)$ on
 * the ranges #NcHaloModelIntegrator:kmin to #NcHaloModelIntegrator:kmax and
 * #NcHaloModelIntegrator:zi to #NcHaloModelIntegrator:zf, to the tolerance
 * #NcHaloModelIntegrator:reltol (#NcmSpectralTensorBuilder), each line of fixed redshift
 * computed at a tenth of that tolerance. After the prepare,
 * nc_halo_model_integrator_eval_pk() and nc_halo_model_integrator_eval_pk_array() compute
 * $P$ from reads of the two tables and of $P_\mathrm{lin}$. The error of $P$ comes from
 * the two tables only; its two-halo term carries twice the relative error of $I_1^1$.
 *
 * The integrals are public for the uses that need the two terms of $P$ separately, such as
 * comparisons of the one-halo and two-halo terms with other codes and tests of each
 * integral. nc_halo_model_integrator_eval() computes them at given wavenumbers of one
 * redshift without tables, and also returns the lower mass limit and the fractions of the
 * mass and of the bias-weighted mass above it. nc_halo_model_integrator_eval_I_1_1(),
 * nc_halo_model_integrator_eval_I_2_0() and nc_halo_model_integrator_eval_array() read the
 * integral tables of the last prepare.
 *
 * nc_halo_model_integrator_eval(), nc_halo_model_integrator_prepare() and
 * nc_halo_model_integrator_prepare_if_needed() report the failures that depend on their
 * arguments and on the ranges as a #GError of the domain %NC_HALO_MODEL_INTEGRATOR_ERROR
 * (#NcHaloModelIntegratorError); with a %NULL error location the same failures abort.
 *
 * A change of a range or of the tolerance takes effect at the next prepare. One computation,
 * prepare or array read runs at a time on one object. The scalar reads of the integrals may
 * run concurrently; a scalar read of $P$ also evaluates #NcHaloModelIntegrator:powspec and
 * may run concurrently when that evaluation may.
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
#include "ncm/algebra/ncm_spectral_tensor.h"
#include "ncm/algebra/ncm_spectral_tensor_builder.h"
#include "ncm/model/ncm_model_ctrl.h"
#include "ncm/core/ncm_c.h"
#include "ncm/core/ncm_util.h"

#include <math.h>
#include <string.h>
#include <gsl/gsl_math.h>

typedef struct _NcHaloModelIntegratorPrivate
{
  NcmPowspec *ps_lin;
  NcHaloMassFunction *mfp;
  NcHaloBias *bias;
  gdouble reltol;

  /*
   * One builder per number of rows: a builder reallocates its work space when that number
   * changes
   */
  NcmSpectralPanelsBuilder *factors_builder;
  NcmSpectralPanelsBuilder *products_builder;
  GPtrArray *blocks;
  GArray *scales;
  GArray *coeffs;
  NcmSpectralPanels *factors;
  NcmSpectralPanels *products;
  GArray *cheb;
  NcmVector *fvec;
  /* Requested ranges of the tables, read by prepare only */
  gdouble zi;
  gdouble zf;
  gdouble kmin;
  gdouble kmax;
  /* Tables of I_1^1 and of ln I_2^0 in (ln k, z), filled by prepare */
  NcmSpectralTensorBuilder *table_builder;
  NcmSpectralTensor *I_1_1_table;
  NcmSpectralTensor *lnI_2_0_table;
  NcmModelCtrl *ctrl_cosmo;
  NcmModelCtrl *ctrl_dp;
  /* Lines of fixed z computed during one prepare: their keys and their values */
  GArray *line_keys;
  GArray *line_vals;
  GArray *line_k;
  GArray *line_I_1_1;
  GArray *line_I_2_0;
  /* Work arrays of the array read */
  GArray *read_z;
  GArray *read_lnk;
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
  gdouble reltol;
  gdouble rho_m;
  gdouble Delta_rho_bg;
  gdouble abstol;
  gdouble scale_max;
  gdouble in_scale;
  gdouble out_scale;
  gdouble lny0;
  gboolean table_u;
  gboolean negative;
  gdouble lnM_negative;
} NcHaloModelIntegratorEval;

/*
 * A line of fixed z of a prepare: its wavenumbers, by their number and their ends, and the
 * position of its values in line_vals
 */
typedef struct _NcHaloModelIntegratorLine
{
  gdouble z;
  gdouble lnk_first;
  gdouble lnk_last;
  guint n;
  guint offset;
} NcHaloModelIntegratorLine;

/* The state of one prepare, read by the function that fills the tables */
typedef struct _NcHaloModelIntegratorTable
{
  NcHaloModelIntegrator *hmi;
  NcHICosmo *cosmo;
  NcHaloDensityProfile *dp;
  gdouble reltol;
  gboolean one_halo;
  /* The error of the first line that failed; the callback has no error argument */
  GError *error;
} NcHaloModelIntegratorTable;

enum
{
  PROP_0,
  PROP_POWSPEC,
  PROP_MASS_FUNCTION,
  PROP_BIAS,
  PROP_RELTOL,
  PROP_ZI,
  PROP_ZF,
  PROP_KMIN,
  PROP_KMAX,
  PROP_LEN,
};

/* *INDENT-OFF* */
G_DEFINE_QUARK (nc-halo-model-integrator-error, nc_halo_model_integrator_error)
/* *INDENT-ON* */
G_DEFINE_TYPE_WITH_PRIVATE (NcHaloModelIntegrator, nc_halo_model_integrator, G_TYPE_OBJECT);

/* Width in ln M of the blocks the mass range is extended by */
#define NC_HALO_MODEL_INTEGRATOR_BLOCK (0.5 * M_LN10)
/* The mass, in solar masses, the block grid starts from */
#define NC_HALO_MODEL_INTEGRATOR_LNM_START (13.0 * M_LN10)

/*
 * Absolute tolerance of a panel in units of reltol, for functions of order one per unit
 * ln M
 */
#define NC_HALO_MODEL_INTEGRATOR_ABSTOL_FACTOR (1.0e-3)

/*
 * Tolerance of a line of fixed z of the tables, and of the variance of the mass function
 * in z, in units of reltol
 */
#define NC_HALO_MODEL_INTEGRATOR_LINE_FACTOR (0.1)
/* Fraction of the tolerance given to the coefficients the tables leave out */
#define NC_HALO_MODEL_INTEGRATOR_TRIM_FRAC (0.9)

static void
nc_halo_model_integrator_init (NcHaloModelIntegrator *hmi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  self->ps_lin           = NULL;
  self->mfp              = NULL;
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
  self->zi               = 0.0;
  self->zf               = 0.0;
  self->kmin             = 0.0;
  self->kmax             = 0.0;
  self->table_builder    = NULL;
  self->I_1_1_table      = NULL;
  self->lnI_2_0_table    = NULL;
  self->ctrl_cosmo       = ncm_model_ctrl_new (NULL);
  self->ctrl_dp          = ncm_model_ctrl_new (NULL);
  self->line_keys        = NULL;
  self->line_vals        = NULL;
  self->line_k           = NULL;
  self->line_I_1_1       = NULL;
  self->line_I_2_0       = NULL;
  self->read_z           = NULL;
  self->read_lnk         = NULL;
}

static void
_nc_halo_model_integrator_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcHaloModelIntegrator *hmi                = NC_HALO_MODEL_INTEGRATOR (object);
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  g_return_if_fail (NC_IS_HALO_MODEL_INTEGRATOR (object));

  switch (prop_id)
  {
    case PROP_POWSPEC:
      self->ps_lin = g_value_dup_object (value);
      break;
    case PROP_MASS_FUNCTION:
      self->mfp = g_value_dup_object (value);
      break;
    case PROP_BIAS:
      self->bias = g_value_dup_object (value);
      break;
    case PROP_RELTOL:
      nc_halo_model_integrator_set_reltol (hmi, g_value_get_double (value));
      break;
    case PROP_ZI:
      nc_halo_model_integrator_set_zi (hmi, g_value_get_double (value));
      break;
    case PROP_ZF:
      nc_halo_model_integrator_set_zf (hmi, g_value_get_double (value));
      break;
    case PROP_KMIN:
      nc_halo_model_integrator_set_kmin (hmi, g_value_get_double (value));
      break;
    case PROP_KMAX:
      nc_halo_model_integrator_set_kmax (hmi, g_value_get_double (value));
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
    case PROP_POWSPEC:
      g_value_set_object (value, self->ps_lin);
      break;
    case PROP_MASS_FUNCTION:
      g_value_set_object (value, self->mfp);
      break;
    case PROP_BIAS:
      g_value_set_object (value, self->bias);
      break;
    case PROP_RELTOL:
      g_value_set_double (value, self->reltol);
      break;
    case PROP_ZI:
      g_value_set_double (value, self->zi);
      break;
    case PROP_ZF:
      g_value_set_double (value, self->zf);
      break;
    case PROP_KMIN:
      g_value_set_double (value, self->kmin);
      break;
    case PROP_KMAX:
      g_value_set_double (value, self->kmax);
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

    if ((self->ps_lin == NULL) || (self->mfp == NULL) || (self->bias == NULL))
      g_error ("nc_halo_model_integrator: the linear power spectrum, the mass function and the bias must all be set.");

    if (nc_halo_bias_peek_mass_function (self->bias) != self->mfp)
      g_error ("nc_halo_model_integrator: the bias `%s' uses another mass function than the one of the integrator.",
               G_OBJECT_TYPE_NAME (self->bias));

    if (ncm_powspec_filter_peek_powspec (nc_halo_mass_function_peek_psf (self->mfp)) != self->ps_lin)
      g_error ("nc_halo_model_integrator: the variance of the mass function uses another power spectrum than "
               "the linear power spectrum `%s' of the integrator.", G_OBJECT_TYPE_NAME (self->ps_lin));

    self->factors_builder  = ncm_spectral_panels_builder_new ();
    self->products_builder = ncm_spectral_panels_builder_new ();
    self->blocks           = g_ptr_array_new_with_free_func ((GDestroyNotify) ncm_spectral_panels_free);
    self->factors          = ncm_spectral_panels_new (NC_HALO_MODEL_INTEGRATOR_ROW_LEN);
    self->products         = ncm_spectral_panels_new (2);
    self->scales           = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->coeffs           = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->cheb             = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->fvec             = ncm_vector_new (NC_HALO_MODEL_INTEGRATOR_ROW_LEN);

    self->table_builder = ncm_spectral_tensor_builder_new ();
    self->I_1_1_table   = ncm_spectral_tensor_new (2);
    self->lnI_2_0_table = ncm_spectral_tensor_new (2);
    self->line_keys     = g_array_new (FALSE, FALSE, sizeof (NcHaloModelIntegratorLine));
    self->line_vals     = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->line_k        = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->line_I_1_1    = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->line_I_2_0    = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->read_z        = g_array_new (FALSE, FALSE, sizeof (gdouble));
    self->read_lnk      = g_array_new (FALSE, FALSE, sizeof (gdouble));

    /* ln M is negative below one solar mass */
    ncm_spectral_panels_builder_set_min_panels_per_efold (self->factors_builder, 0.0);
    ncm_spectral_panels_builder_set_min_panels_per_efold (self->products_builder, 0.0);
    ncm_spectral_tensor_builder_set_trim_frac (self->table_builder, NC_HALO_MODEL_INTEGRATOR_TRIM_FRAC);
  }
}

static void
_nc_halo_model_integrator_dispose (GObject *object)
{
  NcHaloModelIntegrator *hmi                = NC_HALO_MODEL_INTEGRATOR (object);
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  ncm_powspec_clear (&self->ps_lin);
  nc_halo_mass_function_clear (&self->mfp);
  nc_halo_bias_clear (&self->bias);
  ncm_spectral_panels_builder_clear (&self->factors_builder);
  ncm_spectral_panels_builder_clear (&self->products_builder);
  g_clear_pointer (&self->blocks, g_ptr_array_unref);
  ncm_spectral_panels_clear (&self->factors);
  ncm_spectral_panels_clear (&self->products);
  ncm_vector_clear (&self->fvec);
  ncm_spectral_tensor_builder_clear (&self->table_builder);
  ncm_spectral_tensor_clear (&self->I_1_1_table);
  ncm_spectral_tensor_clear (&self->lnI_2_0_table);
  ncm_model_ctrl_clear (&self->ctrl_cosmo);
  ncm_model_ctrl_clear (&self->ctrl_dp);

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
  g_clear_pointer (&self->line_keys, g_array_unref);
  g_clear_pointer (&self->line_vals, g_array_unref);
  g_clear_pointer (&self->line_k, g_array_unref);
  g_clear_pointer (&self->line_I_1_1, g_array_unref);
  g_clear_pointer (&self->line_I_2_0, g_array_unref);
  g_clear_pointer (&self->read_z, g_array_unref);
  g_clear_pointer (&self->read_lnk, g_array_unref);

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
   * NcHaloModelIntegrator:powspec:
   *
   * The linear matter power spectrum: the spectrum of the variance of
   * #NcHaloModelIntegrator:mass-function. Its ranges bound those of the tables.
   */
  g_object_class_install_property (object_class,
                                   PROP_POWSPEC,
                                   g_param_spec_object ("powspec",
                                                        NULL,
                                                        "Linear matter power spectrum",
                                                        NCM_TYPE_POWSPEC,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcHaloModelIntegrator:mass-function:
   *
   * The halo mass function of the integrals.
   */
  g_object_class_install_property (object_class,
                                   PROP_MASS_FUNCTION,
                                   g_param_spec_object ("mass-function",
                                                        NULL,
                                                        "Halo mass function",
                                                        NC_TYPE_HALO_MASS_FUNCTION,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcHaloModelIntegrator:bias:
   *
   * The halo bias, which uses #NcHaloModelIntegrator:mass-function.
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

  /**
   * NcHaloModelIntegrator:zi:
   *
   * The smallest redshift of the tables. A change takes effect at the next prepare.
   */
  g_object_class_install_property (object_class,
                                   PROP_ZI,
                                   g_param_spec_double ("zi",
                                                        NULL,
                                                        "Smallest redshift of the tables",
                                                        0.0, G_MAXDOUBLE, NC_HALO_MODEL_INTEGRATOR_DEFAULT_ZI,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcHaloModelIntegrator:zf:
   *
   * The largest redshift of the tables. A change takes effect at the next prepare.
   */
  g_object_class_install_property (object_class,
                                   PROP_ZF,
                                   g_param_spec_double ("zf",
                                                        NULL,
                                                        "Largest redshift of the tables",
                                                        0.0, G_MAXDOUBLE, NC_HALO_MODEL_INTEGRATOR_DEFAULT_ZF,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcHaloModelIntegrator:kmin:
   *
   * The smallest wavenumber of the tables, in $\mathrm{Mpc}^{-1}$. A change takes effect
   * at the next prepare.
   */
  g_object_class_install_property (object_class,
                                   PROP_KMIN,
                                   g_param_spec_double ("kmin",
                                                        NULL,
                                                        "Smallest wavenumber of the tables",
                                                        0.0, G_MAXDOUBLE, NC_HALO_MODEL_INTEGRATOR_DEFAULT_KMIN,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcHaloModelIntegrator:kmax:
   *
   * The largest wavenumber of the tables, in $\mathrm{Mpc}^{-1}$. A change takes effect
   * at the next prepare.
   */
  g_object_class_install_property (object_class,
                                   PROP_KMAX,
                                   g_param_spec_double ("kmax",
                                                        NULL,
                                                        "Largest wavenumber of the tables",
                                                        0.0, G_MAXDOUBLE, NC_HALO_MODEL_INTEGRATOR_DEFAULT_KMAX,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));
}

/**
 * nc_halo_model_integrator_new:
 * @ps_lin: a #NcmPowspec
 * @mfp: a #NcHaloMassFunction
 * @bias: a #NcHaloBias
 *
 * Creates a new #NcHaloModelIntegrator for the linear power spectrum @ps_lin, the mass
 * function @mfp and the bias @bias. It is an error when @bias does not use @mfp, or when
 * the variance of @mfp does not use @ps_lin.
 *
 * Returns: (transfer full): a new #NcHaloModelIntegrator.
 */
NcHaloModelIntegrator *
nc_halo_model_integrator_new (NcmPowspec *ps_lin, NcHaloMassFunction *mfp, NcHaloBias *bias)
{
  NcHaloModelIntegrator *hmi = g_object_new (NC_TYPE_HALO_MODEL_INTEGRATOR,
                                             "powspec", ps_lin,
                                             "mass-function", mfp,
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
 * Decreases the reference count of *@hmi by one and sets the pointer *@hmi to %NULL.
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
 * Sets the relative tolerance of each integral. nc_halo_model_integrator_eval() uses it
 * at once; the tables are built to it at the next prepare.
 */
void
nc_halo_model_integrator_set_reltol (NcHaloModelIntegrator *hmi, const gdouble reltol)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  g_assert_cmpfloat (reltol, >, 0.0);

  if (self->reltol != reltol)
  {
    self->reltol = reltol;
    ncm_model_ctrl_force_update (self->ctrl_cosmo);
  }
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
 * nc_halo_model_integrator_set_zi:
 * @hmi: a #NcHaloModelIntegrator
 * @zi: the smallest redshift of the tables
 *
 * Sets the smallest redshift of the tables. The change takes effect at the next prepare.
 */
void
nc_halo_model_integrator_set_zi (NcHaloModelIntegrator *hmi, const gdouble zi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  if (self->zi != zi)
  {
    self->zi = zi;
    ncm_model_ctrl_force_update (self->ctrl_cosmo);
  }
}

/**
 * nc_halo_model_integrator_get_zi:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Returns: the smallest redshift requested for the tables.
 */
gdouble
nc_halo_model_integrator_get_zi (NcHaloModelIntegrator *hmi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  return self->zi;
}

/**
 * nc_halo_model_integrator_set_zf:
 * @hmi: a #NcHaloModelIntegrator
 * @zf: the largest redshift of the tables
 *
 * Sets the largest redshift of the tables. The change takes effect at the next prepare.
 */
void
nc_halo_model_integrator_set_zf (NcHaloModelIntegrator *hmi, const gdouble zf)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  if (self->zf != zf)
  {
    self->zf = zf;
    ncm_model_ctrl_force_update (self->ctrl_cosmo);
  }
}

/**
 * nc_halo_model_integrator_get_zf:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Returns: the largest redshift requested for the tables.
 */
gdouble
nc_halo_model_integrator_get_zf (NcHaloModelIntegrator *hmi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  return self->zf;
}

/**
 * nc_halo_model_integrator_set_kmin:
 * @hmi: a #NcHaloModelIntegrator
 * @kmin: the smallest wavenumber of the tables, in $\mathrm{Mpc}^{-1}$
 *
 * Sets the smallest wavenumber of the tables. The change takes effect at the next prepare.
 */
void
nc_halo_model_integrator_set_kmin (NcHaloModelIntegrator *hmi, const gdouble kmin)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  if (self->kmin != kmin)
  {
    self->kmin = kmin;
    ncm_model_ctrl_force_update (self->ctrl_cosmo);
  }
}

/**
 * nc_halo_model_integrator_get_kmin:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Returns: the smallest wavenumber requested for the tables, in $\mathrm{Mpc}^{-1}$.
 */
gdouble
nc_halo_model_integrator_get_kmin (NcHaloModelIntegrator *hmi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  return self->kmin;
}

/**
 * nc_halo_model_integrator_set_kmax:
 * @hmi: a #NcHaloModelIntegrator
 * @kmax: the largest wavenumber of the tables, in $\mathrm{Mpc}^{-1}$
 *
 * Sets the largest wavenumber of the tables. The change takes effect at the next prepare.
 */
void
nc_halo_model_integrator_set_kmax (NcHaloModelIntegrator *hmi, const gdouble kmax)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  if (self->kmax != kmax)
  {
    self->kmax = kmax;
    ncm_model_ctrl_force_update (self->ctrl_cosmo);
  }
}

/**
 * nc_halo_model_integrator_get_kmax:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Returns: the largest wavenumber requested for the tables, in $\mathrm{Mpc}^{-1}$.
 */
gdouble
nc_halo_model_integrator_get_kmax (NcHaloModelIntegrator *hmi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  return self->kmax;
}

/**
 * nc_halo_model_integrator_peek_powspec:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Returns: (transfer none): the linear matter power spectrum.
 */
NcmPowspec *
nc_halo_model_integrator_peek_powspec (NcHaloModelIntegrator *hmi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  return self->ps_lin;
}

/**
 * nc_halo_model_integrator_peek_mass_function:
 * @hmi: a #NcHaloModelIntegrator
 *
 * Returns: (transfer none): the halo mass function.
 */
NcHaloMassFunction *
nc_halo_model_integrator_peek_mass_function (NcHaloModelIntegrator *hmi)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  return self->mfp;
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

static void _nc_halo_model_integrator_check_mass_def (NcHaloMassFunction *mfp, NcHaloMassSummary *hms, GError **error);
static void _nc_halo_model_integrator_add_block (NcHaloModelIntegratorEval *ev, const guint n_blocks, const gint j, NcHaloModelIntegratorSums *sums, NcHaloModelIntegratorSums *block_sums, GError **error);
static gdouble _nc_halo_model_integrator_tail (const gdouble w_lo, const gdouble w_hi, const gdouble dlnM, const gdouble missing, const gdouble p, gdouble *frac);
static void _nc_halo_model_integrator_factors (gpointer user_data, guint i, gdouble lnM, NcmVector *fval);
static void _nc_halo_model_integrator_products (gpointer user_data, guint i, gdouble lnM, NcmVector *fval);
static gdouble _nc_halo_model_integrator_w_m_M (NcHaloModelIntegratorEval *ev, const gdouble lnM);
static gdouble _nc_halo_model_integrator_u (NcHaloModelIntegratorEval *ev, const gdouble lnM, const gdouble c);
static gdouble _nc_halo_model_integrator_lny0 (NcHaloModelIntegratorEval *ev);
static gdouble _nc_halo_model_integrator_integrate_row (NcHaloModelIntegratorPrivate * const self, NcmSpectralPanels *sp, const guint row);
static void _nc_halo_model_integrator_integrate (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, NcHaloDensityProfile *dp, const gdouble z, GArray *k, const gdouble reltol, const gboolean table_u, GArray **I_1_1, GArray **I_2_0, gdouble *M_min, gdouble *F_m, gdouble *F_b, GError **error);
static void _nc_halo_model_integrator_table_f (guint n_vars, const guint *n, const gdouble * const *x, gdouble *fval, gpointer user_data);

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
 * @error: a #GError
 *
 * Computes the two integrals at redshift @z for every wavenumber of @k, each to the
 * relative tolerance #NcHaloModelIntegrator:reltol. The concentration of each mass comes
 * from the mass summary of @dp. A C caller may pass in @I_1_1 and @I_2_0 arrays to reuse,
 * or pointers to %NULL.
 *
 * Sets @error, with a code of #NcHaloModelIntegratorError, when the mass function and the
 * mass summary of @dp use different mass definitions or the friends-of-friends one
 * (%NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF), when the mass function is not positive and
 * finite or the mass function or the bias is negative in the mass range
 * (%NC_HALO_MODEL_INTEGRATOR_ERROR_WEIGHT), when the halos above @M_min hold more than the
 * total mass or bias-weighted mass (%NC_HALO_MODEL_INTEGRATOR_ERROR_FRACTION), when the
 * mass limits leave the range of the variance of the mass function before the tolerance is
 * reached (%NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_LIMIT), and when an integral is not finite
 * (%NC_HALO_MODEL_INTEGRATOR_ERROR_NOT_FINITE). The smallest mass of the range of the
 * variance follows from the largest wavenumber of #NcHaloModelIntegrator:powspec. After an
 * error the output arguments hold no result.
 */
void
nc_halo_model_integrator_eval (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, NcHaloDensityProfile *dp, const gdouble z, GArray *k, GArray **I_1_1, GArray **I_2_0, gdouble *M_min, gdouble *F_m, gdouble *F_b, GError **error)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);

  _nc_halo_model_integrator_integrate (hmi, cosmo, dp, z, k, self->reltol, FALSE, I_1_1, I_2_0, M_min, F_m, F_b, error);
  NCM_UTIL_ON_ERROR_FORWARD (error, , , "nc_halo_model_integrator_eval: ");
}

/**
 * nc_halo_model_integrator_prepare:
 * @hmi: a #NcHaloModelIntegrator
 * @cosmo: a #NcHICosmo
 * @dp: a #NcHaloDensityProfile
 * @error: a #GError
 *
 * Tabulates $I_1^1$ and $\ln I_2^0$ in $(\ln k, z)$ for @cosmo and @dp, on the ranges
 * #NcHaloModelIntegrator:kmin to #NcHaloModelIntegrator:kmax and #NcHaloModelIntegrator:zi
 * to #NcHaloModelIntegrator:zf: $I_1^1$ to the relative tolerance
 * #NcHaloModelIntegrator:reltol and $\ln I_2^0$ to that value as an absolute tolerance.
 * The four ranges are required from the variance of the mass function and, through it,
 * from #NcHaloModelIntegrator:powspec (ncm_powspec_filter_require_kmin() and the other
 * three). Each line of fixed redshift is computed as by nc_halo_model_integrator_eval() at
 * a tenth of the tolerance and serves both tables; the same tenth is required from the
 * interpolation of the variance in $z$ (ncm_powspec_filter_require_reltol_z()), which at a
 * looser tolerance is rougher in $z$ than the tables can represent. The variance is
 * prepared if needed. These requirements change the filter of the mass function: its
 * ranges are widened and its tolerance in $z$ is lowered, and neither is restored. In the
 * lines the integrands read the profile transform from the table of @dp
 * (nc_halo_density_profile_eval_dl_fourier_table()), whose tolerance is required at
 * $10^{-3}$ of the tolerance of the lines (nc_halo_density_profile_require_fourier_reltol())
 * and not restored either; nc_halo_model_integrator_eval() evaluates the transform itself.
 *
 * Sets @error when the ranges are empty or #NcHaloModelIntegrator:kmin is zero
 * (%NC_HALO_MODEL_INTEGRATOR_ERROR_RANGE), when a table does not reach the tolerance (the
 * error of ncm_spectral_tensor_builder_build()), when $I_2^0$ is not positive at a point of
 * its table (%NC_HALO_MODEL_INTEGRATOR_ERROR_NOT_FINITE), and in every case
 * nc_halo_model_integrator_eval() names. After an error the tables are not valid: the
 * reads are undefined until a prepare succeeds, and the next
 * nc_halo_model_integrator_prepare_if_needed() prepares again.
 */
void
nc_halo_model_integrator_prepare (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, NcHaloDensityProfile *dp, GError **error)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);
  NcHaloMassFunction *mfp                   = self->mfp;
  NcmPowspecFilter *psf                     = nc_halo_mass_function_peek_psf (mfp);
  NcHaloModelIntegratorTable tab            = {hmi, cosmo, dp, GSL_MAX (NC_HALO_MODEL_INTEGRATOR_LINE_FACTOR * self->reltol, GSL_DBL_EPSILON), FALSE, NULL};
  guint t;

  /* Every return with an error empties the control, so that the next prepare_if_needed prepares */
  if (!(self->zi < self->zf) || !(self->kmin > 0.0) || !(self->kmin < self->kmax))
  {
    ncm_model_ctrl_force_update (self->ctrl_cosmo);
    ncm_util_set_or_call_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_RANGE,
                                "nc_halo_model_integrator_prepare: the ranges of the tables must satisfy zi < zf and 0 < kmin < kmax, "
                                "they are z from %g to %g and k from %g to %g.", self->zi, self->zf, self->kmin, self->kmax);

    return;
  }

  ncm_powspec_filter_require_zi (psf, self->zi);
  ncm_powspec_filter_require_zf (psf, self->zf);
  ncm_powspec_filter_require_kmin (psf, self->kmin);
  ncm_powspec_filter_require_kmax (psf, self->kmax);
  /* The spline in z of the variance, at its default tolerance, is rougher than the lines */
  ncm_powspec_filter_require_reltol_z (psf, tab.reltol);
  /* The products read the table of the transform, tested pointwise by their panels */
  nc_halo_density_profile_require_fourier_reltol (dp, GSL_MAX (NC_HALO_MODEL_INTEGRATOR_ABSTOL_FACTOR * tab.reltol, GSL_DBL_EPSILON));
  nc_halo_mass_function_prepare_if_needed (mfp, cosmo);
  /* The mass function does not reprepare its filter after a change of the filter's range */
  ncm_powspec_filter_prepare_if_needed (psf, NCM_MODEL (cosmo));

  g_array_set_size (self->line_keys, 0);
  g_array_set_size (self->line_vals, 0);

  for (t = 0; t < 2; t++)
  {
    NcmSpectralTensor *st  = (t == 0) ? self->I_1_1_table : self->lnI_2_0_table;
    const gdouble lower[2] = {log (self->kmin), self->zi};
    const gdouble upper[2] = {log (self->kmax), self->zf};
    GError *build_error    = NULL;

    tab.one_halo = (t == 1);

    ncm_spectral_tensor_set_domain (st, 2, lower, 2, upper);
    ncm_spectral_tensor_builder_build (self->table_builder, &_nc_halo_model_integrator_table_f, st, NULL, NULL,
                                       (t == 0) ? self->reltol : 0.0, (t == 0) ? 0.0 : self->reltol, &tab, NULL, &build_error);

    /*
     * A line that failed left its error in tab.error and the builder went on with zeros:
     * its own error, if any, is then a consequence and is dropped.
     */
    if (tab.error != NULL)
    {
      g_clear_error (&build_error);
      ncm_model_ctrl_force_update (self->ctrl_cosmo);
      /* The helper adds ": " after its prefix */
      ncm_util_forward_or_call_error (error, tab.error, "nc_halo_model_integrator_prepare");

      return;
    }

    if (build_error != NULL)
    {
      ncm_model_ctrl_force_update (self->ctrl_cosmo);                                                                      /* LCOV_EXCL_LINE */
      ncm_util_forward_or_call_error (error, build_error,                                                                  /* LCOV_EXCL_LINE */
                                      "nc_halo_model_integrator_prepare: the table of %s does not reach the tolerance %g", /* LCOV_EXCL_LINE */
                                      (t == 0) ? "I_1^1" : "ln I_2^0", self->reltol);                                      /* LCOV_EXCL_LINE */

      return; /* LCOV_EXCL_LINE */
    }
  }

  ncm_model_ctrl_update (self->ctrl_cosmo, NCM_MODEL (cosmo));
  ncm_model_ctrl_update (self->ctrl_dp, NCM_MODEL (dp));
}

/**
 * nc_halo_model_integrator_prepare_if_needed:
 * @hmi: a #NcHaloModelIntegrator
 * @cosmo: a #NcHICosmo
 * @dp: a #NcHaloDensityProfile
 * @error: a #GError
 *
 * Calls nc_halo_model_integrator_prepare() when @cosmo, @dp or one of their submodels
 * changed since the last prepare, when a range or the tolerance of @hmi did, or when the
 * last prepare ended with an error. Sets @error as that function does.
 */
void
nc_halo_model_integrator_prepare_if_needed (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, NcHaloDensityProfile *dp, GError **error)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);
  const gboolean cosmo_up                   = ncm_model_ctrl_update (self->ctrl_cosmo, NCM_MODEL (cosmo));
  const gboolean dp_up                      = ncm_model_ctrl_update (self->ctrl_dp, NCM_MODEL (dp));

  if (cosmo_up || dp_up)
  {
    nc_halo_model_integrator_prepare (hmi, cosmo, dp, error);
    NCM_UTIL_ON_ERROR_FORWARD (error, , , "nc_halo_model_integrator_prepare_if_needed: ");
  }
}

/**
 * nc_halo_model_integrator_eval_I_1_1:
 * @hmi: a #NcHaloModelIntegrator
 * @z: redshift $z$
 * @k: comoving wavenumber $k\;\left[\mathrm{Mpc}^{-1}\right]$
 *
 * Reads $I_1^1 (k, z)$ from the table of the last prepare. Outside the ranges of that
 * prepare the table is extrapolated, without an error and outside its tolerance.
 *
 * Returns: $I_1^1 (k, z)$.
 */
gdouble
nc_halo_model_integrator_eval_I_1_1 (NcHaloModelIntegrator *hmi, const gdouble z, const gdouble k)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);
  const gdouble x[2]                        = {log (k), z};

  return ncm_spectral_tensor_eval (self->I_1_1_table, 2, x);
}

/**
 * nc_halo_model_integrator_eval_I_2_0:
 * @hmi: a #NcHaloModelIntegrator
 * @z: redshift $z$
 * @k: comoving wavenumber $k\;\left[\mathrm{Mpc}^{-1}\right]$
 *
 * Reads $I_2^0 (k, z)$ from the table of the last prepare. Outside the ranges of that
 * prepare the table is extrapolated, without an error and outside its tolerance.
 *
 * Returns: $I_2^0 (k, z)\;\left[\mathrm{Mpc}^3\right]$.
 */
gdouble
nc_halo_model_integrator_eval_I_2_0 (NcHaloModelIntegrator *hmi, const gdouble z, const gdouble k)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);
  const gdouble x[2]                        = {log (k), z};

  return exp (ncm_spectral_tensor_eval (self->lnI_2_0_table, 2, x));
}

/**
 * nc_halo_model_integrator_eval_array:
 * @hmi: a #NcHaloModelIntegrator
 * @z: redshift $z$
 * @k: (element-type gdouble): comoving wavenumbers $k\;\left[\mathrm{Mpc}^{-1}\right]$
 * @I_1_1: (out callee-allocates) (transfer full) (element-type gdouble): the integrals $I_1^1 (k, z)$
 * @I_2_0: (out callee-allocates) (transfer full) (element-type gdouble): the integrals $I_2^0 (k, z)\;\left[\mathrm{Mpc}^3\right]$
 *
 * Reads the two integrals at redshift @z for every wavenumber of @k from the tables of
 * the last prepare, as nc_halo_model_integrator_eval_I_1_1() and
 * nc_halo_model_integrator_eval_I_2_0() do, to rounding. A C caller may pass in @I_1_1
 * and @I_2_0 arrays to reuse, or pointers to %NULL.
 */
void
nc_halo_model_integrator_eval_array (NcHaloModelIntegrator *hmi, const gdouble z, GArray *k, GArray **I_1_1, GArray **I_2_0)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);
  guint i;

  g_array_set_size (self->read_z, 1);
  g_array_set_size (self->read_lnk, k->len);
  g_array_index (self->read_z, gdouble, 0) = z;

  for (i = 0; i < k->len; i++)
    g_array_index (self->read_lnk, gdouble, i) = log (g_array_index (k, gdouble, i));

  ncm_spectral_tensor_eval_slice_array (self->I_1_1_table, self->read_z, self->read_lnk, I_1_1);
  ncm_spectral_tensor_eval_slice_array (self->lnI_2_0_table, self->read_z, self->read_lnk, I_2_0);

  for (i = 0; i < k->len; i++)
    g_array_index (*I_2_0, gdouble, i) = exp (g_array_index (*I_2_0, gdouble, i));
}

/**
 * nc_halo_model_integrator_eval_pk:
 * @hmi: a #NcHaloModelIntegrator
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 * @k: comoving wavenumber $k\;\left[\mathrm{Mpc}^{-1}\right]$
 *
 * Computes the halo model spectrum $P (k, z) = P_\mathrm{lin} (I_1^1)^2 + I_2^0$ from the
 * tables of the last prepare and #NcHaloModelIntegrator:powspec evaluated for @cosmo, which
 * must be the cosmology of that prepare. Outside the ranges of that prepare the tables are
 * extrapolated, without an error and outside their tolerance.
 *
 * Returns: $P (k, z)\;\left[\mathrm{Mpc}^3\right]$.
 */
gdouble
nc_halo_model_integrator_eval_pk (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, const gdouble z, const gdouble k)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);
  const gdouble x[2]                        = {log (k), z};
  const gdouble I_1_1                       = ncm_spectral_tensor_eval (self->I_1_1_table, 2, x);
  const gdouble I_2_0                       = exp (ncm_spectral_tensor_eval (self->lnI_2_0_table, 2, x));

  return ncm_powspec_eval (self->ps_lin, NCM_MODEL (cosmo), z, k) * I_1_1 * I_1_1 + I_2_0;
}

/**
 * nc_halo_model_integrator_eval_pk_array:
 * @hmi: a #NcHaloModelIntegrator
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 * @k: (element-type gdouble): comoving wavenumbers $k\;\left[\mathrm{Mpc}^{-1}\right]$
 * @pk: (out callee-allocates) (transfer full) (element-type gdouble): the spectrum $P (k, z)\;\left[\mathrm{Mpc}^3\right]$
 *
 * Computes the halo model spectrum at redshift @z for every wavenumber of @k, as
 * nc_halo_model_integrator_eval_pk() does, to rounding. A C caller may pass in a @pk array
 * to reuse, or a pointer to %NULL.
 */
void
nc_halo_model_integrator_eval_pk_array (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, const gdouble z, GArray *k, GArray **pk)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);
  guint i;

  nc_halo_model_integrator_eval_array (hmi, z, k, &self->line_I_1_1, &self->line_I_2_0);

  if (*pk == NULL)
    *pk = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), k->len);

  g_array_set_size (*pk, k->len);

  for (i = 0; i < k->len; i++)
  {
    const gdouble I_1_1 = g_array_index (self->line_I_1_1, gdouble, i);

    g_array_index (*pk, gdouble, i) = ncm_powspec_eval (self->ps_lin, NCM_MODEL (cosmo), z, g_array_index (k, gdouble, i)) * I_1_1 * I_1_1 +
                                      g_array_index (self->line_I_2_0, gdouble, i);
  }
}

/*
 * Fills the values the table builder asks for: n[0] values of ln k times n[1] values of z,
 * z running fastest. A line of fixed z is computed once for its wavenumbers and kept in
 * line_keys and line_vals (I_1^1 of every wavenumber, then I_2^0), so that the second table
 * takes from there the lines the first one computed. The first error of a line is kept in
 * tab->error; from then on every value is zero, so that the builder ends without further
 * computation.
 */
static void
_nc_halo_model_integrator_table_f (guint n_vars, const guint *n, const gdouble * const *x, gdouble *fval, gpointer user_data)
{
  NcHaloModelIntegratorTable *tab           = (NcHaloModelIntegratorTable *) user_data;
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (tab->hmi);
  const guint n_k                           = n[0];
  const guint n_z                           = n[1];
  guint iz, ik, l;

  if (tab->error != NULL)
  {
    memset (fval, 0, sizeof (gdouble) * n_k * n_z);

    return;
  }

  for (iz = 0; iz < n_z; iz++)
  {
    const gdouble z = x[1][iz];
    guint offset    = 0;

    for (l = 0; l < self->line_keys->len; l++)
    {
      const NcHaloModelIntegratorLine *line = &g_array_index (self->line_keys, NcHaloModelIntegratorLine, l);

      if ((line->z == z) && (line->n == n_k) && (line->lnk_first == x[0][0]) && (line->lnk_last == x[0][n_k - 1]))
      {
        offset = line->offset;
        break;
      }
    }

    if (l == self->line_keys->len)
    {
      const NcHaloModelIntegratorLine line = {z, x[0][0], x[0][n_k - 1], n_k, self->line_vals->len};

      g_array_set_size (self->line_k, n_k);

      for (ik = 0; ik < n_k; ik++)
        g_array_index (self->line_k, gdouble, ik) = exp (x[0][ik]);

      _nc_halo_model_integrator_integrate (tab->hmi, tab->cosmo, tab->dp, z, self->line_k, tab->reltol, TRUE, &self->line_I_1_1, &self->line_I_2_0, NULL, NULL, NULL, &tab->error);

      if (tab->error != NULL)
      {
        memset (fval, 0, sizeof (gdouble) * n_k * n_z);

        return;
      }

      offset = line.offset;
      g_array_append_val (self->line_keys, line);
      g_array_append_vals (self->line_vals, self->line_I_1_1->data, n_k);
      g_array_append_vals (self->line_vals, self->line_I_2_0->data, n_k);
    }

    for (ik = 0; ik < n_k; ik++)
    {
      if (tab->one_halo)
      {
        const gdouble I_2_0 = g_array_index (self->line_vals, gdouble, offset + n_k + ik);

        if (!(I_2_0 > 0.0))
        {
          ncm_util_set_or_call_error (&tab->error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_NOT_FINITE, /* LCOV_EXCL_LINE */
                                      "I_2^0 is not positive at k = %g, z = %g: %g.", exp (x[0][ik]), z, I_2_0);              /* LCOV_EXCL_LINE */
          memset (fval, 0, sizeof (gdouble) * n_k * n_z);                                                                     /* LCOV_EXCL_LINE */

          return; /* LCOV_EXCL_LINE */
        }

        fval[ik * n_z + iz] = log (I_2_0);
      }
      else
      {
        fval[ik * n_z + iz] = g_array_index (self->line_vals, gdouble, offset + ik);
      }
    }
  }
}

/*
 * The two integrals at redshift z for every wavenumber of k, each to the relative
 * tolerance reltol, with the lower mass limit and the two fractions above it. See
 * nc_halo_model_integrator_eval(), which also lists the errors. With table_u the integrands
 * read the transform from the table of the profile, which must have a tolerance of at most
 * the absolute tolerance of the panels; without it they evaluate the transform itself.
 */
static void
_nc_halo_model_integrator_integrate (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, NcHaloDensityProfile *dp, const gdouble z, GArray *k, const gdouble reltol, const gboolean table_u, GArray **I_1_1, GArray **I_2_0, gdouble *M_min, gdouble *F_m, gdouble *F_b, GError **error)
{
  NcHaloModelIntegratorPrivate * const self = nc_halo_model_integrator_get_instance_private (hmi);
  NcHaloMassFunction *mfp                   = self->mfp;
  NcHaloMassSummary *hms                    = nc_halo_density_profile_peek_mass_summary (dp);
  const gdouble block                       = NC_HALO_MODEL_INTEGRATOR_BLOCK;
  NcHaloModelIntegratorSums sums            = {0.0, 0.0, 0.0, 0.0, 0.0};
  NcHaloModelIntegratorSums bs;
  NcHaloModelIntegratorEval ev;
  gdouble lnM_top, lnM_bottom, lnM_min, lnM_max, u_min, c_min, tail_m, tail_b, frac_m, frac_b;
  guint n_up = 0, n_down = 0, n_blocks = 0;
  guint i;

  g_assert_cmpuint (k->len, >, 0);

  nc_halo_mass_function_prepare_if_needed (mfp, cosmo);
  _nc_halo_model_integrator_check_mass_def (mfp, hms, error);
  NCM_UTIL_ON_ERROR_RETURN (error, , );

  ev.self         = self;
  ev.mfp          = mfp;
  ev.cosmo        = cosmo;
  ev.dp           = dp;
  ev.hms          = hms;
  ev.factors      = NULL;
  ev.z            = z;
  ev.k            = 0.0;
  ev.reltol       = reltol;
  ev.rho_m        = nc_hicosmo_Omega_m0h2 (cosmo) * ncm_c_crit_mass_density_h2_solar_mass_Mpc3 ();
  ev.Delta_rho_bg = nc_halo_mass_summary_Delta_rho_bg (hms, cosmo, z);
  ev.abstol       = NC_HALO_MODEL_INTEGRATOR_ABSTOL_FACTOR * reltol;
  ev.scale_max    = 0.0;
  ev.in_scale     = 1.0;
  ev.out_scale    = 1.0;
  ev.lny0         = 0.0;
  ev.table_u      = table_u;
  ev.negative     = FALSE;
  ev.lnM_negative = 0.0;

  for (i = 0; i < k->len; i++)
    ev.k = GSL_MAX (ev.k, g_array_index (k, gdouble, i));

  ev.lny0 = _nc_halo_model_integrator_lny0 (&ev);

  g_array_set_size (self->scales, 0);

  lnM_top    = nc_halo_mass_function_lnR_to_lnM (mfp, cosmo, log (ncm_powspec_filter_get_r_max (nc_halo_mass_function_peek_psf (mfp))));
  lnM_bottom = nc_halo_mass_function_lnR_to_lnM (mfp, cosmo, log (ncm_powspec_filter_get_r_min (nc_halo_mass_function_peek_psf (mfp))));

  /*
   * Upper limit: blocks are added above the starting mass until one block holds less
   * than reltol of the sums of w_b and of w_m M / rho_m above the starting mass.
   */
  do {
    if (NC_HALO_MODEL_INTEGRATOR_LNM_START + (n_up + 1) * block > lnM_top)
    {
      ncm_util_set_or_call_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_LIMIT,
                                  "the upper mass limit reached the largest mass of the variance, %g solar masses, before the tolerance %g.",
                                  exp (lnM_top), reltol);

      return;
    }

    _nc_halo_model_integrator_add_block (&ev, n_blocks++, n_up, &sums, &bs, error);
    NCM_UTIL_ON_ERROR_RETURN (error, , );
    n_up++;
  } while ((bs.w_b > reltol * sums.w_b) || (bs.w_m_M > reltol * sums.w_m_M));

  lnM_max = NC_HALO_MODEL_INTEGRATOR_LNM_START + n_up * block;

  /*
   * Lower limit: blocks are added below the starting mass until the two truncation
   * bounds at the lower edge M_min, at the largest wavenumber, are below reltol. The
   * mass 1 - F_m and the bias-weighted mass 1 - F_b outside the halos above M_min are
   * each split in two parts. The halos below M_min hold the tail of the weight, its
   * continuation as a power law of the mass with the slope of the last block. The
   * remainder is outside halos: it enters I_1^1 with u = 1 and does not enter I_2^0. The
   * terms of the tails are the integrals of the continuation, with 1 - u proportional to
   * M^(2/3) below M_min in I_1^1 and with u^2 at its value at M_min in I_2^0, where the
   * integrand carries one more power of M. The bounds are the terms of the tails placed
   * at M_min, which are above those integrals.
   */
  while (TRUE)
  {
    const gint j           = -((gint) n_down + 1);
    const gdouble lnM_b    = NC_HALO_MODEL_INTEGRATOR_LNM_START + (j + 1) * block;
    NcmSpectralPanels *bsp = NULL;
    gdouble w_m_lo, w_b_lo, w_m_hi, w_b_hi, bound_1, bound_2;

    lnM_min = NC_HALO_MODEL_INTEGRATOR_LNM_START + j * block;

    if (lnM_min < lnM_bottom)
    {
      ncm_util_set_or_call_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_LIMIT,
                                  "the lower mass limit reached the smallest mass of the variance, %g solar masses, "
                                  "before the tolerance %g at k = %g / Mpc, z = %g; a larger kmax = %g / Mpc of the linear power spectrum `%s' "
                                  "extends the variance to smaller masses.",
                                  exp (lnM_bottom), reltol, ev.k, z, ncm_powspec_get_kmax (self->ps_lin), G_OBJECT_TYPE_NAME (self->ps_lin));

      return;
    }

    _nc_halo_model_integrator_add_block (&ev, n_blocks++, j, &sums, &bs, error);
    NCM_UTIL_ON_ERROR_RETURN (error, , );
    n_down++;

    bsp = g_ptr_array_index (self->blocks, n_blocks - 1);

    ncm_spectral_panels_eval (bsp, lnM_min, self->fvec);
    w_m_lo = ncm_vector_get (self->fvec, NC_HALO_MODEL_INTEGRATOR_ROW_W_M);
    w_b_lo = ncm_vector_get (self->fvec, NC_HALO_MODEL_INTEGRATOR_ROW_W_B);

    ncm_spectral_panels_eval (bsp, lnM_b, self->fvec);
    w_m_hi = ncm_vector_get (self->fvec, NC_HALO_MODEL_INTEGRATOR_ROW_W_M);
    w_b_hi = ncm_vector_get (self->fvec, NC_HALO_MODEL_INTEGRATOR_ROW_W_B);

    tail_m = _nc_halo_model_integrator_tail (w_m_lo, w_m_hi, block, 1.0 - sums.w_m, 1.0, &frac_m);
    tail_b = _nc_halo_model_integrator_tail (w_b_lo, w_b_hi, block, 1.0 - sums.w_b, 2.0 / 3.0, &frac_b);

    c_min   = nc_halo_mass_summary_concentration_at_mass (hms, cosmo, exp (lnM_min), z);
    u_min   = _nc_halo_model_integrator_u (&ev, lnM_min, c_min);
    bound_1 = fabs (tail_b) * (1.0 - u_min) / fabs (sums.w_b_u + tail_b * u_min + (1.0 - sums.w_b - tail_b));
    bound_2 = fabs (tail_m) * exp (lnM_min) / ev.rho_m * u_min * u_min / sums.w_m_M_u2;

    if ((bound_1 <= reltol) && (bound_2 <= reltol))
      break;
  }

  if (ev.negative)
  {
    ncm_util_set_or_call_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_WEIGHT,
                                "the mass function or the bias is negative at %g solar masses, z = %g.",
                                exp (ev.lnM_negative), z);

    return;
  }

  if ((sums.w_m > 1.0) || (sums.w_b > 1.0))
  {
    ncm_util_set_or_call_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_FRACTION,
                                "the halos above %g solar masses hold the fraction %.15g of the mass and %.15g of the bias-weighted mass at z = %g; "
                                "a fraction above 1 means that the mass function and the bias are not consistent with the mean density.",
                                exp (lnM_min), sums.w_m, sums.w_b, z);

    return;
  }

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

    ev.k    = g_array_index (k, gdouble, i);
    ev.lny0 = _nc_halo_model_integrator_lny0 (&ev);

    ncm_spectral_panels_builder_build (self->products_builder, &_nc_halo_model_integrator_products, &ev, lnM_min, lnM_max, NULL, NULL, NULL, reltol, ev.abstol, self->products);

    two_halo = _nc_halo_model_integrator_integrate_row (self, self->products, 0);
    one_halo = _nc_halo_model_integrator_integrate_row (self, self->products, 1) * ev.out_scale;
    u_min    = _nc_halo_model_integrator_u (&ev, lnM_min, c_min);

    g_array_index (*I_1_1, gdouble, i) = two_halo + (1.0 - sums.w_b) - frac_b * tail_b * (1.0 - u_min);
    g_array_index (*I_2_0, gdouble, i) = one_halo + frac_m * tail_m * exp (lnM_min) / ev.rho_m * u_min * u_min;

    if (!gsl_finite (g_array_index (*I_1_1, gdouble, i)) || !gsl_finite (g_array_index (*I_2_0, gdouble, i)))
    {
      ncm_util_set_or_call_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_NOT_FINITE,
                                  "non-finite integral at k = %g, z = %g.", ev.k, z);

      return;
    }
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
 * definition has no radius r_Delta. Anything else sets error.
 */
static void
_nc_halo_model_integrator_check_mass_def (NcHaloMassFunction *mfp, NcHaloMassSummary *hms, GError **error)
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
  {
    ncm_util_set_or_call_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF,
                                "the mass function uses the friends-of-friends mass definition, which has no radius r_Delta.");

    return;
  }

  if (same_as[mdef_mf] != mdef_hms)
  {
    ncm_util_set_or_call_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF,
                                "the mass function uses the %s mass definition and the mass summary the %s one.",
                                names_mf[mdef_mf], names_hms[mdef_hms]);

    return;
  }

  if (mdef_hms != NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL)
  {
    const gdouble Delta_mf  = nc_multiplicity_func_get_Delta (mulf);
    const gdouble Delta_hms = nc_halo_mass_summary_get_Delta (hms);

    if (Delta_mf != Delta_hms)
    {
      ncm_util_set_or_call_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF,
                                  "the mass function uses Delta = %g (%s) and the mass summary Delta = %g (%s).",
                                  Delta_mf, names_mf[mdef_mf], Delta_hms, names_hms[mdef_hms]);

      return;
    }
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
 * resolving its relative noise. Sets error when that scale is not positive and finite.
 */
static void
_nc_halo_model_integrator_add_block (NcHaloModelIntegratorEval *ev, const guint n_blocks, const gint j, NcHaloModelIntegratorSums *sums, NcHaloModelIntegratorSums *block_sums, GError **error)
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
  {
    ncm_util_set_or_call_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_WEIGHT,
                                "the mass function is not positive and finite at %g and %g solar masses, z = %g.",
                                exp (lnMa), exp (lnMb), ev->z);

    return;
  }

  ev->in_scale  = ev->scale_max;
  ev->out_scale = ev->scale_max;
  g_array_append_val (self->scales, ev->scale_max);

  ncm_spectral_panels_builder_build (self->factors_builder, &_nc_halo_model_integrator_factors, ev, lnMa, lnMb, NULL, NULL, NULL, ev->reltol, ev->abstol, bsp);

  ev->factors = bsp;
  ncm_spectral_panels_builder_build (self->products_builder, &_nc_halo_model_integrator_products, ev, lnMa, lnMb, NULL, NULL, NULL, ev->reltol, ev->abstol, self->products);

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
 * The tail of a weight below the lower edge of the mass range. The weight is w_lo at that
 * edge and w_hi at the upper edge of a block of width dlnM, and is continued below the edge
 * as a power law of the mass with the slope gamma = ln (w_hi / w_lo) / dlnM. Returns the
 * integral of the continuation, w_lo / gamma, at most the missing fraction. Writes to frac
 * the ratio gamma / (gamma + p): the integral of the continuation times (M / M_edge)^p
 * over the integral of the continuation. When the weight does not grow with the mass in
 * the block the tail is the whole missing fraction, at the edge, and frac is 1.
 */
static gdouble
_nc_halo_model_integrator_tail (const gdouble w_lo, const gdouble w_hi, const gdouble dlnM, const gdouble missing, const gdouble p, gdouble *frac)
{
  if ((w_lo > 0.0) && (w_hi > w_lo))
  {
    const gdouble gamma = log (w_hi / w_lo) / dlnM;

    *frac = gamma / (gamma + p);

    return GSL_MIN (w_lo / gamma, missing);
  }

  *frac = 1.0;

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
 * is in units of ev->in_scale. With ev->table_u the transform is read from the table of
 * the profile at ln y = ev->lny0 + lnM / 3 and at the ln c of the factors.
 */
static void
_nc_halo_model_integrator_products (gpointer user_data, guint i, gdouble lnM, NcmVector *fval)
{
  NcHaloModelIntegratorEval *ev = (NcHaloModelIntegratorEval *) user_data;
  NcmVector *fvec               = ev->self->fvec;
  gdouble u;

  ncm_spectral_panels_eval (ev->factors, lnM, fvec);

  if (ev->table_u)
    u = nc_halo_density_profile_eval_dl_fourier_table (ev->dp, ev->lny0 + lnM / 3.0, ncm_vector_get (fvec, NC_HALO_MODEL_INTEGRATOR_ROW_LN_C));
  else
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

/*
 * The part of ln y that does not depend on the mass, y = ev->k (1 + ev->z) r_Delta being
 * the argument of the table of the transform: ln y = ln y0 + ln M / 3.
 */
static gdouble
_nc_halo_model_integrator_lny0 (NcHaloModelIntegratorEval *ev)
{
  return log (ev->k * (1.0 + ev->z)) + log (3.0 / (4.0 * M_PI * ev->Delta_rho_bg)) / 3.0;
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

