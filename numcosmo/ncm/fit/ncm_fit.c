/***************************************************************************
 *            ncm_fit.c
 *
 *  Sat Aug 16 16:22:13 2008
 *  Copyright  2008  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Sandro Dias Pinto Vitenti 2012 <vitenti@uel.br>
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
 * NcmFit:
 *
 * Abstract class for best-fit searches.
 *
 * Minimizes $-2\ln L$ of a #NcmLikelihood over the free parameters of a #NcmMSet. The
 * implementations wrap GSL (#NcmFitGSLLS, #NcmFitGSLMM, #NcmFitGSLMMS), levmar
 * (#NcmFitLevmar) and NLopt (#NcmFitNLOpt); ncm_fit_factory() creates any of them.
 * Least-squares implementations minimize $|f|^2$ with $f$ from
 * ncm_likelihood_leastsquares_f(). The result is kept in a #NcmFitState
 * (ncm_fit_peek_state()), and the covariance of the free parameters follows from the
 * Fisher matrix. A fit can carry equality and inequality constraints, and a subsidiary
 * fit (ncm_fit_set_sub_fit()) that profiles the parameters it does not share.
 *
 * The degrees of freedom are those of the dataset plus one per prior, minus the number
 * of free parameters.
 *
 * The gradient of $-2\ln L$ and the Jacobian of the residuals are computed by the method
 * of #NcmFit:grad-type. #NCM_FIT_GRAD_NUMDIFF_FORWARD and #NCM_FIT_GRAD_NUMDIFF_CENTRAL
 * take one difference per free parameter $p$, with the step $\sqrt{\epsilon}\,s$ or
 * $\epsilon^{1/3} s$, where $s$ is the larger of $|p|$ and the scale of the parameter
 * (#NcmSParam:scale) and $\epsilon$ is the double precision. #NCM_FIT_GRAD_NUMDIFF_ACCURATE
 * and the Hessian of ncm_fit_obs_fisher() use the #NcmDiff of #NcmFit:diff with the scale
 * of each free parameter as the scale of its coordinate: the first step along a parameter
 * is #NcmDiff:ini-h times its scale, whatever its value, and the steps and their error
 * estimates are those of ncm_diff_rf_d1_N_to_M_scaled(). The expected Fisher matrix of
 * ncm_fit_fisher() and ncm_fit_fisher_bias() differentiates the means of the data with the
 * same #NcmDiff and scales, by the method of #NcmFit:fisher-diff-method.
 *
 * These derivatives rest on three assumptions that the fit cannot check. The scale of a
 * parameter must be of the order of the range over which $-2\ln L$ varies along it, its
 * posterior width: with a scale orders of magnitude smaller the differences are dominated
 * by rounding, the error estimates are large, and a Hessian can come out indefinite. The
 * value of $-2\ln L$ must be precise to #NcmDiff:func-precision, by default the double
 * precision: a likelihood with numerical noise (a Boltzmann solver, a Monte Carlo
 * integral) needs that property set to its relative noise and scales for which the first
 * step changes $-2\ln L$ by much more than the noise. The steps are not limited by the
 * bounds of the parameters: to keep every evaluation inside a region, set it as the
 * domain of #NcmFit:diff with ncm_diff_set_domain(), in the units of the parameters.
 *
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "ncm/fit/ncm_fit.h"
#include "ncm/core/ncm_cfg.h"
#include "ncm/core/ncm_util.h"
#include "ncm/integration/ncm_integrate.h"
#include "ncm/core/ncm_memory_pool.h"
#include "ncm/fit/ncm_fit_gsl_ls.h"
#include "ncm/fit/ncm_fit_gsl_mm.h"
#include "ncm/fit/ncm_fit_gsl_mms.h"
#include "ncm/fit/ncm_fit_levmar.h"
#include "ncm/fit/ncm_fit_nlopt.h"
#include "ncm_enum_types.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <gsl/gsl_blas.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_cdf.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_machine.h>
#include <gsl/gsl_statistics_double.h>
#include <gsl/gsl_sort_vector.h>
#include <gsl/gsl_multifit_nlin.h>
#endif /* NUMCOSMO_GIR_SCAN */

enum
{
  PROP_0,
  PROP_LIKELIHOOD,
  PROP_MSET,
  PROP_STATE,
  PROP_GRAD_TYPE,
  PROP_MAXITER,
  PROP_M2LNL_RELTOL,
  PROP_M2LNL_ABSTOL,
  PROP_PARAMS_RELTOL,
  PROP_EQC,
  PROP_EQC_TOT,
  PROP_INEQC,
  PROP_INEQC_TOT,
  PROP_SUBFIT,
  PROP_DIFF,
  PROP_FISHER_DIFF_METHOD,
  PROP_SIZE,
};

typedef struct _NcmFitPrivate
{
  /*< private >*/
  NcmLikelihood *lh;
  NcmMSet *mset;
  NcmFitState *fstate;
  NcmFitRunMsgs mtype;
  NcmFitGrad grad;
  guint maxiter;
  gdouble m2lnL_reltol;
  gdouble m2lnL_abstol;
  gdouble params_reltol;
  GTimer *timer;
  NcmObjArray *equality_constraints;
  GArray *equality_constraints_tot;
  NcmObjArray *inequality_constraints;
  GArray *inequality_constraints_tot;
  NcmFit *sub_fit;
  NcmDiff *diff;
  NcmDiffMethod fisher_diff_method;

  void (*writer) (NcmFit *fit, const gchar *msg);
  void (*updater) (NcmFit *fit, guint n);
  void (*start_update) (NcmFit *fit, const gchar *start_msg);
  void (*end_update) (NcmFit *fit, const gchar *end_msg);
} NcmFitPrivate;

G_DEFINE_ABSTRACT_TYPE_WITH_PRIVATE (NcmFit, ncm_fit, G_TYPE_OBJECT)

static void _ncm_fit_writer (NcmFit *fit, const gchar *msg);
static void _ncm_fit_updater (NcmFit *fit, guint n);
static void _ncm_fit_start_update (NcmFit *fit, const gchar *start_msg);
static void _ncm_fit_end_update (NcmFit *fit, const gchar *end_msg);

static void
ncm_fit_init (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->maxiter       = 0;
  self->m2lnL_reltol  = 0.0;
  self->m2lnL_abstol  = 0.0;
  self->params_reltol = 0.0;
  self->timer         = g_timer_new ();
  self->mtype         = NCM_FIT_RUN_MSGS_NONE;

  self->equality_constraints       = ncm_obj_array_new ();
  self->inequality_constraints     = ncm_obj_array_new ();
  self->equality_constraints_tot   = g_array_new (FALSE, FALSE, sizeof (gdouble));
  self->inequality_constraints_tot = g_array_new (FALSE, FALSE, sizeof (gdouble));

  self->sub_fit            = NULL;
  self->diff               = NULL;
  self->fisher_diff_method = 0;

  self->writer       = &_ncm_fit_writer;
  self->updater      = &_ncm_fit_updater;
  self->start_update = &_ncm_fit_start_update;
  self->end_update   = &_ncm_fit_end_update;
}

static void
_ncm_fit_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcmFit *fit                = NCM_FIT (object);
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_return_if_fail (NCM_IS_FIT (object));

  switch (prop_id)
  {
    case PROP_LIKELIHOOD:
      ncm_likelihood_clear (&self->lh);
      self->lh = g_value_dup_object (value);
      g_assert (self->lh != NULL);
      break;
    case PROP_MSET:
      ncm_mset_clear (&self->mset);
      self->mset = g_value_dup_object (value);
      g_assert (self->mset != NULL);
      break;
    case PROP_STATE:
      ncm_fit_state_clear (&self->fstate);
      self->fstate = g_value_dup_object (value);
      break;
    case PROP_GRAD_TYPE:
      ncm_fit_set_grad_type (fit, g_value_get_enum (value));
      break;
    case PROP_MAXITER:
      ncm_fit_set_maxiter (fit, g_value_get_uint (value));
      break;
    case PROP_M2LNL_RELTOL:
      ncm_fit_set_m2lnL_reltol (fit, g_value_get_double (value));
      break;
    case PROP_M2LNL_ABSTOL:
      ncm_fit_set_m2lnL_abstol (fit, g_value_get_double (value));
      break;
    case PROP_PARAMS_RELTOL:
      ncm_fit_set_params_reltol (fit, g_value_get_double (value));
      break;
    case PROP_EQC:
    {
      NcmObjArray *v = g_value_dup_boxed (value);

      if (v != NULL)
      {
        g_clear_pointer (&self->equality_constraints, g_ptr_array_unref);
        self->equality_constraints = v;
      }
      else
      {
        g_ptr_array_set_size (self->equality_constraints, 0);
      }

      break;
    }
    case PROP_EQC_TOT:
    {
      NcmVector *v = g_value_get_object (value);

      if (v != NULL)
      {
        g_clear_pointer (&self->equality_constraints_tot, g_array_unref);
        self->equality_constraints_tot = ncm_vector_dup_array (v);
      }
      else
      {
        g_array_set_size (self->equality_constraints_tot, 0);
      }

      break;
    }
    case PROP_INEQC:
    {
      NcmObjArray *v = g_value_dup_boxed (value);

      if (v != NULL)
      {
        g_clear_pointer (&self->inequality_constraints, g_ptr_array_unref);
        self->inequality_constraints = v;
      }
      else
      {
        g_ptr_array_set_size (self->inequality_constraints, 0);
      }

      break;
    }
    case PROP_INEQC_TOT:
    {
      NcmVector *v = g_value_get_object (value);

      if (v != NULL)
      {
        g_clear_pointer (&self->inequality_constraints_tot, g_array_unref);
        self->inequality_constraints_tot = ncm_vector_dup_array (v);
      }
      else
      {
        g_array_set_size (self->inequality_constraints_tot, 0);
      }

      break;
    }
    case PROP_SUBFIT:
      ncm_fit_set_sub_fit (fit, g_value_get_object (value));
      break;
    case PROP_DIFF:
    {
      NcmDiff *diff = g_value_get_object (value);

      if (diff != NULL)
      {
        ncm_diff_clear (&self->diff);
        self->diff = ncm_diff_ref (diff);
      }

      break;
    }
    case PROP_FISHER_DIFF_METHOD:
      ncm_fit_set_fisher_diff_method (fit, g_value_get_enum (value));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_ncm_fit_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcmFit *fit                = NCM_FIT (object);
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_return_if_fail (NCM_IS_FIT (object));

  switch (prop_id)
  {
    case PROP_LIKELIHOOD:
      g_value_set_object (value, self->lh);
      break;
    case PROP_MSET:
      g_value_set_object (value, self->mset);
      break;
    case PROP_STATE:
      g_value_set_object (value, self->fstate);
      break;
    case PROP_GRAD_TYPE:
      g_value_set_enum (value, self->grad.gtype);
      break;
    case PROP_MAXITER:
      g_value_set_uint (value, ncm_fit_get_maxiter (fit));
      break;
    case PROP_M2LNL_RELTOL:
      g_value_set_double (value, ncm_fit_get_m2lnL_reltol (fit));
      break;
    case PROP_M2LNL_ABSTOL:
      g_value_set_double (value, ncm_fit_get_m2lnL_abstol (fit));
      break;
    case PROP_PARAMS_RELTOL:
      g_value_set_double (value, ncm_fit_get_params_reltol (fit));
      break;
    case PROP_EQC:
      g_value_set_boxed (value, self->equality_constraints);
      break;
    case PROP_EQC_TOT:

      if (self->equality_constraints_tot->len > 0)
        g_value_take_object (value, ncm_vector_new_array (self->equality_constraints_tot));
      else
        g_value_set_object (value, NULL);

      break;
    case PROP_INEQC:
      g_value_set_boxed (value, self->inequality_constraints);
      break;
    case PROP_INEQC_TOT:

      if (self->inequality_constraints_tot->len > 0)
        g_value_take_object (value, ncm_vector_new_array (self->inequality_constraints_tot));
      else
        g_value_set_object (value, NULL);

      break;
    case PROP_SUBFIT:
      g_value_set_object (value, self->sub_fit);
      break;
    case PROP_DIFF:
      g_value_set_object (value, self->diff);
      break;
    case PROP_FISHER_DIFF_METHOD:
      g_value_set_enum (value, ncm_fit_get_fisher_diff_method (fit));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

/* The state's dimensions: one residual per data point, per least-squares prior
 * component and per m2lnL prior, and the degrees of freedom of the dataset plus one per
 * prior, minus the free parameters. */
static void
_ncm_fit_state_dims (NcmFit *fit, guint *data_len, guint *fparam_len, gint *dof)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmDataset *dset           = ncm_likelihood_peek_dataset (self->lh);
  const guint n_priors       = ncm_likelihood_priors_length_f (self->lh) + ncm_likelihood_priors_length_m2lnL (self->lh);
  const guint n_residuals    = ncm_likelihood_priors_ls_len (self->lh) + ncm_likelihood_priors_length_m2lnL (self->lh);

  g_assert (ncm_dataset_all_init (dset));

  *data_len   = ncm_dataset_get_n (dset) + n_residuals;
  *fparam_len = ncm_mset_fparam_len (self->mset);
  *dof        = ncm_dataset_get_dof (dset) + (gint) n_priors - (gint) * fparam_len;

  g_assert_cmpuint (*data_len, >, 0);
}

static void
_ncm_fit_constructed (GObject *object)
{
  /* Chain up : start */
  G_OBJECT_CLASS (ncm_fit_parent_class)->constructed (object);
  {
    NcmFit *fit                = NCM_FIT (object);
    NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
    guint data_len, fparam_len;
    gint dof;

    if (self->diff == NULL)
      self->diff = ncm_diff_new ();

    if (!ncm_mset_fparam_map_valid (self->mset))
      ncm_mset_prepare_fparam_map (self->mset);

    /* Zero free parameters is allowed: the run then only evaluates -2 ln L. */
    _ncm_fit_state_dims (fit, &data_len, &fparam_len, &dof);

    if (self->fstate == NULL)
      self->fstate = ncm_fit_state_new (data_len, fparam_len, dof, NCM_FIT_GET_CLASS (fit)->is_least_squares);
    else
      ncm_fit_state_set_all (self->fstate, data_len, fparam_len, dof, NCM_FIT_GET_CLASS (fit)->is_least_squares);
  }
}

static void
ncm_fit_dispose (GObject *object)
{
  NcmFit *fit                = NCM_FIT (object);
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_likelihood_clear (&self->lh);
  ncm_mset_clear (&self->mset);
  ncm_fit_state_clear (&self->fstate);

  g_clear_pointer (&self->equality_constraints, ncm_obj_array_unref);
  g_clear_pointer (&self->inequality_constraints, ncm_obj_array_unref);
  g_clear_pointer (&self->equality_constraints_tot, g_array_unref);
  g_clear_pointer (&self->inequality_constraints_tot, g_array_unref);

  ncm_fit_clear (&self->sub_fit);

  ncm_diff_clear (&self->diff);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_fit_parent_class)->dispose (object);
}

static void
ncm_fit_finalize (GObject *object)
{
  NcmFit *fit                = NCM_FIT (object);
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_timer_destroy (self->timer);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_fit_parent_class)->finalize (object);
}

static void _ncm_fit_reset (NcmFit *fit);

/* LCOV_EXCL_START */

static NcmFit *
_ncm_fit_copy_new (NcmFit *fit, NcmLikelihood *lh, NcmMSet *mset, NcmFitGradType gtype)
{
  g_error ("method copy_new not implemented by %s.", G_OBJECT_TYPE_NAME (fit));

  return NULL;
}

static gboolean
_ncm_fit_run (NcmFit *fit, NcmFitRunMsgs mtype)
{
  g_error ("method run not implemented by %s.", G_OBJECT_TYPE_NAME (fit));

  return FALSE;
}

static const gchar *
_ncm_fit_get_desc (NcmFit *fit)
{
  g_error ("method get_desc not implemented by %s.", G_OBJECT_TYPE_NAME (fit));

  return NULL;
}

/* LCOV_EXCL_STOP */

static void
ncm_fit_class_init (NcmFitClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);

  object_class->constructed  = &_ncm_fit_constructed;
  object_class->set_property = &_ncm_fit_set_property;
  object_class->get_property = &_ncm_fit_get_property;
  object_class->dispose      = &ncm_fit_dispose;
  object_class->finalize     = &ncm_fit_finalize;

  klass->is_least_squares = FALSE;
  klass->reset            = &_ncm_fit_reset;
  klass->copy_new         = &_ncm_fit_copy_new;
  klass->run              = &_ncm_fit_run;
  klass->get_desc         = &_ncm_fit_get_desc;

  /**
   * NcmFit:likelihood:
   *
   * The #NcmLikelihood whose $-2\\ln L$ is minimized.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_LIKELIHOOD,
                                   g_param_spec_object ("likelihood",
                                                        NULL,
                                                        "Likelihood object",
                                                        NCM_TYPE_LIKELIHOOD,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:mset:
   *
   * The #NcmMSet whose free parameters are fitted.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_MSET,
                                   g_param_spec_object ("mset",
                                                        NULL,
                                                        "Model set object",
                                                        NCM_TYPE_MSET,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:state:
   *
   * The #NcmFitState that receives the result; one is created when none is given.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_STATE,
                                   g_param_spec_object ("state",
                                                        NULL,
                                                        "Fit state object",
                                                        NCM_TYPE_FIT_STATE,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:grad-type:
   *
   * The #NcmFitGradType of the gradients and Jacobians the fit needs. Default: #NCM_FIT_GRAD_NUMDIFF_FORWARD.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_GRAD_TYPE,
                                   g_param_spec_enum ("grad-type",
                                                      NULL,
                                                      "Differentiation method",
                                                      NCM_TYPE_FIT_GRAD_TYPE, NCM_FIT_GRAD_NUMDIFF_FORWARD,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:maxiter:
   *
   * Maximum number of iterations. Default: 100000.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_MAXITER,
                                   g_param_spec_uint ("maxiter",
                                                      NULL,
                                                      "Maximum number of iterations",
                                                      0, G_MAXUINT32, NCM_FIT_DEFAULT_MAXITER,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:m2lnL-reltol:
   *
   * Relative tolerance on $-2\\ln L$ for convergence. Default: $10^{-8}$.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_M2LNL_RELTOL,
                                   g_param_spec_double ("m2lnL-reltol",
                                                        NULL,
                                                        "Relative tolerance in m2lnL",
                                                        0.0, G_MAXDOUBLE, NCM_FIT_DEFAULT_M2LNL_RELTOL,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:m2lnL-abstol:
   *
   * Absolute tolerance on $-2\\ln L$ for convergence. Default: 0.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_M2LNL_ABSTOL,
                                   g_param_spec_double ("m2lnL-abstol",
                                                        NULL,
                                                        "Absolute tolerance in m2lnL",
                                                        0.0, G_MAXDOUBLE, NCM_FIT_DEFAULT_M2LNL_ABSTOL,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:params-reltol:
   *
   * Relative tolerance on the fitted parameters for convergence. Default: $10^{-5}$.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_PARAMS_RELTOL,
                                   g_param_spec_double ("params-reltol",
                                                        NULL,
                                                        "Relative tolerance in fitted parameters",
                                                        0.0, G_MAXDOUBLE, NCM_FIT_DEFAULT_PARAMS_RELTOL,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:equality-constraints:
   *
   * The equality constraints, scalar #NcmMSetFunc objects required to vanish.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_EQC,
                                   g_param_spec_boxed ("equality-constraints",
                                                       NULL,
                                                       "Equality constraints array",
                                                       NCM_TYPE_OBJ_ARRAY,
                                                       G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:equality-constraints-tot:
   *
   * The tolerances of #NcmFit:equality-constraints, one per constraint.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_EQC_TOT,
                                   g_param_spec_object ("equality-constraints-tot",
                                                        NULL,
                                                        "Equality constraints tolerance",
                                                        NCM_TYPE_VECTOR,
                                                        G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:inequality-constraints:
   *
   * The inequality constraints, scalar #NcmMSetFunc objects required to be non-positive.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_INEQC,
                                   g_param_spec_boxed ("inequality-constraints",
                                                       NULL,
                                                       "Inequality constraints array",
                                                       NCM_TYPE_OBJ_ARRAY,
                                                       G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:inequality-constraints-tot:
   *
   * The tolerances of #NcmFit:inequality-constraints, one per constraint.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_INEQC_TOT,
                                   g_param_spec_object ("inequality-constraints-tot",
                                                        NULL,
                                                        "Inequality constraints tolerance",
                                                        NCM_TYPE_VECTOR,
                                                        G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:sub-fit:
   *
   * The subsidiary fit, see ncm_fit_set_sub_fit().
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_SUBFIT,
                                   g_param_spec_object ("sub-fit",
                                                        NULL,
                                                        "Subsidiary fit",
                                                        NCM_TYPE_FIT,
                                                        G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:diff:
   *
   * The #NcmDiff of the accurate numerical derivatives (#NCM_FIT_GRAD_NUMDIFF_ACCURATE
   * gradients and least-squares Jacobians, the Hessian of ncm_fit_obs_fisher() and the
   * derivatives of the data means of ncm_fit_fisher() and ncm_fit_fisher_bias()); a
   * default one when none is given. Its settings, for example #NcmDiff:ini-h,
   * #NcmDiff:func-precision and #NcmDiff:dual-series, are kept by ncm_fit_dup() and shared
   * by ncm_fit_copy_new(). The steps are relative to the scales of the free parameters,
   * and a domain set on it is in the units of the parameters.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_DIFF,
                                   g_param_spec_object ("diff",
                                                        NULL,
                                                        "Numerical differentiation object",
                                                        NCM_TYPE_DIFF,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmFit:fisher-diff-method:
   *
   * The #NcmDiffMethod of the derivatives of the Fisher matrices: the first derivatives
   * of the data means in ncm_fit_fisher() and ncm_fit_fisher_bias(), and the Hessian of
   * $-2\ln L$ in ncm_fit_obs_fisher(), where both Richardson members give the Richardson
   * Hessian. Default: #NCM_DIFF_METHOD_RICHARDSON_CENTRAL.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_FISHER_DIFF_METHOD,
                                   g_param_spec_enum ("fisher-diff-method",
                                                      NULL,
                                                      "Derivative method of the Fisher matrices",
                                                      NCM_TYPE_DIFF_METHOD, NCM_DIFF_METHOD_RICHARDSON_CENTRAL,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));
}

static void
_ncm_fit_reset (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  guint data_len, fparam_len;
  gint dof;

  _ncm_fit_state_dims (fit, &data_len, &fparam_len, &dof);

  ncm_fit_state_set_all (self->fstate, data_len, fparam_len, dof, NCM_FIT_GET_CLASS (fit)->is_least_squares);
  ncm_fit_state_reset (self->fstate);
}

static void
_ncm_fit_writer (NcmFit *fit, const gchar *msg)
{
  g_message ("%s", msg);
}

static void
_ncm_fit_updater (NcmFit *fit, guint n)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  const guint niter          = ncm_fit_state_get_niter (self->fstate);

  if ((niter < 10) || ((niter % 10) == 0))
    self->writer (fit, ".");
}

static void
_ncm_fit_start_update (NcmFit *fit, const gchar *start_msg)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->writer (fit, "#");
}

static void
_ncm_fit_end_update (NcmFit *fit, const gchar *start_msg)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->writer (fit, "\n");
}

static void
_ncm_fit_message (NcmFit *fit, const gchar *format, ...)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  gchar *message;
  va_list ap;

  va_start (ap, format);
  message = g_strdup_vprintf (format, ap);
  va_end (ap);

  self->writer (fit, message);

  g_free (message);
}

static void
_ncm_fit_message_sepa (NcmFit *fit)
{
  _ncm_fit_message (fit, "#----------------------------------------------------------------------------------\n");
}

/**
 * ncm_fit_factory:
 * @ftype: a #NcmFitType
 * @algo_name: (nullable): name of the algorithm to be used
 * @lh: a #NcmLikelihood
 * @mset: a #NcmMSet
 * @gtype: a #NcmFitGradType
 *
 * Creates the #NcmFit of type @ftype, #NcmFitGSLLS for #NCM_FIT_TYPE_GSL_LS or one of
 * the named algorithms of the others (%NULL selects the implementation's default).
 * An unknown @ftype aborts.
 *
 * Returns: (transfer full): a new #NcmFit.
 */
NcmFit *
ncm_fit_factory (NcmFitType ftype, gchar *algo_name, NcmLikelihood *lh, NcmMSet *mset, NcmFitGradType gtype)
{
  switch (ftype)
  {
    case NCM_FIT_TYPE_GSL_LS:
      return ncm_fit_gsl_ls_new (lh, mset, gtype);

      break;
    case NCM_FIT_TYPE_GSL_MM:
      return ncm_fit_gsl_mm_new_by_name (lh, mset, gtype, algo_name);

      break;
    case NCM_FIT_TYPE_GSL_MMS:
      return ncm_fit_gsl_mms_new_by_name (lh, mset, gtype, algo_name);

      break;
    case NCM_FIT_TYPE_LEVMAR:
      return ncm_fit_levmar_new_by_name (lh, mset, gtype, algo_name);

      break;
    case NCM_FIT_TYPE_NLOPT:
      return ncm_fit_nlopt_new_by_name (lh, mset, gtype, algo_name);

      break;
    default:
      g_error ("ncm_fit_factory: fit-type not found %d.", ftype);
      break;
  }
}

/**
 * ncm_fit_ref:
 * @fit: a #NcmFit
 *
 * Increases the reference count of @fit.
 *
 * Returns: (transfer full): @fit.
 */
NcmFit *
ncm_fit_ref (NcmFit *fit)
{
  return g_object_ref (fit);
}

/**
 * ncm_fit_copy_new:
 * @fit: a #NcmFit
 * @lh: a #NcmLikelihood
 * @mset: a #NcmMSet
 * @gtype: a #NcmFitGradType
 *
 * Creates a #NcmFit of the same type and settings as @fit for @lh, @mset and @gtype.
 * The new fit shares the #NcmFit:diff of @fit.
 *
 * Returns: (transfer full): a new #NcmFit.
 */
NcmFit *
ncm_fit_copy_new (NcmFit *fit, NcmLikelihood *lh, NcmMSet *mset, NcmFitGradType gtype)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmFit *fit_copy           = NCM_FIT_GET_CLASS (fit)->copy_new (fit, lh, mset, gtype);

  g_object_set (fit_copy, "diff", self->diff, NULL);

  return fit_copy;
}

/**
 * ncm_fit_dup:
 * @fit: a #NcmFit
 * @ser: a #NcmSerialize
 *
 * Duplicates @fit and everything it holds, through @ser.
 *
 * Returns: (transfer full): a duplicate of @fit.
 */
NcmFit *
ncm_fit_dup (NcmFit *fit, NcmSerialize *ser)
{
  return NCM_FIT (ncm_serialize_dup_obj (ser, G_OBJECT (fit)));
}

/**
 * ncm_fit_free:
 * @fit: a #NcmFit
 *
 * Decreases the reference count of @fit by one.
 *
 */
void
ncm_fit_free (NcmFit *fit)
{
  g_object_unref (fit);
}

/**
 * ncm_fit_clear:
 * @fit: a #NcmFit
 *
 * Decreases the reference count of *@fit by one and sets *@fit to NULL.
 *
 */
void
ncm_fit_clear (NcmFit **fit)
{
  g_clear_object (fit);
}

/**
 * ncm_fit_set_sub_fit:
 * @fit: a #NcmFit
 * @sub_fit: a #NcmFit
 *
 * Sets @sub_fit as the subsidiary fit of @fit: at every change of the parameters of
 * @fit (ncm_fit_params_update()) @sub_fit is run, so @fit minimizes the profile of
 * $-2\ln L$ over the parameters @sub_fit fits. The #NcmMSet of @sub_fit must be a
 * different object from that of @fit and a subset of it; anything else aborts. A
 * shallow copy (ncm_mset_shallow_copy()) shares the models, and with them the free
 * and fixed types, so which parameters each fit varies is not checked.
 *
 */
void
ncm_fit_set_sub_fit (NcmFit *fit, NcmFit *sub_fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmFitPrivate *sub_self    = ncm_fit_get_instance_private (sub_fit);

  ncm_fit_clear (&self->sub_fit);

  if (self->mset == sub_self->mset)
    g_error ("ncm_fit_set_sub_fit: cannot use the same mset in both fit and sub_fit.");

  if (!ncm_mset_is_subset (self->mset, sub_self->mset))
    g_error ("ncm_fit_set_sub_fit: sub_fit must contain a NcmMSet which is a subset of the NcmMSet of fit.");

  g_assert_cmpuint (ncm_mset_fparams_len (sub_self->mset), >, 0);

  self->sub_fit = ncm_fit_ref (sub_fit);
}

/**
 * ncm_fit_get_sub_fit:
 * @fit: a #NcmFit
 *
 * Returns: (transfer full) (nullable): the subsidiary fit of @fit, or %NULL if it has
 * none.
 */
NcmFit *
ncm_fit_get_sub_fit (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return (self->sub_fit != NULL) ? ncm_fit_ref (self->sub_fit) : NULL;
}

/**
 * ncm_fit_has_sub_fit:
 * @fit: a #NcmFit
 *
 * Checks if @fit has a subsidiary fit.
 *
 * Returns: TRUE if @fit has a subsidiary fit, FALSE otherwise.
 */
gboolean
ncm_fit_has_sub_fit (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->sub_fit != NULL;
}

static void _ncm_fit_m2lnL_grad_nd_fo (NcmFit *fit, NcmVector *grad);
static void _ncm_fit_m2lnL_grad_nd_ce (NcmFit *fit, NcmVector *grad);
static void _ncm_fit_m2lnL_grad_nd_ac (NcmFit *fit, NcmVector *grad);
static void _ncm_fit_m2lnL_val_grad_nd_fo (NcmFit *fit, gdouble *m2lnL, NcmVector *grad);
static void _ncm_fit_m2lnL_val_grad_nd_ce (NcmFit *fit, gdouble *m2lnL, NcmVector *grad);
static void _ncm_fit_m2lnL_val_grad_nd_ac (NcmFit *fit, gdouble *m2lnL, NcmVector *grad);
static void _ncm_fit_ls_J_nd_fo (NcmFit *fit, NcmMatrix *J);
static void _ncm_fit_ls_J_nd_ce (NcmFit *fit, NcmMatrix *J);
static void _ncm_fit_ls_J_nd_ac (NcmFit *fit, NcmMatrix *J);
static void _ncm_fit_ls_f_J_nd_fo (NcmFit *fit, NcmVector *f, NcmMatrix *J);
static void _ncm_fit_ls_f_J_nd_ce (NcmFit *fit, NcmVector *f, NcmMatrix *J);
static void _ncm_fit_ls_f_J_nd_ac (NcmFit *fit, NcmVector *f, NcmMatrix *J);

static NcmFitGrad _ncm_fit_grad_numdiff_forward = {
  NCM_FIT_GRAD_NUMDIFF_FORWARD,
  "Numerical differentiation (forward)",
  &_ncm_fit_ls_J_nd_fo,
  &_ncm_fit_ls_f_J_nd_fo,
  &_ncm_fit_m2lnL_grad_nd_fo,
  &_ncm_fit_m2lnL_val_grad_nd_fo,
};

static NcmFitGrad _ncm_fit_grad_numdiff_central = {
  NCM_FIT_GRAD_NUMDIFF_CENTRAL,
  "Numerical differentiation (central)",
  &_ncm_fit_ls_J_nd_ce,
  &_ncm_fit_ls_f_J_nd_ce,
  &_ncm_fit_m2lnL_grad_nd_ce,
  &_ncm_fit_m2lnL_val_grad_nd_ce,
};

static NcmFitGrad _ncm_fit_grad_numdiff_accurate = {
  NCM_FIT_GRAD_NUMDIFF_ACCURATE,
  "Numerical differentiation (Richardson extrapolation)",
  &_ncm_fit_ls_J_nd_ac,
  &_ncm_fit_ls_f_J_nd_ac,
  &_ncm_fit_m2lnL_grad_nd_ac,
  &_ncm_fit_m2lnL_val_grad_nd_ac,
};

/**
 * ncm_fit_set_grad_type:
 * @fit: a #NcmFit
 * @gtype: a #NcmFitGradType
 *
 * Sets #NcmFit:grad-type. An invalid @gtype aborts.
 *
 */
void
ncm_fit_set_grad_type (NcmFit *fit, NcmFitGradType gtype)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  switch (gtype)
  {
    case NCM_FIT_GRAD_NUMDIFF_FORWARD:
      self->grad = _ncm_fit_grad_numdiff_forward;
      break;
    case NCM_FIT_GRAD_NUMDIFF_CENTRAL:
      self->grad = _ncm_fit_grad_numdiff_central;
      break;
    case NCM_FIT_GRAD_NUMDIFF_ACCURATE:
      self->grad = _ncm_fit_grad_numdiff_accurate;
      break;
    default:
      g_error ("ncm_fit_set_grad_type: invalid gradient type %d.", gtype);
      break;
  }
}

/**
 * ncm_fit_set_maxiter:
 * @fit: a #NcmFit
 * @maxiter: maximum number of iterations
 *
 * Sets the maximum number of iterations.
 *
 */
void
ncm_fit_set_maxiter (NcmFit *fit, guint maxiter)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->maxiter = maxiter;
}

/**
 * ncm_fit_get_grad_type:
 * @fit: a #NcmFit
 *
 * Returns: #NcmFit:grad-type.
 */
NcmFitGradType
ncm_fit_get_grad_type (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->grad.gtype;
}

/**
 * ncm_fit_get_maxiter:
 * @fit: a #NcmFit.
 *
 * Gets the maximum number of iterations.
 *
 * Returns: #NcmFit:maxiter.
 */
guint
ncm_fit_get_maxiter (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->maxiter;
}

/**
 * ncm_fit_set_m2lnL_reltol:
 * @fit: a #NcmFit
 * @tol: relative tolerance
 *
 * Sets #NcmFit:m2lnL-reltol.
 *
 */
void
ncm_fit_set_m2lnL_reltol (NcmFit *fit, gdouble tol)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->m2lnL_reltol = tol;
}

/**
 * ncm_fit_get_m2lnL_reltol:
 * @fit: a #NcmFit
 *
 * Returns: #NcmFit:m2lnL-reltol.
 */
gdouble
ncm_fit_get_m2lnL_reltol (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->m2lnL_reltol;
}

/**
 * ncm_fit_set_m2lnL_abstol:
 * @fit: a #NcmFit
 * @tol: absolute tolerance
 *
 * Sets #NcmFit:m2lnL-abstol.
 *
 */
void
ncm_fit_set_m2lnL_abstol (NcmFit *fit, gdouble tol)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->m2lnL_abstol = tol;
}

/**
 * ncm_fit_get_m2lnL_abstol:
 * @fit: a #NcmFit
 *
 * Returns: #NcmFit:m2lnL-abstol.
 */
gdouble
ncm_fit_get_m2lnL_abstol (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->m2lnL_abstol;
}

/**
 * ncm_fit_set_params_reltol:
 * @fit: a #NcmFit
 * @tol: relative tolerance
 *
 * Sets #NcmFit:params-reltol.
 *
 */
void
ncm_fit_set_params_reltol (NcmFit *fit, gdouble tol)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->params_reltol = tol;
}

/**
 * ncm_fit_set_messages:
 * @fit: a #NcmFit
 * @mtype: a #NcmFitRunMsgs
 *
 * Sets the log level for the messages to be printed during the fit.
 *
 */
void
ncm_fit_set_messages (NcmFit *fit, NcmFitRunMsgs mtype)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->mtype = mtype;
}

/**
 * ncm_fit_get_params_reltol:
 * @fit: a #NcmFit
 *
 * Returns: #NcmFit:params-reltol.
 */
gdouble
ncm_fit_get_params_reltol (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->params_reltol;
}

/**
 * ncm_fit_get_messages:
 * @fit: a #NcmFit
 *
 * Gets the log level for the messages to be printed during the fit.
 *
 * Returns: a #NcmFitRunMsgs.
 */
NcmFitRunMsgs
ncm_fit_get_messages (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->mtype;
}

/**
 * ncm_fit_is_least_squares:
 * @fit: a #NcmFit
 *
 * Returns: whether @fit minimizes a least-squares $|f|^2$.
 */
gboolean
ncm_fit_is_least_squares (NcmFit *fit)
{
  return NCM_FIT_GET_CLASS (fit)->is_least_squares;
}

/**
 * ncm_fit_peek_mset:
 * @fit: a #NcmFit
 *
 * Peeks the #NcmMSet object.
 *
 * Returns: (transfer none): a #NcmMSet object.
 */
NcmMSet *
ncm_fit_peek_mset (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->mset;
}

/**
 * ncm_fit_peek_state:
 * @fit: a #NcmFit
 *
 * Peeks the #NcmFitState object.
 *
 * Returns: (transfer none): a #NcmFitState object.
 */
NcmFitState *
ncm_fit_peek_state (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->fstate;
}

/**
 * ncm_fit_peek_likelihood:
 * @fit: a #NcmFit
 *
 * Peeks the #NcmLikelihood object.
 *
 * Returns: (transfer none): a #NcmLikelihood object.
 */
NcmLikelihood *
ncm_fit_peek_likelihood (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->lh;
}

/**
 * ncm_fit_set_fisher_diff_method:
 * @fit: a #NcmFit
 * @method: a #NcmDiffMethod
 *
 * Sets #NcmFit:fisher-diff-method to @method.
 */
void
ncm_fit_set_fisher_diff_method (NcmFit *fit, NcmDiffMethod method)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->fisher_diff_method = method;
}

/**
 * ncm_fit_get_fisher_diff_method:
 * @fit: a #NcmFit
 *
 * Returns: the value of #NcmFit:fisher-diff-method.
 */
NcmDiffMethod
ncm_fit_get_fisher_diff_method (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->fisher_diff_method;
}

/**
 * ncm_fit_peek_diff:
 * @fit: a #NcmFit
 *
 * Peeks the #NcmDiff object.
 *
 * Returns: (transfer none): a #NcmDiff object.
 */
NcmDiff *
ncm_fit_peek_diff (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->diff;
}

/**
 * ncm_fit_params_set:
 * @fit: a #NcmFit
 * @i: index of a free parameter
 * @x: its value
 *
 * Sets the free parameter @i to @x, then runs ncm_fit_params_update().
 *
 */
void
ncm_fit_params_set (NcmFit *fit, guint i, const gdouble x)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_mset_fparam_set (self->mset, i, x);
  ncm_fit_params_update (fit);
}

/**
 * ncm_fit_params_set_vector:
 * @fit: a #NcmFit
 * @x: a #NcmVector
 *
 * Sets the free parameters to @x, then runs ncm_fit_params_update().
 *
 */
void
ncm_fit_params_set_vector (NcmFit *fit, NcmVector *x)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_mset_fparams_set_vector (self->mset, x);
  ncm_fit_params_update (fit);
}

/**
 * ncm_fit_params_set_vector_offset:
 * @fit: a #NcmFit
 * @x: a #NcmVector
 * @offset: offset
 *
 * Sets the free parameters from @x starting at element @offset, then runs
 * ncm_fit_params_update().
 *
 */
void
ncm_fit_params_set_vector_offset (NcmFit *fit, NcmVector *x, guint offset)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_mset_fparams_set_vector_offset (self->mset, x, offset);
  ncm_fit_params_update (fit);
}

/**
 * ncm_fit_params_set_array:
 * @fit: a #NcmFit
 * @x: (in) (array) (element-type gdouble): an array of gdouble
 *
 * Sets the free parameters from @x, then runs ncm_fit_params_update().
 *
 */
void
ncm_fit_params_set_array (NcmFit *fit, const gdouble *x)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_mset_fparams_set_array (self->mset, x);
  ncm_fit_params_update (fit);
}

/**
 * ncm_fit_params_set_gsl_vector: (skip)
 * @fit: a #NcmFit
 * @x: a gsl_vector
 *
 * Sets the free parameters from @x, then runs ncm_fit_params_update().
 *
 */
void
ncm_fit_params_set_gsl_vector (NcmFit *fit, const gsl_vector *x)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_mset_fparams_set_gsl_vector (self->mset, x);
  ncm_fit_params_update (fit);
}

/**
 * ncm_fit_params_update:
 * @fit: a #NcmFit
 *
 * Runs the subsidiary fit, if any, at the current parameters: what makes @fit see the
 * profile of $-2\ln L$. Every ncm_fit_params_set function calls it.
 *
 */
void
ncm_fit_params_update (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  if (self->sub_fit != NULL)
  {
    NcmFitRunMsgs mlevel = self->mtype == NCM_FIT_RUN_MSGS_FULL ? NCM_FIT_RUN_MSGS_SIMPLE : NCM_FIT_RUN_MSGS_NONE;

    ncm_fit_run (self->sub_fit, mlevel);
  }
}

/**
 * ncm_fit_add_equality_constraint:
 * @fit: a #NcmFit
 * @func: a #NcmMSetFunc
 * @tot: tolerance
 *
 * Adds the equality constraint $f = 0$, @func being a scalar #NcmMSetFunc $f$,
 * satisfied within @tot. Only #NcmFitNLOpt supports constraints; the others abort.
 *
 */
void
ncm_fit_add_equality_constraint (NcmFit *fit, NcmMSetFunc *func, const gdouble tot)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_obj_array_add (self->equality_constraints, G_OBJECT (func));
  g_array_append_val (self->equality_constraints_tot, tot);
}

/**
 * ncm_fit_add_inequality_constraint:
 * @fit: a #NcmFit
 * @func: a #NcmMSetFunc
 * @tot: tolerance
 *
 * Adds the inequality constraint $f \leq 0$, @func being a scalar #NcmMSetFunc $f$,
 * satisfied within @tot. Only #NcmFitNLOpt supports constraints; the others abort.
 *
 */
void
ncm_fit_add_inequality_constraint (NcmFit *fit, NcmMSetFunc *func, const gdouble tot)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_obj_array_add (self->inequality_constraints, G_OBJECT (func));
  g_array_append_val (self->inequality_constraints_tot, tot);
}

/**
 * ncm_fit_remove_equality_constraints:
 * @fit: a #NcmFit
 *
 * Removes all equality constraints.
 *
 */
void
ncm_fit_remove_equality_constraints (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_ptr_array_set_size (self->equality_constraints, 0);
  g_array_set_size (self->equality_constraints_tot, 0);
}

/**
 * ncm_fit_remove_inequality_constraints:
 * @fit: a #NcmFit
 *
 * Removes all inequality constraints.
 *
 */
void
ncm_fit_remove_inequality_constraints (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_ptr_array_set_size (self->inequality_constraints, 0);
  g_array_set_size (self->inequality_constraints_tot, 0);
}

/**
 * ncm_fit_equality_constraints_len:
 * @fit: a #NcmFit
 *
 * Gets the number of equality constraints.
 *
 * Returns: the number of equality constraints.
 */
guint
ncm_fit_equality_constraints_len (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->equality_constraints->len;
}

/**
 * ncm_fit_inequality_constraints_len:
 * @fit: a #NcmFit
 *
 * Gets the number of inequality constraints.
 *
 * Returns: the number of inequality constraints.
 */
guint
ncm_fit_inequality_constraints_len (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  return self->inequality_constraints->len;
}

/**
 * ncm_fit_get_equality_constraint:
 * @fit: a #NcmFit
 * @i: index of the equality constraint
 * @func: (out) (transfer none): a #NcmMSetFunc
 * @tot: (out): a double
 *
 * Gets the equality constraint at index @i.
 *
 */
void
ncm_fit_get_equality_constraint (NcmFit *fit, guint i, NcmMSetFunc **func, gdouble *tot)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_assert_cmpuint (i, <, self->equality_constraints->len);
  g_assert (func != NULL);
  g_assert (tot != NULL);

  *func = NCM_MSET_FUNC (g_ptr_array_index (self->equality_constraints, i));
  *tot  = g_array_index (self->equality_constraints_tot, gdouble, i);
}

/**
 * ncm_fit_get_inequality_constraint:
 * @fit: a #NcmFit
 * @i: index of the inequality constraint
 * @func: (out) (transfer none): a #NcmMSetFunc
 * @tot: (out): a double
 *
 * Gets the inequality constraint at index @i.
 *
 */
void
ncm_fit_get_inequality_constraint (NcmFit *fit, guint i, NcmMSetFunc **func, gdouble *tot)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_assert_cmpuint (i, <, self->inequality_constraints->len);
  g_assert (func != NULL);
  g_assert (tot != NULL);

  *func = NCM_MSET_FUNC (g_ptr_array_index (self->inequality_constraints, i));
  *tot  = g_array_index (self->inequality_constraints_tot, gdouble, i);
}

/**
 * ncm_fit_covar_fparam_var:
 * @fit: a #NcmFit
 * @fpi: index of a free parameter
 *
 * Computes the variance of the fitted parameter @fpi.
 * The index is that of the free parameters of the #NcmMSet.
 *
 * See also the similar function ncm_fit_covar_var() to which one has to provide
 * the respective model of the parameter.
 *
 * Returns: the variance of the fitted parameter @fpi
 */
gdouble
ncm_fit_covar_fparam_var (NcmFit *fit, guint fpi)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_assert (ncm_fit_state_has_covar (self->fstate));
  g_assert_cmpuint (fpi, <, ncm_fit_state_get_fparam_len (self->fstate));

  {
    NcmMatrix *covar = ncm_fit_state_peek_covar (self->fstate);

    return ncm_matrix_get (covar, fpi, fpi);
  }
}

/**
 * ncm_fit_covar_fparam_sd:
 * @fit: a #NcmFit
 * @fpi: index of a free parameter
 *
 * Computes the standard deviation of the fitted parameter @fpi.
 * The index is that of the free parameters of the #NcmMSet.
 *
 * See also the similar function ncm_fit_covar_sd() to which one has to provide
 * the respective model of the parameter.
 *
 * Returns: the standard deviation of the fitted parameter @fpi
 */
gdouble
ncm_fit_covar_fparam_sd (NcmFit *fit, guint fpi)
{
  return sqrt (ncm_fit_covar_fparam_var (fit, fpi));
}

/**
 * ncm_fit_covar_fparam_cov:
 * @fit: a #NcmFit
 * @fpi1: index of a free parameter
 * @fpi2: index of a free parameter
 *
 * Computes the covariance between the fitted parameters @fpi1 and @fpi2.
 * The indices are those of the free parameters of the #NcmMSet.
 *
 * See also the similar function ncm_fit_covar_cov() to which one has to provide
 * the respective models of the parameters.
 *
 * Returns: the covariance between the fitted parameters @fpi1 and @fpi2
 */
gdouble
ncm_fit_covar_fparam_cov (NcmFit *fit, guint fpi1, guint fpi2)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_assert (ncm_fit_state_has_covar (self->fstate));
  g_assert_cmpuint (fpi1, <, ncm_fit_state_get_fparam_len (self->fstate));
  g_assert_cmpuint (fpi2, <, ncm_fit_state_get_fparam_len (self->fstate));

  {
    NcmMatrix *covar = ncm_fit_state_peek_covar (self->fstate);

    return ncm_matrix_get (covar, fpi1, fpi2);
  }
}

/**
 * ncm_fit_covar_fparam_cor:
 * @fit: a #NcmFit
 * @fpi1: index of a free parameter
 * @fpi2: index of a free parameter
 *
 * Computes the correlation between the fitted parameters @fpi1 and @fpi2.
 * The indices are those of the free parameters of the #NcmMSet.
 *
 * See also the similar function ncm_fit_covar_cor() to which one has to provide
 * the respective models of the parameters.
 *
 * Returns: the correlation between the fitted parameters @fpi1 and @fpi2
 */
gdouble
ncm_fit_covar_fparam_cor (NcmFit *fit, guint fpi1, guint fpi2)
{
  return ncm_fit_covar_fparam_cov (fit, fpi1, fpi2) / (ncm_fit_covar_fparam_sd (fit, fpi1) * ncm_fit_covar_fparam_sd (fit, fpi2));
}

/**
 * ncm_fit_covar_var:
 * @fit: a #NcmFit
 * @mid: a #NcmModelID
 * @pid: the parameter's index in the model @mid
 *
 * Computes the variance of the fitted parameter @pid of the model @mid.
 *
 * Returns: the variance of the fitted parameter @pid
 */
gdouble
ncm_fit_covar_var (NcmFit *fit, NcmModelID mid, guint pid)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  gint fpi                   = ncm_mset_fparam_get_fpi (self->mset, mid, pid);

  if (fpi < 0)
    g_error ("ncm_fit_covar_var: parameter (%d:%u) was not fit.", mid, pid);

  return ncm_fit_covar_fparam_var (fit, fpi);
}

/**
 * ncm_fit_covar_sd:
 * @fit: a #NcmFit
 * @mid: a #NcmModelID
 * @pid: the parameter's index in the model @mid
 *
 * Computes the standard deviation of the fitted parameter @pid of the model @mid.
 *
 * Returns: the standard deviation of the fitted parameter @pid
 */
gdouble
ncm_fit_covar_sd (NcmFit *fit, NcmModelID mid, guint pid)
{
  return sqrt (ncm_fit_covar_var (fit, mid, pid));
}

/**
 * ncm_fit_covar_cov:
 * @fit: a #NcmFit
 * @mid1: a #NcmModelID
 * @pid1: the parameter's index in the model @mid1
 * @mid2: a #NcmModelID
 * @pid2: the parameter's index in the model @mid2
 *
 * Computes the covariance between the parameters @pid1 and @pid2 of the models
 * @mid1 and @mid2, respectively.
 *
 * Returns: the covariance between @pid1 and @pid2
 */
gdouble
ncm_fit_covar_cov (NcmFit *fit, NcmModelID mid1, guint pid1, NcmModelID mid2, guint pid2)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  gint fpi1                  = ncm_mset_fparam_get_fpi (self->mset, mid1, pid1);
  gint fpi2                  = ncm_mset_fparam_get_fpi (self->mset, mid2, pid2);

  if ((fpi1 < 0) || (fpi2 < 0))
    g_error ("ncm_fit_covar_cov: parameters (%d:%u, %d:%u) were not both fit.", mid1, pid1, mid2, pid2);

  return ncm_fit_covar_fparam_cov (fit, fpi1, fpi2);
}

/**
 * ncm_fit_covar_cor:
 * @fit: a #NcmFit
 * @mid1: a #NcmModelID
 * @pid1: the parameter's index in the model @mid1
 * @mid2: a #NcmModelID
 * @pid2: the parameter's index in the model @mid2
 *
 * Computes the correlation between the parameters @pid1 and @pid2 of the models
 * @mid1 and @mid2, respectively.
 *
 * Returns: the correlation between @pid1 and @pid2
 */
gdouble
ncm_fit_covar_cor (NcmFit *fit, NcmModelID mid1, guint pid1, NcmModelID mid2, guint pid2)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  gint fpi1                  = ncm_mset_fparam_get_fpi (self->mset, mid1, pid1);
  gint fpi2                  = ncm_mset_fparam_get_fpi (self->mset, mid2, pid2);

  if ((fpi1 < 0) || (fpi2 < 0))
    g_error ("ncm_fit_covar_cor: parameters (%d:%u, %d:%u) were not both fit.", mid1, pid1, mid2, pid2);

  return ncm_fit_covar_fparam_cov (fit, fpi1, fpi2) / (ncm_fit_covar_fparam_sd (fit, fpi1) * ncm_fit_covar_fparam_sd (fit, fpi2));
}

/* A fit with no free parameters only evaluates -2 ln L. */
static gboolean
_ncm_fit_run_empty (NcmFit *fit, NcmFitRunMsgs mtype)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  gdouble m2lnL_curval;

  self->mtype = mtype;

  ncm_fit_m2lnL_val (fit, &m2lnL_curval);
  ncm_fit_state_set_m2lnL_curval (self->fstate, m2lnL_curval);
  ncm_fit_log_step (fit);

  ncm_fit_state_set_m2lnL_prec (self->fstate, 0.0);
  ncm_fit_state_set_params_prec (self->fstate, 0.0);

  ncm_fit_state_set_has_covar (self->fstate, FALSE);
  ncm_fit_state_set_is_best_fit (self->fstate, TRUE);
  ncm_fit_state_set_elapsed_time (self->fstate, 0.0);
  ncm_fit_state_set_niter (self->fstate, 0);
  ncm_fit_state_set_func_eval (self->fstate, 0);
  ncm_fit_state_set_grad_eval (self->fstate, 0);

  return TRUE;
}

/**
 * ncm_fit_reset:
 * @fit: a #NcmFit
 *
 * Resets the state of @fit to the current dimensions of its likelihood and free
 * parameters. ncm_fit_run() calls it.
 *
 */
void
ncm_fit_reset (NcmFit *fit)
{
  NCM_FIT_GET_CLASS (fit)->reset (fit);
}

/**
 * ncm_fit_run:
 * @fit: a #NcmFit
 * @mtype: a #NcmFitRunMsgs
 *
 * Resets @fit and minimizes $-2\ln L$ from the current parameters, leaving the result
 * in the #NcmFitState and the parameters at the minimum found. With no free parameters
 * it only evaluates $-2\ln L$. A non-finite $-2\ln L$ at the starting point gives a
 * warning and returns FALSE. After the run the terms of the likelihood,
 * ncm_likelihood_peek_m2lnL_v(), are those of the final parameters.
 *
 * Returns: TRUE if the minimization converged.
 */
gboolean
ncm_fit_run (NcmFit *fit, NcmFitRunMsgs mtype)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  gboolean run;

  self->mtype = mtype;

  ncm_fit_reset (fit);
  ncm_fit_log_start (fit);
  g_timer_start (self->timer);


  if (ncm_mset_fparam_len (self->mset) == 0)
  {
    run = _ncm_fit_run_empty (fit, mtype);
  }
  else
  {
    gdouble m2lnL_i;

    ncm_fit_m2lnL_val (fit, &m2lnL_i);

    if (!gsl_finite (m2lnL_i))
    {
      g_warning ("ncm_fit_run: initial point provides m2lnL = % 22.15g, giving up.", m2lnL_i);
      run = FALSE;
    }
    else
    {
      gdouble m2lnL_f;

      run = NCM_FIT_GET_CLASS (fit)->run (fit, mtype);

      /* The algorithm's last evaluation need not be at the final parameters, and
       * least-squares algorithms never fill the likelihood terms. */
      ncm_likelihood_m2lnL_val (self->lh, self->mset, &m2lnL_f);
    }
  }

  ncm_fit_state_set_elapsed_time (self->fstate, g_timer_elapsed (self->timer, NULL));
  ncm_fit_state_set_is_best_fit (self->fstate, run);

  ncm_fit_log_end (fit);

  return run;
}

/**
 * ncm_fit_run_restart:
 * @fit: a #NcmFit
 * @mtype: a #NcmFitRunMsgs
 * @abstol: restart absolute tolerance
 * @reltol: restart relative tolerance
 * @save_mset: (nullable): the #NcmMSet used to save progress
 * @mset_file: (nullable): the file name to save progress
 *
 * Runs the fit repeatedly, each run starting where the last one stopped, until the
 * improvement of $-2\ln L$ is below the tolerance,
 * $$ (-2\ln L)_{i-1} - (-2\ln L)_i < \mathrm{abstol} + \mathrm{reltol}\,\vert(-2\ln L)_{i-1}\vert. $$
 * After each run the parameters are copied to @save_mset (when given) and, when
 * @mset_file is given, saved there.
 *
 * Returns: TRUE if the last minimization converged.
 */
gboolean
ncm_fit_run_restart (NcmFit *fit, NcmFitRunMsgs mtype, const gdouble abstol, const gdouble reltol, NcmMSet *save_mset, const gchar *mset_file)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  gboolean save_progress     = (mset_file == NULL) ? FALSE : TRUE;
  NcmMSet *mset_out          = (save_mset == NULL) ? self->mset : save_mset;
  NcmSerialize *ser          = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  gboolean run_ok            = FALSE;

  self->mtype = mtype;

  if (ncm_mset_fparam_len (self->mset) == 0)
  {
    ncm_fit_reset (fit);
    ncm_fit_log_start (fit);

    g_timer_start (self->timer);
    run_ok = _ncm_fit_run_empty (fit, mtype);

    ncm_fit_state_set_elapsed_time (self->fstate, g_timer_elapsed (self->timer, NULL));
    ncm_fit_state_set_is_best_fit (self->fstate, TRUE);

    ncm_fit_log_end (fit);
    ncm_serialize_free (ser);

    return run_ok;
  }
  else
  {
    gboolean restart;
    gdouble last_m2lnL = 0.0, m2lnL = 0.0;
    gint n = 0;

    ncm_fit_m2lnL_val (fit, &last_m2lnL);

    do {
      run_ok = ncm_fit_run (fit, mtype);

      m2lnL   = ncm_fit_state_get_m2lnL_curval (self->fstate);
      restart = (last_m2lnL - m2lnL) >= (abstol + reltol * fabs (last_m2lnL));

      if (self->mset != mset_out)
        ncm_mset_param_set_mset (mset_out, self->mset);

      if (save_progress)
        ncm_mset_save (mset_out, ser, mset_file, TRUE, NULL);

      if (self->mtype > NCM_FIT_RUN_MSGS_NONE)
      {
        _ncm_fit_message_sepa (fit);
        _ncm_fit_message (fit, "# Restarting:              %s\n", restart ? "yes" : "no");
        _ncm_fit_message (fit, "#  - absolute improvement: %-22.15g\n", (last_m2lnL - m2lnL));
        _ncm_fit_message (fit, "#  - relative improvement: %-22.15g\n", (last_m2lnL - m2lnL) / last_m2lnL);
        _ncm_fit_message (fit, "#  - m2lnL_%-3d:            %-22.15g\n", n,     last_m2lnL);
        _ncm_fit_message (fit, "#  - m2lnL_%-3d:            %-22.15g\n", n + 1, m2lnL);
      }

      last_m2lnL = m2lnL;

      n++;
    } while (restart);
  }

  ncm_serialize_free (ser);

  return run_ok;
}

/**
 * ncm_fit_get_desc:
 * @fit: a #NcmFit
 *
 * Gets the fit object description.
 *
 * Returns: (transfer none): fit object description.
 */
const gchar *
ncm_fit_get_desc (NcmFit *fit)
{
  return NCM_FIT_GET_CLASS (fit)->get_desc (fit);
}

/**
 * ncm_fit_set_logger:
 * @fit: a #NcmFit
 * @writer: (scope notified): a #NcmFitWriter
 * @updater: (scope notified): a #NcmFitUpdater
 * @start_update: (scope notified) (nullable): a #NcmFitUpdateChange
 * @end_update: (scope notified) (nullable): a #NcmFitUpdateChange
 *
 *
 * Sets the logger functions. @writer receives every message. With
 * #NCM_FIT_RUN_MSGS_SIMPLE, @updater is called at each step with the number of
 * function evaluations (the default prints a dot), and @start_update and @end_update
 * open and close that progress line.
 *
 */
void
ncm_fit_set_logger (NcmFit *fit, NcmFitWriter writer, NcmFitUpdater updater, NcmFitUpdateChange start_update, NcmFitUpdateChange end_update)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_assert_nonnull (writer);
  g_assert_nonnull (updater);

  self->writer  = writer;
  self->updater = updater;

  self->start_update = start_update;
  self->end_update   = end_update;
}

/**
 * ncm_fit_log_start:
 * @fit: a #NcmFit
 *
 * Logs the solver and the differentiation method at the start of a run.
 *
 */
void
ncm_fit_log_start (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  if (self->mtype > NCM_FIT_RUN_MSGS_NONE)
  {
    _ncm_fit_message_sepa (fit);
    _ncm_fit_message (fit, "# Model fitting. Iterating using:\n");
    _ncm_fit_message (fit, "#  - solver:            %s\n", ncm_fit_get_desc (fit));
    _ncm_fit_message (fit, "#  - differentiation:   %s\n", self->grad.diff_name);

    if ((self->mtype == NCM_FIT_RUN_MSGS_SIMPLE) && (self->start_update != NULL))
      self->start_update (fit, "Computing best-fit: ");
  }
}

/**
 * ncm_fit_log_step_error:
 * @fit: a #NcmFit
 * @strerror: error message
 * @...: arguments
 *
 * Logs a solver error, formatted from @strerror and the arguments.
 *
 */
void
ncm_fit_log_step_error (NcmFit *fit, const gchar *strerror, ...)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  va_list ap;

  va_start (ap, strerror);

  if (self->mtype == NCM_FIT_RUN_MSGS_SIMPLE)
  {
    gchar *errmsg = g_strdup_vprintf (strerror, ap);

    _ncm_fit_message (fit, "\n#  [%s] error = %s\n#", ncm_fit_get_desc (fit), errmsg);
    g_free (errmsg);
  }
  else if (self->mtype == NCM_FIT_RUN_MSGS_FULL)
  {
    gchar *errmsg = g_strdup_vprintf (strerror, ap);

    _ncm_fit_message (fit, "#  [%s] error = %s\n", ncm_fit_get_desc (fit), errmsg);
    g_free (errmsg);
  }

  va_end (ap);

  return;
}

/**
 * ncm_fit_log_end:
 * @fit: a #NcmFit
 *
 * Logs the precision reached by the run and the final state.
 *
 */
void
ncm_fit_log_end (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_timer_stop (self->timer);

  if (self->mtype > NCM_FIT_RUN_MSGS_NONE)
  {
    if ((self->mtype == NCM_FIT_RUN_MSGS_SIMPLE) && (self->end_update != NULL))
      self->end_update (fit, "");

    _ncm_fit_message (fit, "#  Minimum found with precision: |df|/f = % 8.5e and |dx| = % 8.5e\n",
                      ncm_fit_state_get_m2lnL_prec (self->fstate),
                      ncm_fit_state_get_params_prec (self->fstate));
  }

  ncm_fit_log_state (fit);

  return;
}

/**
 * ncm_fit_log_state:
 * @fit: a #NcmFit
 *
 * Logs the current state: elapsed time, counts, degrees of freedom, $-2\ln L$ with its
 * terms, and the free parameters. A least-squares fitter evaluates only residuals, so
 * for it the terms are computed here, at the current parameters.
 *
 */
void
ncm_fit_log_state (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  guint i;

  if (self->mtype > NCM_FIT_RUN_MSGS_NONE)
  {
    NcmVector *m2lnL_v;
    gdouble elap_sec = g_timer_elapsed (self->timer, NULL);
    gulong elap_min  = elap_sec / 60;
    gulong elap_hour = elap_min / 60;
    gulong elap_day  = elap_hour / 24;

    elap_sec  = fmod (elap_sec, 60);
    elap_min  = elap_min % 60;
    elap_hour =  elap_hour % 24;
    _ncm_fit_message (fit, "#  Elapsed time: %02lu days, %02lu:%02lu:%010.7f\n", elap_day, elap_hour, elap_min, elap_sec);
    _ncm_fit_message (fit, "#  iteration            [%06u]\n", ncm_fit_state_get_niter (self->fstate));
    _ncm_fit_message (fit, "#  function evaluations [%06u]\n", ncm_fit_state_get_func_eval (self->fstate));
    _ncm_fit_message (fit, "#  gradient evaluations [%06u]\n", ncm_fit_state_get_grad_eval (self->fstate));
    _ncm_fit_message (fit, "#  degrees of freedom   [%06d]\n", ncm_fit_state_get_dof (self->fstate));

    if (NCM_FIT_GET_CLASS (fit)->is_least_squares)
    {
      gdouble m2lnL;

      ncm_likelihood_m2lnL_val (self->lh, self->mset, &m2lnL);
    }

    m2lnL_v = ncm_likelihood_peek_m2lnL_v (self->lh);

    if (m2lnL_v != NULL)
    {
      _ncm_fit_message (fit, "#  m2lnL     = % 20.15g ( ", ncm_fit_state_get_m2lnL_curval (self->fstate));

      for (i = 0; i < ncm_vector_len (m2lnL_v); i++)
      {
        _ncm_fit_message (fit, "% 13.8g ", ncm_vector_get (m2lnL_v, i));
      }

      _ncm_fit_message (fit, ")\n");
    }
    else
    {
      _ncm_fit_message (fit, "#  m2lnL     = % 20.15g\n", ncm_fit_state_get_m2lnL_curval (self->fstate));
    }

    _ncm_fit_message (fit, "#  Fit parameters:\n#    ");

    for (i = 0; i < ncm_mset_fparam_len (self->mset); i++)
      _ncm_fit_message (fit, "% -22.15g ", ncm_mset_fparam_get (self->mset, i));

    _ncm_fit_message (fit, "\n");
  }

  return;
}

/**
 * ncm_fit_log_step:
 * @fit: a #NcmFit
 *
 * Logs one step of the minimization: the full state with #NCM_FIT_RUN_MSGS_FULL, the
 * progress updater with #NCM_FIT_RUN_MSGS_SIMPLE.
 *
 */
void
ncm_fit_log_step (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  if (self->mtype == NCM_FIT_RUN_MSGS_FULL)
    ncm_fit_log_state (fit);
  else if (self->mtype == NCM_FIT_RUN_MSGS_SIMPLE)
    self->updater (fit, ncm_fit_state_get_func_eval (self->fstate));

  return;
}

/**
 * ncm_fit_log_info:
 * @fit: a #NcmFit
 *
 * Prints to the log the data set and the model set.
 *
 */
void
ncm_fit_log_info (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmDataset *dset           = ncm_likelihood_peek_dataset (self->lh);

  ncm_dataset_log_info (dset);
  ncm_mset_pretty_log (self->mset);

  return;
}

/**
 * ncm_fit_log_covar:
 * @fit: a #NcmFit
 *
 * Prints to the log file the names and indices of the fitted parameters, their best-fit
 * values, standard deviations and correlation matrix.
 */
void
ncm_fit_log_covar (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_assert (ncm_fit_state_has_covar (self->fstate));
  ncm_mset_fparams_log_covar (self->mset, ncm_fit_state_peek_covar (self->fstate));

  return;
}

/**
 * ncm_fit_data_m2lnL_val:
 * @fit: a #NcmFit
 * @data_m2lnL: (out): $-2\ln L$ of the data
 *
 * Computes $-2\ln L$ of the dataset alone, without the priors.
 *
 */
void
ncm_fit_data_m2lnL_val (NcmFit *fit, gdouble *data_m2lnL)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmDataset *dset           = ncm_likelihood_peek_dataset (self->lh);

  ncm_dataset_m2lnL_val (dset, self->mset, data_m2lnL);
}

/**
 * ncm_fit_priors_m2lnL_val:
 * @fit: a #NcmFit
 * @priors_m2lnL: (out): $-2\ln P$ of the priors
 *
 * Computes $-2\ln P$ of the priors alone, see ncm_likelihood_priors_m2lnL_val().
 *
 */
void
ncm_fit_priors_m2lnL_val (NcmFit *fit, gdouble *priors_m2lnL)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_likelihood_priors_m2lnL_val (self->lh, self->mset, priors_m2lnL);
}

/**
 * ncm_fit_m2lnL_val:
 * @fit: a #NcmFit
 * @m2lnL: (out): $-2\ln L$
 *
 * Computes $-2\ln L$ of the likelihood, data and priors, and counts one function
 * evaluation in the state.
 *
 */
void
ncm_fit_m2lnL_val (NcmFit *fit, gdouble *m2lnL)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_likelihood_m2lnL_val (self->lh, self->mset, m2lnL);
  ncm_fit_state_add_func_eval (self->fstate, 1);
}

/**
 * ncm_fit_ls_f:
 * @fit: a #NcmFit
 * @f: a #NcmVector
 *
 * Computes the least-squares residuals $f$ of the likelihood into @f, see
 * ncm_likelihood_leastsquares_f(), and counts one function evaluation.
 *
 */
void
ncm_fit_ls_f (NcmFit *fit, NcmVector *f)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  ncm_likelihood_leastsquares_f (self->lh, self->mset, f);
  ncm_fit_state_add_func_eval (self->fstate, 1);
}

/**
 * ncm_fit_m2lnL_grad:
 * @fit: a #NcmFit
 * @df: a #NcmVector
 *
 * Computes the gradient of $-2\ln L$ with respect to the free parameters, with the
 * method of #NcmFit:grad-type.
 *
 */
void
ncm_fit_m2lnL_grad (NcmFit *fit, NcmVector *df)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->grad.m2lnL_grad (fit, df);
}

static gdouble _ncm_fit_numdiff_m2lnL_val (NcmVector *x, gpointer user_data);
static void _ncm_fit_numdiff_ls_f (NcmVector *x, NcmVector *y, gpointer user_data);

static void
_ncm_fit_m2lnL_grad_nd_fo (NcmFit *fit, NcmVector *grad)
{
  gdouble m2lnL;

  _ncm_fit_m2lnL_val_grad_nd_fo (fit, &m2lnL, grad);
}

static void
_ncm_fit_m2lnL_grad_nd_ce (NcmFit *fit, NcmVector *grad)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  guint fparam_len           = ncm_mset_fparam_len (self->mset);
  guint i;

  for (i = 0; i < fparam_len; i++)
  {
    const gdouble p       = ncm_mset_fparam_get (self->mset, i);
    const gdouble p_scale = GSL_MAX (fabs (p), ncm_mset_fparam_get_scale (self->mset, i));
    const gdouble h       = p_scale * GSL_ROOT3_DBL_EPSILON;
    const gdouble pph     = p + h;
    const gdouble pmh     = p - h;
    const gdouble twoh    = pph - pmh;
    const gdouble one_2h  = 1.0 / twoh;
    gdouble m2lnL_pph, m2lnL_pmh;

    ncm_fit_params_set (fit, i, pph);
    ncm_likelihood_m2lnL_val (self->lh, self->mset, &m2lnL_pph);

    ncm_fit_params_set (fit, i, pmh);
    ncm_likelihood_m2lnL_val (self->lh, self->mset, &m2lnL_pmh);

    ncm_vector_set (grad, i, (m2lnL_pph - m2lnL_pmh) * one_2h);
    ncm_fit_params_set (fit, i, p);
  }

  ncm_fit_state_add_grad_eval (self->fstate, 1);
}

static void
_ncm_fit_m2lnL_grad_nd_ac (NcmFit *fit, NcmVector *grad)
{
  NcmFitPrivate * const self  = ncm_fit_get_instance_private (fit);
  const guint free_params_len = ncm_mset_fparams_len (self->mset);
  GArray *x_a                 = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *scale_a             = NULL;
  NcmVector *x                = NULL;
  GArray *grad_a              = NULL;

  g_array_set_size (x_a, free_params_len);
  x = ncm_vector_new_array (x_a);

  ncm_mset_fparams_get_vector (self->mset, x);
  ncm_mset_fparams_get_scales (self->mset, &scale_a);
  grad_a = ncm_diff_rf_d1_N_to_1_scaled (self->diff, x_a, scale_a, _ncm_fit_numdiff_m2lnL_val, fit, NULL);

  ncm_vector_set_array (grad, grad_a);
  ncm_fit_params_set_vector (fit, x);

  g_array_unref (x_a);
  g_array_unref (scale_a);
  g_array_unref (grad_a);
  ncm_vector_free (x);

  ncm_fit_state_add_grad_eval (self->fstate, 1);
}

/**
 * ncm_fit_m2lnL_val_grad:
 * @fit: a #NcmFit
 * @result: (out): $-2\ln L$
 * @df: a #NcmVector
 *
 * Computes $-2\ln L$ and its gradient with respect to the free parameters, with the
 * method of #NcmFit:grad-type.
 *
 */
void
ncm_fit_m2lnL_val_grad (NcmFit *fit, gdouble *result, NcmVector *df)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->grad.m2lnL_val_grad (fit, result, df);
}

static void
_ncm_fit_m2lnL_val_grad_nd_fo (NcmFit *fit, gdouble *m2lnL, NcmVector *grad)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  guint fparam_len           = ncm_mset_fparam_len (self->mset);
  guint i;

  ncm_fit_m2lnL_val (fit, m2lnL);

  for (i = 0; i < fparam_len; i++)
  {
    const gdouble p       = ncm_mset_fparam_get (self->mset, i);
    const gdouble p_scale = GSL_MAX (fabs (p), ncm_mset_fparam_get_scale (self->mset, i));
    const gdouble htilde  = GSL_SQRT_DBL_EPSILON * p_scale;
    const gdouble pph     = p + htilde;
    const gdouble h       = pph - p;
    const gdouble one_h   = 1.0 / h;
    gdouble m2lnL_pph;

    ncm_fit_params_set (fit, i, pph);
    ncm_fit_m2lnL_val (fit, &m2lnL_pph);
    ncm_vector_set (grad, i, (m2lnL_pph - *m2lnL) * one_h);
    ncm_fit_params_set (fit, i, p);
  }

  /* ncm_fit_m2lnL_val() counted the function evaluations. */
  ncm_fit_state_add_grad_eval (self->fstate, 1);
}

static void
_ncm_fit_m2lnL_val_grad_nd_ce (NcmFit *fit, gdouble *m2lnL, NcmVector *grad)
{
  ncm_fit_m2lnL_val (fit, m2lnL);
  _ncm_fit_m2lnL_grad_nd_ce (fit, grad);
}

static void
_ncm_fit_m2lnL_val_grad_nd_ac (NcmFit *fit, gdouble *m2lnL, NcmVector *grad)
{
  ncm_fit_m2lnL_val (fit, m2lnL);
  _ncm_fit_m2lnL_grad_nd_ac (fit, grad);
}

/**
 * ncm_fit_ls_J:
 * @fit: a #NcmFit
 * @J: a #NcmMatrix
 *
 * Computes the Jacobian $J_{ij} = \partial f_i / \partial \theta_j$ of the least-squares
 * residuals with respect to the free parameters, with the method of #NcmFit:grad-type.
 *
 */
void
ncm_fit_ls_J (NcmFit *fit, NcmMatrix *J)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->grad.ls_J (fit, J);
}

static void
_ncm_fit_ls_J_nd_fo (NcmFit *fit, NcmMatrix *J)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  guint fparam_len           = ncm_mset_fparam_len (self->mset);
  NcmVector *f               = ncm_fit_state_peek_f (self->fstate);
  guint i;

  ncm_fit_ls_f (fit, f);

  for (i = 0; i < fparam_len; i++)
  {
    NcmVector *J_col_i    = ncm_matrix_get_col (J, i);
    const gdouble p       = ncm_mset_fparam_get (self->mset, i);
    const gdouble p_scale = GSL_MAX (fabs (p), ncm_mset_fparam_get_scale (self->mset, i));
    const gdouble htilde  = p_scale * GSL_SQRT_DBL_EPSILON;
    const gdouble pph     = p + htilde;
    const gdouble h       = pph - p;
    const gdouble one_h   = 1.0 / h;
    guint k;

    ncm_fit_params_set (fit, i, pph);
    ncm_fit_ls_f (fit, J_col_i);

    for (k = 0; k < ncm_vector_len (f); k++)
      ncm_vector_set (J_col_i, k,
                      (ncm_vector_get (J_col_i, k) - ncm_vector_get (f, k)) * one_h
      );

    ncm_fit_params_set (fit, i, p);
    ncm_vector_free (J_col_i);
  }

  ncm_fit_state_add_grad_eval (self->fstate, 1);
}

static void
_ncm_fit_ls_J_nd_ce (NcmFit *fit, NcmMatrix *J)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  guint fparam_len           = ncm_mset_fparam_len (self->mset);
  NcmVector *f               = ncm_fit_state_peek_f (self->fstate);
  guint i;

  for (i = 0; i < fparam_len; i++)
  {
    NcmVector *J_col_i    = ncm_matrix_get_col (J, i);
    const gdouble p       = ncm_mset_fparam_get (self->mset, i);
    const gdouble p_scale = GSL_MAX (fabs (p), ncm_mset_fparam_get_scale (self->mset, i));
    const gdouble h       = p_scale * GSL_ROOT3_DBL_EPSILON;
    const gdouble pph     = p + h;
    const gdouble pmh     = p - h;
    const gdouble twoh    = pph - pmh;
    const gdouble one_2h  = 1.0 / twoh;
    guint k;

    ncm_fit_params_set (fit, i, pph);
    ncm_fit_ls_f (fit, J_col_i);

    ncm_fit_params_set (fit, i, pmh);
    ncm_fit_ls_f (fit, f);

    for (k = 0; k < ncm_vector_len (f); k++)
      ncm_vector_set (J_col_i, k,
                      (ncm_vector_get (J_col_i, k) - ncm_vector_get (f, k)) * one_2h
      );

    ncm_fit_params_set (fit, i, p);
    ncm_vector_free (J_col_i);
  }

  ncm_fit_state_add_grad_eval (self->fstate, 1);
}

static void
_ncm_fit_ls_J_nd_ac (NcmFit *fit, NcmMatrix *J)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  const guint fparam_len     = ncm_mset_fparam_len (self->mset);
  const guint data_len       = ncm_fit_state_get_data_len (self->fstate);
  GArray *x_a                = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *scale_a            = NULL;
  NcmVector *x               = NULL;
  GArray *J_a                = NULL;

  g_array_set_size (x_a, fparam_len);
  x = ncm_vector_new_array (x_a);

  ncm_mset_fparams_get_vector (self->mset, x);
  ncm_mset_fparams_get_scales (self->mset, &scale_a);
  J_a = ncm_diff_rf_d1_N_to_M_scaled (self->diff, x_a, scale_a, data_len, _ncm_fit_numdiff_ls_f, fit, NULL);

  /* J_a holds one derivative vector per free parameter: J^T, which is not square
   * unless there are as many residuals as free parameters. */
  {
    NcmMatrix *JT = ncm_matrix_new_data_static ((gdouble *) J_a->data, fparam_len, data_len);

    ncm_matrix_transpose_memcpy (J, JT);
    ncm_matrix_free (JT);
  }
  ncm_fit_params_set_vector (fit, x);

  g_array_unref (x_a);
  g_array_unref (scale_a);
  g_array_unref (J_a);
  ncm_vector_free (x);

  ncm_fit_state_add_grad_eval (self->fstate, 1);
}

/**
 * ncm_fit_ls_f_J:
 * @fit: a #NcmFit
 * @f: a #NcmVector
 * @J: a #NcmMatrix
 *
 * Computes the least-squares residuals and their Jacobian, see ncm_fit_ls_f() and
 * ncm_fit_ls_J().
 *
 */
void
ncm_fit_ls_f_J (NcmFit *fit, NcmVector *f, NcmMatrix *J)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  self->grad.ls_f_J (fit, f, J);
}

static void
_ncm_fit_ls_f_J_nd_fo (NcmFit *fit, NcmVector *f, NcmMatrix *J)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmVector *fit_f           = ncm_fit_state_peek_f (self->fstate);

  _ncm_fit_ls_J_nd_fo (fit, J);
  ncm_vector_memcpy (f, fit_f);
}

static void
_ncm_fit_ls_f_J_nd_ce (NcmFit *fit, NcmVector *f, NcmMatrix *J)
{
  ncm_fit_ls_f (fit, f);
  _ncm_fit_ls_J_nd_ce (fit, J);
}

static void
_ncm_fit_ls_f_J_nd_ac (NcmFit *fit, NcmVector *f, NcmMatrix *J)
{
  ncm_fit_ls_f (fit, f);
  _ncm_fit_ls_J_nd_ac (fit, J);
}

static gdouble
_ncm_fit_numdiff_m2lnL_val (NcmVector *x, gpointer user_data)
{
  NcmFit *fit                = NCM_FIT (user_data);
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  gdouble res                = 0.0;

  ncm_fit_params_set_vector (fit, x);

  ncm_likelihood_m2lnL_val (self->lh, self->mset, &res);
  ncm_fit_state_add_func_eval (self->fstate, 1);

  if (self->mtype > NCM_FIT_RUN_MSGS_NONE)
    self->updater (fit, ncm_fit_state_get_func_eval (self->fstate));

  return res;
}

static void
_ncm_fit_numdiff_ls_f (NcmVector *x, NcmVector *y, gpointer user_data)
{
  NcmFit *fit = NCM_FIT (user_data);

  ncm_fit_params_set_vector (fit, x);

  ncm_fit_ls_f (fit, y);
}

static void
_ncm_fit_numdiff_m2lnL_hessian (NcmFit *fit, NcmMatrix *H)
{
  NcmFitPrivate * const self  = ncm_fit_get_instance_private (fit);
  const guint free_params_len = ncm_mset_fparams_len (self->mset);
  GArray *x_a                 = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *scale_a             = NULL;
  GArray *errors_a            = NULL;
  NcmVector *x                = NULL;
  GArray *H_a                 = NULL;

  g_array_set_size (x_a, free_params_len);
  x = ncm_vector_new_array (x_a);

  if (self->mtype > NCM_FIT_RUN_MSGS_NONE)
  {
    _ncm_fit_message (fit, "# Computing Hessian matrix using numerical differentiation.\n");
    self->start_update (fit, "Computing Hessian matrix: ");
  }

  ncm_mset_fparams_get_vector (self->mset, x);
  ncm_mset_fparams_get_scales (self->mset, &scale_a);

  if (self->fisher_diff_method == NCM_DIFF_METHOD_SPECTRAL)
    H_a = ncm_diff_sc_Hessian_N_to_1_scaled (self->diff, x_a, scale_a, _ncm_fit_numdiff_m2lnL_val, fit, &errors_a);
  else
    H_a = ncm_diff_rf_Hessian_N_to_1_scaled (self->diff, x_a, scale_a, _ncm_fit_numdiff_m2lnL_val, fit, &errors_a);

  /*
   * The error estimate of entry ij relative to sqrt (|H_ii|) sqrt (|H_jj|): a zero
   * off-diagonal entry is not a large error. Entries in a row or column with a zero
   * diagonal have no such scale and are counted apart. A Hessian with an entry that is
   * not finite is an error, and an estimate at or above that scale is warned about: both
   * name the two parameters and their scales, which set the steps.
   */
  {
    gdouble worst_error = 0.0;
    guint n_unscaled    = 0;
    guint worst_i       = 0;
    guint worst_j       = 0;
    guint i, j;

    for (i = 0; i < free_params_len; i++)
    {
      for (j = 0; j < free_params_len; j++)
      {
        const gdouble Hij = g_array_index (H_a, gdouble, i * free_params_len + j);
        const gdouble Hii = fabs (g_array_index (H_a, gdouble, i * free_params_len + i));
        const gdouble Hjj = fabs (g_array_index (H_a, gdouble, j * free_params_len + j));
        const gdouble err = g_array_index (errors_a, gdouble, i * free_params_len + j);

        if (!gsl_finite (Hij))
          g_error ("NcmFit: the Hessian of -2lnL with respect to `%s' and `%s' is % g: -2lnL is not finite "
                   "at the steps of the numerical derivative, NcmDiff:ini-h times the scales %.5g and %.5g "
                   "of these parameters, and their multiples up to the move-up guard.",
                   ncm_mset_fparam_full_name (self->mset, i), ncm_mset_fparam_full_name (self->mset, j), Hij,
                   g_array_index (scale_a, gdouble, i), g_array_index (scale_a, gdouble, j));

        if ((Hii > 0.0) && (Hjj > 0.0))
        {
          const gdouble rel_error = gsl_finite (err) ? err / (sqrt (Hii) * sqrt (Hjj)) : GSL_POSINF;

          if (rel_error > worst_error)
          {
            worst_error = rel_error;
            worst_i     = i;
            worst_j     = j;
          }
        }
        else
        {
          n_unscaled++;
        }
      }
    }

    if (self->mtype > NCM_FIT_RUN_MSGS_NONE)
    {
      self->end_update (fit, "");
      _ncm_fit_message (fit, "#  - worst error relative to sqrt (|H_ii H_jj|): %.2e (`%s', `%s')\n", worst_error,
                        ncm_mset_fparam_full_name (self->mset, worst_i), ncm_mset_fparam_full_name (self->mset, worst_j));

      if (n_unscaled > 0)
        _ncm_fit_message (fit, "#  - %u entries with a zero diagonal are not included\n", n_unscaled);
    }

    if (worst_error >= 1.0)
      g_warning ("NcmFit: the error estimate of the Hessian of -2lnL with respect to `%s' and `%s' is %.2e times "
                 "sqrt (|H_ii H_jj|). The scales %.5g and %.5g of these parameters, which set the steps, may be far "
                 "from the range over which -2lnL varies, or -2lnL less precise than %s.",
                 ncm_mset_fparam_full_name (self->mset, worst_i), ncm_mset_fparam_full_name (self->mset, worst_j), worst_error,
                 g_array_index (scale_a, gdouble, worst_i), g_array_index (scale_a, gdouble, worst_j),
                 (self->fisher_diff_method == NCM_DIFF_METHOD_SPECTRAL) ? "NcmDiff:func-abs-precision" : "NcmDiff:func-precision");
  }

  ncm_matrix_set_from_array (H, H_a);
  ncm_fit_params_set_vector (fit, x);

  g_array_unref (x_a);
  g_array_unref (scale_a);
  g_array_unref (errors_a);
  g_array_unref (H_a);
  ncm_vector_free (x);
}

static void _ncm_fit_fisher_LU_decomp (NcmMatrix *LU, gsl_permutation *p, gint *signum);

static void
_ncm_fit_fisher_to_covar (NcmFit *fit, NcmMatrix *fisher, gboolean decomp)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmMatrix *covar           = ncm_fit_state_peek_covar (self->fstate);
  gint ret                   = 0;

  if (ncm_mset_fparam_len (self->mset) == 0)
    g_error ("_ncm_fit_fisher_to_covar: mset object has 0 free parameters");

  if (!decomp)
  {
    ncm_matrix_memcpy (covar, fisher);
    ret = ncm_matrix_cholesky_decomp (covar, 'U');
  }
  else
  {
    /*
     * Here we assume that the hessian matrix was already copied to the covariance
     * matrix, and that it was decomposed using the cholesky decomposition in the upper
     * triangular matrix.
     */
    g_assert_null (fisher);
  }

  if (ret == 0)
  {
    ret = ncm_matrix_cholesky_inverse (covar, 'U');

    if (ret != 0)
      g_error ("_ncm_fit_fisher_to_covar[ncm_matrix_cholesky_decomp]: %d.", ret);

    ncm_matrix_copy_triangle (covar, 'U');
  }
  else if (ret > 0)
  {
    NcmMatrix *LU      = ncm_matrix_dup (fisher);
    gsl_permutation *p = gsl_permutation_alloc (ncm_mset_fparam_len (self->mset));
    gint signum;
    gint ret1;

    /* @fisher is already the Fisher matrix, as in the Cholesky branch. */
    g_warning ("_ncm_fit_fisher_to_covar: covariance matrix not positive definite, errors are not trustworthy.");

    _ncm_fit_fisher_LU_decomp (LU, p, &signum);

    ret1 = gsl_linalg_LU_invert (ncm_matrix_gsl (LU), p, ncm_matrix_gsl (covar));
    NCM_TEST_GSL_RESULT ("_ncm_fit_fisher_to_covar[gsl_linalg_LU_invert]", ret1);

    gsl_permutation_free (p);
    ncm_matrix_free (LU);
  }
  else
  {
    g_error ("_ncm_fit_fisher_to_covar[ncm_matrix_cholesky_decomp]: %d.", ret);
  }

  ncm_fit_state_set_has_covar (self->fstate, TRUE);
}

/*
 * LU decomposition of a Fisher matrix that is not positive definite. A singular matrix
 * (a zero or NaN pivot) is an error: it has no inverse and no finite log-determinant. The
 * return value of gsl_linalg_LU_decomp() is not a GSL error code: GSL 2.8 returns the
 * position of the first zero pivot, earlier versions always zero.
 */
static void
_ncm_fit_fisher_LU_decomp (NcmMatrix *LU, gsl_permutation *p, gint *signum)
{
  const guint len = ncm_matrix_nrows (LU);
  guint i;

  gsl_linalg_LU_decomp (ncm_matrix_gsl (LU), p, signum);

  for (i = 0; i < len; i++)
  {
    const gdouble pivot = ncm_matrix_get (LU, i, i);

    if (!(fabs (pivot) > 0.0))
      g_error ("NcmFit: the Fisher matrix is singular (pivot %u of its LU decomposition is % g), the covariance "
               "does not exist. A numerical Hessian is singular when -2lnL does not change within the steps along "
               "a free parameter, whose scale is then too small, or when -2lnL does not depend on a combination "
               "of the free parameters.", i, pivot);
  }
}

static void _ncm_fit_reset_on_new_dims (NcmFit *fit);

/**
 * ncm_fit_obs_fisher:
 * @fit: a #NcmFit
 *
 * Computes the covariance matrix using the inverse of the Hessian matrix
 * $\partial_i\partial_j -\ln(L)$, where the derivatives are taken with respect to the
 * free parameters. This function does not use the gradient defined in the @fit object,
 * it always uses the accurate numerical differentiation methods implemented in the
 * #NcmDiff object.
 *
 * It sets both the covariance matrix and the Hessian matrix in the #NcmFitState object
 * associated to the @fit object, and keeps the best fit there unless the numbers of
 * residuals or free parameters changed since the last run.
 *
 * The Hessian is the observed Fisher matrix at the current values of the free parameters,
 * not its expectation over the data: it is positive definite only at an interior minimum
 * of $-2\ln L$, so the fit must have converged there first. Its steps are #NcmDiff:ini-h
 * times the scales of the parameters, under the assumptions stated in #NcmFit. With
 * #NcmFit:fisher-diff-method set to #NCM_DIFF_METHOD_SPECTRAL the Hessian is that of
 * ncm_diff_sc_Hessian_N_to_1_scaled(), which evaluates $-2\ln L$ up to
 * #NcmDiff:spectral-window scales from the point: the likelihood must be computable
 * there. The outcomes other than a positive-definite matrix are reported as follows. An entry that
 * is not finite is an error naming its two parameters. An error estimate at or above
 * $\sqrt{|H_{ii} H_{jj}|}$ for an entry gives a warning naming its two parameters and
 * their scales: the steps do not suit these parameters, although the entry may still be
 * accurate. A matrix that is not positive definite gives a warning, and the covariance
 * is its inverse by LU decomposition. A singular matrix is an error. With messages
 * enabled (ncm_fit_set_messages()) the largest relative error estimate and its
 * parameters are logged.
 */
void
ncm_fit_obs_fisher (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmMatrix *hessian;

  if (ncm_mset_fparam_len (self->mset) == 0)
    g_error ("ncm_fit_obs_fisher: mset object has 0 free parameters");

  _ncm_fit_reset_on_new_dims (fit);
  hessian = ncm_fit_state_peek_hessian (self->fstate);

  _ncm_fit_numdiff_m2lnL_hessian (fit, hessian);
  ncm_matrix_scale (hessian, 0.5);

  _ncm_fit_fisher_to_covar (fit, hessian, FALSE);
}

/* Resets @fit only when its dimensions changed since the last reset, so a Fisher
 * matrix computed after a run keeps the best fit in the #NcmFitState. */
static void
_ncm_fit_reset_on_new_dims (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  guint data_len, fparam_len;
  gint dof;

  _ncm_fit_state_dims (fit, &data_len, &fparam_len, &dof);

  if ((data_len != ncm_fit_state_get_data_len (self->fstate)) ||
      (fparam_len != ncm_fit_state_get_fparam_len (self->fstate)) ||
      (dof != ncm_fit_state_get_dof (self->fstate)))
    ncm_fit_reset (fit);
}

/**
 * ncm_fit_ls_fisher:
 * @fit: a #NcmFit
 *
 * Computes the covariance matrix using the jacobian matrix and the least squares
 * problem, see ncm_fit_ls_J(). Note that this function uses the gradient defined
 * in the @fit object using ncm_fit_set_grad_type() to compute the jacobian matrix.
 *
 * This function is similar to ncm_fit_fisher() but it computes the covariance
 * using the full jacobian matrix instead adding the individual contributions
 * of each #NcmData in the data set.
 *
 * It sets both the covariance matrix in the #NcmFitState object associated to the
 * @fit object.
 */
void
ncm_fit_ls_fisher (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmMatrix *J               = ncm_fit_state_peek_J (self->fstate);
  NcmMatrix *covar           = ncm_fit_state_peek_covar (self->fstate);

  ncm_fit_ls_J (fit, J);
  gsl_multifit_covar (ncm_matrix_gsl (J), 0.0,
                      ncm_matrix_gsl (covar));

  ncm_fit_state_set_has_covar (self->fstate, TRUE);
}

/**
 * ncm_fit_fisher:
 * @fit: a #NcmFit
 *
 * Calculates the covariance from the expected Fisher matrix, see
 * ncm_dataset_fisher_matrix_full(). The derivatives of the means of the data are computed
 * by the method of #NcmFit:fisher-diff-method on #NcmFit:diff, with the scales of the
 * free parameters; the gradient type of @fit is not used.
 *
 * It sets the covariance matrix in the #NcmFitState object associated to the @fit
 * object.
 */
void
ncm_fit_fisher (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmDataset *dset           = ncm_likelihood_peek_dataset (self->lh);
  NcmMatrix *IM              = NULL;

  if ((ncm_likelihood_priors_length_f (self->lh) > 0) || (ncm_likelihood_priors_length_m2lnL (self->lh) > 0))
    g_warning ("ncm_fit_fisher: the analysis contains priors which are ignored in the Fisher matrix calculation.");

  ncm_dataset_fisher_matrix_full (dset, self->mset, self->diff, self->fisher_diff_method, &IM);
  _ncm_fit_fisher_to_covar (fit, IM, FALSE);

  ncm_matrix_clear (&IM);
}

/**
 * ncm_fit_fisher_bias:
 * @fit: a #NcmFit
 * @f_true: a #NcmVector
 *
 * Calculates the covariance from the Fisher matrix and the bias vector, see
 * ncm_dataset_fisher_matrix_bias(). The bias vector is calculated using the
 * the theory vector @f_true as the true model expectation values.
 *
 * The derivatives of the means of the data are computed as in ncm_fit_fisher(), by the
 * method of #NcmFit:fisher-diff-method on #NcmFit:diff; the gradient type of @fit is not
 * used.
 *
 * It sets the covariance matrix in the #NcmFitState object associated to the
 * @fit object. Moreover, it computes the final bias vector, that is, the inverse
 * of the Fisher matrix times the bias vector returns it.
 *
 * Returns: (transfer full): the bias vector
 */
NcmVector *
ncm_fit_fisher_bias (NcmFit *fit, NcmVector *f_true)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmDataset *dset           = ncm_likelihood_peek_dataset (self->lh);
  NcmMatrix *cov             = ncm_fit_state_peek_covar (self->fstate);
  NcmMatrix *IM              = NULL;
  NcmVector *bias            = NULL;
  gint ret;

  if ((ncm_likelihood_priors_length_f (self->lh) > 0) || (ncm_likelihood_priors_length_m2lnL (self->lh) > 0))
    g_warning ("ncm_fit_fisher_bias: the analysis contains priors which are ignored in the Fisher matrix calculation.");

  ncm_dataset_fisher_matrix_bias_full (dset, self->mset, f_true, self->diff, self->fisher_diff_method, &IM, &bias);

  ret = ncm_matrix_cholesky_solve (IM, bias, 'U');

  if (ret != 0)
    g_error ("ncm_fit_fisher_bias[ncm_matrix_cholesky_solve]: %d.", ret);

  ncm_matrix_memcpy (cov, IM);

  _ncm_fit_fisher_to_covar (fit, NULL, TRUE);

  ncm_matrix_clear (&IM);

  return bias;
}

/**
 * ncm_fit_numdiff_m2lnL_covar:
 * @fit: a #NcmFit
 *
 * Calculates the covariance matrix using the inverse of the
 * Hessian matrix $\partial_i\partial_j -\ln(L)$, where
 * the derivatives are taken with respect to the free parameters.
 *
 * Deprecated: 0.18.2: Use ncm_fit_obs_fisher() instead.
 */
void
ncm_fit_numdiff_m2lnL_covar (NcmFit *fit)
{
  ncm_fit_obs_fisher (fit);
}

/**
 * ncm_fit_numdiff_m2lnL_lndet_covar:
 * @fit: a #NcmFit
 *
 * Calculates the logarithm of the determinant of the covariance matrix using the
 * inverse of the Hessian matrix $\partial_i\partial_j -\ln(L)$, where the derivatives
 * are taken with respect to the free parameters.
 *
 * It sets the covariance matrix in the #NcmFitState object associated to the @fit
 * object.
 *
 * Returns: the logarithm of the determinant of the covariance matrix.
 */
gdouble
ncm_fit_numdiff_m2lnL_lndet_covar (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmMatrix *covar           = ncm_fit_state_peek_covar (self->fstate);
  NcmMatrix *hessian         = ncm_fit_state_peek_hessian (self->fstate);
  const guint len            = ncm_matrix_nrows (covar);
  gdouble lndetC             = 0.0;
  guint i;
  gint ret;

  if (ncm_mset_fparam_len (self->mset) == 0)
    g_error ("ncm_fit_numdiff_m2lnL_lndet_covar: mset object has 0 free parameters");

  _ncm_fit_numdiff_m2lnL_hessian (fit, hessian);
  ncm_matrix_scale (hessian, 0.5);

  ncm_matrix_memcpy (covar, hessian);
  ret = ncm_matrix_cholesky_decomp (covar, 'U');

  if (ret == 0)
  {
    for (i = 0; i < len; i++)
      lndetC += log (ncm_matrix_get (covar, i, i));

    lndetC = -2.0 * lndetC;
  }
  else if (ret > 0)
  {
    NcmMatrix *LU      = ncm_matrix_dup (hessian);
    gsl_permutation *p = gsl_permutation_alloc (ncm_mset_fparam_len (self->mset));
    gint signum;

    /* The Hessian is already halved, as in the Cholesky branch. */

    g_warning ("ncm_fit_numdiff_m2lnL_lndet_covar: covariance matrix not positive definite, errors are not trustworthy.");

    _ncm_fit_fisher_LU_decomp (LU, p, &signum);

    for (i = 0; i < len; i++)
      lndetC += log (fabs (ncm_matrix_get (LU, i, i)));

    lndetC = -lndetC;

    gsl_permutation_free (p);
    ncm_matrix_free (LU);
  }
  else
  {
    g_error ("ncm_fit_numdiff_m2lnL_lndet_covar[ncm_matrix_cholesky_decomp]: %d.", ret);
  }

  _ncm_fit_fisher_to_covar (fit, NULL, TRUE);

  return lndetC;
}

/**
 * ncm_fit_get_covar:
 * @fit: a #NcmFit
 *
 * Returns a copy of the covariance matrix, computed before by ncm_fit_obs_fisher(),
 * ncm_fit_ls_fisher(), ncm_fit_fisher() or ncm_fit_fisher_bias().
 *
 * Returns: (transfer full): the covariance matrix
 */
NcmMatrix *
ncm_fit_get_covar (NcmFit *fit)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  g_assert (ncm_fit_state_has_covar (self->fstate));

  return ncm_matrix_dup (ncm_fit_state_peek_covar (self->fstate));
}

/**
 * ncm_fit_lr_test_range:
 * @fit: a #NcmFit
 * @mid: a #NcmModelID.
 * @pid: the parameter id
 * @start: starting value
 * @stop: ending value
 * @nsteps: number of values, at least 2
 *
 * Computes the likelihood ratio test for the parameter @pid of the model @mid at
 * @nsteps equally spaced values in [@start, @stop], fitting the other free parameters
 * at each. @fit must hold its best fit (ncm_fit_run()). The function returns a
 * #NcmMatrix with the following columns:
 *   1. Parameter value.
 *   2. The difference in -2 times the natural logarithm of the likelihood
 *      between the full model and the model with the parameter @pid fixed to the
 *      value in the first column.
 *   3. The probability density of the difference in -2 times the natural logarithm
 *      of the likelihood between the full model and the model with the parameter
 *      @pid fixed to the value in the first column, assuming a chi-squared distribution
 *      with one degree of freedom.
 *   4. The probability of a larger difference under that distribution, the p-value
 *      (for one degree of freedom, the two-sided Gaussian tail).
 *
 * Returns: (transfer full): a #NcmMatrix with the results.
 */
NcmMatrix *
ncm_fit_lr_test_range (NcmFit *fit, NcmModelID mid, guint pid, gdouble start, gdouble stop, guint nsteps)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmSerialize *ser          = ncm_serialize_global ();
  NcmMSet *mset_val          = ncm_mset_dup (self->mset, ser);
  NcmMatrix *results         = ncm_matrix_new (nsteps, 4);
  NcmFit *fit_val;
  gdouble step;
  guint i;

  g_assert_cmpuint (nsteps, >=, 2);
  step = (stop - start) / (nsteps - 1);

  ncm_serialize_free (ser);
  ncm_mset_param_set_ftype (mset_val, mid, pid, NCM_PARAM_TYPE_FIXED);
  fit_val = ncm_fit_copy_new (fit, self->lh, mset_val, self->grad.gtype);

  {
    NcmFitPrivate * const self_val = ncm_fit_get_instance_private (fit_val);

    for (i = 0; i < nsteps; i++)
    {
      const gdouble walk = start + i * step;

      ncm_mset_param_set (self_val->mset, mid, pid, walk);
      ncm_fit_run (fit_val, NCM_FIT_RUN_MSGS_NONE);

      {
        const gdouble m2lnL_fv = ncm_fit_state_get_m2lnL_curval (self_val->fstate);
        const gdouble m2lnL    = ncm_fit_state_get_m2lnL_curval (self->fstate);

        ncm_matrix_set (results, i, 0, walk);
        ncm_matrix_set (results, i, 1, m2lnL_fv - m2lnL);
        ncm_matrix_set (results, i, 2, gsl_ran_chisq_pdf (m2lnL_fv - m2lnL, 1));
        ncm_matrix_set (results, i, 3, gsl_cdf_chisq_Q (m2lnL_fv - m2lnL, 1));
      }
    }

    ncm_fit_free (fit_val);
    ncm_mset_free (mset_val);
  }

  return results;
}

/**
 * ncm_fit_lr_test:
 * @fit: a #NcmFit.
 * @mid: a #NcmModelID.
 * @pid: the parameter id
 * @val: the parameter value
 * @dof: degrees of freedom
 *
 * Computes the likelihood ratio test for the parameter @pid of the model @mid
 * fixed to @val, fitting the other free parameters. The difference in $-2\ln L$
 * against the best fit held by @fit (ncm_fit_run()) is compared with a chi-squared
 * distribution with @dof degrees of freedom.
 *
 * Returns: the upper tail of that distribution at the difference, the p-value.
 */
gdouble
ncm_fit_lr_test (NcmFit *fit, NcmModelID mid, guint pid, gdouble val, gint dof)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);
  NcmSerialize *ser          = ncm_serialize_global ();
  NcmMSet *mset_val          = ncm_mset_dup (self->mset, ser);
  NcmFit *fit_val;
  gdouble result;

  ncm_serialize_free (ser);
  ncm_mset_param_set_ftype (mset_val, mid, pid, NCM_PARAM_TYPE_FIXED);
  fit_val = ncm_fit_copy_new (fit, self->lh, mset_val, self->grad.gtype);

  {
    NcmFitPrivate * const self_val = ncm_fit_get_instance_private (fit_val);

    ncm_mset_param_set (self_val->mset, mid, pid, val);
    ncm_fit_run (fit_val, NCM_FIT_RUN_MSGS_NONE);
    {
      const gdouble m2lnL_fv = ncm_fit_state_get_m2lnL_curval (self_val->fstate);
      const gdouble m2lnL    = ncm_fit_state_get_m2lnL_curval (self->fstate);

      result = gsl_cdf_chisq_Q (m2lnL_fv - m2lnL, dof);
    }
    ncm_fit_free (fit_val);
    ncm_mset_free (mset_val);
  }

  return result;
}

/**
 * ncm_fit_function_error:
 * @fit: a #NcmFit
 * @func: a #NcmMSetFunc
 * @x: the argument for the function
 * @f: (out): the function value
 * @sigma_f: (out): the error in the function value
 *
 * Propagates the errors in the free parameters to the function @func.
 * If no free parameters are set in the #NcmMSet object associated to the
 * @fit object, the computed error is 0.
 *
 * Note that the covariance matrix must be calculated before calling this
 * function. Otherwise, it will raise an error.
 *
 */
void
ncm_fit_function_error (NcmFit *fit, NcmMSetFunc *func, gdouble *x, gdouble *f, gdouble *sigma_f)
{
  NcmFitPrivate * const self = ncm_fit_get_instance_private (fit);

  if (ncm_mset_fparam_len (self->mset) < 1)
  {
    g_warning ("ncm_fit_function_error: called but no free parameters were set in #NcmMSet.");
    *f       = ncm_mset_func_eval_nvar (func, self->mset, x);
    *sigma_f = 0.0;
  }
  else
  {
    NcmMatrix *covar = ncm_fit_state_peek_covar (self->fstate);
    NcmVector *v     = NULL;
    NcmVector *tmp1  = NULL;
    gdouble result;
    gint ret;

    ncm_mset_func_numdiff_fparams (func, self->mset, x, &v);
    tmp1 = ncm_vector_dup (v);

    if (!ncm_fit_state_has_covar (self->fstate))
      g_error ("ncm_fit_function_error: called without any covariance matrix calculated.");

    ret = gsl_blas_dgemv (CblasNoTrans, 1.0, ncm_matrix_gsl (covar), ncm_vector_gsl (v), 0.0, ncm_vector_gsl (tmp1));
    NCM_TEST_GSL_RESULT ("ncm_fit_function_error[covar.v]", ret);
    ret = gsl_blas_ddot (ncm_vector_gsl (v), ncm_vector_gsl (tmp1), &result);
    NCM_TEST_GSL_RESULT ("ncm_fit_function_error[v.covar.v]", ret);

    *f       = ncm_mset_func_eval_nvar (func, self->mset, x);
    *sigma_f = sqrt (result);

    ncm_vector_free (v);
    ncm_vector_free (tmp1);

    return;
  }
}

