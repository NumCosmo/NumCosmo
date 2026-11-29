/***************************************************************************
 *            nc_galaxy_shape_factor.c
 *
 *  Thu Jul 2 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * nc_galaxy_shape_factor.c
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
 * with this program. If not, see <http://www.gnu.org/licenses/>.
 */

/**
 * NcGalaxyShapeFactor:
 *
 * Shape likelihood-factor calculator for the weak-lensing pipeline.
 *
 * A shape factor is the factor of a galaxy's shape measurement at a given reduced shear
 * $g = g_1 + i g_2$, the shape term of the per-galaxy likelihood of
 * #NcDataClusterWLFactor. The caller passes $g$, with the calibration bias
 * $(1+m)\,g + c$ applied, in the frame of the galaxy's ellipticity. The per-galaxy data
 * (#NcGalaxyShapeFactorData) holds the observed ellipticity, its noise and the
 * calibration of the galaxy.
 *
 * This is a calculator, not a model: it holds no fitted parameters and does not live in
 * the #NcmMSet. A subclass lists the models it uses (`get_model_ids`), and
 * nc_galaxy_shape_factor_prepare() counts their changes. A caller that evaluates many
 * galaxies takes the evaluation closure of nc_galaxy_shape_factor_integ(), bound to the
 * models of a model set and refreshed with nc_galaxy_shape_factor_integrand_prepare(); the
 * per-galaxy update and the draw take the model set. The reduced shear comes from the
 * caller, for example #NcDataClusterWLFactor through #NcGalaxyHaloWL and #NcWLClusterLens.
 * #NcGalaxyShapeFactorIntrinsic implements these for the factors that marginalize over
 * the intrinsic ellipticity.
 *
 * Thread safety: every subclass must support its per-galaxy methods being
 * called for different galaxies from different threads at the same time,
 * because nc_data_cluster_wl_factor_data_prepare() prepares galaxies in
 * parallel. A per-galaxy method may write only that galaxy's own data
 * fragment; shared instance state may change only in prepare(), which always
 * runs alone. Models reached through the #NcmMSet that update themselves
 * lazily on their first call after a parameter change are handled by
 * #NcDataClusterWLFactor, which prepares one galaxy alone before starting
 * the rest.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc_enum_types.h"
#include "nc/lss/galaxy/nc_galaxy_wl_obs.h"
#include "nc/lss/galaxy/nc_galaxy_shape_factor.h"
#include "ncm/core/ncm_prefetch_private.h"
#include "ncm/core/ncm_cfg.h"
#include "ncm/stats/ncm_stats_vec.h"
#include "ncm/model/ncm_model.h"
#include "ncm/model/ncm_model_ctrl.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <gsl/gsl_math.h>
#include <complex.h>
#include <string.h>
#endif /* NUMCOSMO_GIR_SCAN */

typedef struct _NcGalaxyShapeFactorPrivate
{
  NcGalaxyWLObsEllipConv ellip_conv;

  GArray *model_ids;      /* the NcmModelID of each model of the factor, from get_model_ids */
  GPtrArray *model_ctrls; /* one #NcmModelCtrl per model in model_ids */
  guint64 model_hash;     /* the number of prepares that changed a model of the factor */
} NcGalaxyShapeFactorPrivate;

enum
{
  PROP_0,
  PROP_ELLIP_CONV,
  PROP_LEN,
};

/* *INDENT-OFF* */
G_DEFINE_QUARK (nc-galaxy-shape-factor-error, nc_galaxy_shape_factor_error)
/* *INDENT-ON* */
G_DEFINE_ABSTRACT_TYPE_WITH_PRIVATE (NcGalaxyShapeFactor, nc_galaxy_shape_factor, G_TYPE_OBJECT)
G_DEFINE_BOXED_TYPE (NcGalaxyShapeFactorData, nc_galaxy_shape_factor_data, nc_galaxy_shape_factor_data_ref, nc_galaxy_shape_factor_data_unref);                     /* LCOV_EXCL_LINE */
G_DEFINE_BOXED_TYPE (NcGalaxyShapeFactorIntegrand, nc_galaxy_shape_factor_integrand, nc_galaxy_shape_factor_integrand_copy, nc_galaxy_shape_factor_integrand_free); /* LCOV_EXCL_LINE */

static void
nc_galaxy_shape_factor_init (NcGalaxyShapeFactor *gsf)
{
  NcGalaxyShapeFactorPrivate * const self = nc_galaxy_shape_factor_get_instance_private (gsf);

  self->ellip_conv  = 0;
  self->model_ids   = g_array_new (FALSE, FALSE, sizeof (NcmModelID));
  self->model_ctrls = g_ptr_array_new_with_free_func ((GDestroyNotify) ncm_model_ctrl_free);
  self->model_hash  = 0;
}

static void _nc_galaxy_shape_factor_set_ellip_conv (NcGalaxyShapeFactor *gsf, NcGalaxyWLObsEllipConv ellip_conv);

static void
_nc_galaxy_shape_factor_set_property (GObject *object, guint property_id, const GValue *value, GParamSpec *pspec)
{
  NcGalaxyShapeFactor *gsf = NC_GALAXY_SHAPE_FACTOR (object);

  g_return_if_fail (NC_IS_GALAXY_SHAPE_FACTOR (gsf));

  switch (property_id)
  {
    case PROP_ELLIP_CONV:
      _nc_galaxy_shape_factor_set_ellip_conv (gsf, g_value_get_enum (value));
      break;
    default:                                                          /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, property_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                          /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shape_factor_get_property (GObject *object, guint property_id, GValue *value, GParamSpec *pspec)
{
  NcGalaxyShapeFactor *gsf = NC_GALAXY_SHAPE_FACTOR (object);

  g_return_if_fail (NC_IS_GALAXY_SHAPE_FACTOR (gsf));

  switch (property_id)
  {
    case PROP_ELLIP_CONV:
      g_value_set_enum (value, nc_galaxy_shape_factor_get_ellip_conv (gsf));
      break;
    default:                                                          /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, property_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                          /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shape_factor_dispose (GObject *object)
{
  NcGalaxyShapeFactor *gsf                = NC_GALAXY_SHAPE_FACTOR (object);
  NcGalaxyShapeFactorPrivate * const self = nc_galaxy_shape_factor_get_instance_private (gsf);

  g_clear_pointer (&self->model_ids, g_array_unref);
  g_clear_pointer (&self->model_ctrls, g_ptr_array_unref);

  /* Chain up: end */
  G_OBJECT_CLASS (nc_galaxy_shape_factor_parent_class)->dispose (object);
}

static void
_nc_galaxy_shape_factor_finalize (GObject *object)
{
  /* Chain up: end */
  G_OBJECT_CLASS (nc_galaxy_shape_factor_parent_class)->finalize (object);
}

/* LCOV_EXCL_START */
static void
_nc_galaxy_shape_factor_data_init (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data)
{
  g_error ("_nc_galaxy_shape_factor_data_init: method not implemented.");
}

static NcGalaxyShapeFactorIntegrand *
_nc_galaxy_shape_factor_integ (NcGalaxyShapeFactor *gsf, NcmMSet *mset)
{
  g_error ("_nc_galaxy_shape_factor_integ: method not implemented.");

  return NULL;
}

static void
_nc_galaxy_shape_factor_gen_shear (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gboolean lensed, const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, NcmRNG *rng)
{
  g_error ("_nc_galaxy_shape_factor_gen_shear: method not implemented.");
}

/* LCOV_EXCL_STOP */

/* Default get_model_ids: the factor uses no model */
static void
_nc_galaxy_shape_factor_get_model_ids (NcGalaxyShapeFactor *gsf, GArray *model_ids)
{
}

/* Default is_compatible: the id of @model is one of the factor's model ids */
static gboolean
_nc_galaxy_shape_factor_is_compatible (NcGalaxyShapeFactor *gsf, NcmModel *model)
{
  GArray *model_ids    = g_array_new (FALSE, FALSE, sizeof (NcmModelID));
  const NcmModelID mid = ncm_model_id (model);
  gboolean compatible  = FALSE;
  guint i;

  NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf)->get_model_ids (gsf, model_ids);

  for (i = 0; i < model_ids->len; i++)
    compatible = compatible || (g_array_index (model_ids, NcmModelID, i) == mid);

  g_array_unref (model_ids);

  return compatible;
}

/* Default update_data: no per-galaxy state depends on the models */
static void
_nc_galaxy_shape_factor_update_data (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data)
{
}

static void
_nc_galaxy_shape_factor_prepare (NcGalaxyShapeFactor *gsf, NcmMSet *mset)
{
  /* Default: the evaluation strategy needs no additional setup. */
}

static void
_nc_galaxy_shape_factor_data_prepare (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gdouble z_max)
{
  /* Default: the evaluation strategy caches nothing per galaxy. */
}

/* Default workspace: none, the evaluations need no scratch space */
static gpointer
_nc_galaxy_shape_factor_workspace_get (NcGalaxyShapeFactor *gsf)
{
  return NULL;
}

static void
_nc_galaxy_shape_factor_workspace_return (NcGalaxyShapeFactor *gsf, gpointer workspace)
{
}

static gchar *
_nc_galaxy_shape_factor_get_desc (NcGalaxyShapeFactor *gsf)
{
  const NcGalaxyWLObsEllipConv ellip_conv = nc_galaxy_shape_factor_get_ellip_conv (gsf);
  const GEnumValue *ellip_val             = ncm_cfg_enum_get_value (NC_TYPE_GALAXY_WL_OBS_ELLIP_CONV, ellip_conv);

  /* Default: only the property shared by every subclass. */
  return g_strdup_printf ("%s (ellip_conv=%s)", G_OBJECT_TYPE_NAME (gsf), ellip_val->value_nick);
}

static void
nc_galaxy_shape_factor_class_init (NcGalaxyShapeFactorClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);

  object_class->set_property = &_nc_galaxy_shape_factor_set_property;
  object_class->get_property = &_nc_galaxy_shape_factor_get_property;
  object_class->dispose      = &_nc_galaxy_shape_factor_dispose;
  object_class->finalize     = &_nc_galaxy_shape_factor_finalize;

  /**
   * NcGalaxyShapeFactor:ellip-conv:
   *
   * Weak lensing observables ellipticity convention #NcGalaxyWLObsEllipConv.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_ELLIP_CONV,
                                   g_param_spec_enum ("ellip-conv",
                                                      "Ellipticity convention",
                                                      "Weak lensing observables ellipticity convention",
                                                      NC_TYPE_GALAXY_WL_OBS_ELLIP_CONV,
                                                      NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));

  klass->data_init        = &_nc_galaxy_shape_factor_data_init;
  klass->prepare          = &_nc_galaxy_shape_factor_prepare;
  klass->data_prepare     = &_nc_galaxy_shape_factor_data_prepare;
  klass->get_desc         = &_nc_galaxy_shape_factor_get_desc;
  klass->workspace_get    = &_nc_galaxy_shape_factor_workspace_get;
  klass->workspace_return = &_nc_galaxy_shape_factor_workspace_return;
  klass->integ            = &_nc_galaxy_shape_factor_integ;
  klass->get_model_ids    = &_nc_galaxy_shape_factor_get_model_ids;
  klass->update_data      = &_nc_galaxy_shape_factor_update_data;
  klass->gen_shear        = &_nc_galaxy_shape_factor_gen_shear;
  klass->is_compatible    = &_nc_galaxy_shape_factor_is_compatible;
}

static void
_nc_galaxy_shape_factor_set_ellip_conv (NcGalaxyShapeFactor *gsf, NcGalaxyWLObsEllipConv ellip_conv)
{
  NcGalaxyShapeFactorPrivate * const self = nc_galaxy_shape_factor_get_instance_private (gsf);

  switch (ellip_conv)
  {
    case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE:
    case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET:
      break;
    default:                                                                                           /* LCOV_EXCL_LINE */
      g_error ("nc_galaxy_shape_factor_set_ellip_conv: ellipse type %d not implemented.", ellip_conv); /* LCOV_EXCL_LINE */
      break;                                                                                           /* LCOV_EXCL_LINE */
  }

  self->ellip_conv = ellip_conv;
}

/**
 * nc_galaxy_shape_factor_get_ellip_conv:
 * @gsf: a #NcGalaxyShapeFactor
 *
 * Gets the ellipticity convention of @gsf.
 *
 * Returns: a #NcGalaxyWLObsEllipConv
 */
NcGalaxyWLObsEllipConv
nc_galaxy_shape_factor_get_ellip_conv (NcGalaxyShapeFactor *gsf)
{
  NcGalaxyShapeFactorPrivate * const self = nc_galaxy_shape_factor_get_instance_private (gsf);

  return self->ellip_conv;
}

/**
 * nc_galaxy_shape_factor_check_obs:
 * @gsf: a #NcGalaxyShapeFactor
 * @obs: a #NcGalaxyWLObs
 * @error: return location for a #GError
 *
 * Checks that @obs's ellipticity convention matches @gsf's own
 * #NcGalaxyWLObsEllipConv. Validation the shape factor owns (it is the one
 * that knows what convention it expects), not its callers.
 *
 * Returns: %TRUE if the conventions match, %FALSE otherwise (with @error set).
 */
gboolean
nc_galaxy_shape_factor_check_obs (NcGalaxyShapeFactor *gsf, NcGalaxyWLObs *obs, GError **error)
{
  const NcGalaxyWLObsEllipConv obs_conv = nc_galaxy_wl_obs_get_ellip_conv (obs);
  const NcGalaxyWLObsEllipConv gsf_conv = nc_galaxy_shape_factor_get_ellip_conv (gsf);

  if (obs_conv != gsf_conv)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_SHAPE_FACTOR_ERROR, NC_GALAXY_SHAPE_FACTOR_ERROR_ELLIP_CONV_MISMATCH,
                                "nc_galaxy_shape_factor_check_obs: observation ellipticity convention (%d) "
                                "does not match the shape factor's (%d).", obs_conv, gsf_conv);

    return FALSE;
  }

  return TRUE;
}

/**
 * nc_galaxy_shape_factor_get_desc:
 * @gsf: a #NcGalaxyShapeFactor
 *
 * Returns: (transfer full): a human-readable one-line description of this
 * scheme's own configuration (default: the concrete type name plus
 * :ellip-conv).
 */
gchar *
nc_galaxy_shape_factor_get_desc (NcGalaxyShapeFactor *gsf)
{
  return NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf)->get_desc (gsf);
}

/**
 * nc_galaxy_shape_factor_prepare:
 * @gsf: a #NcGalaxyShapeFactor
 * @mset: a #NcmMSet with the models of @gsf
 *
 * Increments the model counter (nc_galaxy_shape_factor_get_model_hash()) when a model of
 * @gsf (the `get_model_ids` hook) in @mset is another object or its state changed
 * (#NcmModelCtrl), then calls the subclass's `prepare` hook. The factor keeps no model: the evaluation closure
 * (nc_galaxy_shape_factor_integ()) binds the population of a model set, and the
 * per-galaxy updates and the draw take the model set. It does nothing else when
 * nothing changed, so it can be called every prepare cycle.
 */
void
nc_galaxy_shape_factor_prepare (NcGalaxyShapeFactor *gsf, NcmMSet *mset)
{
  NcGalaxyShapeFactorClass *klass         = NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf);
  NcGalaxyShapeFactorPrivate * const self = nc_galaxy_shape_factor_get_instance_private (gsf);
  gboolean changed                        = FALSE;
  guint i;

  g_array_set_size (self->model_ids, 0);
  klass->get_model_ids (gsf, self->model_ids);

  while (self->model_ctrls->len < self->model_ids->len)
    g_ptr_array_add (self->model_ctrls, ncm_model_ctrl_new (NULL));

  for (i = 0; i < self->model_ids->len; i++)
  {
    NcmModel *model = ncm_mset_peek (mset, g_array_index (self->model_ids, NcmModelID, i));

    g_assert_nonnull (model);

    if (!klass->is_compatible (gsf, model))
      g_error ("nc_galaxy_shape_factor_prepare: %s cannot evaluate with the model %s.",
               G_OBJECT_TYPE_NAME (gsf), G_OBJECT_TYPE_NAME (model));

    /* Every ctrl is updated, also after a change was found */
    if (ncm_model_ctrl_update (g_ptr_array_index (self->model_ctrls, i), model))
      changed = TRUE;
  }

  if (changed)
    self->model_hash++;

  klass->prepare (gsf, mset);
}

/**
 * nc_galaxy_shape_factor_integ:
 * @gsf: a #NcGalaxyShapeFactor
 * @mset: a #NcmMSet with the models of @gsf
 *
 * Creates the evaluation closure of @gsf bound to the models of @mset: for the
 * intrinsic-ellipticity factors, the #NcGalaxyShapePop. A caller that keeps the closure
 * across model sets refreshes it with nc_galaxy_shape_factor_integrand_prepare() before
 * each use.
 *
 * Returns: (transfer full): a new #NcGalaxyShapeFactorIntegrand.
 */
NcGalaxyShapeFactorIntegrand *
nc_galaxy_shape_factor_integ (NcGalaxyShapeFactor *gsf, NcmMSet *mset)
{
  return NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf)->integ (gsf, mset);
}

/**
 * nc_galaxy_shape_factor_integrand_new: (skip)
 * @eval: (scope async) (closure callback_data): a #NcGalaxyShapeFactorIntegrandEval
 * @eval_nodes: (scope async) (closure callback_data): a #NcGalaxyShapeFactorIntegrandEvalNodes
 * @eval_line: (scope async) (closure callback_data): a #NcGalaxyShapeFactorIntegrandEvalLine
 * @callback_data_free: (scope async) (closure callback_data): a #NcGalaxyShapeFactorIntegrandFreeData
 * @callback_data_copy: (scope async) (closure callback_data): a #NcGalaxyShapeFactorIntegrandCopyData
 * @callback_data_prepare: (scope async) (closure callback_data): a #NcGalaxyShapeFactorIntegrandPrepareData
 * @callback_data: the payload of the closure
 *
 * Creates an evaluation closure of a shape factor from its three evaluation functions and
 * the functions that free, copy and refresh its payload @callback_data.
 *
 * Returns: (transfer full): a new #NcGalaxyShapeFactorIntegrand.
 */
NcGalaxyShapeFactorIntegrand *
nc_galaxy_shape_factor_integrand_new (NcGalaxyShapeFactorIntegrandEval eval, NcGalaxyShapeFactorIntegrandEvalNodes eval_nodes, NcGalaxyShapeFactorIntegrandEvalLine eval_line,
                                      NcGalaxyShapeFactorIntegrandFreeData callback_data_free, NcGalaxyShapeFactorIntegrandCopyData callback_data_copy,
                                      NcGalaxyShapeFactorIntegrandPrepareData callback_data_prepare, gpointer callback_data)
{
  NcGalaxyShapeFactorIntegrand *integ = g_new0 (NcGalaxyShapeFactorIntegrand, 1);

  g_assert_nonnull (eval);
  g_assert_nonnull (eval_nodes);
  g_assert_nonnull (eval_line);
  g_assert_nonnull (callback_data_free);
  g_assert_nonnull (callback_data_copy);
  g_assert_nonnull (callback_data_prepare);

  integ->eval                  = eval;
  integ->eval_nodes            = eval_nodes;
  integ->eval_line             = eval_line;
  integ->callback_data_free    = callback_data_free;
  integ->callback_data_copy    = callback_data_copy;
  integ->callback_data_prepare = callback_data_prepare;
  integ->callback_data         = callback_data;

  return integ;
}

/**
 * nc_galaxy_shape_factor_integrand_copy:
 * @integ: a #NcGalaxyShapeFactorIntegrand
 *
 * Copies @integ; the copy has its own payload, bound to the same models.
 *
 * Returns: (transfer full): a copy of @integ.
 */
NcGalaxyShapeFactorIntegrand *
nc_galaxy_shape_factor_integrand_copy (NcGalaxyShapeFactorIntegrand *integ)
{
  return nc_galaxy_shape_factor_integrand_new (integ->eval, integ->eval_nodes, integ->eval_line,
                                               integ->callback_data_free, integ->callback_data_copy, integ->callback_data_prepare,
                                               integ->callback_data_copy (integ->callback_data));
}

/**
 * nc_galaxy_shape_factor_integrand_free:
 * @integ: a #NcGalaxyShapeFactorIntegrand
 *
 * Frees @integ and its payload.
 */
void
nc_galaxy_shape_factor_integrand_free (NcGalaxyShapeFactorIntegrand *integ)
{
  integ->callback_data_free (integ->callback_data);
  g_free (integ);
}

/**
 * nc_galaxy_shape_factor_integrand_prepare:
 * @integ: a #NcGalaxyShapeFactorIntegrand
 * @mset: a #NcmMSet with the models of the factor
 *
 * Binds @integ to the models of @mset, replacing those it was bound to.
 */
void
nc_galaxy_shape_factor_integrand_prepare (NcGalaxyShapeFactorIntegrand *integ, NcmMSet *mset)
{
  integ->callback_data_prepare (integ->callback_data, mset);
}

/**
 * nc_galaxy_shape_factor_integrand_eval:
 * @integ: a #NcGalaxyShapeFactorIntegrand
 * @data: a #NcGalaxyShapeFactorData
 * @g_1: real part of the reduced shear, bias applied, in the frame of @data
 * @g_2: imaginary part of the reduced shear
 * @u_1: real part of the tangential direction $u = e^{2 i \phi}$ of the galaxy, in the frame of @data
 * @u_2: imaginary part of the tangential direction
 * @want_log: whether to return the logarithm
 *
 * Evaluates the shape factor of the galaxy of @data at the shear $g$ with the models
 * @integ is bound to. A factor that uses only $g$ ignores $u$.
 *
 * Returns: the shape factor or its logarithm.
 */
gdouble
nc_galaxy_shape_factor_integrand_eval (NcGalaxyShapeFactorIntegrand *integ, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, const gboolean want_log)
{
  return integ->eval (integ->callback_data, data, g_1, g_2, u_1, u_2, want_log);
}

/**
 * nc_galaxy_shape_factor_integrand_eval_nodes:
 * @integ: a #NcGalaxyShapeFactorIntegrand
 * @data: a #NcGalaxyShapeFactorData
 * @workspace: (nullable): a workspace of the factor (nc_galaxy_shape_factor_workspace_get()), or %NULL
 * @n: the number of shears
 * @g_1: (array length=n): real parts of the reduced shears, bias applied
 * @g_2: (array length=n): imaginary parts of the reduced shears
 * @u_1: real part of the tangential direction $u = e^{2 i \phi}$ of the galaxy, in the frame of @data
 * @u_2: imaginary part of the tangential direction
 * @want_log: whether to compute the logarithms
 * @out: (array length=n) (out caller-allocates): the values
 *
 * Evaluates nc_galaxy_shape_factor_integrand_eval() at the @n shears. With %NULL for
 * @workspace the factor takes a workspace of its own for the call.
 */
void
nc_galaxy_shape_factor_integrand_eval_nodes (NcGalaxyShapeFactorIntegrand *integ, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n,
                                             const gdouble *g_1, const gdouble *g_2, const gdouble u_1, const gdouble u_2, const gboolean want_log, gdouble *out)
{
  integ->eval_nodes (integ->callback_data, data, workspace, n, g_1, g_2, u_1, u_2, want_log, out);
}

/**
 * nc_galaxy_shape_factor_integrand_eval_line:
 * @integ: a #NcGalaxyShapeFactorIntegrand
 * @data: a #NcGalaxyShapeFactorData
 * @workspace: (nullable): a workspace of the factor (nc_galaxy_shape_factor_workspace_get()), or %NULL
 * @n: the number of shears
 * @t: (array length=n): the positions $t_j$ along the line
 * @u_1: real part of the direction $u$
 * @u_2: imaginary part of the direction
 * @b_1: real part of the offset $b$
 * @b_2: imaginary part of the offset
 * @want_log: whether to compute the logarithms
 * @out: (array length=n): the values
 *
 * Evaluates nc_galaxy_shape_factor_integrand_eval() at the @n shears $b + t_j u$ of one
 * line, when the factor computes them along the line. @out may be @t.
 *
 * Returns: whether the factor computed them; when FALSE, @out is unchanged unless it is
 *   @t.
 */
gboolean
nc_galaxy_shape_factor_integrand_eval_line (NcGalaxyShapeFactorIntegrand *integ, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *t,
                                            const gdouble u_1, const gdouble u_2, const gdouble b_1, const gdouble b_2, const gboolean want_log, gdouble *out)
{
  return integ->eval_line (integ->callback_data, data, workspace, n, t, u_1, u_2, b_1, b_2, want_log, out);
}

/**
 * nc_galaxy_shape_factor_data_prepare:
 * @gsf: a #NcGalaxyShapeFactor
 * @mset: a #NcmMSet
 * @data: a #NcGalaxyShapeFactorData
 * @z_max: an upper bound on the galaxy's redshift support
 *
 * Per-galaxy prepare: calls the subclass's data_prepare with @mset and
 * @data, so that it precomputes what depends on the galaxy and on the
 * models together. Call it after nc_galaxy_shape_factor_update_data() and
 * after setting the bound fields of @data, whose values it may read, and
 * before any redshift quadrature evaluates the marginal of the galaxy.
 *
 * It is an optimization, not a precondition: a subclass that caches here
 * must build the same state lazily when this function did not run for a
 * galaxy.
 */
void
nc_galaxy_shape_factor_data_prepare (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gdouble z_max)
{
  NcGalaxyShapeFactorClass *klass = NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf);

  klass->data_prepare (gsf, mset, data, z_max);
}

/**
 * nc_galaxy_shape_factor_data_prefetch:
 * @gsf: a #NcGalaxyShapeFactor
 * @data: a #NcGalaxyShapeFactorData
 * @stage: prefetch stage, 0, 1 or 2
 *
 * Issues software prefetches for the memory nc_galaxy_shape_factor_intrinsic_eval_shear_nodes()
 * reads for @data, so that a loop over galaxies fetches the next galaxies'
 * state while it evaluates the current one. Each galaxy's state is a chain
 * of small heap allocations, which the hardware prefetcher cannot follow;
 * with many galaxies it does not fit in cache, and without prefetching
 * every evaluation waits on memory at each link of the chain.
 *
 * The chain is walked one link per @stage, so that no stage reads a pointer
 * that is not already being fetched:
 *
 * - stage 0: @data itself;
 * - stage 1: the structures @data points to, read through @data;
 * - stage 2: the arrays those structures point to.
 *
 * The caller issues the stages for a galaxy on consecutive iterations, the
 * highest stage for the galaxy evaluated next: stage 2 for galaxy i+1,
 * stage 1 for i+2 and stage 0 for i+3 while evaluating galaxy i. A stage
 * called out of order changes nothing and stalls on the pointer the skipped
 * stage would have fetched.
 *
 * This only issues hints: it changes no state and has no effect on results.
 */
void
nc_galaxy_shape_factor_data_prefetch (NcGalaxyShapeFactor *gsf, NcGalaxyShapeFactorData *data, const guint stage)
{
  NcGalaxyShapeFactorClass *klass = NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf);

  switch (stage)
  {
    case 0:
      ncm_prefetch_span (data, sizeof (NcGalaxyShapeFactorData));
      break;
    case 1:
    case 2:
      break;
    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */
      break;                   /* LCOV_EXCL_LINE */
  }

  if (klass->data_prefetch != NULL)
    klass->data_prefetch (gsf, data, stage);
}

/**
 * nc_galaxy_shape_factor_get_model_hash:
 * @gsf: a #NcGalaxyShapeFactor
 *
 * Returns: the number of nc_galaxy_shape_factor_prepare() calls in which a model of @gsf
 *   changed; a different value means a change.
 */
guint64
nc_galaxy_shape_factor_get_model_hash (NcGalaxyShapeFactor *gsf)
{
  NcGalaxyShapeFactorPrivate * const self = nc_galaxy_shape_factor_get_instance_private (gsf);

  return self->model_hash;
}

/**
 * nc_galaxy_shape_factor_is_compatible: (virtual is_compatible)
 * @gsf: a #NcGalaxyShapeFactor
 * @model: a #NcmModel
 *
 * Whether @gsf can evaluate with @model: @model is one of the models @gsf uses and has what
 * @gsf needs of it, for #NcGalaxyShapeFactorVarAdd a population with a Gaussian width.
 * nc_galaxy_shape_factor_prepare() aborts on the models of the #NcmMSet it returns %FALSE
 * for.
 *
 * Returns: whether @gsf can evaluate with @model.
 */
gboolean
nc_galaxy_shape_factor_is_compatible (NcGalaxyShapeFactor *gsf, NcmModel *model)
{
  return NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf)->is_compatible (gsf, model);
}

/**
 * nc_galaxy_shape_factor_update_data:
 * @gsf: a #NcGalaxyShapeFactor
 * @mset: a #NcmMSet with the models of @gsf
 * @data: a #NcGalaxyShapeFactorData
 *
 * Updates the per-galaxy state of @data that depends on the models of @gsf in @mset, for
 * the intrinsic-ellipticity factors the population fragment. Unconditional: call it when
 * nc_galaxy_shape_factor_get_model_hash() changed.
 */
void
nc_galaxy_shape_factor_update_data (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data)
{
  NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf)->update_data (gsf, mset, data);
}

/**
 * nc_galaxy_shape_factor_apply_shear:
 * @gsf: a #NcGalaxyShapeFactor
 * @g: input reduced shear as a #NcmComplex
 * @E: input intrinsic ellipticity as a #NcmComplex
 * @E_obs: output observed ellipticity as a #NcmComplex
 *
 * Applies the reduced shear @g to the intrinsic ellipticity @E, storing the
 * resulting observed ellipticity in @E_obs. The transformation depends on the
 * #NcGalaxyWLObsEllipConv configured in @gsf.
 */
void
nc_galaxy_shape_factor_apply_shear (NcGalaxyShapeFactor *gsf, const NcmComplex *g, const NcmComplex *E, NcmComplex *E_obs)
{
  NcGalaxyShapeFactorPrivate * const self = nc_galaxy_shape_factor_get_instance_private (gsf);
  const complex double gn                 = ncm_complex_c (g);
  const complex double En                 = ncm_complex_c (E);

  switch (self->ellip_conv)
  {
    case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE:
      ncm_complex_set_c (E_obs, nc_wl_ellipticity_apply_shear_trace (gn, En));
      break;
    case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET:
      ncm_complex_set_c (E_obs, nc_wl_ellipticity_apply_shear_trace_det (gn, En));
      break;
    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */
  }
}

/**
 * nc_galaxy_shape_factor_apply_shear_inv:
 * @gsf: a #NcGalaxyShapeFactor
 * @g: input reduced shear as a #NcmComplex
 * @E_obs: input observed ellipticity as a #NcmComplex
 * @E: output intrinsic ellipticity as a #NcmComplex
 *
 * Applies the inverse shear transformation using @g to recover the intrinsic
 * ellipticity @E from the observed ellipticity @E_obs. The transformation
 * depends on the #NcGalaxyWLObsEllipConv configured in @gsf.
 */
void
nc_galaxy_shape_factor_apply_shear_inv (NcGalaxyShapeFactor *gsf, const NcmComplex *g, const NcmComplex *E_obs, NcmComplex *E)
{
  NcGalaxyShapeFactorPrivate * const self = nc_galaxy_shape_factor_get_instance_private (gsf);
  const complex double gn                 = ncm_complex_c (g);
  const complex double En_obs             = ncm_complex_c (E_obs);

  switch (self->ellip_conv)
  {
    case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE:
      ncm_complex_set_c (E, nc_wl_ellipticity_apply_shear_inv_trace (gn, En_obs));
      break;
    case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET:
      ncm_complex_set_c (E, nc_wl_ellipticity_apply_shear_inv_trace_det (gn, En_obs));
      break;
    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */
  }
}

/**
 * nc_galaxy_shape_factor_lndet_jac:
 * @gsf: a #NcGalaxyShapeFactor
 * @g: input reduced shear as a #NcmComplex
 * @E_obs: input observed ellipticity as a #NcmComplex
 *
 * Computes the natural logarithm of the absolute value of the Jacobian
 * determinant of the transformation from intrinsic to observed ellipticity.
 *
 * Returns: the log-determinant of the shear Jacobian.
 */
gdouble
nc_galaxy_shape_factor_lndet_jac (NcGalaxyShapeFactor *gsf, const NcmComplex *g, const NcmComplex *E_obs)
{
  NcGalaxyShapeFactorPrivate * const self = nc_galaxy_shape_factor_get_instance_private (gsf);
  const complex double gn                 = ncm_complex_c (g);
  const complex double En_obs             = ncm_complex_c (E_obs);

  switch (self->ellip_conv)
  {
    case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE:
      return nc_wl_ellipticity_lndet_jac_trace (gn, En_obs);

    case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET:
      return nc_wl_ellipticity_lndet_jac_trace_det (gn, En_obs);

    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */

      return 0.0; /* LCOV_EXCL_LINE */
  }
}

/* LCOV_EXCL_START */

/**
 * nc_galaxy_shape_factor_data_ref:
 * @data: a #NcGalaxyShapeFactorData
 *
 * Increases the reference count of @data by one.
 *
 * Returns: (transfer full): @data.
 */
NcGalaxyShapeFactorData *
nc_galaxy_shape_factor_data_ref (NcGalaxyShapeFactorData *data)
{
  g_atomic_ref_count_inc (&data->ref_count);

  return data;
}

/* LCOV_EXCL_STOP */

/**
 * nc_galaxy_shape_factor_data_unref:
 * @data: a #NcGalaxyShapeFactorData
 *
 * Decreases the reference count of @data by one. If the reference count
 * reaches 0, the data is freed.
 *
 */
void
nc_galaxy_shape_factor_data_unref (NcGalaxyShapeFactorData *data)
{
  if (g_atomic_ref_count_dec (&data->ref_count))
  {
    g_assert_nonnull (data->ldata_destroy);
    data->ldata_destroy (data->ldata);

    if (data->pdata_destroy != NULL)
      data->pdata_destroy (data->pdata);

    g_free (data);
  }
}

/**
 * nc_galaxy_shape_factor_data_read_row:
 * @data: a #NcGalaxyShapeFactorData
 * @obs: a #NcGalaxyWLObs
 * @i: the row index
 *
 * Reads the row @i from @obs into @data, cascading to the population fragment and the
 * subclass fragment.
 */
void
nc_galaxy_shape_factor_data_read_row (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i)
{
  data->coord         = nc_galaxy_wl_obs_get_coord (obs);
  data->epsilon_int_1 = ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_INT_1, i, NULL);
  data->epsilon_int_2 = ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_INT_2, i, NULL);
  data->epsilon_obs_1 = ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_OBS_1, i, NULL);
  data->epsilon_obs_2 = ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_OBS_2, i, NULL);
  data->std_noise     = ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_STD_NOISE, i, NULL);
  data->c1            = ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_C1, i, NULL);
  data->c2            = ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_C2, i, NULL);
  data->m             = ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_M, i, NULL);

  if (data->pdata_read_row != NULL)
    data->pdata_read_row (data, obs, i);

  data->ldata_read_row (data, obs, i);
}

/**
 * nc_galaxy_shape_factor_data_write_row:
 * @data: a #NcGalaxyShapeFactorData
 * @obs: a #NcGalaxyWLObs
 * @i: the row index
 *
 * Writes the row @i of @data into @obs, cascading to the population fragment and the
 * subclass fragment.
 */
void
nc_galaxy_shape_factor_data_write_row (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i)
{
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_INT_1, i, data->epsilon_int_1, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_INT_2, i, data->epsilon_int_2, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_OBS_1, i, data->epsilon_obs_1, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_OBS_2, i, data->epsilon_obs_2, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_STD_NOISE, i, data->std_noise, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_C1, i, data->c1, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_C2, i, data->c2, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_M, i, data->m, NULL);

  if (data->pdata_write_row != NULL)
    data->pdata_write_row (data, obs, i);

  data->ldata_write_row (data, obs, i);
}

/**
 * nc_galaxy_shape_factor_data_required_columns:
 * @data: a #NcGalaxyShapeFactorData
 *
 * Returns: (element-type utf8) (transfer full): the columns of the shape data: its own,
 *   those of the population fragment and those of the subclass fragment.
 */
GList *
nc_galaxy_shape_factor_data_required_columns (NcGalaxyShapeFactorData *data)
{
  GList *columns = NULL;

  columns = g_list_append (columns, g_strdup (NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_INT_1));
  columns = g_list_append (columns, g_strdup (NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_INT_2));
  columns = g_list_append (columns, g_strdup (NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_OBS_1));
  columns = g_list_append (columns, g_strdup (NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_OBS_2));
  columns = g_list_append (columns, g_strdup (NC_GALAXY_SHAPE_FACTOR_COL_STD_NOISE));
  columns = g_list_append (columns, g_strdup (NC_GALAXY_SHAPE_FACTOR_COL_C1));
  columns = g_list_append (columns, g_strdup (NC_GALAXY_SHAPE_FACTOR_COL_C2));
  columns = g_list_append (columns, g_strdup (NC_GALAXY_SHAPE_FACTOR_COL_M));

  if (data->pdata_required_columns != NULL)
    data->pdata_required_columns (data, &columns);

  data->ldata_required_columns (data, &columns);

  return columns;
}

/**
 * nc_galaxy_shape_factor_ref:
 * @gsf: a #NcGalaxyShapeFactor
 *
 * Increases the reference count of @gsf by one.
 *
 * Returns: (transfer full): @gsf.
 */
NcGalaxyShapeFactor *
nc_galaxy_shape_factor_ref (NcGalaxyShapeFactor *gsf)
{
  return g_object_ref (gsf);
}

/**
 * nc_galaxy_shape_factor_free:
 * @gsf: a #NcGalaxyShapeFactor
 *
 * Decreases the reference count of @gsf by one.
 *
 */
void
nc_galaxy_shape_factor_free (NcGalaxyShapeFactor *gsf)
{
  g_object_unref (gsf);
}

/**
 * nc_galaxy_shape_factor_clear:
 * @gsf: a #NcGalaxyShapeFactor
 *
 * Decreases the reference count of @gsf by one, and sets the pointer *@gsf to
 * NULL.
 *
 */
void
nc_galaxy_shape_factor_clear (NcGalaxyShapeFactor **gsf)
{
  g_clear_object (gsf);
}

/**
 * nc_galaxy_shape_factor_data_new:
 * @gsf: a #NcGalaxyShapeFactor
 * @mset: a #NcmMSet
 *
 * Creates a new per-galaxy shape data. The intrinsic-ellipticity fragment is
 * allocated by the #NcGalaxyShapePop resolved from @mset.
 *
 * Returns: (transfer full): a new #NcGalaxyShapeFactorData object.
 */
NcGalaxyShapeFactorData *
nc_galaxy_shape_factor_data_new (NcGalaxyShapeFactor *gsf, NcmMSet *mset)
{
  NcGalaxyShapeFactorData *data = g_new0 (NcGalaxyShapeFactorData, 1);

  data->coord = NC_WL_ELLIPTICITY_FRAME_CELESTIAL;

  data->bound_ready = FALSE;
  data->bound_holds = FALSE;
  data->bound_z_cl  = GSL_NAN;
  data->bound_R_min = GSL_NAN;
  data->bound_kappa = GSL_NAN;
  data->bound_g_t   = GSL_NAN;

  data->pdata                  = NULL;
  data->pdata_destroy          = NULL;
  data->pdata_read_row         = NULL;
  data->pdata_write_row        = NULL;
  data->pdata_required_columns = NULL;
  data->ldata                  = NULL;
  data->ldata_destroy          = NULL;
  data->ldata_read_row         = NULL;
  data->ldata_write_row        = NULL;
  data->ldata_required_columns = NULL;

  g_atomic_ref_count_init (&data->ref_count);
  NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf)->data_init (gsf, mset, data);

  g_assert_nonnull (data->ldata_destroy);
  g_assert_nonnull (data->ldata_read_row);
  g_assert_nonnull (data->ldata_write_row);
  g_assert_nonnull (data->ldata_required_columns);

  return data;
}

/**
 * nc_galaxy_shape_factor_data_set:
 * @gsf: a #NcGalaxyShapeFactor
 * @data: a #NcGalaxyShapeFactorData
 * @epsilon_obs_1: the observed ellipticity component 1
 * @epsilon_obs_2: the observed ellipticity component 2
 * @std_noise: the observational shape dispersion
 * @c1: the first additive bias parameter (in the @coord frame)
 * @c2: the second additive bias parameter (in the @coord frame)
 * @m: the multiplicative bias parameter
 * @coord: the ellipticity handedness frame #NcWLEllipticityFrame
 *
 * Sets the observed ellipticity and the per-galaxy measurement quantities.
 *
 */
void
nc_galaxy_shape_factor_data_set (NcGalaxyShapeFactor *gsf, NcGalaxyShapeFactorData *data, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2, const gdouble std_noise, const gdouble c1, const gdouble c2, const gdouble m, NcWLEllipticityFrame coord)
{
  data->epsilon_obs_1 = epsilon_obs_1;
  data->epsilon_obs_2 = epsilon_obs_2;
  data->std_noise     = std_noise;
  data->c1            = c1;
  data->c2            = c2;
  data->m             = m;
  data->coord         = coord;
}

/**
 * nc_galaxy_shape_factor_data_get:
 * @gsf: a #NcGalaxyShapeFactor
 * @data: a #NcGalaxyShapeFactorData
 * @epsilon_obs_1: (out): the observed ellipticity component 1
 * @epsilon_obs_2: (out): the observed ellipticity component 2
 * @std_noise: (out): the observational shape dispersion
 * @c1: (out): the first additive bias parameter
 * @c2: (out): the second additive bias parameter
 * @m: (out): the multiplicative bias parameter
 *
 * Gets the observed ellipticity and the per-galaxy measurement quantities.
 *
 */
void
nc_galaxy_shape_factor_data_get (NcGalaxyShapeFactor *gsf, NcGalaxyShapeFactorData *data, gdouble *epsilon_obs_1, gdouble *epsilon_obs_2, gdouble *std_noise, gdouble *c1, gdouble *c2, gdouble *m)
{
  *epsilon_obs_1 = data->epsilon_obs_1;
  *epsilon_obs_2 = data->epsilon_obs_2;
  *std_noise     = data->std_noise;
  *c1            = data->c1;
  *c2            = data->c2;
  *m             = data->m;
}

/**
 * nc_galaxy_shape_factor_prepare_data_array:
 * @gsf: a #NcGalaxyShapeFactor
 * @mset: a #NcmMSet
 * @data_array: (element-type NcGalaxyShapeFactorData): a #GPtrArray of #NcGalaxyShapeFactorData
 *
 * Prepares @gsf (nc_galaxy_shape_factor_prepare()) and the population fragment
 * of every galaxy of @data_array (nc_galaxy_shape_factor_update_data()).
 *
 * Returns: TRUE.
 */
gboolean
nc_galaxy_shape_factor_prepare_data_array (NcGalaxyShapeFactor *gsf, NcmMSet *mset, GPtrArray *data_array)
{
  guint i;

  nc_galaxy_shape_factor_prepare (gsf, mset);

  for (i = 0; i < data_array->len; i++)
    nc_galaxy_shape_factor_update_data (gsf, mset, g_ptr_array_index (data_array, i));

  return TRUE;
}

/**
 * nc_galaxy_shape_factor_workspace_get: (skip)
 * @gsf: a #NcGalaxyShapeFactor
 *
 * Takes a workspace of @gsf: the scratch space of nc_galaxy_shape_factor_intrinsic_eval_shear_nodes()
 * and nc_galaxy_shape_factor_intrinsic_eval_shear_line(). A caller that evaluates many galaxies takes
 * it once and passes it to every call, instead of each call taking one. A workspace is used
 * by one thread at a time. It is %NULL when @gsf needs none. Return it with
 * nc_galaxy_shape_factor_workspace_return().
 *
 * Returns: (transfer none) (nullable): a workspace of @gsf.
 */
gpointer
nc_galaxy_shape_factor_workspace_get (NcGalaxyShapeFactor *gsf)
{
  return NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf)->workspace_get (gsf);
}

/**
 * nc_galaxy_shape_factor_workspace_return: (skip)
 * @gsf: a #NcGalaxyShapeFactor
 * @workspace: (nullable): a workspace of @gsf from nc_galaxy_shape_factor_workspace_get()
 *
 * Returns @workspace to @gsf.
 */
void
nc_galaxy_shape_factor_workspace_return (NcGalaxyShapeFactor *gsf, gpointer workspace)
{
  NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf)->workspace_return (gsf, workspace);
}

/**
 * nc_galaxy_shape_factor_gen_shear:
 * @gsf: a #NcGalaxyShapeFactor
 * @mset: a #NcmMSet with the models of @gsf
 * @data: a #NcGalaxyShapeFactorData
 * @lensed: whether the galaxy is behind the lens
 * @g_1: real part of the reduced shear, bias applied, in the frame of @data
 * @g_2: imaginary part of the reduced shear
 * @u_1: real part of the tangential direction $u = e^{2 i \phi}$ of the galaxy, in the frame of @data
 * @u_2: imaginary part of the tangential direction
 * @rng: a #NcmRNG
 *
 * Draws the observed ellipticity of the galaxy of @data at the reduced shear $g$ with the
 * models of @gsf in @mset; for the intrinsic-ellipticity factors also the intrinsic
 * ellipticity. When @lensed is %FALSE, $g$ is the additive bias alone.
 */
void
nc_galaxy_shape_factor_gen_shear (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gboolean lensed, const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, NcmRNG *rng)
{
  NC_GALAXY_SHAPE_FACTOR_GET_CLASS (gsf)->gen_shear (gsf, mset, data, lensed, g_1, g_2, u_1, u_2, rng);
}

