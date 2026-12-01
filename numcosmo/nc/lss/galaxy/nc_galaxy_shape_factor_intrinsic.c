/***************************************************************************
 *            nc_galaxy_shape_factor_intrinsic.c
 *
 *  Sun November 29 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_galaxy_shape_factor_intrinsic.c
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
 * NcGalaxyShapeFactorIntrinsic:
 *
 * Shape factors that marginalize over the intrinsic ellipticity.
 *
 * The intrinsic ellipticity $\chi_I$ is drawn from the #NcGalaxyShapePop resolved from the
 * #NcmMSet, mapped deterministically by the reduced-shear transformation with calibration
 * bias $\tilde g = (1+m)\,g + c$, and observed with additive per-galaxy Gaussian pixel
 * noise, $\epsilon_\mathrm{obs} = f_{\tilde g}(\chi_I) + n$,
 * $n \sim N_2(0, \sigma_\mathrm{noise}^2)$. The shape factor is the marginal over the
 * latent intrinsic shape,
 * $$P(\epsilon_\mathrm{obs} \mid g) = \int_{|\chi_I| < 1} d^2\chi_I\,
 *   P_\mathrm{pop}(\chi_I)\, N_2\!\big(\epsilon_\mathrm{obs} - f_{\tilde g}(\chi_I);
 *   \sigma_\mathrm{noise}^2\big).$$
 * Subclasses implement the eval_marginal() and eval_ln_marginal() hooks, the evaluation
 * strategy of the marginal.
 *
 * The only model of these factors is the #NcGalaxyShapePop. The evaluation closure
 * (nc_galaxy_shape_factor_integ()) binds it, the per-galaxy updates and the draw take the
 * #NcmMSet, and the evaluation methods of this class take it as an argument.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/galaxy/nc_galaxy_shape_factor_intrinsic.h"
#include "nc/lss/galaxy/nc_galaxy_shape_pop.h"
#include "nc/lss/wl/nc_wl_ellipticity.h"
#include "ncm/stats/ncm_stats_vec.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <gsl/gsl_math.h>
#include <complex.h>
#endif /* NUMCOSMO_GIR_SCAN */

typedef struct _NcGalaxyShapeFactorIntrinsicPrivate
{
  NcmStatsVec *obs_stats;
} NcGalaxyShapeFactorIntrinsicPrivate;

G_DEFINE_ABSTRACT_TYPE_WITH_PRIVATE (NcGalaxyShapeFactorIntrinsic, nc_galaxy_shape_factor_intrinsic, NC_TYPE_GALAXY_SHAPE_FACTOR)

static void
nc_galaxy_shape_factor_intrinsic_init (NcGalaxyShapeFactorIntrinsic *gsfi)
{
  NcGalaxyShapeFactorIntrinsicPrivate * const self = nc_galaxy_shape_factor_intrinsic_get_instance_private (gsfi);

  self->obs_stats = ncm_stats_vec_new (6, NCM_STATS_VEC_COV, FALSE);
}

static void
_nc_galaxy_shape_factor_intrinsic_dispose (GObject *object)
{
  NcGalaxyShapeFactorIntrinsic *gsfi               = NC_GALAXY_SHAPE_FACTOR_INTRINSIC (object);
  NcGalaxyShapeFactorIntrinsicPrivate * const self = nc_galaxy_shape_factor_intrinsic_get_instance_private (gsfi);

  ncm_stats_vec_clear (&self->obs_stats);

  /* Chain up: end */
  G_OBJECT_CLASS (nc_galaxy_shape_factor_intrinsic_parent_class)->dispose (object);
}

/* The payload of the default closure: the factor and the population it is bound to */
typedef struct _NcGalaxyShapeFactorIntrinsicPopInteg
{
  NcGalaxyShapeFactorIntrinsic *gsfi;
  NcGalaxyShapePop *pop;
} NcGalaxyShapeFactorIntrinsicPopInteg;

static void
_nc_galaxy_shape_factor_intrinsic_pdata_read_row (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i)
{
  nc_galaxy_shape_pop_data_read_row (NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP (data), obs, i);
}

static void
_nc_galaxy_shape_factor_intrinsic_pdata_write_row (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i)
{
  nc_galaxy_shape_pop_data_write_row (NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP (data), obs, i);
}

static void
_nc_galaxy_shape_factor_intrinsic_pdata_required_columns (NcGalaxyShapeFactorData *data, GList **columns)
{
  *columns = g_list_concat (*columns, nc_galaxy_shape_pop_data_required_columns (NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP (data)));
}

/*
 * data_init: the population fragment of the galaxy, from the #NcGalaxyShapePop of @mset.
 * The concrete classes chain up to it before setting their own state.
 */
static void
_nc_galaxy_shape_factor_intrinsic_data_init (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data)
{
  NcGalaxyShapePop *pop = NC_GALAXY_SHAPE_POP (ncm_mset_peek (mset, nc_galaxy_shape_pop_id ()));

  g_assert_nonnull (pop);

  data->pdata                  = nc_galaxy_shape_pop_data_new (pop);
  data->pdata_destroy          = (GDestroyNotify) nc_galaxy_shape_pop_data_unref;
  data->pdata_read_row         = &_nc_galaxy_shape_factor_intrinsic_pdata_read_row;
  data->pdata_write_row        = &_nc_galaxy_shape_factor_intrinsic_pdata_write_row;
  data->pdata_required_columns = &_nc_galaxy_shape_factor_intrinsic_pdata_required_columns;
}

/* LCOV_EXCL_START */
static gdouble
_nc_galaxy_shape_factor_intrinsic_eval_marginal (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2)
{
  g_error ("_nc_galaxy_shape_factor_intrinsic_eval_marginal: method not implemented.");

  return 0.0;
}

static gdouble
_nc_galaxy_shape_factor_intrinsic_eval_ln_marginal (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2)
{
  g_error ("_nc_galaxy_shape_factor_intrinsic_eval_ln_marginal: method not implemented.");

  return 0.0;
}

/* LCOV_EXCL_STOP */

/* Default eval_nodes: eval_marginal or eval_ln_marginal at each shear */
static void
_nc_galaxy_shape_factor_intrinsic_eval_nodes (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, gpointer workspace,
                                              const guint n, const gdouble *g_1, const gdouble *g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2,
                                              const gboolean want_log, gdouble *out)
{
  NcGalaxyShapeFactorIntrinsicClass *klass = NC_GALAXY_SHAPE_FACTOR_INTRINSIC_GET_CLASS (gsfi);
  guint j;

  if (want_log)
    for (j = 0; j < n; j++)
      out[j] = klass->eval_ln_marginal (gsfi, pop, data, g_1[j], g_2[j], epsilon_obs_1, epsilon_obs_2);

  else
    for (j = 0; j < n; j++)
      out[j] = klass->eval_marginal (gsfi, pop, data, g_1[j], g_2[j], epsilon_obs_1, epsilon_obs_2);
}

/* Default eval_line: no evaluation along the line */
static gboolean
_nc_galaxy_shape_factor_intrinsic_eval_line (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, gpointer workspace,
                                             const guint n, const gdouble *t, const gdouble u_1, const gdouble u_2, const gdouble b_1, const gdouble b_2,
                                             const gdouble epsilon_obs_1, const gdouble epsilon_obs_2, const gboolean want_log, gdouble *out)
{
  return FALSE;
}

static gdouble
_nc_galaxy_shape_factor_intrinsic_pop_integ_eval (gpointer callback_data, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, const gboolean want_log)
{
  NcGalaxyShapeFactorIntrinsicPopInteg *pi = (NcGalaxyShapeFactorIntrinsicPopInteg *) callback_data;

  return nc_galaxy_shape_factor_intrinsic_eval_shear (pi->gsfi, pi->pop, data, g_1, g_2, want_log);
}

static void
_nc_galaxy_shape_factor_intrinsic_pop_integ_eval_nodes (gpointer callback_data, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n,
                                                        const gdouble *g_1, const gdouble *g_2, const gdouble u_1, const gdouble u_2, const gboolean want_log, gdouble *out)
{
  NcGalaxyShapeFactorIntrinsicPopInteg *pi = (NcGalaxyShapeFactorIntrinsicPopInteg *) callback_data;

  nc_galaxy_shape_factor_intrinsic_eval_shear_nodes (pi->gsfi, pi->pop, data, workspace, n, g_1, g_2, want_log, out);
}

static gboolean
_nc_galaxy_shape_factor_intrinsic_pop_integ_eval_line (gpointer callback_data, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *t,
                                                       const gdouble u_1, const gdouble u_2, const gdouble b_1, const gdouble b_2, const gboolean want_log, gdouble *out)
{
  NcGalaxyShapeFactorIntrinsicPopInteg *pi = (NcGalaxyShapeFactorIntrinsicPopInteg *) callback_data;

  return nc_galaxy_shape_factor_intrinsic_eval_shear_line (pi->gsfi, pi->pop, data, workspace, n, t, u_1, u_2, b_1, b_2, want_log, out);
}

static void
_nc_galaxy_shape_factor_intrinsic_pop_integ_free (gpointer callback_data)
{
  NcGalaxyShapeFactorIntrinsicPopInteg *pi = (NcGalaxyShapeFactorIntrinsicPopInteg *) callback_data;

  nc_galaxy_shape_factor_intrinsic_clear (&pi->gsfi);
  nc_galaxy_shape_pop_clear (&pi->pop);
  g_free (pi);
}

static gpointer
_nc_galaxy_shape_factor_intrinsic_pop_integ_copy (gpointer callback_data)
{
  NcGalaxyShapeFactorIntrinsicPopInteg *pi     = (NcGalaxyShapeFactorIntrinsicPopInteg *) callback_data;
  NcGalaxyShapeFactorIntrinsicPopInteg *new_pi = g_new0 (NcGalaxyShapeFactorIntrinsicPopInteg, 1);

  new_pi->gsfi = nc_galaxy_shape_factor_intrinsic_ref (pi->gsfi);
  new_pi->pop  = (pi->pop != NULL) ? nc_galaxy_shape_pop_ref (pi->pop) : NULL;

  return new_pi;
}

/* Binds the #NcGalaxyShapePop of @mset, replacing the one bound before */
static void
_nc_galaxy_shape_factor_intrinsic_pop_integ_prepare (gpointer callback_data, NcmMSet *mset)
{
  NcGalaxyShapeFactorIntrinsicPopInteg *pi = (NcGalaxyShapeFactorIntrinsicPopInteg *) callback_data;
  NcGalaxyShapePop *pop                    = NC_GALAXY_SHAPE_POP (ncm_mset_peek (mset, nc_galaxy_shape_pop_id ()));

  g_assert_nonnull (pop);

  nc_galaxy_shape_pop_clear (&pi->pop);
  pi->pop = nc_galaxy_shape_pop_ref (pop);
}

/* integ: the closure bound to the #NcGalaxyShapePop of @mset */
static NcGalaxyShapeFactorIntegrand *
_nc_galaxy_shape_factor_intrinsic_integ (NcGalaxyShapeFactor *gsf, NcmMSet *mset)
{
  NcGalaxyShapeFactorIntrinsicPopInteg *pi = g_new0 (NcGalaxyShapeFactorIntrinsicPopInteg, 1);

  pi->gsfi = nc_galaxy_shape_factor_intrinsic_ref (NC_GALAXY_SHAPE_FACTOR_INTRINSIC (gsf));
  pi->pop  = NULL;
  _nc_galaxy_shape_factor_intrinsic_pop_integ_prepare (pi, mset);

  return nc_galaxy_shape_factor_integrand_new (&_nc_galaxy_shape_factor_intrinsic_pop_integ_eval,
                                               &_nc_galaxy_shape_factor_intrinsic_pop_integ_eval_nodes,
                                               &_nc_galaxy_shape_factor_intrinsic_pop_integ_eval_line,
                                               &_nc_galaxy_shape_factor_intrinsic_pop_integ_free,
                                               &_nc_galaxy_shape_factor_intrinsic_pop_integ_copy,
                                               &_nc_galaxy_shape_factor_intrinsic_pop_integ_prepare,
                                               pi);
}

/* get_model_ids: the #NcGalaxyShapePop */
static void
_nc_galaxy_shape_factor_intrinsic_get_model_ids (NcGalaxyShapeFactor *gsf, GArray *model_ids)
{
  const NcmModelID pop_id = nc_galaxy_shape_pop_id ();

  g_array_append_val (model_ids, pop_id);
}

/* update_data: resolves the current parameters of the #NcGalaxyShapePop of @mset into the
 * population fragment of @data */
static void
_nc_galaxy_shape_factor_intrinsic_update_data (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data)
{
  NcGalaxyShapePop *pop = NC_GALAXY_SHAPE_POP (ncm_mset_peek (mset, nc_galaxy_shape_pop_id ()));

  g_assert_nonnull (pop);

  nc_galaxy_shape_pop_prepare (pop, NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP (data));
}

/*
 * gen_shear: draws the noise, then the intrinsic ellipticity from the #NcGalaxyShapePop of
 * @mset, both expressed in the frame of @data; the observed ellipticity is the intrinsic
 * one sheared by g when @lensed and translated by g (the bias alone) otherwise, plus the
 * noise.
 */
static void
_nc_galaxy_shape_factor_intrinsic_gen_shear (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gboolean lensed, const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, NcmRNG *rng)
{
  NcGalaxyShapePop *pop  = NC_GALAXY_SHAPE_POP (ncm_mset_peek (mset, nc_galaxy_shape_pop_id ()));
  const gdouble noise1   = ncm_rng_gaussian_gen (rng, 0.0, data->std_noise);
  const gdouble noise2   = ncm_rng_gaussian_gen (rng, 0.0, data->std_noise);
  complex double noise   = noise1 + I * noise2;
  const complex double g = g_1 + I * g_2;
  gdouble e_int_1, e_int_2;
  complex double e_s, e_o;

  nc_galaxy_shape_pop_prepare (pop, NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP (data));
  nc_galaxy_shape_pop_gen (pop, NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP (data), rng, &e_int_1, &e_int_2);
  e_s = e_int_1 + I * e_int_2;

  /*
   * e_s and the noise are isotropic: expressing them in data->coord changes nothing
   * statistically and keeps them in the frame of g
   */
  e_s   = nc_wl_ellipticity_celestial_to_frame (data->coord, e_s);
  noise = nc_wl_ellipticity_celestial_to_frame (data->coord, noise);

  if (lensed)
  {
    NcmComplex cplx_E_s = NCM_COMPLEX_INIT (e_s);
    NcmComplex cplx_E_o, cplx_g;

    ncm_complex_set_c (&cplx_g, g);
    nc_galaxy_shape_factor_apply_shear (gsf, &cplx_g, &cplx_E_s, &cplx_E_o);

    e_o = ncm_complex_c (&cplx_E_o);
  }
  else
  {
    e_o = e_s + g;
  }

  e_o += noise;

  data->epsilon_int_1 = creal (e_s);
  data->epsilon_int_2 = cimag (e_s);
  data->epsilon_obs_1 = creal (e_o);
  data->epsilon_obs_2 = cimag (e_o);
}

static void
nc_galaxy_shape_factor_intrinsic_class_init (NcGalaxyShapeFactorIntrinsicClass *klass)
{
  GObjectClass *object_class          = G_OBJECT_CLASS (klass);
  NcGalaxyShapeFactorClass *gsf_class = NC_GALAXY_SHAPE_FACTOR_CLASS (klass);

  object_class->dispose = &_nc_galaxy_shape_factor_intrinsic_dispose;

  gsf_class->data_init     = &_nc_galaxy_shape_factor_intrinsic_data_init;
  gsf_class->integ         = &_nc_galaxy_shape_factor_intrinsic_integ;
  gsf_class->get_model_ids = &_nc_galaxy_shape_factor_intrinsic_get_model_ids;
  gsf_class->update_data   = &_nc_galaxy_shape_factor_intrinsic_update_data;
  gsf_class->gen_shear     = &_nc_galaxy_shape_factor_intrinsic_gen_shear;

  klass->eval_marginal    = &_nc_galaxy_shape_factor_intrinsic_eval_marginal;
  klass->eval_ln_marginal = &_nc_galaxy_shape_factor_intrinsic_eval_ln_marginal;
  klass->eval_nodes       = &_nc_galaxy_shape_factor_intrinsic_eval_nodes;
  klass->eval_line        = &_nc_galaxy_shape_factor_intrinsic_eval_line;
}

/**
 * nc_galaxy_shape_factor_intrinsic_ref:
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 *
 * Increases the reference count of @gsfi by one.
 *
 * Returns: (transfer full): @gsfi.
 */
NcGalaxyShapeFactorIntrinsic *
nc_galaxy_shape_factor_intrinsic_ref (NcGalaxyShapeFactorIntrinsic *gsfi)
{
  return g_object_ref (gsfi);
}

/**
 * nc_galaxy_shape_factor_intrinsic_free:
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 *
 * Decreases the reference count of @gsfi by one.
 */
void
nc_galaxy_shape_factor_intrinsic_free (NcGalaxyShapeFactorIntrinsic *gsfi)
{
  g_object_unref (gsfi);
}

/**
 * nc_galaxy_shape_factor_intrinsic_clear:
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 *
 * Decreases the reference count of *@gsfi by one and sets the pointer *@gsfi to NULL.
 */
void
nc_galaxy_shape_factor_intrinsic_clear (NcGalaxyShapeFactorIntrinsic **gsfi)
{
  g_clear_object (gsfi);
}

/**
 * nc_galaxy_shape_factor_intrinsic_data_peek_pop_data:
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 * @data: a #NcGalaxyShapeFactorData created by @gsfi
 *
 * Returns: (transfer none): the population fragment of the galaxy of @data.
 */
NcGalaxyShapePopData *
nc_galaxy_shape_factor_intrinsic_data_peek_pop_data (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapeFactorData *data)
{
  return NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP (data);
}

/**
 * nc_galaxy_shape_factor_intrinsic_eval_shear:
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 * @pop: the #NcGalaxyShapePop of the last nc_galaxy_shape_factor_prepare()
 * @data: a #NcGalaxyShapeFactorData
 * @g_1: real part of the reduced shear, bias applied, in the frame of @data
 * @g_2: imaginary part of the reduced shear
 * @want_log: whether to return the logarithm
 *
 * Evaluates the marginal $P(\epsilon_\mathrm{obs} | g)$ of the galaxy of @data, or its
 * logarithm, with @pop.
 *
 * Returns: the marginal or its logarithm.
 */
gdouble
nc_galaxy_shape_factor_intrinsic_eval_shear (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gboolean want_log)
{
  NcGalaxyShapeFactorIntrinsicClass *klass = NC_GALAXY_SHAPE_FACTOR_INTRINSIC_GET_CLASS (gsfi);

  return want_log ?
         klass->eval_ln_marginal (gsfi, pop, data, g_1, g_2, data->epsilon_obs_1, data->epsilon_obs_2) :
         klass->eval_marginal (gsfi, pop, data, g_1, g_2, data->epsilon_obs_1, data->epsilon_obs_2);
}

/**
 * nc_galaxy_shape_factor_intrinsic_eval_shear_nodes:
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 * @pop: the #NcGalaxyShapePop of the last nc_galaxy_shape_factor_prepare()
 * @data: a #NcGalaxyShapeFactorData
 * @workspace: (nullable): a workspace of @gsfi (nc_galaxy_shape_factor_workspace_get()), or %NULL
 * @n: the number of shears
 * @g_1: (array length=n): real parts of the reduced shears, bias applied
 * @g_2: (array length=n): imaginary parts of the reduced shears
 * @want_log: whether to compute the logarithms
 * @out: (array length=n) (out caller-allocates): the values
 *
 * Evaluates nc_galaxy_shape_factor_intrinsic_eval_shear() of the galaxy of @data at the @n shears,
 * together when the subclass supports it. With %NULL for @workspace the subclass takes a
 * workspace of its own for the call.
 */
void
nc_galaxy_shape_factor_intrinsic_eval_shear_nodes (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *g_1, const gdouble *g_2, const gboolean want_log, gdouble *out)
{
  NC_GALAXY_SHAPE_FACTOR_INTRINSIC_GET_CLASS (gsfi)->eval_nodes (gsfi, pop, data, workspace, n, g_1, g_2, data->epsilon_obs_1, data->epsilon_obs_2, want_log, out);
}

/**
 * nc_galaxy_shape_factor_intrinsic_eval_shear_line:
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 * @pop: the #NcGalaxyShapePop of the last nc_galaxy_shape_factor_prepare()
 * @data: a #NcGalaxyShapeFactorData
 * @workspace: (nullable): a workspace of @gsfi (nc_galaxy_shape_factor_workspace_get()), or %NULL
 * @n: the number of shears
 * @t: (array length=n): the positions $t_j$ along the line
 * @u_1: real part of the direction $u$
 * @u_2: imaginary part of the direction
 * @b_1: real part of the offset $b$
 * @b_2: imaginary part of the offset
 * @want_log: whether to compute the logarithms
 * @out: (array length=n): the values
 *
 * Evaluates nc_galaxy_shape_factor_intrinsic_eval_shear() of the galaxy of @data at the @n shears
 * $b + t_j u$ of one line, when the subclass computes them along the line. @out may be
 * @t. With %NULL for @workspace the subclass takes a workspace of its own for the call.
 *
 * Returns: whether the subclass computed them; when FALSE, @out is unchanged unless it is
 *   @t.
 */
gboolean
nc_galaxy_shape_factor_intrinsic_eval_shear_line (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *t,
                                                  const gdouble u_1, const gdouble u_2, const gdouble b_1, const gdouble b_2, const gboolean want_log, gdouble *out)
{
  return NC_GALAXY_SHAPE_FACTOR_INTRINSIC_GET_CLASS (gsfi)->eval_line (gsfi, pop, data, workspace, n, t, u_1, u_2, b_1, b_2, data->epsilon_obs_1, data->epsilon_obs_2, want_log, out);
}

/**
 * nc_galaxy_shape_factor_intrinsic_direct_estimate:
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 * @mset: a #NcmMSet
 * @data_array: (element-type NcGalaxyShapeFactorData): a #GPtrArray of #NcGalaxyShapeFactorData
 * @rotations: (element-type gdouble): the pairs $\cos 2\phi_i$, $\sin 2\phi_i$ of every galaxy
 * @gt: (out): the reduced tangential shear
 * @gx: (out): the cross shear
 * @sigma_t: (out): the tangential scatter
 * @sigma_x: (out): the cross scatter
 * @rho: (out): the correlation
 *
 * Computes the inverse-variance-weighted direct estimate of the reduced shear
 * from the observed ellipticities. The per-galaxy intrinsic scatter enters
 * through the population model's rms (see nc_galaxy_shape_pop_e_rms()). The
 * ellipticity and the additive bias c1, c2 of each galaxy are rotated to its
 * tangential/cross frame before they are averaged.
 *
 * The angle $\phi_i$ is the celestial position angle of galaxy $i$ around the
 * halo center (nc_galaxy_halo_wl_data_get_rotation()). @rotations holds
 * $2 n$ values for the $n$ galaxies of @data_array.
 */
void
nc_galaxy_shape_factor_intrinsic_direct_estimate (NcGalaxyShapeFactorIntrinsic *gsfi, NcmMSet *mset, GPtrArray *data_array, GArray *rotations, gdouble *gt, gdouble *gx, gdouble *sigma_t, gdouble *sigma_x, gdouble *rho)
{
  NcGalaxyShapeFactorIntrinsicPrivate * const self = nc_galaxy_shape_factor_intrinsic_get_instance_private (gsfi);
  NcGalaxyShapePop *pop                            = NC_GALAXY_SHAPE_POP (ncm_mset_peek (mset, nc_galaxy_shape_pop_id ()));
  NcGalaxyWLObsEllipConv ellip_conv                = nc_galaxy_shape_factor_get_ellip_conv (NC_GALAXY_SHAPE_FACTOR (gsfi));
  guint i;

  g_assert_nonnull (pop);
  g_assert_cmpuint (rotations->len, ==, 2 * data_array->len);

  ncm_stats_vec_reset (self->obs_stats, TRUE);

  for (i = 0; i < data_array->len; i++)
  {
    NcGalaxyShapeFactorData *data_i = g_ptr_array_index (data_array, i);
    const gdouble rot_re            = g_array_index (rotations, gdouble, 2 * i);
    const gdouble rot_im            = g_array_index (rotations, gdouble, 2 * i + 1);
    const gdouble e1                = data_i->epsilon_obs_1;
    const gdouble e2                = data_i->epsilon_obs_2;
    const gdouble std_noise         = data_i->std_noise;
    const gdouble m                 = data_i->m;
    const gdouble c1                = data_i->c1;
    const gdouble c2                = data_i->c2;
    complex double e_o              = e1 + I * e2;
    complex double c_o              = c1 + I * c2;
    gdouble std_shape;
    complex double hat_g, hat_c;
    gdouble var_tot, weight;
    NcmComplex rot;

    nc_galaxy_shape_pop_prepare (pop, NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP (data_i));
    std_shape = nc_galaxy_shape_pop_e_rms (pop, NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP (data_i));
    var_tot   = std_shape * std_shape + std_noise * std_noise;
    weight    = 1.0 / var_tot;

    /* Rotate the data-frame ellipticity and additive bias into the tangential/cross frame */
    rot   = nc_wl_ellipticity_celestial_to_frame (data_i->coord, rot_re + I * rot_im);
    hat_g = e_o * conj (rot);
    hat_c = c_o * conj (rot);

    ncm_stats_vec_set (self->obs_stats, 0, creal (hat_g));
    ncm_stats_vec_set (self->obs_stats, 1, cimag (hat_g));
    ncm_stats_vec_set (self->obs_stats, 2, std_shape * std_shape);
    ncm_stats_vec_set (self->obs_stats, 3, m);
    ncm_stats_vec_set (self->obs_stats, 4, creal (hat_c));
    ncm_stats_vec_set (self->obs_stats, 5, cimag (hat_c));

    ncm_stats_vec_update_weight (self->obs_stats, weight);
  }

  {
    const gdouble mean_gt          = ncm_stats_vec_get_mean (self->obs_stats, 0);
    const gdouble mean_gx          = ncm_stats_vec_get_mean (self->obs_stats, 1);
    const gdouble mean_sigma_true2 = ncm_stats_vec_get_mean (self->obs_stats, 2);
    const gdouble mean_m           = ncm_stats_vec_get_mean (self->obs_stats, 3);
    const gdouble mean_ct          = ncm_stats_vec_get_mean (self->obs_stats, 4);
    const gdouble mean_cx          = ncm_stats_vec_get_mean (self->obs_stats, 5);
    const gdouble R                = 1.0 - mean_sigma_true2;

    switch (ellip_conv)
    {
      case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET:
        /* epsilon convention: <epsilon> = g, no responsivity factor R */
        *gt      = (mean_gt - mean_ct) / (1.0 + mean_m);
        *gx      = (mean_gx - mean_cx) / (1.0 + mean_m);
        *sigma_t = ncm_stats_vec_get_sd (self->obs_stats, 0) / (1.0 + mean_m);
        *sigma_x = ncm_stats_vec_get_sd (self->obs_stats, 1) / (1.0 + mean_m);
        *rho     = ncm_stats_vec_get_cor (self->obs_stats, 0, 1);
        break;
      case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE:
        /* distortion convention: <chi> = 2 R g, responsivity applies to both components */
        *gt      = (0.5 * mean_gt / R - mean_ct) / (1.0 + mean_m);
        *gx      = (0.5 * mean_gx / R - mean_cx) / (1.0 + mean_m);
        *sigma_t = 0.5 * ncm_stats_vec_get_sd (self->obs_stats, 0) / R / (1.0 + mean_m);
        *sigma_x = 0.5 * ncm_stats_vec_get_sd (self->obs_stats, 1) / R / (1.0 + mean_m);
        *rho     = ncm_stats_vec_get_cor (self->obs_stats, 0, 1);
        break;
      default:                   /* LCOV_EXCL_LINE */
        g_assert_not_reached (); /* LCOV_EXCL_LINE */
        break;                   /* LCOV_EXCL_LINE */
    }
  }
}

/**
 * nc_galaxy_shape_factor_intrinsic_eval_marginal: (virtual eval_marginal)
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 * @pop: the #NcGalaxyShapePop intrinsic-ellipticity model
 * @data: a #NcGalaxyShapeFactorData
 * @g_1: real part of the reduced shear (bias applied)
 * @g_2: imaginary part of the reduced shear (bias applied)
 * @epsilon_obs_1: observed ellipticity component 1 (same frame as @g_1, @g_2)
 * @epsilon_obs_2: observed ellipticity component 2 (same frame as @g_1, @g_2)
 *
 * Evaluates the intrinsic-ellipticity marginal
 * P(epsilon_obs | g) = int d^2chi_I P_pop(chi_I) N_2(epsilon_obs - f_g(chi_I); std_noise^2)
 * using the subclass evaluation strategy. The shear and the observed
 * ellipticity must be expressed in the same frame; @data supplies the
 * per-galaxy noise (std_noise) and the population fragment (pop_data).
 *
 * Returns: the marginal probability density.
 */
gdouble
nc_galaxy_shape_factor_intrinsic_eval_marginal (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2)
{
  return NC_GALAXY_SHAPE_FACTOR_INTRINSIC_GET_CLASS (gsfi)->eval_marginal (gsfi, pop, data, g_1, g_2, epsilon_obs_1, epsilon_obs_2);
}

/**
 * nc_galaxy_shape_factor_intrinsic_eval_ln_marginal: (virtual eval_ln_marginal)
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 * @pop: the #NcGalaxyShapePop intrinsic-ellipticity model
 * @data: a #NcGalaxyShapeFactorData
 * @g_1: real part of the reduced shear (bias applied)
 * @g_2: imaginary part of the reduced shear (bias applied)
 * @epsilon_obs_1: observed ellipticity component 1 (same frame as @g_1, @g_2)
 * @epsilon_obs_2: observed ellipticity component 2 (same frame as @g_1, @g_2)
 *
 * Logarithmic counterpart of nc_galaxy_shape_factor_intrinsic_eval_marginal().
 *
 * Returns: the natural logarithm of the marginal probability density.
 */
gdouble
nc_galaxy_shape_factor_intrinsic_eval_ln_marginal (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2)
{
  return NC_GALAXY_SHAPE_FACTOR_INTRINSIC_GET_CLASS (gsfi)->eval_ln_marginal (gsfi, pop, data, g_1, g_2, epsilon_obs_1, epsilon_obs_2);
}

/**
 * nc_galaxy_shape_factor_intrinsic_eval_ln_marginal_array:
 * @gsfi: a #NcGalaxyShapeFactorIntrinsic
 * @pop: the #NcGalaxyShapePop intrinsic-ellipticity model
 * @data: a #NcGalaxyShapeFactorData
 * @g_1: real parts of the reduced shears
 * @g_2: imaginary parts of the reduced shears
 * @epsilon_obs_1: observed ellipticities, component 1
 * @epsilon_obs_2: observed ellipticities, component 2
 * @out: a #NcmVector receiving the results
 *
 * Sets element $i$ of @out to nc_galaxy_shape_factor_intrinsic_eval_ln_marginal() at element $i$
 * of @g_1, @g_2, @epsilon_obs_1 and @epsilon_obs_2, in order and in one call, for the
 * galaxy of @data. The five vectors must have the same length. It evaluates many points
 * without a call per point from the caller, for example to time the evaluation of a
 * class from a language binding without the cost of the binding.
 */
void
nc_galaxy_shape_factor_intrinsic_eval_ln_marginal_array (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data,
                                                         const NcmVector *g_1, const NcmVector *g_2,
                                                         const NcmVector *epsilon_obs_1, const NcmVector *epsilon_obs_2,
                                                         NcmVector *out)
{
  NcGalaxyShapeFactorIntrinsicClass *klass = NC_GALAXY_SHAPE_FACTOR_INTRINSIC_GET_CLASS (gsfi);
  const guint n                            = ncm_vector_len (out);
  guint i;

  g_assert_cmpuint (ncm_vector_len (g_1), ==, n);
  g_assert_cmpuint (ncm_vector_len (g_2), ==, n);
  g_assert_cmpuint (ncm_vector_len (epsilon_obs_1), ==, n);
  g_assert_cmpuint (ncm_vector_len (epsilon_obs_2), ==, n);

  for (i = 0; i < n; i++)
    ncm_vector_set (out, i,
                    klass->eval_ln_marginal (gsfi, pop, data,
                                             ncm_vector_get (g_1, i), ncm_vector_get (g_2, i),
                                             ncm_vector_get (epsilon_obs_1, i), ncm_vector_get (epsilon_obs_2, i)));
}

