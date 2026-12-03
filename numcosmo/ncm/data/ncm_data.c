/***************************************************************************
 *            ncm_data.c
 *
 *  Sat Mar 29 15:51:46 2008
 *  Copyright  2008  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) 2012 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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
 * NcmData:
 *
 * Abstract class for implementing data objects.
 *
 * A #NcmData represents a data set and its statistical model given the models in a
 * #NcmMSet. It is the root object of a statistical analysis; several of them are
 * combined in a #NcmDataset. The methods an implementation provides are those of
 * #NcmDataClass.
 *
 * An implementation must provide at least ncm_data_m2lnL_val(), for a likelihood
 * analysis, or ncm_data_leastsquares_f(), for a least-squares one.
 *
 * Every evaluation first calls ncm_data_prepare(). The begin method, when present,
 * runs once before the first prepare after the data change (after it is initialized
 * and after each ncm_data_resample()), and prepare runs every time.
 *
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "ncm/data/ncm_data.h"
#include "ncm/data/ncm_data_private.h"
#include "ncm/core/ncm_cfg.h"

enum
{
  PROP_0,
  PROP_NAME,
  PROP_DESC,
  PROP_LONG_DESC,
  PROP_INIT,
  PROP_BSTRAP,
  PROP_SIZE,
};

typedef struct _NcmDataPrivate
{
  gchar *desc;
  gchar *long_desc;
  gboolean init;
  gboolean begin;
  gboolean is_resampling;
  NcmBootstrap *bstrap;
  NcmDiff *diff;
} NcmDataPrivate;

G_DEFINE_ABSTRACT_TYPE_WITH_PRIVATE (NcmData, ncm_data, G_TYPE_OBJECT)

static void
ncm_data_init (NcmData *data)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  self->desc          = NULL;
  self->long_desc     = NULL;
  self->init          = FALSE;
  self->begin         = FALSE;
  self->is_resampling = FALSE;
  self->diff          = ncm_diff_new ();
}

static void
_ncm_data_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcmData *data               = NCM_DATA (object);
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  g_return_if_fail (NCM_IS_DATA (object));

  switch (prop_id)
  {
    case PROP_DESC:
      ncm_data_set_desc (data, g_value_get_string (value));
      break;
    case PROP_LONG_DESC:
      g_clear_pointer (&self->long_desc, g_free);
      self->long_desc = g_value_dup_string (value);
      break;
    case PROP_INIT:
      ncm_data_set_init (data, g_value_get_boolean (value));
      break;
    case PROP_BSTRAP:
    {
      NcmBootstrap *bstrap = g_value_get_object (value);

      ncm_data_bootstrap_set (data, bstrap);
      break;
    }
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_ncm_data_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcmData *data               = NCM_DATA (object);
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);
  NcmDataClass *data_class    = NCM_DATA_GET_CLASS (object);

  g_return_if_fail (NCM_IS_DATA (object));

  switch (prop_id)
  {
    case PROP_NAME:
      g_value_set_string (value, data_class->name);
      break;
    case PROP_DESC:
      g_value_set_string (value, ncm_data_peek_desc (data));
      break;
    case PROP_LONG_DESC:
      g_value_set_string (value, self->long_desc);
      break;
    case PROP_INIT:
      g_value_set_boolean (value, self->init);
      break;
    case PROP_BSTRAP:
    {
      g_value_set_object (value, self->bstrap);
      break;
    }
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_ncm_data_dispose (GObject *object)
{
  NcmData *data               = NCM_DATA (object);
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  ncm_bootstrap_clear (&self->bstrap);
  ncm_diff_clear (&self->diff);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_data_parent_class)->dispose (object);
}

static void
_ncm_data_finalize (GObject *object)
{
  NcmData *data               = NCM_DATA (object);
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  g_clear_pointer (&self->desc, g_free);
  g_clear_pointer (&self->long_desc, g_free);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_data_parent_class)->finalize (object);
}

static void _ncm_data_fisher_matrix (NcmData *data, NcmMSet *mset, NcmMatrix **IM);
static void _ncm_data_fisher_matrix_bias (NcmData *data, NcmMSet *mset, NcmVector *f_true, NcmMatrix **IM, NcmVector **delta_theta);

static void
ncm_data_class_init (NcmDataClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);
  NcmDataClass *data_class   = NCM_DATA_CLASS (klass);

  object_class->set_property = &_ncm_data_set_property;
  object_class->get_property = &_ncm_data_get_property;
  object_class->dispose      = &_ncm_data_dispose;
  object_class->finalize     = &_ncm_data_finalize;

  /**
   * NcmData:name:
   *
   * Name of the data object.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_NAME,
                                   g_param_spec_string ("name",
                                                        NULL,
                                                        "Data type name",
                                                        NULL,
                                                        G_PARAM_READABLE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmData:desc:
   *
   * Description of the data object.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_DESC,
                                   g_param_spec_string ("desc",
                                                        NULL,
                                                        "Data description",
                                                        NULL,
                                                        G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmData:long-desc:
   *
   * Detailed description of the data object.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_LONG_DESC,
                                   g_param_spec_string ("long-desc",
                                                        NULL,
                                                        "Data detailed description",
                                                        NULL,
                                                        G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmData:init:
   *
   * Whether the #NcmData is initialized, i.e., holds data.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_INIT,
                                   g_param_spec_boolean ("init",
                                                         NULL,
                                                         "Data initialized state",
                                                         FALSE,
                                                         G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmData:bootstrap:
   *
   * The #NcmData bootstrap object if any.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_BSTRAP,
                                   g_param_spec_object ("bootstrap",
                                                        NULL,
                                                        "Data bootstrap object",
                                                        NCM_TYPE_BOOTSTRAP,
                                                        G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  data_class->name           = NULL;
  data_class->get_length     = NULL;
  data_class->begin          = NULL;
  data_class->prepare        = NULL;
  data_class->resample       = NULL;
  data_class->leastsquares_f = NULL;
  data_class->m2lnL_val      = NULL;

  data_class->mean_vector = NULL;
  data_class->inv_cov_UH  = NULL;
  data_class->inv_cov_Uf  = NULL;

  data_class->fisher_matrix      = &_ncm_data_fisher_matrix;
  data_class->fisher_matrix_bias = &_ncm_data_fisher_matrix_bias;

  data_class->register_shared         = NULL;
  data_class->notify_shared_duplicate = NULL;
}

typedef struct _NcmDataDiffArg
{
  NcmMSet *mset;
  NcmData *data;
} NcmDataDiffArg;

static void
_ncm_data_diff_f (NcmVector *x, NcmVector *y, gpointer user_data)
{
  NcmDataDiffArg *arg = (NcmDataDiffArg *) user_data;

  ncm_mset_fparams_set_vector (arg->mset, x);
  ncm_data_mean_vector (arg->data, arg->mset, y);
}

/* Allocates *IM, or checks that the matrix passed in is fparams_len x fparams_len. */
static void
_ncm_data_check_fisher_matrix (NcmData *data, NcmMatrix **IM, const guint fparams_len)
{
  if (*IM == NULL)
    *IM = ncm_matrix_new (fparams_len, fparams_len);
  else if ((ncm_matrix_nrows (*IM) != fparams_len) || (ncm_matrix_ncols (*IM) != fparams_len))
    g_error ("ncm_data_fisher_matrix: data `%s': the Fisher matrix passed in is %u x %u, "
             "but there are %u free parameters.",
             ncm_data_peek_desc (data), ncm_matrix_nrows (*IM), ncm_matrix_ncols (*IM), fparams_len);
}

static void _ncm_data_fisher_matrix_diff (NcmData *data, NcmMSet *mset, NcmDiff *diff, NcmDiffMethod method, NcmMatrix **IM);
static void _ncm_data_fisher_matrix_bias_diff (NcmData *data, NcmMSet *mset, NcmVector *f_true, NcmDiff *diff, NcmDiffMethod method, NcmMatrix **IM, NcmVector **delta_theta);

/* The default fisher_matrix: the derivatives by the central method on the NcmDiff of @data. */
static void
_ncm_data_fisher_matrix (NcmData *data, NcmMSet *mset, NcmMatrix **IM)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  _ncm_data_fisher_matrix_diff (data, mset, self->diff, NCM_DIFF_METHOD_RICHARDSON_CENTRAL, IM);
}

/* The default fisher_matrix_bias: the derivatives by the central method on the NcmDiff of @data. */
static void
_ncm_data_fisher_matrix_bias (NcmData *data, NcmMSet *mset, NcmVector *f_true, NcmMatrix **IM, NcmVector **delta_theta)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  _ncm_data_fisher_matrix_bias_diff (data, mset, f_true, self->diff, NCM_DIFF_METHOD_RICHARDSON_CENTRAL, IM, delta_theta);
}

static GArray *_ncm_data_diff_mean (NcmData *data, NcmMSet *mset, NcmDiff *diff, NcmDiffMethod method, GArray *x_a, const guint dim);

static void
_ncm_data_fisher_matrix_diff (NcmData *data, NcmMSet *mset, NcmDiff *diff, NcmDiffMethod method, NcmMatrix **IM)
{
  const guint fparams_len = ncm_mset_fparams_len (mset);

  if (fparams_len == 0)
  {
    ncm_matrix_clear (IM);
  }
  else
  {
    NcmVector *x_v  = ncm_vector_new (fparams_len);
    const guint dim = ncm_data_get_length (data);

    _ncm_data_check_fisher_matrix (data, IM, fparams_len);

    ncm_mset_fparams_get_vector (mset, x_v);
    {
      GArray *x_a    = ncm_vector_dup_array (x_v);
      GArray *dmu_a  = _ncm_data_diff_mean (data, mset, diff, method, x_a, dim);
      NcmMatrix *dmu = ncm_matrix_new_array (dmu_a, dim);

      /* The derivative leaves the free parameters at its last step; the covariance
       * must be evaluated at the point itself. */
      ncm_mset_fparams_set_vector (mset, x_v);

      ncm_data_inv_cov_UH (data, mset, dmu);

      ncm_matrix_dgemm (*IM, 'N', 'T', 1.0, dmu, dmu, 0.0);

      g_array_unref (dmu_a);
      g_array_unref (x_a);
      ncm_matrix_free (dmu);
    }
    ncm_vector_free (x_v);
  }
}

static void
_ncm_data_fisher_matrix_bias_diff (NcmData *data, NcmMSet *mset, NcmVector *f_true, NcmDiff *diff, NcmDiffMethod method, NcmMatrix **IM, NcmVector **delta_theta)
{
  const guint fparams_len = ncm_mset_fparams_len (mset);

  if (fparams_len == 0)
  {
    ncm_matrix_clear (IM);
    ncm_vector_clear (delta_theta);
  }
  else
  {
    NcmVector *x_v  = ncm_vector_new (fparams_len);
    const guint dim = ncm_data_get_length (data);

    _ncm_data_check_fisher_matrix (data, IM, fparams_len);

    if (*delta_theta == NULL)
      *delta_theta = ncm_vector_new (fparams_len);
    else if (ncm_vector_len (*delta_theta) != fparams_len)
      g_error ("ncm_data_fisher_matrix_bias: data `%s': the bias vector has %u components, "
               "but there are %u free parameters.",
               ncm_data_peek_desc (data), ncm_vector_len (*delta_theta), fparams_len);

    if (ncm_vector_len (f_true) != dim)
      g_error ("ncm_data_fisher_matrix_bias: data `%s' has %u points, but f_true has %u.",
               ncm_data_peek_desc (data), dim, ncm_vector_len (f_true));

    ncm_mset_fparams_get_vector (mset, x_v);
    {
      GArray *x_a    = ncm_vector_dup_array (x_v);
      GArray *dmu_a  = _ncm_data_diff_mean (data, mset, diff, method, x_a, dim);
      NcmMatrix *dmu = ncm_matrix_new_array (dmu_a, dim);
      NcmVector *mu  = ncm_vector_new (dim);

      /* The derivative leaves the free parameters at its last step; the mean and the
       * covariance must be evaluated at the point itself. */
      ncm_mset_fparams_set_vector (mset, x_v);

      ncm_data_inv_cov_UH (data, mset, dmu);

      ncm_matrix_dgemm (*IM, 'N', 'T', 1.0, dmu, dmu, 0.0);

      ncm_data_mean_vector (data, mset, mu);
      ncm_vector_sub (mu, f_true);
      ncm_data_inv_cov_Uf (data, mset, mu);

      ncm_matrix_update_vector (dmu, 'N', -1.0, mu, 0.0, *delta_theta);

      g_array_unref (dmu_a);
      g_array_unref (x_a);
      ncm_matrix_free (dmu);
      ncm_vector_free (mu);
    }
    ncm_vector_free (x_v);
  }
}

/*
 * The derivatives of the mean of @data with respect to the free parameters at @x_a, by
 * @method on @diff with the scales of the free parameters: one vector of @dim values per
 * free parameter, in a new array. The free parameters are left at the last step.
 */
static GArray *
_ncm_data_diff_mean (NcmData *data, NcmMSet *mset, NcmDiff *diff, NcmDiffMethod method, GArray *x_a, const guint dim)
{
  NcmDataDiffArg arg = {mset, data};
  GArray *scale_a    = NULL;
  GArray *dmu_a      = NULL;

  ncm_mset_fparams_get_scales (mset, &scale_a);

  switch (method)
  {
    case NCM_DIFF_METHOD_RICHARDSON_FORWARD:
      dmu_a = ncm_diff_rf_d1_N_to_M_scaled (diff, x_a, scale_a, dim, _ncm_data_diff_f, &arg, NULL);
      break;
    case NCM_DIFF_METHOD_RICHARDSON_CENTRAL:
      dmu_a = ncm_diff_rc_d1_N_to_M_scaled (diff, x_a, scale_a, dim, _ncm_data_diff_f, &arg, NULL);
      break;
    case NCM_DIFF_METHOD_SPECTRAL:
      dmu_a = ncm_diff_sc_d1_N_to_M_scaled (diff, x_a, scale_a, dim, _ncm_data_diff_f, &arg, NULL);
      break;
    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */
      break;                   /* LCOV_EXCL_LINE */
  }

  g_array_unref (scale_a);

  return dmu_a;
}

/**
 * ncm_data_ref:
 * @data: a #NcmData.
 *
 * Increases the reference count of @data by one.
 *
 * Returns: (transfer full): @data.
 */
NcmData *
ncm_data_ref (NcmData *data)
{
  return g_object_ref (data);
}

/**
 * ncm_data_free:
 * @data: a #NcmData.
 *
 * Decreases the reference count of @data by one. If the reference count reaches
 * zero, @data is freed.
 *
 */
void
ncm_data_free (NcmData *data)
{
  g_object_unref (data);
}

/**
 * ncm_data_clear:
 * @data: a #NcmData.
 *
 * If *@data is not %NULL, decreases the reference count of *@data by one and sets
 * *@data to %NULL.
 *
 */
void
ncm_data_clear (NcmData **data)
{
  g_clear_object (data);
}

/**
 * ncm_data_dup:
 * @data: a #NcmData.
 * @ser_obj: a #NcmSerialize.
 *
 * Duplicate the @data object.
 *
 * Returns: (transfer full): a duplicate of @data.
 */
NcmData *
ncm_data_dup (NcmData *data, NcmSerialize *ser_obj)
{
  return NCM_DATA (ncm_serialize_dup_obj (ser_obj, G_OBJECT (data)));
}

/**
 * ncm_data_get_length: (virtual get_length)
 * @data: a #NcmData.
 *
 * Return a integer representing the number of data points.
 *
 * Returns: number of data points.
 */
guint
ncm_data_get_length (NcmData *data)
{
  g_assert (NCM_DATA_GET_CLASS (data)->get_length != NULL);

  return NCM_DATA_GET_CLASS (data)->get_length (data);
}

/**
 * ncm_data_get_dof: (virtual get_dof)
 * @data: a #NcmData.
 *
 * Calculates the degrees of freedom associated with the data.
 *
 * Returns: degrees of freedom of the data.
 */
guint
ncm_data_get_dof (NcmData *data)
{
  g_assert ((NCM_DATA_GET_CLASS (data)->get_dof != NULL) ||
            (NCM_DATA_GET_CLASS (data)->get_length != NULL));

  if (NCM_DATA_GET_CLASS (data)->get_dof != NULL)
    return NCM_DATA_GET_CLASS (data)->get_dof (data);
  else
    return NCM_DATA_GET_CLASS (data)->get_length (data);
}

/**
 * ncm_data_set_init:
 * @data: a #NcmData
 * @state: a boolean
 *
 * Sets the @data to initialized or not @state.
 *
 */
void
ncm_data_set_init (NcmData *data, gboolean state)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  if (self->init)
  {
    if (!state)
    {
      self->init  = FALSE;
      self->begin = FALSE;
    }
  }
  else
  {
    if (state)
    {
      self->init  = TRUE;
      self->begin = FALSE;
    }
  }
}

/**
 * ncm_data_is_init:
 * @data: a #NcmData
 *
 * Returns: whether the @data object is initialized.
 */
gboolean
ncm_data_is_init (NcmData *data)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  return self->init;
}

/**
 * ncm_data_set_desc:
 * @data: a #NcmData.
 * @desc: description.
 *
 * Sets the @data description. It gets a copy of desc.
 *
 */
void
ncm_data_set_desc (NcmData *data, const gchar *desc)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  g_clear_pointer (&self->desc, g_free);
  self->desc = g_strdup (desc);
}

/**
 * ncm_data_take_desc:
 * @data: a #NcmData.
 * @desc: description.
 *
 * Sets the @data description @desc without copying it, the @desc memory will
 * be freed (g_free) when the object is freed.
 *
 */
void
ncm_data_take_desc (NcmData *data, gchar *desc)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  g_clear_pointer (&self->desc, g_free);
  self->desc = desc;
}

/**
 * ncm_data_peek_desc:
 * @data: a #NcmData.
 *
 * Gets @data description.
 *
 * Returns: (transfer none): internal @data description.
 */
const gchar *
ncm_data_peek_desc (NcmData *data)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  if (self->desc == NULL)
  {
    NcmDataClass *data_class = NCM_DATA_GET_CLASS (data);

    if (data_class->name == NULL)
      self->desc = g_strdup (G_OBJECT_TYPE_NAME (data));
    else
      self->desc = g_strdup (data_class->name);
  }

  return self->desc;
}

/**
 * ncm_data_get_desc:
 * @data: a #NcmData.
 *
 * Gets @data description.
 *
 * Returns: (transfer full): copy of the @data description.
 */
gchar *
ncm_data_get_desc (NcmData *data)
{
  return g_strdup (ncm_data_peek_desc (data));
}

void
_ncm_data_prepare_full (NcmData *data, NcmMSet *mset, const gboolean resampling)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  if (!resampling && !self->init)
    g_error ("ncm_data_prepare: data `%s' is not initialized; set its data or resample it first.",
             ncm_data_peek_desc (data));

  if ((NCM_DATA_GET_CLASS (data)->begin != NULL) && !self->begin)
  {
    NCM_DATA_GET_CLASS (data)->begin (data);
    self->begin = TRUE;
  }

  self->is_resampling = resampling;

  if (NCM_DATA_GET_CLASS (data)->prepare != NULL)
    NCM_DATA_GET_CLASS (data)->prepare (data, mset);

  self->is_resampling = FALSE;
}

/**
 * ncm_data_prepare: (virtual prepare)
 * @data: a #NcmData.
 * @mset: a #NcmMSet.
 *
 * Prepare all models in @data necessary for the statistical calculations.
 *
 */
void
ncm_data_prepare (NcmData *data, NcmMSet *mset)
{
  _ncm_data_prepare_full (data, mset, FALSE);
}

/**
 * ncm_data_resample: (virtual resample)
 * @data: a #NcmData
 * @mset: a #NcmMSet
 * @rng: a #NcmRNG
 *
 * Resamples the data in @data from the models contained in @mset. During the
 * resampling @data is marked as resampling (see ncm_data_is_resampling()) and
 * prepared; afterwards @data is initialized and its begin method runs again before
 * the next evaluation, since the data changed.
 *
 */
void
ncm_data_resample (NcmData *data, NcmMSet *mset, NcmRNG *rng)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  if (NCM_DATA_GET_CLASS (data)->resample == NULL)
    g_error ("ncm_data_resample: The data (%s) does not implement resample.",
             ncm_data_peek_desc (data));

  _ncm_data_prepare_full (data, mset, TRUE);

  self->is_resampling = TRUE;
  NCM_DATA_GET_CLASS (data)->resample (data, mset, rng);

  self->is_resampling = FALSE;
  self->begin         = FALSE;
  ncm_data_set_init (data, TRUE);
}

/**
 * ncm_data_is_resampling:
 * @data: a #NcmData
 *
 * Returns: whether the @data is resampling.
 */
gboolean
ncm_data_is_resampling (NcmData *data)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  return self->is_resampling;
}

/**
 * ncm_data_register_shared: (virtual register_shared)
 * @data: a #NcmData
 * @ser: a #NcmSerialize
 *
 * Gives @data the chance to register, via ncm_serialize_set(), any of its
 * own internal objects it wants shared (as an anchor, not deep-copied) by
 * every later ncm_serialize_dup_obj()/ncm_serialize_to_variant() call made
 * through the same @ser -- typically a large, read-only, per-instance
 * payload that would otherwise be duplicated once per parallel worker.
 * Subclasses only need to override this when they hold such a payload; the
 * default implementation does nothing.
 *
 * The registered objects are shared read-only. Whoever calls this function must call
 * ncm_data_notify_shared_duplicate() on every duplicate made through @ser, before the
 * duplicate is used, so that a duplicate that writes its data first takes storage of its
 * own.
 *
 */
void
ncm_data_register_shared (NcmData *data, NcmSerialize *ser)
{
  if (NCM_DATA_GET_CLASS (data)->register_shared != NULL)
    NCM_DATA_GET_CLASS (data)->register_shared (data, ser);
}

/**
 * ncm_data_notify_shared_duplicate: (virtual notify_shared_duplicate)
 * @data: a #NcmData
 *
 * Tells @data that it is a duplicate made through a #NcmSerialize in which
 * ncm_data_register_shared() registered objects, so those objects are shared with other
 * duplicates. A subclass that writes such an object, as resample() writes the rows of a
 * shared catalog, first gives itself a copy of what it writes. The default implementation
 * does nothing.
 *
 */
void
ncm_data_notify_shared_duplicate (NcmData *data)
{
  if (NCM_DATA_GET_CLASS (data)->notify_shared_duplicate != NULL)
    NCM_DATA_GET_CLASS (data)->notify_shared_duplicate (data);
}

/**
 * ncm_data_bootstrap_create:
 * @data: a #NcmData.
 *
 * Creates a bootstrap object inside of @data. Uses the default bsize == fsize.
 *
 */
void
ncm_data_bootstrap_create (NcmData *data)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  if (!NCM_DATA_GET_CLASS (data)->bootstrap)
    g_error ("ncm_data_bootstrap_create: The data (%s) does not implement bootstrap.",
             ncm_data_peek_desc (data));

  if (!self->init)
    g_error ("ncm_data_bootstrap_create: data `%s' is not initialized.", ncm_data_peek_desc (data));

  if (self->bstrap == NULL)
  {
    self->bstrap = ncm_bootstrap_sized_new (ncm_data_get_length (data));
  }
  else
  {
    ncm_bootstrap_set_fsize (self->bstrap, ncm_data_get_length (data));
    ncm_bootstrap_set_bsize (self->bstrap, ncm_data_get_length (data));
  }
}

/**
 * ncm_data_bootstrap_remove:
 * @data: a #NcmData.
 *
 * Removes a bootstrap object inside of @data if any.
 *
 */
void
ncm_data_bootstrap_remove (NcmData *data)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  ncm_bootstrap_clear (&self->bstrap);
}

/**
 * ncm_data_bootstrap_set:
 * @data: a #NcmData.
 * @bstrap: a #NcmBootstrap.
 *
 * Sets the @bstrap object in @data checking if they are compatible.
 *
 */
void
ncm_data_bootstrap_set (NcmData *data, NcmBootstrap *bstrap)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  if (!NCM_DATA_GET_CLASS (data)->bootstrap)
    g_error ("ncm_data_bootstrap_set: The data (%s) does not implement bootstrap.",
             ncm_data_peek_desc (data));

  if (!self->init)
    g_error ("ncm_data_bootstrap_set: data `%s' is not initialized.", ncm_data_peek_desc (data));

  if (bstrap == NULL)
    g_error ("ncm_data_bootstrap_set: data `%s': use ncm_data_bootstrap_remove() to remove the bootstrap.",
             ncm_data_peek_desc (data));

  if (ncm_bootstrap_get_fsize (bstrap) != ncm_data_get_length (data))
    g_error ("ncm_data_bootstrap_set: data `%s' has %u points, but the bootstrap has a full size of %u.",
             ncm_data_peek_desc (data), ncm_data_get_length (data), ncm_bootstrap_get_fsize (bstrap));

  ncm_bootstrap_ref (bstrap);
  ncm_bootstrap_clear (&self->bstrap);
  self->bstrap = bstrap;
}

/**
 * ncm_data_bootstrap_resample:
 * @data: a #NcmData.
 * @rng: a #NcmRNG.
 *
 * Perform one bootstrap, i.e., resample the data with replacement.
 *
 */
void
ncm_data_bootstrap_resample (NcmData *data, NcmRNG *rng)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  if (!NCM_DATA_GET_CLASS (data)->bootstrap)
    g_error ("ncm_data_bootstrap_resample: The data (%s) does not implement bootstrap.",
             ncm_data_peek_desc (data));

  if (self->bstrap == NULL)
    g_error ("ncm_data_bootstrap_resample: Bootstrap of %s is not enabled.",
             ncm_data_peek_desc (data));

  ncm_bootstrap_resample (self->bstrap, rng);
}

/**
 * ncm_data_bootstrap_enabled:
 * @data: a #NcmData.
 *
 * Checks whether bootstrap is enabled in @data.
 *
 * Returns: if bootstrap is enabled in @data.
 */
gboolean
ncm_data_bootstrap_enabled (NcmData *data)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  if (NCM_DATA_GET_CLASS (data)->bootstrap && (self->bstrap != NULL))
    return TRUE;
  else
    return FALSE;
}

/**
 * ncm_data_peek_bootstrap:
 * @data: a #NcmData.
 *
 * Returns: (transfer none): the current #NcmBootstrap object or NULL.
 */
NcmBootstrap *
ncm_data_peek_bootstrap (NcmData *data)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  return self->bstrap;
}

/**
 * ncm_data_leastsquares_f: (virtual leastsquares_f)
 * @data: a #NcmData.
 * @mset: a #NcmMSet.
 * @f: a #NcmVector
 *
 * Calculates the least squares vector $\vec{f}$ using the models contained in
 * @mset and set the results in @f.
 *
 */
void
ncm_data_leastsquares_f (NcmData *data, NcmMSet *mset, NcmVector *f)
{
  ncm_data_prepare (data, mset);

  if (NCM_DATA_GET_CLASS (data)->leastsquares_f == NULL)
    g_error ("ncm_data_leastsquares_f: The data (%s) does not implement leastsquares_f.",
             ncm_data_peek_desc (data));

  NCM_DATA_GET_CLASS (data)->leastsquares_f (data, mset, f);
}

/**
 * ncm_data_m2lnL_val: (virtual m2lnL_val)
 * @data: a #NcmData.
 * @mset: a #NcmMSet.
 * @m2lnL: (out): a #double
 *
 * Calculates the value of $-2\ln(L)$, where $L$ represents the likelihood of
 * the data given the models in @mset. The result is stored in @m2lnL. With a
 * bootstrap enabled, aborts if the bootstrap has no realization.
 *
 */
void
ncm_data_m2lnL_val (NcmData *data, NcmMSet *mset, gdouble *m2lnL)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);

  ncm_data_prepare (data, mset);

  if (NCM_DATA_GET_CLASS (data)->m2lnL_val == NULL)
    g_error ("ncm_data_m2lnL_val: The data (%s) does not implement m2lnL_val.",
             ncm_data_peek_desc (data));

  if ((self->bstrap != NULL) && !ncm_bootstrap_is_init (self->bstrap))
    g_error ("ncm_data_m2lnL_val: data `%s': the bootstrap has no realization, call ncm_data_bootstrap_resample() first.",
             ncm_data_peek_desc (data));

  NCM_DATA_GET_CLASS (data)->m2lnL_val (data, mset, m2lnL);
}

/**
 * ncm_data_has_mean_vector:
 * @data: a #NcmData
 *
 * This method returns TRUE if the likelihood implements
 * the ncm_data_mean_vector() virtual method.
 *
 * Returns: whether the data can calculate the mean vector.
 */
gboolean
ncm_data_has_mean_vector (NcmData *data)
{
  return NCM_DATA_GET_CLASS (data)->mean_vector != NULL;
}

/**
 * ncm_data_mean_vector: (virtual mean_vector)
 * @data: a #NcmData
 * @mset: a #NcmMSet
 * @mu: the mean output #NcmVector
 *
 * Calculates the Gaussian mean vector (for non-Gaussian distribution
 * it should calculate the Gaussian approximated mean of the actual
 * distribution).
 *
 */
void
ncm_data_mean_vector (NcmData *data, NcmMSet *mset, NcmVector *mu)
{
  ncm_data_prepare (data, mset);

  if (NCM_DATA_GET_CLASS (data)->mean_vector == NULL)
    g_error ("ncm_data_mean_vector: The data (%s) does not implement mean_vector.",
             ncm_data_peek_desc (data));

  NCM_DATA_GET_CLASS (data)->mean_vector (data, mset, mu);
}

/**
 * ncm_data_inv_cov_UH: (virtual inv_cov_UH)
 * @data: a #NcmData
 * @mset: a #NcmMSet
 * @H: a #NcmMatrix
 *
 *
 * Given the Cholesky decomposition of the inverse covariance $C^{-1} = L\cdot U$
 * this function returns in-place the product $U\cdot H$.
 *
 */
void
ncm_data_inv_cov_UH (NcmData *data, NcmMSet *mset, NcmMatrix *H)
{
  ncm_data_prepare (data, mset);

  if (NCM_DATA_GET_CLASS (data)->inv_cov_UH == NULL)
    g_error ("ncm_data_inv_cov_UH: The data (%s) does not implement inv_cov_UH.",
             ncm_data_peek_desc (data));

  NCM_DATA_GET_CLASS (data)->inv_cov_UH (data, mset, H);
}

/**
 * ncm_data_inv_cov_Uf: (virtual inv_cov_Uf)
 * @data: a #NcmData
 * @mset: a #NcmMSet
 * @f: a #NcmVector
 *
 *
 * Given the Cholesky decomposition of the inverse covariance $C^{-1} = L\cdot U$
 * this function returns in-place the product $U\cdot\vec{f}$.
 *
 */
void
ncm_data_inv_cov_Uf (NcmData *data, NcmMSet *mset, NcmVector *f)
{
  ncm_data_prepare (data, mset);

  if (NCM_DATA_GET_CLASS (data)->inv_cov_Uf == NULL)
    g_error ("ncm_data_inv_cov_Uf: The data (%s) does not implement inv_cov_Uf.",
             ncm_data_peek_desc (data));

  NCM_DATA_GET_CLASS (data)->inv_cov_Uf (data, mset, f);
}

/**
 * ncm_data_fisher_matrix: (virtual fisher_matrix)
 * @data: a #NcmData
 * @mset: a #NcmMSet
 * @IM: (inout) (allow-none) (transfer full): the Fisher matrix
 *
 * Calculates the Fisher-information matrix of @data with respect to the free
 * parameters of @mset. If *@IM is %NULL a new matrix is allocated, otherwise *@IM
 * must be a square matrix of the number of free parameters and is overwritten.
 * Without free parameters *@IM is freed and set to %NULL. The Fisher matrix is
 * additive: those of uncorrelated data sets add up. The default implementation
 * differentiates the mean of the data with #NcmDiff, with the scale of each free
 * parameter (#NcmSParam:scale) as the scale of its coordinate, by the central method
 * (#NCM_DIFF_METHOD_RICHARDSON_CENTRAL) on an #NcmDiff with the default settings;
 * ncm_data_fisher_matrix_full() takes the method and the #NcmDiff.
 *
 */
void
ncm_data_fisher_matrix (NcmData *data, NcmMSet *mset, NcmMatrix **IM)
{
  ncm_data_fisher_matrix_full (data, mset, NULL, NCM_DIFF_METHOD_RICHARDSON_CENTRAL, IM);
}

/**
 * ncm_data_fisher_matrix_full:
 * @data: a #NcmData
 * @mset: a #NcmMSet
 * @diff: (nullable): the #NcmDiff of the derivatives, or %NULL for that of @data
 * @method: the #NcmDiffMethod of the derivatives
 * @IM: (inout) (allow-none) (transfer full): the Fisher matrix
 *
 * Calculates the Fisher-information matrix as ncm_data_fisher_matrix() does, with the
 * derivatives of the mean computed by @method on @diff, whose settings (for example
 * #NcmDiff:ini-h and #NcmDiff:func-precision) apply. #NCM_DIFF_METHOD_RICHARDSON_FORWARD
 * takes fewer evaluations of the mean and has a larger error; #NCM_DIFF_METHOD_SPECTRAL
 * uses ncm_diff_sc_d1_N_to_M_scaled(). A class with its own fisher_matrix method takes no
 * such derivative and ignores @diff and @method.
 *
 */
void
ncm_data_fisher_matrix_full (NcmData *data, NcmMSet *mset, NcmDiff *diff, NcmDiffMethod method, NcmMatrix **IM)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);
  NcmDataClass *data_class    = NCM_DATA_GET_CLASS (data);

  ncm_data_prepare (data, mset);

  if (data_class->fisher_matrix == NULL)
    g_error ("ncm_data_fisher_matrix: The data (%s) does not implement fisher_matrix.",
             ncm_data_peek_desc (data));

  if (data_class->fisher_matrix == &_ncm_data_fisher_matrix)
    _ncm_data_fisher_matrix_diff (data, mset, (diff != NULL) ? diff : self->diff, method, IM);
  else
    data_class->fisher_matrix (data, mset, IM);
}

/**
 * ncm_data_fisher_matrix_bias: (virtual fisher_matrix_bias)
 * @data: a #NcmData
 * @mset: a #NcmMSet
 * @f_true: a #NcmVector
 * @IM: (inout) (allow-none) (transfer full): the Fisher matrix
 * @delta_theta: (inout) (allow-none) (transfer full): the parameter shift vector
 *
 * Calculates the Fisher-information matrix, as ncm_data_fisher_matrix(), and the
 * parameter shift @delta_theta obtained when the true mean is @f_true, which must
 * have ncm_data_get_length() components. *@delta_theta is allocated when %NULL and
 * overwritten otherwise; without free parameters both are freed and set to %NULL.
 * Both quantities are additive over uncorrelated data sets. The derivatives are those of
 * ncm_data_fisher_matrix(); ncm_data_fisher_matrix_bias_full() takes their method and
 * #NcmDiff.
 *
 */
void
ncm_data_fisher_matrix_bias (NcmData *data, NcmMSet *mset, NcmVector *f_true, NcmMatrix **IM, NcmVector **delta_theta)
{
  ncm_data_fisher_matrix_bias_full (data, mset, f_true, NULL, NCM_DIFF_METHOD_RICHARDSON_CENTRAL, IM, delta_theta);
}

/**
 * ncm_data_fisher_matrix_bias_full:
 * @data: a #NcmData
 * @mset: a #NcmMSet
 * @f_true: a #NcmVector
 * @diff: (nullable): the #NcmDiff of the derivatives, or %NULL for that of @data
 * @method: the #NcmDiffMethod of the derivatives
 * @IM: (inout) (allow-none) (transfer full): the Fisher matrix
 * @delta_theta: (inout) (allow-none) (transfer full): the parameter shift vector
 *
 * Calculates the Fisher-information matrix and the parameter shift as
 * ncm_data_fisher_matrix_bias() does, with the derivatives of the mean computed by
 * @method on @diff as in ncm_data_fisher_matrix_full().
 *
 */
void
ncm_data_fisher_matrix_bias_full (NcmData *data, NcmMSet *mset, NcmVector *f_true, NcmDiff *diff, NcmDiffMethod method, NcmMatrix **IM, NcmVector **delta_theta)
{
  NcmDataPrivate * const self = ncm_data_get_instance_private (data);
  NcmDataClass *data_class    = NCM_DATA_GET_CLASS (data);

  ncm_data_prepare (data, mset);

  if (data_class->fisher_matrix_bias == NULL)
    g_error ("ncm_data_fisher_matrix_bias: The data (%s) does not implement fisher_matrix_bias.",
             ncm_data_peek_desc (data));

  if (data_class->fisher_matrix_bias == &_ncm_data_fisher_matrix_bias)
    _ncm_data_fisher_matrix_bias_diff (data, mset, f_true, (diff != NULL) ? diff : self->diff, method, IM, delta_theta);
  else
    data_class->fisher_matrix_bias (data, mset, f_true, IM, delta_theta);
}

