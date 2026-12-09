/***************************************************************************
 *            ncm_mset_trans_kern_cat.c
 *
 *  Fri September 23 12:36:45 2016
 *  Copyright  2016  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * ncm_mset_trans_kern_cat.c
 * Copyright (C) 2016 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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
 * NcmMSetTransKernCat:
 *
 * Proposals drawn from a #NcmMSetCatalog.
 *
 * It picks a row of the catalog (#NCM_MSET_TRANS_KERN_CAT_SAMPLING_CHOOSE, each row at
 * most once), or samples a #NcmStatsDist built from the last rows of the catalog, the
 * last ensemble for an ensemble sampler: an interpolation of $-2\ln L$
 * (#NCM_MSET_TRANS_KERN_CAT_SAMPLING_RBF_INTERP) or a kernel density estimate
 * (#NCM_MSET_TRANS_KERN_CAT_SAMPLING_KDE). The proposals do not depend on the current
 * point and have no density (ncm_mset_trans_kern_pdf() aborts), so the kernel serves
 * as a prior sampler, e.g. for the initial points of #NcmFitESMCMC, not for
 * #NcmFitMCMC.
 *
 * The catalog's free parameters are matched to those of the model set by full name, in
 * any order. Every free parameter of the catalog must be free in the model set. A free
 * parameter of the model set that the catalog does not have is an error, unless
 * #NcmMSetTransKernCat:missing-param-scale-factor $f$ is positive: then it is drawn,
 * independently of the others, from a Gaussian with mean $c$ and standard deviation
 * $f\,s$, where $c$ is its value in the model set and $s$ its scale
 * (ncm_mset_fparam_get_scale()) when ncm_mset_trans_kern_set_mset() is called. A catalog
 * of an analysis without a parameter, such as a supernova magnitude, then provides the
 * initial points of an analysis with it.
 *
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "ncm/fit/ncm_mset_trans_kern_cat.h"
#include "ncm/core/ncm_c.h"
#include "ncm/stats/ncm_stats_dist_kde.h"
#include "ncm/stats/ncm_stats_dist_vkde.h"
#include "ncm/stats/ncm_stats_dist_kernel_gauss.h"
#include "ncm/stats/ncm_stats_dist_kernel_st.h"
#include "ncm_enum_types.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_rstat.h>
#endif /* NUMCOSMO_GIR_SCAN */

typedef struct _NcmMSetTransKernCatPrivate
{
  NcmMSetCatalog *mcat;
  NcmMSetTransKernCatSampling stype;
  NcmStatsDist *sd;
  gboolean sd_prep;
  gdouble m2lnL_reltol;
  GTree *m2lnL_tree;
  gboolean choose_cut;
  gdouble choose_percentile;
  gdouble missing_scale_factor;
  gboolean identity_map;
  GArray *cat_index;
  NcmVector *missing_center;
  NcmVector *missing_sigma;
  NcmVector *cat_theta;
  GMutex cat_theta_lock;
} NcmMSetTransKernCatPrivate;

enum
{
  PROP_0,
  PROP_MCAT,
  PROP_SD,
  PROP_STYPE,
  PROP_M2LNL_RELTOL,
  PROP_CHOOSE_CUT,
  PROP_CHOOSE_PERCENTILE,
  PROP_MISSING_SCALE_FACTOR,
};

struct _NcmMSetTransKernCat
{
  /*< private >*/
  NcmMSetTransKern parent_instance;
};

G_DEFINE_TYPE_WITH_PRIVATE (NcmMSetTransKernCat, ncm_mset_trans_kern_cat, NCM_TYPE_MSET_TRANS_KERN)

static gint gdouble_compare (gconstpointer a, gconstpointer b, gpointer user_data);

static void
ncm_mset_trans_kern_cat_init (NcmMSetTransKernCat *tcat)
{
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);

  self->mcat                 = NULL;
  self->stype                = NCM_MSET_TRANS_KERN_CAT_SAMPLING_LEN;
  self->sd                   = NULL;
  self->sd_prep              = FALSE;
  self->m2lnL_reltol         = 0.0;
  self->choose_cut           = FALSE;
  self->choose_percentile    = 0.0;
  self->missing_scale_factor = 0.0;
  self->identity_map         = FALSE;
  self->cat_index            = g_array_new (FALSE, FALSE, sizeof (guint));
  self->missing_center       = NULL;
  self->missing_sigma        = NULL;
  self->cat_theta            = NULL;
  g_mutex_init (&self->cat_theta_lock);
  self->m2lnL_tree = g_tree_new_full (gdouble_compare,
                                      &self->m2lnL_reltol,
                                      g_free,
                                      NULL);
}

static void
_ncm_mset_trans_kern_cat_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcmMSetTransKernCat *tcat               = NCM_MSET_TRANS_KERN_CAT (object);
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);

  g_return_if_fail (NCM_IS_MSET_TRANS_KERN_CAT (object));

  switch (prop_id)
  {
    case PROP_MCAT:
    {
      ncm_mset_catalog_clear (&self->mcat);
      self->mcat = g_value_dup_object (value);
      g_assert (self->mcat != NULL);
      break;
    }
    case PROP_SD:
      self->sd = g_value_dup_object (value);
      break;
    case PROP_STYPE:
      ncm_mset_trans_kern_cat_set_sampling (tcat, g_value_get_enum (value));
      break;
    case PROP_M2LNL_RELTOL:
      self->m2lnL_reltol = g_value_get_double (value);
      break;
    case PROP_CHOOSE_CUT:
      self->choose_cut = g_value_get_boolean (value);
      break;
    case PROP_CHOOSE_PERCENTILE:
      self->choose_percentile = g_value_get_double (value);
      g_assert_cmpfloat (self->choose_percentile, >, 0.01);
      g_assert_cmpfloat (self->choose_percentile, <, 1.0);
      break;
    case PROP_MISSING_SCALE_FACTOR:
      self->missing_scale_factor = g_value_get_double (value);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_ncm_mset_trans_kern_cat_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcmMSetTransKernCat *tcat               = NCM_MSET_TRANS_KERN_CAT (object);
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);

  g_return_if_fail (NCM_IS_MSET_TRANS_KERN_CAT (object));

  switch (prop_id)
  {
    case PROP_MCAT:
      g_value_set_object (value, self->mcat);
      break;
    case PROP_SD:
      g_value_set_object (value, self->sd);
      break;
    case PROP_STYPE:
      g_value_set_enum (value, ncm_mset_trans_kern_cat_get_sampling (tcat));
      break;
    case PROP_M2LNL_RELTOL:
      g_value_set_double (value, self->m2lnL_reltol);
      break;
    case PROP_CHOOSE_CUT:
      g_value_set_boolean (value, self->choose_cut);
      break;
    case PROP_CHOOSE_PERCENTILE:
      g_value_set_double (value, self->choose_percentile);
      break;
    case PROP_MISSING_SCALE_FACTOR:
      g_value_set_double (value, self->missing_scale_factor);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_ncm_mset_trans_kern_cat_dispose (GObject *object)
{
  NcmMSetTransKernCat *tcat               = NCM_MSET_TRANS_KERN_CAT (object);
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);

  ncm_mset_catalog_clear (&self->mcat);
  ncm_stats_dist_clear (&self->sd);
  ncm_vector_clear (&self->missing_center);
  ncm_vector_clear (&self->missing_sigma);
  ncm_vector_clear (&self->cat_theta);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_mset_trans_kern_cat_parent_class)->dispose (object);
}

static void
_ncm_mset_trans_kern_cat_finalize (GObject *object)
{
  NcmMSetTransKernCat *tcat               = NCM_MSET_TRANS_KERN_CAT (object);
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);

  g_tree_destroy (self->m2lnL_tree);
  g_array_unref (self->cat_index);
  g_mutex_clear (&self->cat_theta_lock);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_mset_trans_kern_cat_parent_class)->finalize (object);
}

static void _ncm_mset_trans_kern_cat_set_mset (NcmMSetTransKern *tkern, NcmMSet *mset);
static void _ncm_mset_trans_kern_cat_generate (NcmMSetTransKern *tkern, NcmVector *theta, NcmVector *thetastar, NcmRNG *rng);
static gdouble _ncm_mset_trans_kern_cat_pdf (NcmMSetTransKern *tkern, NcmVector *theta, NcmVector *thetastar);
static void _ncm_mset_trans_kern_cat_reset (NcmMSetTransKern *tkern);
static const gchar *_ncm_mset_trans_kern_cat_get_name (NcmMSetTransKern *tkern);

static void
ncm_mset_trans_kern_cat_class_init (NcmMSetTransKernCatClass *klass)
{
  GObjectClass *object_class         = G_OBJECT_CLASS (klass);
  NcmMSetTransKernClass *tkern_class = NCM_MSET_TRANS_KERN_CLASS (klass);

  object_class->set_property = &_ncm_mset_trans_kern_cat_set_property;
  object_class->get_property = &_ncm_mset_trans_kern_cat_get_property;
  object_class->dispose      = &_ncm_mset_trans_kern_cat_dispose;
  object_class->finalize     = &_ncm_mset_trans_kern_cat_finalize;

  g_object_class_install_property (object_class,
                                   PROP_MCAT,
                                   g_param_spec_object ("catalog",
                                                        NULL,
                                                        "catalog",
                                                        NCM_TYPE_MSET_CATALOG,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));
  g_object_class_install_property (object_class,
                                   PROP_SD,
                                   g_param_spec_object ("stats-dist",
                                                        NULL,
                                                        "NcmStatsDist object",
                                                        NCM_TYPE_STATS_DIST,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  g_object_class_install_property (object_class,
                                   PROP_STYPE,
                                   g_param_spec_enum ("sampling-type",
                                                      NULL,
                                                      "Sampling method to use",
                                                      NCM_TYPE_MSET_TRANS_KERN_CAT_SAMPLING, NCM_MSET_TRANS_KERN_CAT_SAMPLING_RBF_INTERP,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  g_object_class_install_property (object_class,
                                   PROP_M2LNL_RELTOL,
                                   g_param_spec_double ("m2lnL-reltol",
                                                        NULL,
                                                        "Relative tolerance within which two rows' m2lnL mark the same point",
                                                        GSL_DBL_EPSILON, 1.0e-3, GSL_DBL_EPSILON,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));
  g_object_class_install_property (object_class,
                                   PROP_CHOOSE_CUT,
                                   g_param_spec_boolean ("choose-cut",
                                                         NULL,
                                                         "Whether to cut the catalog at the choose-percentile before choosing",
                                                         FALSE,
                                                         G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  g_object_class_install_property (object_class,
                                   PROP_CHOOSE_PERCENTILE,
                                   g_param_spec_double ("choose-percentile",
                                                        NULL,
                                                        "Max percentile to choose from",
                                                        1.0e-2, 1.0, 0.9,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmMSetTransKernCat:missing-param-scale-factor:
   *
   * Factor $f$ of the standard deviation $f\,s$ of the Gaussian that draws a free parameter
   * of the model set absent from the catalog, $s$ being the parameter's scale. Zero
   * makes such a parameter an error in ncm_mset_trans_kern_set_mset().
   */
  g_object_class_install_property (object_class,
                                   PROP_MISSING_SCALE_FACTOR,
                                   g_param_spec_double ("missing-param-scale-factor",
                                                        NULL,
                                                        "Factor of the scale of the Gaussian drawing free parameters absent from the catalog",
                                                        0.0, G_MAXDOUBLE, 0.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  tkern_class->set_mset = &_ncm_mset_trans_kern_cat_set_mset;
  tkern_class->generate = &_ncm_mset_trans_kern_cat_generate;
  tkern_class->pdf      = &_ncm_mset_trans_kern_cat_pdf;
  tkern_class->reset    = &_ncm_mset_trans_kern_cat_reset;
  tkern_class->get_name = &_ncm_mset_trans_kern_cat_get_name;
}

static gint
gdouble_compare (gconstpointer a, gconstpointer b, gpointer user_data)
{
  gdouble *reltol = (gdouble *) user_data;

  return gsl_fcmp (*((gdouble *) a), *((gdouble *) b), reltol[0]);
}

static void
_ncm_mset_trans_kern_cat_set_mset (NcmMSetTransKern *tkern, NcmMSet *mset)
{
  NcmMSetTransKernCat *tcat               = NCM_MSET_TRANS_KERN_CAT (tkern);
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);
  NcmMSet *mcat_mset                      = ncm_mset_catalog_peek_mset (self->mcat);
  const guint nfree                       = ncm_mset_fparams_len (mset);
  const guint cat_nfree                   = ncm_mset_fparams_len (mcat_mset);
  guint nmapped                           = 0;
  guint i, j;

  /*
   * Stores, for each free parameter of mset, its catalog column (found by full name;
   * G_MAXUINT when the catalog does not have it), and the mean and standard deviation of
   * the Gaussian for the parameters without a column. identity_map is TRUE when the
   * catalog has the same free parameters in the same order; then a catalog point is
   * written directly into thetastar.
   */
  g_array_set_size (self->cat_index, nfree);
  ncm_vector_clear (&self->missing_center);
  ncm_vector_clear (&self->missing_sigma);
  ncm_vector_clear (&self->cat_theta);

  self->identity_map = (nfree == cat_nfree);

  for (i = 0; i < nfree; i++)
  {
    const gchar *name = ncm_mset_fparam_full_name (mset, i);
    guint col         = G_MAXUINT;

    for (j = 0; j < cat_nfree; j++)
    {
      if (strcmp (name, ncm_mset_fparam_full_name (mcat_mset, j)) == 0)
      {
        col = j;
        break;
      }
    }

    g_array_index (self->cat_index, guint, i) = col;

    if (col != i)
      self->identity_map = FALSE;

    if (col != G_MAXUINT)
      nmapped++;
    else if (self->missing_scale_factor == 0.0)
      g_error ("_ncm_mset_trans_kern_cat_set_mset: free parameter `%s' of the model set is not in the catalog "
               "(set missing-param-scale-factor to draw it).", name);
  }

  if (nmapped != cat_nfree)
    g_error ("_ncm_mset_trans_kern_cat_set_mset: the catalog has %u free parameters and the model set "
             "has %u of them free.", cat_nfree, nmapped);

  if (!self->identity_map)
  {
    self->missing_center = ncm_vector_new (nfree);
    self->missing_sigma  = ncm_vector_new (nfree);
    self->cat_theta      = ncm_vector_new (cat_nfree);

    for (i = 0; i < nfree; i++)
    {
      ncm_vector_set (self->missing_center, i, ncm_mset_fparam_get (mset, i));
      ncm_vector_set (self->missing_sigma, i, self->missing_scale_factor * ncm_mset_fparam_get_scale (mset, i));
    }
  }
}

/*
 * Whether the catalog-space vector cat_theta lies inside the bounds that mset gives to
 * the parameters of its columns.
 */
static gboolean
_ncm_mset_trans_kern_cat_valid_cat_bounds (NcmMSetTransKernCatPrivate * const self, NcmMSet *mset, NcmVector *cat_theta)
{
  const guint nfree = ncm_mset_fparams_len (mset);
  guint i;

  for (i = 0; i < nfree; i++)
  {
    const guint col = g_array_index (self->cat_index, guint, i);

    if (col != G_MAXUINT)
    {
      const gdouble v = ncm_vector_get (cat_theta, col);

      if ((v < ncm_mset_fparam_get_lower_bound (mset, i)) || (v > ncm_mset_fparam_get_upper_bound (mset, i)))
        return FALSE;
    }
  }

  return TRUE;
}

static void
_ncm_mset_trans_kern_cat_generate_choose (NcmMSetTransKern *tkern, NcmVector *theta, NcmVector *thetastar, NcmRNG *rng)
{
  NcmMSet *mset                           = ncm_mset_trans_kern_peek_mset (tkern);
  NcmMSetTransKernCat *tcat               = NCM_MSET_TRANS_KERN_CAT (tkern);
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);
  guint nth                               = 0;
  NcmMSet *mcat_mset                      = ncm_mset_catalog_peek_mset (self->mcat);
  const guint cat_len                     = ncm_mset_catalog_len (self->mcat);
  const guint theta_size                  = ncm_mset_fparams_len (mcat_mset);
  const gdouble m2lnL_cut                 = ncm_mset_catalog_get_nth_m2lnL_percentile (self->mcat, self->choose_percentile, &nth);
  const guint m2lnL_index                 = ncm_mset_catalog_get_m2lnp_var (self->mcat);
  const guint max_iter                    = 100000;
  guint iter                              = 0;

  g_assert_cmpuint (theta_size, ==, ncm_vector_len (thetastar));

  if (self->choose_cut)
    nth++;
  else
    nth = cat_len;

  if ((guint) g_tree_nnodes (self->m2lnL_tree) >= nth)
    g_error ("_ncm_mset_trans_kern_cat_generate_choose: cannot choose from %u points, no rows available.",
             nth);

  ncm_rng_lock (rng);

  while (++iter < max_iter)
  {
    gulong i        = ncm_rng_uniform_int_gen (rng, cat_len);
    NcmVector *row  = ncm_mset_catalog_peek_row (self->mcat, i);
    gdouble m2lnL_i = ncm_vector_get (row, m2lnL_index);

    if (self->choose_cut && (m2lnL_i > m2lnL_cut))
      continue;

    ncm_vector_memcpy2 (thetastar, row, 0, ncm_mset_catalog_nadd_vals (self->mcat), theta_size);

    if (self->identity_map ? ncm_mset_fparam_valid_bounds (mset, thetastar) : _ncm_mset_trans_kern_cat_valid_cat_bounds (self, mset, thetastar))
    {
      if (g_tree_lookup_extended (self->m2lnL_tree, &m2lnL_i, NULL, NULL))
      {
        continue;
      }
      else
      {
        gdouble *m2lnL_i_copy = g_new (gdouble, 1);

        m2lnL_i_copy[0] = m2lnL_i;

        g_tree_insert (self->m2lnL_tree, m2lnL_i_copy, NULL);
        break;
      }
    }
  }

  if (iter >= max_iter)
    g_error ("_ncm_mset_trans_kern_cat_generate_choose: no unused row found in %u draws: "
             "%d of %u rows already chosen (rows whose m2lnL agree within m2lnL-reltol count as one).",
             max_iter, g_tree_nnodes (self->m2lnL_tree), nth);

  ncm_rng_unlock (rng);
}

static void
_ncm_mset_trans_kern_cat_generate_rbf_interp (NcmMSetTransKern *tkern, NcmVector *theta, NcmVector *thetastar, NcmRNG *rng)
{
  NcmMSetTransKernCat *tcat               = NCM_MSET_TRANS_KERN_CAT (tkern);
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);
  NcmMSet *mcat_mset                      = ncm_mset_catalog_peek_mset (self->mcat);
  const guint cat_len                     = ncm_mset_catalog_len (self->mcat);
  const guint theta_size                  = ncm_mset_fparams_len (mcat_mset);

  g_assert_cmpuint (theta_size, ==, ncm_vector_len (thetastar));

  if (!self->sd_prep)
  {
    const guint nchains = ncm_mset_catalog_nchains (self->mcat);
    const guint np      = nchains > 1 ? nchains : ((cat_len > 1000) ? (cat_len / 10) : cat_len);
    const guint n       = MIN (cat_len, np);
    const guint nadd    = ncm_mset_catalog_nadd_vals (self->mcat);
    const guint m2lnp_i = ncm_mset_catalog_get_m2lnp_var (self->mcat);
    NcmVector *m2lnp    = ncm_vector_new (np);
    gdouble last_row_0  = GSL_NAN;
    guint i, j;

    ncm_stats_dist_reset (self->sd);

    j = 0;

    for (i = cat_len - n; i < cat_len; i++)
    {
      NcmVector *row_i = ncm_mset_catalog_peek_row (self->mcat, i);

      if (ncm_vector_get (row_i, 0) == last_row_0)
      {
        continue;
      }
      else
      {
        NcmVector *srow_i = ncm_vector_get_subvector (row_i, nadd, theta_size);

        ncm_stats_dist_add_obs (self->sd, srow_i);
        ncm_vector_set (m2lnp, j, ncm_vector_get (row_i, m2lnp_i));
        j++;

        ncm_vector_free (srow_i);
      }

      last_row_0 = ncm_vector_get (row_i, 0);
    }

    /* Consecutive repeated rows are added once, so only j entries are filled. */
    {
      NcmVector *m2lnp_j = ncm_vector_get_subvector (m2lnp, 0, j);

      ncm_stats_dist_prepare (self->sd, m2lnp_j);
      ncm_vector_free (m2lnp_j);
    }
    ncm_vector_free (m2lnp);

    self->sd_prep = TRUE;
  }

  /* One draw; ncm_mset_trans_kern_prior_sample() draws again outside the bounds. */
  ncm_rng_lock (rng);
  ncm_stats_dist_sample (self->sd, thetastar, rng);
  ncm_rng_unlock (rng);
}

static void
_ncm_mset_trans_kern_cat_generate_kde (NcmMSetTransKern *tkern, NcmVector *theta, NcmVector *thetastar, NcmRNG *rng)
{
  NcmMSetTransKernCat *tcat               = NCM_MSET_TRANS_KERN_CAT (tkern);
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);
  NcmMSet *mcat_mset                      = ncm_mset_catalog_peek_mset (self->mcat);
  const guint cat_len                     = ncm_mset_catalog_len (self->mcat);
  const guint theta_size                  = ncm_mset_fparams_len (mcat_mset);

  g_assert_cmpuint (theta_size, ==, ncm_vector_len (thetastar));

  if (!self->sd_prep)
  {
    const guint nchains = ncm_mset_catalog_nchains (self->mcat);
    const guint np      = nchains > 1 ? nchains : ((cat_len > 1000) ? (cat_len / 10) : cat_len);
    const guint n       = MIN (cat_len, np);
    const guint nadd    = ncm_mset_catalog_nadd_vals (self->mcat);
    gdouble last_row_0  = GSL_NAN;
    guint i;

    ncm_stats_dist_reset (self->sd);

    for (i = cat_len - n; i < cat_len; i++)
    {
      NcmVector *row_i = ncm_mset_catalog_peek_row (self->mcat, i);

      if (ncm_vector_get (row_i, 0) == last_row_0)
      {
        continue;
      }
      else
      {
        NcmVector *srow_i = ncm_vector_get_subvector (row_i, nadd, theta_size);

        ncm_stats_dist_add_obs (self->sd, srow_i);

        ncm_vector_free (srow_i);
      }

      last_row_0 = ncm_vector_get (row_i, 0);
    }

    ncm_stats_dist_prepare (self->sd, NULL);
    self->sd_prep = TRUE;
  }

  /* One draw; ncm_mset_trans_kern_prior_sample() draws again outside the bounds. */
  ncm_rng_lock (rng);
  ncm_stats_dist_sample (self->sd, thetastar, rng);
  ncm_rng_unlock (rng);
}

static void
_ncm_mset_trans_kern_cat_generate (NcmMSetTransKern *tkern, NcmVector *theta, NcmVector *thetastar, NcmRNG *rng)
{
  NcmMSetTransKernCat *tcat               = NCM_MSET_TRANS_KERN_CAT (tkern);
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);
  NcmVector *cat_theta                    = self->identity_map ? thetastar : self->cat_theta;

  /*
   * The sampler writes a point of the catalog's parameters into cat_theta; the loop below
   * copies each column to its parameter in thetastar and draws the parameters without a
   * column. cat_theta is shared by all calls, so the whole draw holds cat_theta_lock.
   */
  if (!self->identity_map)
    g_mutex_lock (&self->cat_theta_lock);

  switch (self->stype)
  {
    case NCM_MSET_TRANS_KERN_CAT_SAMPLING_CHOOSE:
      _ncm_mset_trans_kern_cat_generate_choose (tkern, theta, cat_theta, rng);
      break;
    case NCM_MSET_TRANS_KERN_CAT_SAMPLING_RBF_INTERP:

      if (self->sd == NULL)
        g_error ("NcmMSetTransKernCat: RBF interpolation requires a NcmStatsDist.");

      _ncm_mset_trans_kern_cat_generate_rbf_interp (tkern, theta, cat_theta, rng);
      break;
    case NCM_MSET_TRANS_KERN_CAT_SAMPLING_KDE:

      if (self->sd == NULL)
        g_error ("NcmMSetTransKernCat: KDE requires a NcmStatsDist.");

      _ncm_mset_trans_kern_cat_generate_kde (tkern, theta, cat_theta, rng);
      break;
    default:
      g_assert_not_reached ();
      break;
  }

  if (!self->identity_map)
  {
    const guint nfree = ncm_vector_len (thetastar);
    guint i;

    ncm_rng_lock (rng);

    for (i = 0; i < nfree; i++)
    {
      const guint col = g_array_index (self->cat_index, guint, i);

      if (col != G_MAXUINT)
        ncm_vector_set (thetastar, i, ncm_vector_get (cat_theta, col));
      else
        ncm_vector_set (thetastar, i, ncm_rng_gaussian_gen (rng,
                                                            ncm_vector_get (self->missing_center, i),
                                                            ncm_vector_get (self->missing_sigma, i)));
    }

    ncm_rng_unlock (rng);
    g_mutex_unlock (&self->cat_theta_lock);
  }
}

static gdouble
_ncm_mset_trans_kern_cat_pdf (NcmMSetTransKern *tkern, NcmVector *theta, NcmVector *thetastar)
{
  g_error ("NcmMSetTransKernCat: does not implement pdf.");

  return 0.0;
}

static void
_ncm_mset_trans_kern_cat_reset (NcmMSetTransKern *tkern)
{
  NcmMSetTransKernCat *tcat               = NCM_MSET_TRANS_KERN_CAT (tkern);
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);

  self->sd_prep = FALSE;

  if (self->sd != NULL)
    ncm_stats_dist_reset (self->sd);

#if GLIB_CHECK_VERSION (2, 70, 0)
  g_tree_remove_all (self->m2lnL_tree);
#else
  g_tree_destroy (self->m2lnL_tree);
  self->m2lnL_tree = g_tree_new_full (gdouble_compare,
                                      &self->m2lnL_reltol,
                                      g_free,
                                      NULL);
#endif /* GLIB_CHECK_VERSION(2,70,0) */
}

static const gchar *
_ncm_mset_trans_kern_cat_get_name (NcmMSetTransKern *tkern)
{
  return "Catalog Sampler";
}

/**
 * ncm_mset_trans_kern_cat_new:
 * @mcat: a #NcmMSetCatalog
 * @sd: (allow-none): a #NcmStatsDist
 *
 * New NcmMSetTransKernCat from @mcat catalog with the interpolation
 * object @sd.
 *
 * Returns: (transfer full): a new #NcmMSetTransKernCat.
 *
 */
NcmMSetTransKernCat *
ncm_mset_trans_kern_cat_new (NcmMSetCatalog *mcat, NcmStatsDist *sd)
{
  NcmMSetTransKernCat *tcat = g_object_new (NCM_TYPE_MSET_TRANS_KERN_CAT,
                                            "catalog", mcat,
                                            "stats-dist", sd,
                                            NULL);

  return tcat;
}

/**
 * ncm_mset_trans_kern_cat_set_sampling:
 * @tcat: a #NcmMSetTransKernCat
 * @sampling: a #NcmMSetTransKernCatSampling
 *
 * Sets the sampling type to @sampling.
 *
 */
void
ncm_mset_trans_kern_cat_set_sampling (NcmMSetTransKernCat *tcat, NcmMSetTransKernCatSampling sampling)
{
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);

  self->stype   = sampling;
  self->sd_prep = FALSE;
}

/**
 * ncm_mset_trans_kern_cat_get_sampling:
 * @tcat: a #NcmMSetTransKernCat
 *
 * Gets the sampling type.
 *
 * Returns: the current sampling type #NcmMSetTransKernCat.
 */
NcmMSetTransKernCatSampling
ncm_mset_trans_kern_cat_get_sampling (NcmMSetTransKernCat *tcat)
{
  NcmMSetTransKernCatPrivate * const self = ncm_mset_trans_kern_cat_get_instance_private (tcat);

  return self->stype;
}

