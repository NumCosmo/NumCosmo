/***************************************************************************
 *            test_ncm_mset_trans_kern_cat.c
 *
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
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
 * with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

/*
 * #NcmMSetTransKernCat's CHOOSE sampler, which draws a starting point by picking a row
 * of a catalog rather than from a fitted density. It needs no #NcmStatsDist, so a
 * catalog built by hand is the whole input -- nothing has to be sampled to test it.
 *
 * Two properties of the sampler decide what the fixture has to look like. It draws
 * without replacement, keyed on each row's m2lnL, so the rows need distinct m2lnL values
 * and no more draws than rows may be asked for. And it rejects any row outside the
 * mset's bounds, so the rows are laid inside them by construction rather than drawn and
 * hoped over.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

#define TEST_TKC_DIM 3
#define TEST_TKC_NROWS 64
#define TEST_TKC_MISSING_NROWS 4000

typedef struct _TestNcmMSetTransKernCat
{
  NcmMSet *mset;
  NcmMSetCatalog *mcat;
  NcmMSetTransKernCat *tcat;
  NcmRNG *rng;
} TestNcmMSetTransKernCat;

static void test_ncm_mset_trans_kern_cat_new (TestNcmMSetTransKernCat *test, gconstpointer pdata);
static void test_ncm_mset_trans_kern_cat_free (TestNcmMSetTransKernCat *test, gconstpointer pdata);
static void test_ncm_mset_trans_kern_cat_choose (TestNcmMSetTransKernCat *test, gconstpointer pdata);
static void test_ncm_mset_trans_kern_cat_choose_cut (TestNcmMSetTransKernCat *test, gconstpointer pdata);
static void test_ncm_mset_trans_kern_cat_rbf_repeated (TestNcmMSetTransKernCat *test, gconstpointer pdata);
static void test_ncm_mset_trans_kern_cat_set_mset_traps (TestNcmMSetTransKernCat *test, gconstpointer pdata);
static void test_ncm_mset_trans_kern_cat_set_mset_subprocess (TestNcmMSetTransKernCat *test, gconstpointer pdata);
static void test_ncm_mset_trans_kern_cat_missing (TestNcmMSetTransKernCat *test, gconstpointer pdata);
static void test_ncm_mset_trans_kern_cat_missing_traps (TestNcmMSetTransKernCat *test, gconstpointer pdata);
static void test_ncm_mset_trans_kern_cat_missing_subprocess (TestNcmMSetTransKernCat *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add ("/ncm/mset/trans_kern/cat/choose", TestNcmMSetTransKernCat, NULL,
              &test_ncm_mset_trans_kern_cat_new,
              &test_ncm_mset_trans_kern_cat_choose,
              &test_ncm_mset_trans_kern_cat_free);

  g_test_add ("/ncm/mset/trans_kern/cat/choose/cut", TestNcmMSetTransKernCat, NULL,
              &test_ncm_mset_trans_kern_cat_new,
              &test_ncm_mset_trans_kern_cat_choose_cut,
              &test_ncm_mset_trans_kern_cat_free);

  g_test_add ("/ncm/mset/trans_kern/cat/rbf/repeated", TestNcmMSetTransKernCat, NULL,
              &test_ncm_mset_trans_kern_cat_new,
              &test_ncm_mset_trans_kern_cat_rbf_repeated,
              &test_ncm_mset_trans_kern_cat_free);

  g_test_add ("/ncm/mset/trans_kern/cat/set_mset/traps", TestNcmMSetTransKernCat, NULL,
              &test_ncm_mset_trans_kern_cat_new,
              &test_ncm_mset_trans_kern_cat_set_mset_traps,
              &test_ncm_mset_trans_kern_cat_free);

  g_test_add ("/ncm/mset/trans_kern/cat/set_mset/subprocess", TestNcmMSetTransKernCat, NULL,
              &test_ncm_mset_trans_kern_cat_new,
              &test_ncm_mset_trans_kern_cat_set_mset_subprocess,
              &test_ncm_mset_trans_kern_cat_free);

  g_test_add ("/ncm/mset/trans_kern/cat/missing", TestNcmMSetTransKernCat, NULL,
              &test_ncm_mset_trans_kern_cat_new,
              &test_ncm_mset_trans_kern_cat_missing,
              &test_ncm_mset_trans_kern_cat_free);

  g_test_add ("/ncm/mset/trans_kern/cat/missing/traps", TestNcmMSetTransKernCat, NULL,
              &test_ncm_mset_trans_kern_cat_new,
              &test_ncm_mset_trans_kern_cat_missing_traps,
              &test_ncm_mset_trans_kern_cat_free);

  g_test_add ("/ncm/mset/trans_kern/cat/missing/subprocess", TestNcmMSetTransKernCat, NULL,
              &test_ncm_mset_trans_kern_cat_new,
              &test_ncm_mset_trans_kern_cat_missing_subprocess,
              &test_ncm_mset_trans_kern_cat_free);

  g_test_run ();
}

/* Is @thetastar one of the catalog's rows? The sampler picks, it does not interpolate,
 * so every point it returns has to be a row and not something between them. */
static gboolean
_test_tkc_is_catalog_row (TestNcmMSetTransKernCat *test, NcmVector *thetastar)
{
  const guint nadd = ncm_mset_catalog_nadd_vals (test->mcat);
  const guint len  = ncm_vector_len (thetastar);
  guint i, j;

  for (i = 0; i < ncm_mset_catalog_len (test->mcat); i++)
  {
    NcmVector *row = ncm_mset_catalog_peek_row (test->mcat, i);
    gboolean same  = TRUE;

    for (j = 0; j < len; j++)
    {
      if (ncm_vector_get (row, nadd + j) != ncm_vector_get (thetastar, j))
      {
        same = FALSE;
        break;
      }
    }

    if (same)
      return TRUE;
  }

  return FALSE;
}

/* A catalog of the first and last parameters of the model set: the middle one is fixed. */
static NcmMSetCatalog *
_test_tkc_missing_catalog (TestNcmMSetTransKernCat *test, NcmMSet **mset_cat)
{
  NcmMSet *msetc = ncm_mset_dup (test->mset, ncm_serialize_global ());
  NcmVector *x;
  NcmMSetCatalog *mcat;
  guint i, j;

  ncm_mset_param_set_ftype (msetc, ncm_model_mvnd_id (), 1, NCM_PARAM_TYPE_FIXED);
  ncm_mset_prepare_fparam_map (msetc);

  mcat = ncm_mset_catalog_new (msetc, 1, 1, FALSE, "m2lnL", "-2\\ln(L)", NULL);
  ncm_mset_catalog_set_m2lnp_var (mcat, 0);
  ncm_mset_catalog_set_run_type (mcat, "trans-kern-cat");

  x = ncm_vector_new (ncm_mset_fparams_len (msetc));

  for (i = 0; i < TEST_TKC_MISSING_NROWS; i++)
  {
    gdouble ax[1] = { 10.0 + i };

    for (j = 0; j < ncm_mset_fparams_len (msetc); j++)
    {
      const gdouble lb = ncm_mset_fparam_get_lower_bound (msetc, j);
      const gdouble ub = ncm_mset_fparam_get_upper_bound (msetc, j);

      ncm_vector_set (x, j, lb + (ub - lb) * ncm_rng_uniform_gen (test->rng, 0.2, 0.8));
    }

    ncm_mset_catalog_add_from_vector_array (mcat, x, ax);
  }

  ncm_vector_free (x);
  mset_cat[0] = msetc;

  return mcat;
}

static void
test_ncm_mset_trans_kern_cat_new (TestNcmMSetTransKernCat *test, gconstpointer pdata)
{
  NcmModelMVND *model_mvnd = ncm_model_mvnd_new (TEST_TKC_DIM);
  NcmMSet *mset            = ncm_mset_new (NCM_MODEL (model_mvnd), NULL, NULL);
  NcmRNG *rng              = ncm_rng_seeded_new (NULL, 24681357);
  NcmMSetCatalog *mcat;
  guint i, j;

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);
  ncm_mset_prepare_fparam_map (mset);

  mcat = ncm_mset_catalog_new (mset, 1, 1, FALSE, "m2lnL", "-2\\ln(L)", NULL);
  ncm_mset_catalog_set_m2lnp_var (mcat, 0);
  ncm_mset_catalog_set_run_type (mcat, "trans-kern-cat");

  {
    NcmVector *x = ncm_vector_new (ncm_mset_fparams_len (mset));

    for (i = 0; i < TEST_TKC_NROWS; i++)
    {
      /* Distinct, so the without-replacement bookkeeping has something to key on. */
      gdouble ax[1] = { 10.0 + i };

      for (j = 0; j < ncm_mset_fparams_len (mset); j++)
      {
        const gdouble lb = ncm_mset_fparam_get_lower_bound (mset, j);
        const gdouble ub = ncm_mset_fparam_get_upper_bound (mset, j);
        const gdouble u  = ncm_rng_uniform_gen (rng, 0.2, 0.8);

        ncm_vector_set (x, j, lb + (ub - lb) * u);
      }

      g_assert_true (ncm_mset_fparam_valid_bounds (mset, x));
      ncm_mset_catalog_add_from_vector_array (mcat, x, ax);
    }

    ncm_vector_clear (&x);
  }

  test->mset = mset;
  test->mcat = mcat;
  test->rng  = rng;
  test->tcat = ncm_mset_trans_kern_cat_new (mcat, NULL);

  ncm_mset_trans_kern_set_mset (NCM_MSET_TRANS_KERN (test->tcat), mset);

  /* The default is RBF interpolation, which would need a NcmStatsDist; CHOOSE is what
   * these check and it has to be asked for. */
  ncm_mset_trans_kern_cat_set_sampling (test->tcat, NCM_MSET_TRANS_KERN_CAT_SAMPLING_CHOOSE);

  ncm_model_mvnd_clear (&model_mvnd);
}

static void
test_ncm_mset_trans_kern_cat_free (TestNcmMSetTransKernCat *test, gconstpointer pdata)
{
  ncm_mset_catalog_clear (&test->mcat);
  ncm_mset_clear (&test->mset);
  ncm_rng_free (test->rng);

  NCM_TEST_FREE (ncm_mset_trans_kern_free, NCM_MSET_TRANS_KERN (test->tcat));
}

/* A free parameter of the catalog that is fixed in the model set would be dropped
 * silently, so it is refused. */
static void
test_ncm_mset_trans_kern_cat_set_mset_traps (TestNcmMSetTransKernCat *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/mset/trans_kern/cat/set_mset/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*free parameters and the model set has*");
}

static void
test_ncm_mset_trans_kern_cat_set_mset_subprocess (TestNcmMSetTransKernCat *test, gconstpointer pdata)
{
  NcmMSet *mset2 = ncm_mset_dup (test->mset, ncm_serialize_global ());

  ncm_mset_param_set_ftype (mset2, ncm_model_mvnd_id (), 0, NCM_PARAM_TYPE_FIXED);
  ncm_mset_prepare_fparam_map (mset2);

  ncm_mset_trans_kern_set_mset (NCM_MSET_TRANS_KERN (test->tcat), mset2);

  g_assert_not_reached ();
}

static void
test_ncm_mset_trans_kern_cat_choose (TestNcmMSetTransKernCat *test, gconstpointer pdata)
{
  NcmVector *theta     = ncm_vector_new (ncm_mset_fparams_len (test->mset));
  NcmVector *thetastar = ncm_vector_new (ncm_mset_fparams_len (test->mset));
  const guint ndraws   = 16;
  guint i;

  g_assert_cmpuint (ncm_mset_trans_kern_cat_get_sampling (test->tcat), ==,
                    NCM_MSET_TRANS_KERN_CAT_SAMPLING_CHOOSE);

  ncm_mset_fparams_get_vector (test->mset, theta);

  for (i = 0; i < ndraws; i++)
  {
    ncm_vector_set_all (thetastar, GSL_NAN);
    ncm_mset_trans_kern_generate (NCM_MSET_TRANS_KERN (test->tcat), theta, thetastar, test->rng);

    g_assert_true (_test_tkc_is_catalog_row (test, thetastar));
    g_assert_true (ncm_mset_fparam_valid_bounds (test->mset, thetastar));
  }

  ncm_vector_free (theta);
  ncm_vector_free (thetastar);
}

/* The percentile cut restricts the draw to the best rows: with the cut on, every point
 * has to come from below the m2lnL threshold, which by construction is the low end of
 * the values written above. */
static void
test_ncm_mset_trans_kern_cat_choose_cut (TestNcmMSetTransKernCat *test, gconstpointer pdata)
{
  NcmVector *theta     = ncm_vector_new (ncm_mset_fparams_len (test->mset));
  NcmVector *thetastar = ncm_vector_new (ncm_mset_fparams_len (test->mset));
  const gdouble pct    = 0.5;
  guint nth            = 0;
  gdouble cut;
  guint i;

  g_object_set (test->tcat, "choose-cut", TRUE, "choose-percentile", pct, NULL);

  cut = ncm_mset_catalog_get_nth_m2lnL_percentile (test->mcat, pct, &nth);

  g_assert_true (gsl_finite (cut));
  g_assert_cmpuint (nth, <, TEST_TKC_NROWS);

  ncm_mset_fparams_get_vector (test->mset, theta);

  for (i = 0; i < nth; i++)
  {
    ncm_mset_trans_kern_generate (NCM_MSET_TRANS_KERN (test->tcat), theta, thetastar, test->rng);
    g_assert_true (_test_tkc_is_catalog_row (test, thetastar));
  }

  ncm_vector_free (theta);
  ncm_vector_free (thetastar);
}

static void
test_ncm_mset_trans_kern_cat_rbf_repeated (TestNcmMSetTransKernCat *test, gconstpointer pdata)
{
  /* A repeated row, as a sampler that rejects writes, is added to the interpolation once;
   * the sampler must still draw points within the bounds. */
  NcmStatsDistKernelGauss *sdk = ncm_stats_dist_kernel_gauss_new (TEST_TKC_DIM);
  NcmStatsDistKDE *sd          = ncm_stats_dist_kde_new (NCM_STATS_DIST_KERNEL (sdk), NCM_STATS_DIST_CV_NONE);
  NcmVector *thetastar         = ncm_vector_new (TEST_TKC_DIM);
  NcmMSetTransKernCat *tcat;
  guint i;

  ncm_mset_catalog_add_from_vector (test->mcat, ncm_mset_catalog_peek_row (test->mcat, TEST_TKC_NROWS - 1));

  tcat = ncm_mset_trans_kern_cat_new (test->mcat, NCM_STATS_DIST (sd));
  ncm_mset_trans_kern_set_mset (NCM_MSET_TRANS_KERN (tcat), test->mset);
  ncm_mset_trans_kern_cat_set_sampling (tcat, NCM_MSET_TRANS_KERN_CAT_SAMPLING_RBF_INTERP);
  ncm_mset_trans_kern_set_prior_from_mset (NCM_MSET_TRANS_KERN (tcat));

  for (i = 0; i < 10; i++)
  {
    ncm_mset_trans_kern_prior_sample (NCM_MSET_TRANS_KERN (tcat), thetastar, test->rng);
    g_assert_true (ncm_mset_fparam_valid_bounds (test->mset, thetastar));
  }

  ncm_vector_free (thetastar);
  ncm_mset_trans_kern_free (NCM_MSET_TRANS_KERN (tcat));
  ncm_stats_dist_free (NCM_STATS_DIST (sd));
  ncm_stats_dist_kernel_free (NCM_STATS_DIST_KERNEL (sdk));
}

/*
 * A catalog of the first and last parameters seeds a model set where the middle one is
 * also free: the mapped columns come from the rows unchanged and the middle one is drawn
 * from N(c, (f s)^2), c and s its value and scale in the model set.
 */
static void
test_ncm_mset_trans_kern_cat_missing (TestNcmMSetTransKernCat *test, gconstpointer pdata)
{
  NcmMSet *msetc       = NULL;
  NcmMSetCatalog *mcat = _test_tkc_missing_catalog (test, &msetc);
  const gdouble f      = 0.5;
  const guint nfree    = ncm_mset_fparams_len (test->mset);
  NcmVector *theta     = ncm_vector_new (nfree);
  NcmVector *thetastar = ncm_vector_new (nfree);
  NcmVector *row_vals  = ncm_vector_new (ncm_mset_fparams_len (msetc));
  const gdouble c      = ncm_mset_fparam_get (test->mset, 1);
  const gdouble sigma  = f * ncm_mset_fparam_get_scale (test->mset, 1);
  gdouble sum = 0.0, sum2 = 0.0;
  NcmMSetTransKernCat *tcat;
  guint i, k;

  g_assert_cmpuint (nfree, ==, TEST_TKC_DIM);

  tcat = ncm_mset_trans_kern_cat_new (mcat, NULL);
  g_object_set (tcat, "missing-param-scale-factor", f, NULL);
  ncm_mset_trans_kern_set_mset (NCM_MSET_TRANS_KERN (tcat), test->mset);
  ncm_mset_trans_kern_cat_set_sampling (tcat, NCM_MSET_TRANS_KERN_CAT_SAMPLING_CHOOSE);

  ncm_mset_fparams_get_vector (test->mset, theta);

  for (i = 0; i < TEST_TKC_MISSING_NROWS; i++)
  {
    const guint nadd = ncm_mset_catalog_nadd_vals (mcat);
    gboolean found   = FALSE;
    gdouble v;

    ncm_mset_trans_kern_generate (NCM_MSET_TRANS_KERN (tcat), theta, thetastar, test->rng);

    /* Parameters 0 and 2 of the model set are columns 0 and 1 of the catalog. */
    ncm_vector_set (row_vals, 0, ncm_vector_get (thetastar, 0));
    ncm_vector_set (row_vals, 1, ncm_vector_get (thetastar, 2));

    for (k = 0; k < ncm_mset_catalog_len (mcat); k++)
    {
      NcmVector *row = ncm_mset_catalog_peek_row (mcat, k);

      if ((ncm_vector_get (row, nadd + 0) == ncm_vector_get (row_vals, 0)) &&
          (ncm_vector_get (row, nadd + 1) == ncm_vector_get (row_vals, 1)))
      {
        found = TRUE;
        break;
      }
    }

    g_assert_true (found);

    v     = ncm_vector_get (thetastar, 1);
    sum  += v;
    sum2 += (v - c) * (v - c);
  }

  {
    const gdouble n    = TEST_TKC_MISSING_NROWS;
    const gdouble mean = sum / n;
    const gdouble sd   = sqrt (sum2 / n);

    /* Five standard errors of the mean and of the standard deviation. */
    g_assert_cmpfloat (fabs (mean - c), <, 5.0 * sigma / sqrt (n));
    g_assert_cmpfloat (fabs (sd - sigma), <, 5.0 * sigma / sqrt (2.0 * n));
  }

  ncm_vector_free (theta);
  ncm_vector_free (thetastar);
  ncm_vector_free (row_vals);
  ncm_mset_trans_kern_free (NCM_MSET_TRANS_KERN (tcat));
  ncm_mset_catalog_free (mcat);
  ncm_mset_free (msetc);
}

/* Without the factor a free parameter absent from the catalog is refused. */
static void
test_ncm_mset_trans_kern_cat_missing_traps (TestNcmMSetTransKernCat *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/mset/trans_kern/cat/missing/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*is not in the catalog*");
}

static void
test_ncm_mset_trans_kern_cat_missing_subprocess (TestNcmMSetTransKernCat *test, gconstpointer pdata)
{
  NcmMSet *msetc       = NULL;
  NcmMSetCatalog *mcat = _test_tkc_missing_catalog (test, &msetc);
  NcmMSetTransKernCat *tcat;

  tcat = ncm_mset_trans_kern_cat_new (mcat, NULL);
  ncm_mset_trans_kern_set_mset (NCM_MSET_TRANS_KERN (tcat), test->mset);

  g_assert_not_reached ();
}

