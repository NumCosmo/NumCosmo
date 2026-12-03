/***************************************************************************
 *            test_ncm_fit_esmcmc_mpi.c
 *
 *  Wed February 14 22:07:06 2024
 *  Copyright  2024  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Sandro Dias Pinto Vitenti 2024 <vitenti@uel.br>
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
 * Minor contributions:
 * Caio Lima de Oliveira <caiolimadeoliveira@pm.me> (2026)
 * - /ncm/fit/esmcmc/parity/named_serial_vs_mpi: MPI parity with named data.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>
#include "test_ncm_fit_esmcmc_parity.h"

typedef struct _TestNcmFitESMCMC
{
  gint dim;
  NcmFit *fit;
  NcmRNG *rng;
  NcmDataGaussCovMVND *data_mvnd;
  NcmFitESMCMC *esmcmc;
  guint ntests;
  guint nrun_div;
  gchar *tmp_dir;
  gchar *filename;
} TestNcmFitESMCMC;

/* Puts the catalog of test->esmcmc on a FITS storage in a temporary directory. */
static void
_test_ncm_fit_esmcmc_mpi_set_file (TestNcmFitESMCMC *test, NcmFitESMCMC *esmcmc)
{
  NcmMSetCatalogStorageFits *storage_fits;

  test->tmp_dir  = g_dir_make_tmp ("tmp_test_ncm_fit_esmcmc_mpi_XXXXXX", NULL);
  test->filename = g_build_filename (test->tmp_dir, "cat.fits", NULL);
  storage_fits   = ncm_mset_catalog_storage_fits_new (test->filename, FALSE, NULL);

  ncm_fit_esmcmc_set_storage (esmcmc, NCM_MSET_CATALOG_STORAGE (storage_fits));
  ncm_mset_catalog_storage_fits_free (storage_fits);
}

typedef struct _TestNcmFitEsmcmcFunc
{
  void (*func) (TestNcmFitESMCMC *, gconstpointer);

  const gchar *name;
  gpointer pdata;
} TestNcmFitEsmcmcFunc;

#define TEST_NCM_FIT_ESMCMC_NWALKERS 2
#define TEST_NCM_FIT_ESMCMC_TESTS 2
#define TEST_NCM_FIT_ESMCMC_TOL (2.5e-1)

void test_ncm_fit_esmcmc_new_stretch (TestNcmFitESMCMC *test, gconstpointer pdata);
void test_ncm_fit_esmcmc_new_apes (TestNcmFitESMCMC *test, gconstpointer pdata);

void test_ncm_fit_esmcmc_free (TestNcmFitESMCMC *test, gconstpointer pdata);
void test_ncm_fit_esmcmc_run (TestNcmFitESMCMC *test, gconstpointer pdata);
void test_ncm_fit_esmcmc_run_exploration (TestNcmFitESMCMC *test, gconstpointer pdata);
void test_ncm_fit_esmcmc_parity_serial_vs_mpi (void);
void test_ncm_fit_esmcmc_parity_named_serial_vs_mpi (void);
void test_ncm_fit_esmcmc_parity_apes_serial_vs_mpi (void);
void test_ncm_fit_esmcmc_parity_stats_serial_vs_mpi (void);

TestNcmFitEsmcmcFunc walkers[TEST_NCM_FIT_ESMCMC_NWALKERS] =
{
  {test_ncm_fit_esmcmc_new_stretch, "stretch",          NULL},
  {test_ncm_fit_esmcmc_new_apes,    "apes/vkde/cauchy", NULL},
};

TestNcmFitEsmcmcFunc tests[TEST_NCM_FIT_ESMCMC_TESTS] =
{
  {test_ncm_fit_esmcmc_run,             "run",             NULL},
  {test_ncm_fit_esmcmc_run_exploration, "run/exploration", NULL},
};

gint
main (gint argc, gchar *argv[])
{
  gint i, j;

  ncm_cfg_init_full_ptr (&argc, &argv);
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_enable_gsl_err_handler ();
  /*g_test_set_nonfatal_assertions ();*/

  for (i = 0; i < TEST_NCM_FIT_ESMCMC_NWALKERS; i++)
  {
    for (j = 0; j < TEST_NCM_FIT_ESMCMC_TESTS; j++)
    {
      gchar *test_path = g_strdup_printf ("/ncm/fit/esmcmc/%s/%s", walkers[i].name, tests[j].name);

      g_test_add (test_path, TestNcmFitESMCMC, walkers[i].pdata, walkers[i].func, tests[j].func, &test_ncm_fit_esmcmc_free);
      g_free (test_path);
    }
  }

  g_test_add_func ("/ncm/fit/esmcmc/parity/serial_vs_mpi", &test_ncm_fit_esmcmc_parity_serial_vs_mpi);
  g_test_add_func ("/ncm/fit/esmcmc/parity/named_serial_vs_mpi", &test_ncm_fit_esmcmc_parity_named_serial_vs_mpi);
  g_test_add_func ("/ncm/fit/esmcmc/parity/apes_serial_vs_mpi", &test_ncm_fit_esmcmc_parity_apes_serial_vs_mpi);
  g_test_add_func ("/ncm/fit/esmcmc/parity/stats_serial_vs_mpi", &test_ncm_fit_esmcmc_parity_stats_serial_vs_mpi);

  g_test_run ();
}

void
test_ncm_fit_esmcmc_new_apes (TestNcmFitESMCMC *test, gconstpointer pdata)
{
  const gint dim                      = test->dim = g_test_rand_int_range (2, 4);
  const gint nwalkers                 = 100 * test->dim;
  NcmRNG *rng                         = ncm_rng_seeded_new (NULL, g_test_rand_int ());
  NcmDataGaussCovMVND *data_mvnd      = ncm_data_gauss_cov_mvnd_new_full (dim, 2.0e-2, 5.0e-2, 30.0, 1.0, 2.0, rng);
  NcmModelMVND *model_mvnd            = ncm_model_mvnd_new (dim);
  NcmDataset *dset                    = ncm_dataset_new_list (data_mvnd, NULL);
  NcmLikelihood *lh                   = ncm_likelihood_new (dset);
  NcmMSet *mset                       = ncm_mset_new (NCM_MODEL (model_mvnd), NULL, NULL);
  NcmMSetTransKernGauss *init_sampler = ncm_mset_trans_kern_gauss_new (0);

  NcmFitESMCMCWalkerAPES *apes;
  NcmFitESMCMC *esmcmc;
  NcmFit *fit;

  test->nrun_div = 1000;

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);

  fit = ncm_fit_factory (NCM_FIT_TYPE_GSL_MMS, "nmsimplex", lh, mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);

  ncm_fit_set_maxiter (fit, 10000000);
  apes = ncm_fit_esmcmc_walker_apes_new (nwalkers, ncm_mset_fparams_len (mset));

  {
    NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);

    ncm_fit_esmcmc_walker_apes_ref (apes);
    ncm_fit_esmcmc_walker_apes_free (apes);

    ncm_fit_esmcmc_walker_apes_set_over_smooth (apes, 1.01);
    g_assert_true (ncm_fit_esmcmc_walker_apes_get_over_smooth (apes) == 1.01);

    {
      NcmFitESMCMCWalkerAPES *apes0 = ncm_fit_esmcmc_walker_apes_ref (apes);

      ncm_fit_esmcmc_walker_apes_clear (&apes0);
      g_assert_true (apes0 == NULL);
    }

    {
      gchar *apes_ser               = ncm_serialize_to_string (ser, G_OBJECT (apes), TRUE);
      NcmFitESMCMCWalkerAPES *apes0 = NCM_FIT_ESMCMC_WALKER_APES (ncm_serialize_from_string (ser, apes_ser));

      g_assert_true (ncm_fit_esmcmc_walker_apes_get_uniform_weights (apes) == ncm_fit_esmcmc_walker_apes_get_uniform_weights (apes0));
      g_assert_true (ncm_fit_esmcmc_walker_apes_get_method (apes) == ncm_fit_esmcmc_walker_apes_get_method (apes0));
      g_assert_true (ncm_fit_esmcmc_walker_apes_get_k_type (apes) == ncm_fit_esmcmc_walker_apes_get_k_type (apes0));

      ncm_assert_cmpdouble_e (ncm_fit_esmcmc_walker_apes_get_over_smooth (apes), ==, ncm_fit_esmcmc_walker_apes_get_over_smooth (apes0), 1.0e-15, 0.0);

      ncm_fit_esmcmc_walker_apes_clear (&apes0);
      g_assert_true (apes0 == NULL);
      g_free (apes_ser);
    }

    {
      NcmStatsDist *sd0 = NULL;
      NcmStatsDist *sd1 = NULL;

      ncm_fit_esmcmc_walker_apes_peek_sds (apes, &sd0, &sd1);

      g_assert_true (NCM_IS_STATS_DIST (sd0));
      g_assert_true (NCM_IS_STATS_DIST (sd1));
    }

    ncm_serialize_free (ser);

    {
      const gchar *desc = ncm_fit_esmcmc_walker_desc (NCM_FIT_ESMCMC_WALKER (apes));

      g_assert_true (strlen (desc) > 0);
    }
  }

  esmcmc = ncm_fit_esmcmc_new (fit,
                               nwalkers,
                               NCM_MSET_TRANS_KERN (init_sampler),
                               NCM_FIT_ESMCMC_WALKER (apes),
                               NCM_FIT_RUN_MSGS_NONE);

  ncm_fit_esmcmc_set_rng (esmcmc, rng);
  _test_ncm_fit_esmcmc_mpi_set_file (test, esmcmc);
  ncm_fit_esmcmc_use_mpi (esmcmc, TRUE);

  ncm_fit_run_restart (fit, NCM_FIT_RUN_MSGS_NONE, 1.0e-1, 0.0, NULL, NULL);
  ncm_fit_fisher (fit);

  ncm_mset_trans_kern_set_mset (NCM_MSET_TRANS_KERN (init_sampler), mset);
  ncm_mset_trans_kern_set_prior_from_mset (NCM_MSET_TRANS_KERN (init_sampler));

  {
    NcmMatrix *cov = ncm_fit_get_covar (fit);

    ncm_mset_trans_kern_gauss_set_cov (init_sampler, cov);
    ncm_matrix_free (cov);
  }

  test->data_mvnd = ncm_data_gauss_cov_mvnd_ref (data_mvnd);
  test->esmcmc    = ncm_fit_esmcmc_ref (esmcmc);
  test->fit       = ncm_fit_ref (fit);
  test->rng       = rng;

  g_assert_true (NCM_IS_FIT (fit));

  ncm_data_gauss_cov_mvnd_clear (&data_mvnd);
  ncm_model_mvnd_clear (&model_mvnd);
  ncm_dataset_clear (&dset);
  ncm_likelihood_clear (&lh);
  ncm_mset_clear (&mset);
  ncm_mset_trans_kern_free (NCM_MSET_TRANS_KERN (init_sampler));
  ncm_fit_clear (&fit);
  ncm_fit_esmcmc_walker_free (NCM_FIT_ESMCMC_WALKER (apes));
  ncm_fit_esmcmc_clear (&esmcmc);
}

void
test_ncm_fit_esmcmc_new_stretch (TestNcmFitESMCMC *test, gconstpointer pdata)
{
  const gint dim                      = test->dim = g_test_rand_int_range (2, 4);
  const gint nwalkers                 = 10 * g_test_rand_int_range (2, 5);
  NcmRNG *rng                         = ncm_rng_seeded_new (NULL, g_test_rand_int ());
  NcmDataGaussCovMVND *data_mvnd      = ncm_data_gauss_cov_mvnd_new_full (dim, 1.0e-2, 2.0e-2, 30.0, 1.0, 2.0, rng);
  NcmModelMVND *model_mvnd            = ncm_model_mvnd_new (dim);
  NcmDataset *dset                    = ncm_dataset_new_list (data_mvnd, NULL);
  NcmLikelihood *lh                   = ncm_likelihood_new (dset);
  NcmMSet *mset                       = ncm_mset_new (NCM_MODEL (model_mvnd), NULL, NULL);
  NcmMSetTransKernGauss *init_sampler = ncm_mset_trans_kern_gauss_new (0);

  NcmFitESMCMCWalkerStretch *stretch;
  NcmFitESMCMC *esmcmc;
  NcmFit *fit;

  test->nrun_div = 1;

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);

  fit = ncm_fit_factory (NCM_FIT_TYPE_GSL_MMS, "nmsimplex", lh, mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  ncm_fit_set_maxiter (fit, 10000000);

  stretch = ncm_fit_esmcmc_walker_stretch_new (nwalkers, ncm_mset_fparams_len (mset));
  esmcmc  = ncm_fit_esmcmc_new (fit,
                                nwalkers,
                                NCM_MSET_TRANS_KERN (init_sampler),
                                NCM_FIT_ESMCMC_WALKER (stretch),
                                NCM_FIT_RUN_MSGS_NONE);

  ncm_fit_esmcmc_set_rng (esmcmc, rng);
  _test_ncm_fit_esmcmc_mpi_set_file (test, esmcmc);
  ncm_fit_esmcmc_set_use_threads (esmcmc, TRUE);
  ncm_fit_esmcmc_use_mpi (esmcmc, TRUE);

  ncm_mset_trans_kern_set_mset (NCM_MSET_TRANS_KERN (init_sampler), mset);
  ncm_mset_trans_kern_set_prior_from_mset (NCM_MSET_TRANS_KERN (init_sampler));
  ncm_mset_trans_kern_gauss_set_cov_from_rescale (init_sampler, 1.0e-2);

  test->data_mvnd = ncm_data_gauss_cov_mvnd_ref (data_mvnd);
  test->esmcmc    = ncm_fit_esmcmc_ref (esmcmc);
  test->fit       = ncm_fit_ref (fit);
  test->rng       = rng;

  g_assert_true (NCM_IS_FIT (fit));

  ncm_data_gauss_cov_mvnd_clear (&data_mvnd);
  ncm_model_mvnd_clear (&model_mvnd);
  ncm_dataset_clear (&dset);
  ncm_likelihood_clear (&lh);
  ncm_mset_clear (&mset);
  ncm_mset_trans_kern_free (NCM_MSET_TRANS_KERN (init_sampler));
  ncm_fit_clear (&fit);
  ncm_fit_esmcmc_walker_free (NCM_FIT_ESMCMC_WALKER (stretch));
  ncm_fit_esmcmc_clear (&esmcmc);
}

void
test_ncm_fit_esmcmc_run (TestNcmFitESMCMC *test, gconstpointer pdata)
{
  gint run = 100;

  ncm_fit_esmcmc_start_run (test->esmcmc, NULL);
  ncm_fit_esmcmc_run (test->esmcmc, run);
  ncm_fit_esmcmc_end_run (test->esmcmc);
}

void
test_ncm_fit_esmcmc_run_exploration (TestNcmFitESMCMC *test, gconstpointer pdata)
{
  NcmFitESMCMCWalker *walker = ncm_fit_esmcmc_peek_walker (test->esmcmc);

  if (!NCM_IS_FIT_ESMCMC_WALKER_APES (walker))
  {
    g_test_skip ("Exploration tests only for APES-Move walkers");

    return;
  }

  ncm_fit_esmcmc_walker_apes_set_exploration (NCM_FIT_ESMCMC_WALKER_APES (walker), 10);

  ncm_fit_esmcmc_start_run (test->esmcmc, NULL);
  ncm_fit_esmcmc_run (test->esmcmc, 100);
  ncm_fit_esmcmc_end_run (test->esmcmc);

  /* Trimmed at the constant break of -2ln(L), what the auto-trim of the sampler did. */
  {
    NcmMSetCatalog *mcat = ncm_fit_esmcmc_peek_catalog (test->esmcmc);
    const guint tc       = ncm_mset_catalog_calc_const_break (mcat, ncm_mset_catalog_get_m2lnp_var (mcat), NCM_FIT_RUN_MSGS_NONE);

    ncm_mset_catalog_trim (mcat, tc, 1);
  }

  {
    NcmMSetCatalog *mcat   = ncm_fit_esmcmc_peek_catalog (test->esmcmc);
    const gint m2lnL_index = ncm_mset_catalog_get_m2lnp_var (mcat);
    NcmMatrix *cov         = NULL;
    gdouble var_m2lnL;

    ncm_mset_catalog_get_full_covar (mcat, &cov);

    var_m2lnL = ncm_matrix_get (cov, m2lnL_index, m2lnL_index);

    ncm_assert_cmpdouble_e (var_m2lnL, ==, (2.0 * test->dim), 0.4, 0.0);
  }
}

/*
 * Fixed-seed scenario for parity-checking MPI vs. plain draw sequences;
 * worker ranks never reach here, diverted by ncm_cfg_init_full_ptr(). With
 * @named_data the data is a named instance of the sampler's serializer, as the
 * objects ncm_dataset_register_shared() registers are.
 */
static NcmMSetCatalog *
_test_ncm_fit_esmcmc_parity_run (gboolean use_mpi, gboolean named_data)
{
  const gint dim                      = 2;
  const gint nwalkers                 = 60;
  NcmRNG *rng                         = ncm_rng_seeded_new (NULL, 20260721);
  NcmDataGaussCovMVND *data_mvnd      = ncm_data_gauss_cov_mvnd_new_full (dim, 1.0e-2, 2.0e-2, 0.3, -1.0, 1.0, rng);
  NcmModelMVND *model_mvnd            = ncm_model_mvnd_new (dim);
  NcmDataset *dset                    = ncm_dataset_new_list (data_mvnd, NULL);
  NcmLikelihood *lh                   = ncm_likelihood_new (dset);
  NcmMSet *mset                       = ncm_mset_new (NCM_MODEL (model_mvnd), NULL, NULL);
  NcmMSetTransKernGauss *init_sampler = ncm_mset_trans_kern_gauss_new (0);
  NcmRNG *esmcmc_rng                  = ncm_rng_seeded_new (NULL, 20260721);
  NcmFitESMCMCWalkerStretch *stretch;
  NcmFit *fit;
  NcmFitESMCMC *esmcmc;
  NcmMSetCatalog *mcat;

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);

  fit     = ncm_fit_factory (NCM_FIT_TYPE_GSL_MMS, "nmsimplex", lh, mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  stretch = ncm_fit_esmcmc_walker_stretch_new (nwalkers, ncm_mset_fparams_len (mset));
  esmcmc  = ncm_fit_esmcmc_new (fit,
                                nwalkers,
                                NCM_MSET_TRANS_KERN (init_sampler),
                                NCM_FIT_ESMCMC_WALKER (stretch),
                                NCM_FIT_RUN_MSGS_NONE);

  ncm_fit_esmcmc_set_rng (esmcmc, esmcmc_rng);
  ncm_fit_esmcmc_set_use_threads (esmcmc, FALSE);
  ncm_fit_esmcmc_use_mpi (esmcmc, use_mpi);

  if (named_data)
    ncm_serialize_set (ncm_fit_esmcmc_peek_ser (esmcmc), data_mvnd, "test-named-data", FALSE);

  ncm_mset_trans_kern_set_mset (NCM_MSET_TRANS_KERN (init_sampler), mset);
  ncm_mset_trans_kern_set_prior_from_mset (NCM_MSET_TRANS_KERN (init_sampler));
  ncm_mset_trans_kern_gauss_set_cov_from_rescale (init_sampler, 1.0e-2);

  ncm_fit_esmcmc_start_run (esmcmc, NULL);
  ncm_fit_esmcmc_run (esmcmc, 5);
  ncm_fit_esmcmc_end_run (esmcmc);

  mcat = ncm_mset_catalog_ref (ncm_fit_esmcmc_peek_catalog (esmcmc));

  ncm_data_gauss_cov_mvnd_clear (&data_mvnd);
  ncm_model_mvnd_clear (&model_mvnd);
  ncm_dataset_clear (&dset);
  ncm_likelihood_clear (&lh);
  ncm_mset_clear (&mset);
  ncm_mset_trans_kern_free (NCM_MSET_TRANS_KERN (init_sampler));
  ncm_fit_clear (&fit);
  ncm_fit_esmcmc_walker_free (NCM_FIT_ESMCMC_WALKER (stretch));
  ncm_fit_esmcmc_clear (&esmcmc);
  ncm_rng_free (rng);

  return mcat;
}

/* Keeps the lines of the ensemble diagnostic summary, which depend on the step
 * statistics only, and drops the rest (timings). */
static void
_test_ncm_fit_esmcmc_capture_summary (const gchar *log_domain, GLogLevelFlags log_level, const gchar *message, gpointer user_data)
{
  GString *summary = user_data;

  if (g_str_has_prefix (message, "# log10 ") ||
      g_str_has_prefix (message, "# accept. prob:") ||
      g_str_has_prefix (message, "#                "))
    g_string_append (summary, message);
}

/* The stretch scenario of the parity test inside tight bounds, so that some proposals
 * fall outside them, at the full message level. */
static GString *
_test_ncm_fit_esmcmc_parity_stats_run (gboolean use_mpi, gdouble *offboard_ratio)
{
  const gint dim                      = 2;
  const gint nwalkers                 = 60;
  NcmRNG *rng                         = ncm_rng_seeded_new (NULL, 20260721);
  NcmDataGaussCovMVND *data_mvnd      = ncm_data_gauss_cov_mvnd_new_full (dim, 1.0e-2, 2.0e-2, 0.3, -1.0, 1.0, rng);
  NcmModelMVND *model_mvnd            = ncm_model_mvnd_new (dim);
  NcmDataset *dset                    = ncm_dataset_new_list (data_mvnd, NULL);
  NcmLikelihood *lh                   = ncm_likelihood_new (dset);
  NcmMSet *mset                       = ncm_mset_new (NCM_MODEL (model_mvnd), NULL, NULL);
  NcmMSetTransKernGauss *init_sampler = ncm_mset_trans_kern_gauss_new (0);
  NcmRNG *esmcmc_rng                  = ncm_rng_seeded_new (NULL, 20260721);
  NcmVector *y                        = ncm_data_gauss_cov_peek_mean (NCM_DATA_GAUSS_COV (data_mvnd));
  NcmMatrix *cov                      = ncm_data_gauss_cov_peek_cov (NCM_DATA_GAUSS_COV (data_mvnd));
  GString *summary                    = g_string_new (NULL);
  NcmFitESMCMCWalkerStretch *stretch;
  NcmFit *fit;
  NcmFitESMCMC *esmcmc;
  guint handler_id;
  gint i;

  for (i = 0; i < dim; i++)
  {
    const gdouble sigma = sqrt (ncm_matrix_get (cov, i, i));

    ncm_model_param_set_lower_bound (NCM_MODEL (model_mvnd), i, ncm_vector_get (y, i) - sigma);
    ncm_model_param_set_upper_bound (NCM_MODEL (model_mvnd), i, ncm_vector_get (y, i) + sigma);
    ncm_model_orig_param_set (NCM_MODEL (model_mvnd), i, ncm_vector_get (y, i));
  }

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);

  fit     = ncm_fit_factory (NCM_FIT_TYPE_GSL_MMS, "nmsimplex", lh, mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  stretch = ncm_fit_esmcmc_walker_stretch_new (nwalkers, ncm_mset_fparams_len (mset));
  esmcmc  = ncm_fit_esmcmc_new (fit,
                                nwalkers,
                                NCM_MSET_TRANS_KERN (init_sampler),
                                NCM_FIT_ESMCMC_WALKER (stretch),
                                NCM_FIT_RUN_MSGS_FULL);

  ncm_fit_esmcmc_set_rng (esmcmc, esmcmc_rng);
  ncm_fit_esmcmc_set_use_threads (esmcmc, FALSE);
  ncm_fit_esmcmc_use_mpi (esmcmc, use_mpi);

  ncm_mset_trans_kern_set_mset (NCM_MSET_TRANS_KERN (init_sampler), mset);
  ncm_mset_trans_kern_set_prior_from_mset (NCM_MSET_TRANS_KERN (init_sampler));
  ncm_mset_trans_kern_gauss_set_cov_from_rescale (init_sampler, 1.0e-1);

  handler_id = g_log_set_handler ("NUMCOSMO", G_LOG_LEVEL_MESSAGE, &_test_ncm_fit_esmcmc_capture_summary, summary);

  ncm_fit_esmcmc_start_run (esmcmc, NULL);
  ncm_fit_esmcmc_run (esmcmc, 5);
  ncm_fit_esmcmc_end_run (esmcmc);

  g_log_remove_handler ("NUMCOSMO", handler_id);

  offboard_ratio[0] = ncm_fit_esmcmc_get_offboard_ratio (esmcmc);

  ncm_data_gauss_cov_mvnd_clear (&data_mvnd);
  ncm_model_mvnd_clear (&model_mvnd);
  ncm_dataset_clear (&dset);
  ncm_likelihood_clear (&lh);
  ncm_mset_clear (&mset);
  ncm_mset_trans_kern_free (NCM_MSET_TRANS_KERN (init_sampler));
  ncm_fit_clear (&fit);
  ncm_fit_esmcmc_walker_free (NCM_FIT_ESMCMC_WALKER (stretch));
  ncm_fit_esmcmc_clear (&esmcmc);
  ncm_rng_free (rng);

  return summary;
}

void
test_ncm_fit_esmcmc_free (TestNcmFitESMCMC *test, gconstpointer pdata)
{
  NCM_TEST_FREE (ncm_fit_esmcmc_free, test->esmcmc);
  NCM_TEST_FREE (ncm_fit_free, test->fit);
  NCM_TEST_FREE (ncm_data_free, NCM_DATA (test->data_mvnd));
  NCM_TEST_FREE (ncm_rng_free, test->rng);

  if (test->filename != NULL)
  {
    g_unlink (test->filename);
    g_rmdir (test->tmp_dir);
  }

  g_clear_pointer (&test->filename, g_free);
  g_clear_pointer (&test->tmp_dir, g_free);
}

static void
_test_ncm_fit_esmcmc_parity_serial_vs_mpi (gboolean named_data)
{
  NcmMSetCatalog *mcat_serial = _test_ncm_fit_esmcmc_parity_run (FALSE, FALSE);
  NcmMSetCatalog *mcat_mpi    = _test_ncm_fit_esmcmc_parity_run (TRUE, named_data);
  const guint len             = ncm_mset_catalog_len (mcat_serial);
  const guint ncols           = ncm_mset_catalog_ncols (mcat_serial);
  guint i;

  g_assert_cmpuint (len, >, 0);
  g_assert_cmpuint (len, ==, ncm_mset_catalog_len (mcat_mpi));
  g_assert_cmpuint (ncols, ==, ncm_mset_catalog_ncols (mcat_mpi));

  for (i = 0; i < len; i++)
  {
    NcmVector *row_serial = ncm_mset_catalog_peek_row (mcat_serial, i);
    NcmVector *row_mpi    = ncm_mset_catalog_peek_row (mcat_mpi, i);
    guint j;

    for (j = 0; j < ncols; j++)
      g_assert_cmpfloat (ncm_vector_get (row_serial, j), ==, ncm_vector_get (row_mpi, j));
  }

  ncm_mset_catalog_clear (&mcat_serial);
  ncm_mset_catalog_clear (&mcat_mpi);
}

void
test_ncm_fit_esmcmc_parity_serial_vs_mpi (void)
{
  _test_ncm_fit_esmcmc_parity_serial_vs_mpi (FALSE);
}

/* The MPI chain equals the serial chain when the data is named in the sampler's serializer. */
void
test_ncm_fit_esmcmc_parity_named_serial_vs_mpi (void)
{
  _test_ncm_fit_esmcmc_parity_serial_vs_mpi (TRUE);
}

/* APES with the production configuration, MPI evaluation against serial. The proposal is
 * drawn on the master in both cases and each slave decides acceptance with the jump it
 * received, so the result does not depend on which slave answers first; the two must
 * agree to rounding on the first new ensemble. The threaded arm is checked against the
 * same serial reference in test_ncm_fit_esmcmc (OMP lane); this binary runs with
 * OMP_THREAD_LIMIT=1, where a threaded arm would only repeat the serial one. */
void
test_ncm_fit_esmcmc_parity_apes_serial_vs_mpi (void)
{
  NcmMSetCatalog *mcat_serial = test_ncm_fit_esmcmc_parity_apes_catalog (FALSE, FALSE);
  NcmMSetCatalog *mcat_mpi    = test_ncm_fit_esmcmc_parity_apes_catalog (FALSE, TRUE);

  test_ncm_fit_esmcmc_parity_compare (mcat_serial, mcat_mpi, 1.0e-12, 1.0e-14);

  ncm_mset_catalog_clear (&mcat_serial);
  ncm_mset_catalog_clear (&mcat_mpi);
}

/* The step statistics behind the diagnostic summary are those of the proposals that were
 * evaluated; serial and MPI runs from the same seed must report the same summary, with
 * proposals outside the bounds in the run. */
void
test_ncm_fit_esmcmc_parity_stats_serial_vs_mpi (void)
{
  gdouble offboard_serial = 0.0;
  gdouble offboard_mpi    = 0.0;
  GString *summary_serial = _test_ncm_fit_esmcmc_parity_stats_run (FALSE, &offboard_serial);
  GString *summary_mpi    = _test_ncm_fit_esmcmc_parity_stats_run (TRUE, &offboard_mpi);

  g_assert_cmpfloat (offboard_serial, >, 0.0);
  g_assert_cmpfloat (offboard_mpi, ==, offboard_serial);
  g_assert_cmpuint (summary_serial->len, >, 0);
  g_assert_cmpstr (summary_mpi->str, ==, summary_serial->str);

  g_string_free (summary_serial, TRUE);
  g_string_free (summary_mpi, TRUE);
}

