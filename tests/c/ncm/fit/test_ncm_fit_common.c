/***************************************************************************
 *            test_ncm_fit.c
 *
 *  Sun February 04 16:02:57 2018
 *  Copyright  2018  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Sandro Dias Pinto Vitenti 2018 <vitenti@uel.br>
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
 * Fixture and checks shared by every NcmFit algorithm; see test_ncm_fit_common.h.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>
#include "test_ncm_fit_common.h"

/*
 * The checks every algorithm runs, in the order they were registered before.
 * A table rather than a macro: the set is readable here, and greppable by name.
 */
typedef struct _TestNcmFitCase
{
  const gchar *suffix;

  void (*setup) (TestNcmFit *test, gconstpointer pdata);
  void (*func) (TestNcmFit *test, gconstpointer pdata);
} TestNcmFitCase;

void test_ncm_fit_free (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_new (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_new_empty (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_new_stall (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_new_badly_scaled (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_traps (TestNcmFit *test, gconstpointer pdata);

void test_ncm_fit_free (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_set_get (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_log_info (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_log_covar (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_m2lnL_val (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_ls_f_J (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_params_set_get (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_simple (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_m2lnL_v (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_badly_scaled (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_levmar_stop_reason (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_log_state_m2lnL_v (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_diff_dup_copy (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_dof (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_levmar_set_algo (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_gsl_ls_invalid_step (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_gsl_mm_set_algo (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_gsl_mms_set_algo (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_nlopt_set_algo (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_equality_constraints_two (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_covar_not_fit (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_get_sub_fit_none (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_full (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_grad_forward (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_grad_accurate (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_grad_wrong_type (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_empty (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_empty_free (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_maxiter (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_restart (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_restart_simple (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_restart_save (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_restart_save_file (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_run_likelihood_ratio (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_serialize (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_copy_new (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_sub_fit_wrong_fit (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_sub_fit_wrong_mset (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_sub_fit_wrong_param (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_sub_fit_run (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_sub_fit_run_stall (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_sub_fit_set (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_sub_fit_save_mset (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_equality_constraints (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_inequality_constraints (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_serialize_constraints (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_fisher_ls (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_fisher_obs (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_fisher_gauss (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_fisher_bias_gauss (TestNcmFit *test, gconstpointer pdata);
void test_ncm_fit_invalid_run (TestNcmFit *test, gconstpointer pdata);

static const TestNcmFitCase test_ncm_fit_cases[] = {
  { "/run",                    &test_ncm_fit_new, &test_ncm_fit_run },
  { "/run/simple",             &test_ncm_fit_new, &test_ncm_fit_run_simple },
  { "/run/m2lnL_v",            &test_ncm_fit_new, &test_ncm_fit_run_m2lnL_v },
  { "/run/badly_scaled",       &test_ncm_fit_new_badly_scaled, &test_ncm_fit_run_badly_scaled },
  { "/run/levmar_stop_reason", &test_ncm_fit_new_badly_scaled, &test_ncm_fit_run_levmar_stop_reason },
  { "/log_state/m2lnL_v",      &test_ncm_fit_new, &test_ncm_fit_log_state_m2lnL_v },
  { "/diff/dup_copy",          &test_ncm_fit_new, &test_ncm_fit_diff_dup_copy },
  { "/dof",                    &test_ncm_fit_new, &test_ncm_fit_dof },
  { "/levmar_set_algo",        &test_ncm_fit_new, &test_ncm_fit_levmar_set_algo },
  { "/gsl_ls_invalid_step",    &test_ncm_fit_new, &test_ncm_fit_gsl_ls_invalid_step },
  { "/gsl_mm_set_algo",        &test_ncm_fit_new, &test_ncm_fit_gsl_mm_set_algo },
  { "/gsl_mms_set_algo",       &test_ncm_fit_new, &test_ncm_fit_gsl_mms_set_algo },
  { "/nlopt_set_algo",         &test_ncm_fit_new, &test_ncm_fit_nlopt_set_algo },
  { "/covar/not_fit",          &test_ncm_fit_new, &test_ncm_fit_covar_not_fit },
  { "/sub_fit/none",           &test_ncm_fit_new, &test_ncm_fit_get_sub_fit_none },
  { "/run/full",               &test_ncm_fit_new, &test_ncm_fit_run_full },
  { "/set_get",                &test_ncm_fit_new, &test_ncm_fit_set_get },
  { "/log_info",               &test_ncm_fit_new, &test_ncm_fit_log_info },
  { "/log_covar",              &test_ncm_fit_new, &test_ncm_fit_log_covar },
  { "/m2lnL_val",              &test_ncm_fit_new, &test_ncm_fit_m2lnL_val },
  { "/ls_f_J",                 &test_ncm_fit_new, &test_ncm_fit_ls_f_J },
  { "/params/set_get",         &test_ncm_fit_new, &test_ncm_fit_params_set_get },
  { "/run/grad/forward",       &test_ncm_fit_new, &test_ncm_fit_run_grad_forward },
  { "/run/grad/accurate",      &test_ncm_fit_new, &test_ncm_fit_run_grad_accurate },
  { "/run/grad/wrong/type",    &test_ncm_fit_new, &test_ncm_fit_run_grad_wrong_type },
  { "/run/empty",              &test_ncm_fit_new_empty, &test_ncm_fit_run_empty },
  { "/run/empty/free",         &test_ncm_fit_new_empty, &test_ncm_fit_run_empty_free },
  { "/run/maxiter",            &test_ncm_fit_new, &test_ncm_fit_run_maxiter },
  { "/run/empty/restart",      &test_ncm_fit_new_empty, &test_ncm_fit_run_restart },
  { "/run/restart",            &test_ncm_fit_new, &test_ncm_fit_run_restart },
  { "/run/restart/simple",     &test_ncm_fit_new, &test_ncm_fit_run_restart_simple },
  { "/run/restart/save",       &test_ncm_fit_new, &test_ncm_fit_run_restart_save },
  { "/run/restart/save/file",  &test_ncm_fit_new, &test_ncm_fit_run_restart_save_file },
  { "/run/likelihood_ratio",   &test_ncm_fit_new, &test_ncm_fit_run_likelihood_ratio },
  { "/serialize",              &test_ncm_fit_new, &test_ncm_fit_serialize },
  { "/copy_new",               &test_ncm_fit_new, &test_ncm_fit_copy_new },
  { "/sub_fit/wrong/fit",      &test_ncm_fit_new, &test_ncm_fit_sub_fit_wrong_fit },
  { "/sub_fit/wrong/mset",     &test_ncm_fit_new, &test_ncm_fit_sub_fit_wrong_mset },
  { "/sub_fit/wrong/param",    &test_ncm_fit_new, &test_ncm_fit_sub_fit_wrong_param },
  { "/sub_fit/run",            &test_ncm_fit_new, &test_ncm_fit_sub_fit_run },
  { "/sub_fit/run/stall",      &test_ncm_fit_new_stall, &test_ncm_fit_sub_fit_run_stall },
  { "/sub_fit/set",            &test_ncm_fit_new, &test_ncm_fit_sub_fit_set },
  { "/sub_fit/save_mset",      &test_ncm_fit_new, &test_ncm_fit_sub_fit_save_mset },
  { "/constraints/equality",   &test_ncm_fit_new, &test_ncm_fit_equality_constraints },
  { "/constraints/equality/two", &test_ncm_fit_new, &test_ncm_fit_equality_constraints_two },
  { "/constraints/inequality", &test_ncm_fit_new, &test_ncm_fit_inequality_constraints },
  { "/serialize/constraints",  &test_ncm_fit_new, &test_ncm_fit_serialize_constraints },
  { "/fisher/ls",              &test_ncm_fit_new, &test_ncm_fit_fisher_ls },
  { "/fisher/obs",             &test_ncm_fit_new, &test_ncm_fit_fisher_obs },
  { "/fisher/gauss",           &test_ncm_fit_new, &test_ncm_fit_fisher_gauss },
  { "/fisher_bias/gauss",      &test_ncm_fit_new, &test_ncm_fit_fisher_bias_gauss },
  { "/traps",                  &test_ncm_fit_new, &test_ncm_fit_traps },
  { "/invalid/run/subprocess", &test_ncm_fit_new, &test_ncm_fit_invalid_run },
};

static gdouble _test_ncm_fit_x0_max = 0.0;

gint
test_ncm_fit_main (gint argc, gchar *argv[], const TestNcmFitAlgo *algo)
{
  guint i;

  g_test_init (&argc, &argv, NULL);

  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  for (i = 0; i < G_N_ELEMENTS (test_ncm_fit_cases); i++)
  {
    gchar *path = g_strdup_printf ("/ncm/fit/%s/%s%s", algo->lib, algo->algo,
                                   test_ncm_fit_cases[i].suffix);

    g_test_add (path, TestNcmFit, algo,
                test_ncm_fit_cases[i].setup,
                test_ncm_fit_cases[i].func,
                &test_ncm_fit_free);

    g_free (path);
  }

  return g_test_run ();
}

static void _test_ncm_fit_new_dim_seed (TestNcmFit *test, gconstpointer pdata, NcmParamType ptype, const gint dim, const gulong seed);

static void
_test_ncm_fit_new_dim (TestNcmFit *test, gconstpointer pdata, NcmParamType ptype, const gint dim)
{
  _test_ncm_fit_new_dim_seed (test, pdata, ptype, dim, g_test_rand_int ());
}

/*
 * Build the fit the descriptor names, on data drawn with @seed. This was TESTS_NCM_NEW,
 * which emitted one of these per algorithm only to give each a distinct symbol; the
 * descriptor arrives as fixture data, so one function does for all of them.
 */
static void
_test_ncm_fit_new_dim_seed (TestNcmFit *test, gconstpointer pdata, NcmParamType ptype, const gint dim, const gulong seed)
{
  const TestNcmFitAlgo *algo     = pdata;
  NcmRNG *rng                    = ncm_rng_seeded_new (NULL, seed);
  NcmDataGaussCovMVND *data_mvnd = ncm_data_gauss_cov_mvnd_new_full (dim, 1.0e-2, 1.0e0, 50.0, -1.0, 1.0, rng);
  NcmModelMVND *model_mvnd       = ncm_model_mvnd_new (dim);
  NcmDataset *dset               = ncm_dataset_new_list (data_mvnd, NULL);
  NcmLikelihood *lh              = ncm_likelihood_new (dset);
  NcmMSet *mset                  = ncm_mset_new (NCM_MODEL (model_mvnd), NULL, NULL);
  NcmFit *fit;

  ncm_mset_param_set_all_ftype (mset, ptype);

  /* ncm_fit_factory takes a non-const name; the descriptor is const because nothing
   * here owns or modifies it. */
  fit = ncm_fit_factory (algo->fit_type, (gchar *) algo->algo_str, lh, mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  ncm_fit_set_maxiter (fit, algo->max_iter);

  test->data_mvnd = ncm_data_gauss_cov_mvnd_ref (data_mvnd);
  test->fit       = ncm_fit_ref (fit);
  test->rng       = rng;

  g_assert_true (NCM_IS_FIT (fit));

  ncm_data_gauss_cov_mvnd_clear (&data_mvnd);
  ncm_model_mvnd_clear (&model_mvnd);
  ncm_dataset_clear (&dset);
  ncm_likelihood_clear (&lh);
  ncm_mset_clear (&mset);
  ncm_fit_clear (&fit);
}

static void
_test_ncm_fit_new (TestNcmFit *test, gconstpointer pdata, NcmParamType ptype)
{
  const TestNcmFitAlgo *algo = pdata;

  _test_ncm_fit_new_dim (test, pdata, ptype, g_test_rand_int_range (1, algo->max_dim));
}

void
test_ncm_fit_new (TestNcmFit *test, gconstpointer pdata)
{
  const TestNcmFitAlgo *algo = pdata;

  _test_ncm_fit_new (test, pdata, NCM_PARAM_TYPE_FREE);

  g_assert_true (G_TYPE_CHECK_INSTANCE_TYPE (test->fit, algo->fit_gtype ()));
}

void
test_ncm_fit_new_empty (TestNcmFit *test, gconstpointer pdata)
{
  _test_ncm_fit_new (test, pdata, NCM_PARAM_TYPE_FIXED);
}

/* The data of dimension 11 drawn with the seed 1003993061, see test_ncm_fit_sub_fit_run_stall(). */
void
test_ncm_fit_new_stall (TestNcmFit *test, gconstpointer pdata)
{
  _test_ncm_fit_new_dim_seed (test, pdata, NCM_PARAM_TYPE_FREE, 11, 1003993061);
}

/*
 * Rosenbrock beside a one-dimensional MVND whose mean is 1e5, started at that mean:
 * the parameter vector has norm 1e5 while the Rosenbrock steps from (-1.2, 1) are of
 * order 1 or smaller.
 */
void
test_ncm_fit_new_badly_scaled (TestNcmFit *test, gconstpointer pdata)
{
  const TestNcmFitAlgo *algo     = pdata;
  NcmRNG *rng                    = ncm_rng_seeded_new (NULL, g_test_rand_int ());
  NcmDataGaussCovMVND *data_mvnd = ncm_data_gauss_cov_mvnd_new_full (1, 1.0, 2.0, 1.0, 1.0e5, 1.0e5, rng);
  NcmModelMVND *model_mvnd       = ncm_model_mvnd_new (1);
  NcmDataRosenbrock *drb         = ncm_data_rosenbrock_new ();
  NcmModelRosenbrock *mrb        = ncm_model_rosenbrock_new ();
  NcmDataset *dset               = ncm_dataset_new_list (data_mvnd, drb, NULL);
  NcmLikelihood *lh              = ncm_likelihood_new (dset);
  NcmMSet *mset                  = ncm_mset_new (NCM_MODEL (model_mvnd), NULL, NCM_MODEL (mrb), NULL);
  NcmFit *fit;

  ncm_model_param_set_lower_bound (NCM_MODEL (model_mvnd), 0, -1.0e6);
  ncm_model_param_set_upper_bound (NCM_MODEL (model_mvnd), 0, 1.0e6);
  ncm_model_param_set (NCM_MODEL (model_mvnd), 0, ncm_vector_get (ncm_data_gauss_cov_mvnd_peek_mean (data_mvnd), 0));
  ncm_model_param_set (NCM_MODEL (mrb), NCM_MODEL_ROSENBROCK_X1, -1.2);
  ncm_model_param_set (NCM_MODEL (mrb), NCM_MODEL_ROSENBROCK_X2, 1.0);
  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);

  fit = ncm_fit_factory (algo->fit_type, (gchar *) algo->algo_str, lh, mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  ncm_fit_set_maxiter (fit, algo->max_iter);

  test->data_mvnd = ncm_data_gauss_cov_mvnd_ref (data_mvnd);
  test->fit       = ncm_fit_ref (fit);
  test->rng       = rng;

  ncm_data_gauss_cov_mvnd_clear (&data_mvnd);
  ncm_model_mvnd_clear (&model_mvnd);
  ncm_data_rosenbrock_free (drb);
  ncm_model_rosenbrock_free (mrb);
  ncm_dataset_clear (&dset);
  ncm_likelihood_clear (&lh);
  ncm_mset_clear (&mset);
  ncm_fit_clear (&fit);
}

void
test_ncm_fit_traps (TestNcmFit *test, gconstpointer pdata)
{
  const TestNcmFitAlgo *algo = pdata;
  gchar *path                = g_strdup_printf ("/ncm/fit/%s/%s/invalid/run/subprocess", algo->lib, algo->algo);

  g_test_trap_subprocess (path, 0, 0);
  g_test_trap_assert_failed ();

  g_free (path);
}

void
test_ncm_fit_set_get (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit                 = test->fit;
  const guint maxiter         = g_test_rand_int_range (1, 1000);
  const gdouble m2lnL_abstol  = g_test_rand_double_range (1.0e-6, 1.0e-3);
  const gdouble m2lnL_reltol  = g_test_rand_double_range (1.0e-6, 1.0e-3);
  const gdouble params_reltol = g_test_rand_double_range (1.0e-6, 1.0e-3);

  ncm_fit_set_maxiter (fit, maxiter);
  g_assert_true (ncm_fit_get_maxiter (fit) == maxiter);

  ncm_fit_set_m2lnL_abstol (fit, m2lnL_abstol);
  g_assert_true (ncm_fit_get_m2lnL_abstol (fit) == m2lnL_abstol);

  ncm_fit_set_m2lnL_reltol (fit, m2lnL_reltol);
  g_assert_true (ncm_fit_get_m2lnL_reltol (fit) == m2lnL_reltol);

  ncm_fit_set_params_reltol (fit, params_reltol);
  g_assert_true (ncm_fit_get_params_reltol (fit) == params_reltol);

  ncm_fit_set_messages (fit, NCM_FIT_RUN_MSGS_NONE);
  g_assert_true (ncm_fit_get_messages (fit) == NCM_FIT_RUN_MSGS_NONE);

  ncm_fit_set_messages (fit, NCM_FIT_RUN_MSGS_SIMPLE);
  g_assert_true (ncm_fit_get_messages (fit) == NCM_FIT_RUN_MSGS_SIMPLE);

  ncm_fit_set_messages (fit, NCM_FIT_RUN_MSGS_FULL);
  g_assert_true (ncm_fit_get_messages (fit) == NCM_FIT_RUN_MSGS_FULL);

  ncm_fit_set_grad_type (fit, NCM_FIT_GRAD_NUMDIFF_FORWARD);
  g_assert_true (ncm_fit_get_grad_type (fit) == NCM_FIT_GRAD_NUMDIFF_FORWARD);

  ncm_fit_set_grad_type (fit, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  g_assert_true (ncm_fit_get_grad_type (fit) == NCM_FIT_GRAD_NUMDIFF_CENTRAL);

  ncm_fit_set_grad_type (fit, NCM_FIT_GRAD_NUMDIFF_ACCURATE);
  g_assert_true (ncm_fit_get_grad_type (fit) == NCM_FIT_GRAD_NUMDIFF_ACCURATE);

  if (NCM_IS_FIT_LEVMAR (fit) || NCM_IS_FIT_GSL_LS (fit))
    g_assert_true (ncm_fit_is_least_squares (fit));
  else
    g_assert_false (ncm_fit_is_least_squares (fit));

  g_assert_true (NCM_IS_MSET (ncm_fit_peek_mset (fit)));
  g_assert_true (NCM_IS_FIT_STATE (ncm_fit_peek_state (fit)));
  g_assert_true (NCM_IS_LIKELIHOOD (ncm_fit_peek_likelihood (fit)));
  g_assert_true (NCM_IS_DIFF (ncm_fit_peek_diff (fit)));
}

void
test_ncm_fit_params_set_get (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit             = test->fit;
  NcmMSet *mset           = ncm_fit_peek_mset (fit);
  const gdouble x0        = g_test_rand_double_range (-1.0, 1.0);
  const guint fparams_len = ncm_mset_fparam_len (mset);

  ncm_fit_params_set (fit, 0, x0);
  g_assert_true (ncm_mset_fparam_get (mset, 0) == x0);

  /* Testing setting vector */
  {
    NcmVector *x_vec = ncm_vector_new (fparams_len);
    guint i;

    for (i = 0; i < fparams_len; i++)
      ncm_vector_set (x_vec, i, g_test_rand_double_range (-1.0, 1.0));

    ncm_fit_params_set_vector (fit, x_vec);

    for (i = 0; i < fparams_len; i++)
      g_assert_true (ncm_mset_fparam_get (mset, i) == ncm_vector_get (x_vec, i));
  }

  /* Testing setting vector with offset */
  {
    guint offset     = g_test_rand_int_range (1, 10);
    NcmVector *x_vec = ncm_vector_new (fparams_len + offset);
    guint i;

    for (i = 0; i < fparams_len + offset; i++)
      ncm_vector_set (x_vec, i, g_test_rand_double_range (-1.0, 1.0));

    ncm_fit_params_set_vector_offset (fit, x_vec, offset);

    for (i = 0; i < fparams_len; i++)
      g_assert_true (ncm_mset_fparam_get (mset, i) == ncm_vector_get (x_vec, i + offset));
  }

  /* Testing setting array */
  {
    GArray *x_array = g_array_new (FALSE, FALSE, sizeof (gdouble));
    guint i;

    g_array_set_size (x_array, fparams_len);

    for (i = 0; i < fparams_len; i++)
      g_array_index (x_array, gdouble, i) = g_test_rand_double_range (-1.0, 1.0);

    ncm_fit_params_set_array (fit, (gdouble *) x_array->data);

    for (i = 0; i < fparams_len; i++)
      g_assert_true (ncm_mset_fparam_get (mset, i) == g_array_index (x_array, gdouble, i));
  }

  /* Testing setting gsl_vector */
  {
    NcmVector *x_vec = ncm_vector_new (fparams_len);
    guint i;

    for (i = 0; i < fparams_len; i++)
      ncm_vector_set (x_vec, i, g_test_rand_double_range (-1.0, 1.0));

    ncm_fit_params_set_gsl_vector (fit, ncm_vector_gsl (x_vec));

    for (i = 0; i < fparams_len; i++)
      g_assert_true (ncm_mset_fparam_get (mset, i) == ncm_vector_get (x_vec, i));
  }
}

void
test_ncm_fit_log_info (TestNcmFit *test, gconstpointer pdata)
{
  if (g_test_subprocess ())
  {
    NcmFit *fit = test->fit;

    ncm_fit_log_info (fit);

    return;
  }

  /* Reruns this same test in a subprocess */
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_passed ();
  g_test_trap_assert_stdout ("*Data used*Model parameters*");
}

void
test_ncm_fit_log_covar (TestNcmFit *test, gconstpointer pdata)
{
  if (g_test_subprocess ())
  {
    NcmFit *fit = test->fit;

    ncm_fit_run_restart (fit, NCM_FIT_RUN_MSGS_NONE, 1.0e-3, 0.0, NULL, NULL);
    ncm_fit_obs_fisher (fit);
    ncm_fit_log_covar (fit);

    return;
  }

  /* Reruns this same test in a subprocess */
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_passed ();
  g_test_trap_assert_stdout ("*NcmMSet parameters covariance matrix*");
}

void
test_ncm_fit_m2lnL_val (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;
  gdouble m2lnL_val, data_m2lnL_val, priors_m2lnL_val;

  ncm_fit_data_m2lnL_val (fit, &data_m2lnL_val);
  ncm_fit_priors_m2lnL_val (fit, &priors_m2lnL_val);
  ncm_fit_m2lnL_val (fit, &m2lnL_val);

  ncm_assert_cmpdouble_e (m2lnL_val, ==, data_m2lnL_val + priors_m2lnL_val, 1.0e-15, 0.0);
}

void
test_ncm_fit_ls_f_J (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  if (ncm_fit_is_least_squares (fit))
  {
    NcmFitState *fstate         = ncm_fit_peek_state (fit);
    const guint data_len        = ncm_fit_state_get_data_len (fstate);
    const guint fparams_len     = ncm_fit_state_get_fparam_len (fstate);
    NcmVector *f1               = ncm_vector_new (data_len);
    NcmVector *f2               = ncm_vector_new (data_len);
    NcmMatrix *J1               = ncm_matrix_new (data_len, fparams_len);
    NcmMatrix *J2               = ncm_matrix_new (data_len, fparams_len);
    NcmFitGradType grad_type[3] = {
      NCM_FIT_GRAD_NUMDIFF_FORWARD,
      NCM_FIT_GRAD_NUMDIFF_CENTRAL,
      NCM_FIT_GRAD_NUMDIFF_ACCURATE
    };
    guint i;

    for (i = 0; i < sizeof (grad_type) / sizeof (NcmFitGradType); i++)
    {
      ncm_fit_set_grad_type (fit, grad_type[i]);

      ncm_fit_ls_f_J (fit, f1, J1);
      ncm_fit_ls_f (fit, f2);
      ncm_fit_ls_J (fit, J2);

      g_assert_cmpint (ncm_vector_cmp2 (f1, f2, 1.0e-15, 0.0), ==, 0);
      g_assert_cmpfloat (ncm_matrix_cmp (J1, J2, 0.0), <, 1.0e-15);
    }
  }
  else
  {
    g_test_skip ("Fit is not a least squares fit");
  }
}

static void
_test_ncm_fit_assert_best_fit (TestNcmFit *test)
{
  NcmMSet *mset   = ncm_fit_peek_mset (test->fit);
  NcmModel *model = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
  NcmVector *ym   = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);
  NcmVector *y    = ncm_data_gauss_cov_mvnd_peek_mean (test->data_mvnd);
  guint i;

  for (i = 0; i < ncm_vector_len (y); i++)
    ncm_assert_cmpdouble_e (ncm_vector_get (y, i), ==, ncm_vector_get (ym, i), 5.0e-2, 5.0e-2);

  ncm_vector_free (ym);
}

void
test_ncm_fit_run (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  _test_ncm_fit_assert_best_fit (test);
}

void
test_ncm_fit_dof (TestNcmFit *test, gconstpointer pdata)
{
  /* Each prior adds one degree of freedom, and a run (which resets the state) keeps it. */
  NcmFit *fit            = test->fit;
  NcmMSet *mset          = ncm_fit_peek_mset (fit);
  NcmLikelihood *lh      = ncm_fit_peek_likelihood (fit);
  NcmModel *model        = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
  NcmPriorGaussParam *p0 = ncm_prior_gauss_param_new (model, 0, 0.0, 10.0);
  NcmPriorGaussParam *p1 = ncm_prior_gauss_param_new (model, 0, 0.5, 20.0);
  gint dof;

  ncm_likelihood_priors_take (lh, NCM_PRIOR (p0));
  ncm_likelihood_priors_take (lh, NCM_PRIOR (p1));
  ncm_fit_reset (fit);

  dof = ncm_dataset_get_dof (ncm_likelihood_peek_dataset (lh)) + 2 - (gint) ncm_mset_fparam_len (mset);

  g_assert_cmpint (ncm_fit_state_get_dof (ncm_fit_peek_state (fit)), ==, dof);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  g_assert_cmpint (ncm_fit_state_get_dof (ncm_fit_peek_state (fit)), ==, dof);
}

void
test_ncm_fit_levmar_set_algo (TestNcmFit *test, gconstpointer pdata)
{
  /* Levmar only: ncm_fit_levmar_set_algo() switches the algorithm, and the fit still runs. */
  NcmFit *fit = test->fit;
  NcmFitLevmarAlgos algo, other;

  if (!NCM_IS_FIT_LEVMAR (fit))
    return;

  g_object_get (fit, "algorithm", &algo, NULL);
  other = (algo == NCM_FIT_LEVMAR_DIF) ? NCM_FIT_LEVMAR_DER : NCM_FIT_LEVMAR_DIF;

  ncm_fit_levmar_set_algo (NCM_FIT_LEVMAR (fit), other);
  g_object_get (fit, "algorithm", &algo, NULL);
  g_assert_cmpint (algo, ==, other);

  g_assert_true (ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE));
}

void
test_ncm_fit_gsl_mm_set_algo (TestNcmFit *test, gconstpointer pdata)
{
  /* GSL multidimensional minimization only: after ncm_fit_gsl_mm_set_algo() the
   * description names the new algorithm, and the fit still runs. */
  NcmFit *fit = test->fit;
  NcmFitGSLMMAlgos algo, other;

  if (!NCM_IS_FIT_GSL_MM (fit))
    return;

  g_object_get (fit, "algorithm", &algo, NULL);
  other = (algo == NCM_FIT_GSL_MM_VECTOR_BFGS2) ? NCM_FIT_GSL_MM_CONJUGATE_FR : NCM_FIT_GSL_MM_VECTOR_BFGS2;

  g_assert_nonnull (ncm_fit_get_desc (fit));
  ncm_fit_gsl_mm_set_algo (NCM_FIT_GSL_MM (fit), other);
  g_object_get (fit, "algorithm", &algo, NULL);
  g_assert_cmpint (algo, ==, other);
  g_assert_true (g_str_has_suffix (ncm_fit_get_desc (fit), (other == NCM_FIT_GSL_MM_VECTOR_BFGS2) ? ":vector_bfgs2" : ":conjugate_fr"));

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  _test_ncm_fit_assert_best_fit (test);
}

void
test_ncm_fit_gsl_mms_set_algo (TestNcmFit *test, gconstpointer pdata)
{
  /* GSL simplex minimization only: after ncm_fit_gsl_mms_set_algo() the description
   * names the new algorithm, and the fit still runs. */
  NcmFit *fit = test->fit;
  NcmFitGSLMMSAlgos algo, other;

  if (!NCM_IS_FIT_GSL_MMS (fit))
    return;

  g_object_get (fit, "algorithm", &algo, NULL);
  other = (algo == NCM_FIT_GSL_MMS_NMSIMPLEX2) ? NCM_FIT_GSL_MMS_NMSIMPLEX : NCM_FIT_GSL_MMS_NMSIMPLEX2;

  g_assert_nonnull (ncm_fit_get_desc (fit));
  ncm_fit_gsl_mms_set_algo (NCM_FIT_GSL_MMS (fit), other);
  g_object_get (fit, "algorithm", &algo, NULL);
  g_assert_cmpint (algo, ==, other);
  g_assert_true (g_str_has_suffix (ncm_fit_get_desc (fit), (other == NCM_FIT_GSL_MMS_NMSIMPLEX2) ? ":nmsimplex2" : ":nmsimplex"));

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  _test_ncm_fit_assert_best_fit (test);
}

void
test_ncm_fit_nlopt_set_algo (TestNcmFit *test, gconstpointer pdata)
{
  /* NLopt only: the description follows the algorithms, and a reset for a new number
   * of free parameters keeps the algorithm and the local one. */
  NcmFit *fit   = test->fit;
  NcmMSet *mset = ncm_fit_peek_mset (fit);
  NcmFitNloptAlgorithm algo, local_algo;

  if (!NCM_IS_FIT_NLOPT (fit))
    return;

  ncm_fit_nlopt_set_algo (NCM_FIT_NLOPT (fit), NCM_FIT_NLOPT_LN_NELDERMEAD);
  g_assert_cmpstr (ncm_fit_get_desc (fit), ==, "NLOpt:ln-neldermead");

  ncm_fit_nlopt_set_algo (NCM_FIT_NLOPT (fit), NCM_FIT_NLOPT_GN_CRS2_LM);
  ncm_fit_nlopt_set_local_algo (NCM_FIT_NLOPT (fit), NCM_FIT_NLOPT_LN_BOBYQA);
  g_assert_cmpstr (ncm_fit_get_desc (fit), ==, "NLOpt:gn-crs2-lm:ln-bobyqa");

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FIXED);
  ncm_fit_reset (fit);
  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);
  ncm_fit_reset (fit);

  g_object_get (fit, "algorithm", &algo, "local-algorithm", &local_algo, NULL);
  g_assert_cmpint (algo, ==, NCM_FIT_NLOPT_GN_CRS2_LM);
  g_assert_cmpint (local_algo, ==, NCM_FIT_NLOPT_LN_BOBYQA);
  g_assert_cmpstr (ncm_fit_get_desc (fit), ==, "NLOpt:gn-crs2-lm:ln-bobyqa");
}

static gboolean
_test_ncm_fit_valid_x0 (NcmModel *model)
{
  return ncm_model_orig_param_get (model, 0) <= _test_ncm_fit_x0_max;
}

void
test_ncm_fit_gsl_ls_invalid_step (TestNcmFit *test, gconstpointer pdata)
{
  /*
   * GSL least squares only: a trial step to parameters the model reports invalid is
   * rejected, so a run whose minimum lies beyond x0_max ends valid, next to x0_max
   * within the step tolerance. The test replaces the MVND valid method for its
   * duration.
   */
  NcmFit *fit          = test->fit;
  NcmMSet *mset        = ncm_fit_peek_mset (fit);
  NcmModel *model      = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
  NcmModelClass *klass = NCM_MODEL_GET_CLASS (model);
  NcmVector *y         = ncm_data_gauss_cov_mvnd_peek_mean (test->data_mvnd);

  gboolean (*valid) (NcmModel *model) = klass->valid;

  if (!NCM_IS_FIT_GSL_LS (fit))
    return;

  _test_ncm_fit_x0_max = ncm_vector_get (y, 0) - 0.2;
  ncm_model_orig_param_set (model, 0, _test_ncm_fit_x0_max - 0.3);
  klass->valid = &_test_ncm_fit_valid_x0;

  /* The messages go to stderr, out of the TAP stream, and report the solver status on failure */
  ncm_cfg_set_logstream (stderr);
  g_assert_true (ncm_fit_run (fit, NCM_FIT_RUN_MSGS_SIMPLE));
  ncm_cfg_set_logstream (stdout);
  g_assert_cmpfloat (ncm_model_orig_param_get (model, 0), <=, _test_ncm_fit_x0_max);
  g_assert_cmpfloat (ncm_model_orig_param_get (model, 0), >=, _test_ncm_fit_x0_max - 10.0 * ncm_fit_get_params_reltol (fit));

  klass->valid = valid;
}

void
test_ncm_fit_covar_not_fit (TestNcmFit *test, gconstpointer pdata)
{
  /*
   * The covariance with a parameter that was not fit aborts, whichever of the two it is.
   * The child builds its own two-parameter fit: it does not share the parent's seed, so
   * the fixture's random dimension could be one there.
   */
  const NcmModelID mid = ncm_model_mvnd_id ();

  if (g_test_subprocess ())
  {
    const gchar *which = g_getenv ("TEST_NCM_FIT_COVAR");
    const guint dim    = 2;
    TestNcmFit test2;
    NcmFit *fit;
    NcmMSet *mset;

    _test_ncm_fit_new_dim (&test2, pdata, NCM_PARAM_TYPE_FREE, dim);
    fit  = test2.fit;
    mset = ncm_fit_peek_mset (fit);

    ncm_mset_param_set_ftype (mset, mid, dim - 1, NCM_PARAM_TYPE_FIXED);
    ncm_mset_prepare_fparam_map (mset);
    ncm_fit_reset (fit);
    ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
    ncm_fit_obs_fisher (fit);

    if (g_str_equal (which, "cov"))
      ncm_fit_covar_cov (fit, mid, 0, mid, dim - 1);
    else
      ncm_fit_covar_cor (fit, mid, 0, mid, dim - 1);

    return;
  }

  g_setenv ("TEST_NCM_FIT_COVAR", "cov", TRUE);
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*ncm_fit_covar_cov: parameters * were not both fit*");

  g_setenv ("TEST_NCM_FIT_COVAR", "cor", TRUE);
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*ncm_fit_covar_cor: parameters * were not both fit*");

  g_unsetenv ("TEST_NCM_FIT_COVAR");
}

void
test_ncm_fit_get_sub_fit_none (TestNcmFit *test, gconstpointer pdata)
{
  g_assert_false (ncm_fit_has_sub_fit (test->fit));
  g_assert_null (ncm_fit_get_sub_fit (test->fit));
}

void
test_ncm_fit_run_simple (TestNcmFit *test, gconstpointer pdata)
{
  if (g_test_subprocess ())
  {
    NcmFit *fit = test->fit;

    ncm_fit_run (fit, NCM_FIT_RUN_MSGS_SIMPLE);
    ncm_fit_run (fit, NCM_FIT_RUN_MSGS_SIMPLE);

    {
      NcmMSet *mset   = ncm_fit_peek_mset (fit);
      NcmModel *model = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
      NcmVector *ym   = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);
      NcmVector *y    = ncm_data_gauss_cov_mvnd_peek_mean (test->data_mvnd);
      guint i;

      for (i = 0; i < ncm_vector_len (y); i++)
      {
        ncm_assert_cmpdouble_e (ncm_vector_get (y, i), ==, ncm_vector_get (ym, i), 5.0e-2, 5.0e-2);

        /*
         *  printf ("[%4d] % 22.15g % 22.15g %e\n", i,
         *       ncm_vector_get (y, i),
         *       ncm_vector_get (ym, i),
         *       fabs (ncm_vector_get (y, i) / ncm_vector_get (ym, i) - 1.0));
         */
      }
    }

    return;
  }

  /* Reruns this same test in a subprocess */
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_passed ();
  g_test_trap_assert_stdout ("*Minimum found with precision*");
}

void
test_ncm_fit_run_full (TestNcmFit *test, gconstpointer pdata)
{
  if (g_test_subprocess ())
  {
    NcmFit *fit = test->fit;

    ncm_fit_run (fit, NCM_FIT_RUN_MSGS_FULL);
    ncm_fit_run (fit, NCM_FIT_RUN_MSGS_FULL);

    {
      NcmMSet *mset   = ncm_fit_peek_mset (fit);
      NcmModel *model = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
      NcmVector *ym   = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);
      NcmVector *y    = ncm_data_gauss_cov_mvnd_peek_mean (test->data_mvnd);
      guint i;

      for (i = 0; i < ncm_vector_len (y); i++)
      {
        ncm_assert_cmpdouble_e (ncm_vector_get (y, i), ==, ncm_vector_get (ym, i), 5.0e-2, 5.0e-2);

        /*
         *  printf ("[%4d] % 22.15g % 22.15g %e\n", i,
         *       ncm_vector_get (y, i),
         *       ncm_vector_get (ym, i),
         *       fabs (ncm_vector_get (y, i) / ncm_vector_get (ym, i) - 1.0));
         */
      }
    }

    return;
  }

  /* Reruns this same test in a subprocess */
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_passed ();
  g_test_trap_assert_stdout ("*Minimum found with precision*");
}

void
test_ncm_fit_run_grad_forward (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  ncm_fit_set_grad_type (fit, NCM_FIT_GRAD_NUMDIFF_FORWARD);
  g_assert_true (ncm_fit_get_grad_type (fit) == NCM_FIT_GRAD_NUMDIFF_FORWARD);

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  {
    NcmMSet *mset   = ncm_fit_peek_mset (fit);
    NcmModel *model = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
    NcmVector *ym   = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);
    NcmVector *y    = ncm_data_gauss_cov_mvnd_peek_mean (test->data_mvnd);
    guint i;

    for (i = 0; i < ncm_vector_len (y); i++)
    {
      ncm_assert_cmpdouble_e (ncm_vector_get (y, i), ==, ncm_vector_get (ym, i), 5.0e-2, 5.0e-2);

      /*
       *  printf ("[%4d] % 22.15g % 22.15g %e\n", i,
       *       ncm_vector_get (y, i),
       *       ncm_vector_get (ym, i),
       *       fabs (ncm_vector_get (y, i) / ncm_vector_get (ym, i) - 1.0));
       */
    }
  }
}

void
test_ncm_fit_run_grad_accurate (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  ncm_fit_set_grad_type (fit, NCM_FIT_GRAD_NUMDIFF_ACCURATE);
  g_assert_true (ncm_fit_get_grad_type (fit) == NCM_FIT_GRAD_NUMDIFF_ACCURATE);

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);


  {
    NcmMSet *mset   = ncm_fit_peek_mset (fit);
    NcmModel *model = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
    NcmVector *ym   = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);
    NcmVector *y    = ncm_data_gauss_cov_mvnd_peek_mean (test->data_mvnd);
    guint i;

    for (i = 0; i < ncm_vector_len (y); i++)
    {
      ncm_assert_cmpdouble_e (ncm_vector_get (y, i), ==, ncm_vector_get (ym, i), 5.0e-2, 5.0e-2);

      /*
       *  printf ("[%4d] % 22.15g % 22.15g %e\n", i,
       *       ncm_vector_get (y, i),
       *       ncm_vector_get (ym, i),
       *       fabs (ncm_vector_get (y, i) / ncm_vector_get (ym, i) - 1.0));
       */
    }
  }
}

void
test_ncm_fit_run_grad_wrong_type (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  /* LCOV_EXCL_START */
  if (g_test_subprocess ())
  {
    ncm_fit_set_grad_type (fit, 1000);

    return;
  }

  /* LCOV_EXCL_STOP */

  /* Reruns this same test in a subprocess */
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_failed ();
}

void
test_ncm_fit_run_empty (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
}

void
test_ncm_fit_run_empty_free (TestNcmFit *test, gconstpointer pdata)
{
  /* A fit built without free parameters runs once they are freed, fixed and freed again. */
  NcmFit *fit   = test->fit;
  NcmMSet *mset = ncm_fit_peek_mset (fit);
  guint i;

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  _test_ncm_fit_assert_best_fit (test);

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FIXED);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);

  for (i = 0; i < ncm_mset_fparams_len (mset); i++)
    ncm_mset_fparam_set (mset, i, 0.0);

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  _test_ncm_fit_assert_best_fit (test);
}

void
test_ncm_fit_run_maxiter (TestNcmFit *test, gconstpointer pdata)
{
  /* A run stopped by the iteration limit before converging reports no best fit. */
  NcmFit *fit   = test->fit;
  NcmMSet *mset = ncm_fit_peek_mset (fit);
  NcmVector *y  = ncm_data_gauss_cov_mvnd_peek_mean (test->data_mvnd);
  gboolean ok;
  guint i;

  for (i = 0; i < ncm_mset_fparams_len (mset); i++)
    ncm_mset_fparam_set (mset, i, ncm_vector_get (y, i) + 1.0);


  ncm_fit_set_maxiter (fit, 1);
  ok = ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  g_assert_false (ok);
  g_assert_false (ncm_fit_state_is_best_fit (ncm_fit_peek_state (fit)));
}

void
test_ncm_fit_run_restart (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  ncm_fit_run_restart (fit, NCM_FIT_RUN_MSGS_NONE, 1.0e-3, 0.0, NULL, NULL);
}

void
test_ncm_fit_run_restart_simple (TestNcmFit *test, gconstpointer pdata)
{
  if (g_test_subprocess ())
  {
    NcmFit *fit = test->fit;

    ncm_fit_run_restart (fit, NCM_FIT_RUN_MSGS_SIMPLE, 1.0e-3, 0.0, NULL, NULL);

    {
      NcmMSet *mset   = ncm_fit_peek_mset (fit);
      NcmModel *model = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
      NcmVector *ym   = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);
      NcmVector *y    = ncm_data_gauss_cov_mvnd_peek_mean (test->data_mvnd);
      guint i;

      for (i = 0; i < ncm_vector_len (y); i++)
      {
        ncm_assert_cmpdouble_e (ncm_vector_get (y, i), ==, ncm_vector_get (ym, i), 5.0e-2, 5.0e-2);

        /*
         *  printf ("[%4d] % 22.15g % 22.15g %e\n", i,
         *       ncm_vector_get (y, i),
         *       ncm_vector_get (ym, i),
         *       fabs (ncm_vector_get (y, i) / ncm_vector_get (ym, i) - 1.0));
         */
      }
    }

    return;
  }

  /* Reruns this same test in a subprocess */
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_passed ();
  g_test_trap_assert_stdout ("*Minimum found with precision*Restarting*no*");
}

void
test_ncm_fit_run_restart_save (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit       = test->fit;
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmMSet *mset     = ncm_fit_peek_mset (fit);
  NcmMSet *mset_dup = ncm_mset_dup (mset, ser);

  ncm_fit_run_restart (fit, NCM_FIT_RUN_MSGS_NONE, 1.0e-3, 0.0, mset_dup, NULL);

  g_assert_true (ncm_mset_cmp (mset, mset_dup, TRUE));

  {
    const guint fparams_len = ncm_mset_fparams_len (mset);
    NcmVector *x            = ncm_vector_new (fparams_len);
    NcmVector *x_dup        = ncm_vector_new (fparams_len);

    g_assert_true (fparams_len == ncm_mset_fparams_len (mset_dup));

    ncm_mset_fparams_get_vector (mset, x);
    ncm_mset_fparams_get_vector (mset_dup, x_dup);

    g_assert_true (ncm_vector_cmp2 (x, x_dup, 1.0e-3, 0.0) == 0);
  }

  ncm_mset_free (mset_dup);
  ncm_serialize_free (ser);
}

void
test_ncm_fit_run_restart_save_file (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit       = test->fit;
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmMSet *mset     = ncm_fit_peek_mset (fit);
  gchar *tmp_dir    = g_dir_make_tmp ("tmp_test_ncm_fit_run_restart_save_file_XXXXXX", NULL);
  gchar *filename   = g_strdup_printf ("%s/tmp_test_ncm_fit_run_restart_save_file.mset", tmp_dir);
  NcmMSet *mset_dup;

  ncm_fit_run_restart (fit, NCM_FIT_RUN_MSGS_NONE, 1.0e-3, 0.0, NULL, filename);

  mset_dup = ncm_mset_load (filename, ser, NULL);

  g_assert_true (ncm_mset_cmp (mset, mset_dup, TRUE));

  {
    const guint fparams_len = ncm_mset_fparams_len (mset);
    NcmVector *x            = ncm_vector_new (fparams_len);
    NcmVector *x_dup        = ncm_vector_new (fparams_len);

    g_assert_true (fparams_len == ncm_mset_fparams_len (mset_dup));

    ncm_mset_fparams_get_vector (mset, x);
    ncm_mset_fparams_get_vector (mset_dup, x_dup);

    g_assert_true (ncm_vector_cmp2 (x, x_dup, 1.0e-3, 0.0) == 0);
  }

  ncm_mset_free (mset_dup);
  ncm_serialize_free (ser);

  g_unlink (filename);
  g_rmdir (tmp_dir);

  g_free (filename);
  g_free (tmp_dir);
}

void
test_ncm_fit_run_likelihood_ratio (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;
  NcmMatrix *results;
  guint i;

  ncm_fit_run_restart (fit, NCM_FIT_RUN_MSGS_NONE, 1.0e-3, 0.0, NULL, NULL);
  results = ncm_fit_lr_test_range (fit, ncm_model_mvnd_id (), 0, -1.0, 1.0, 100);

  for (i = 0; i < 100; i++)
  {
    const gdouble val = ncm_matrix_get (results, i, 0);

    if (ncm_matrix_get (results, i, 3) > 1.0e-8)
      ncm_assert_cmpdouble_e (
        ncm_fit_lr_test (fit, ncm_model_mvnd_id (), 0, val, 1),
        ==,
        ncm_matrix_get (results, i, 3), 1.0e-1, 1.0e-1);
  }


  ncm_matrix_free (results);

  return;
}

void
test_ncm_fit_serialize (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit       = test->fit;
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmFit *fit_dup   = NCM_FIT (ncm_serialize_dup_obj (ser, G_OBJECT (fit)));

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  ncm_fit_run (fit_dup, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit_dup, NCM_FIT_RUN_MSGS_NONE);

  {
    NcmMSet *mset       = ncm_fit_peek_mset (fit);
    NcmMSet *mset_dup   = ncm_fit_peek_mset (fit_dup);
    NcmModel *model     = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
    NcmModel *model_dup = NCM_MODEL (ncm_mset_peek (mset_dup, ncm_model_mvnd_id ()));
    NcmVector *y        = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);
    NcmVector *y_dup    = ncm_model_orig_vparam_get_vector (model_dup, NCM_MODEL_MVND_MEAN);
    guint i;

    g_assert_true (NCM_IS_FIT (fit_dup));
    g_assert_true (mset != mset_dup);
    g_assert_true (model != model_dup);
    g_assert_true (y != y_dup);

    for (i = 0; i < ncm_vector_len (y); i++)
    {
      ncm_assert_cmpdouble_e (ncm_vector_get (y, i), ==, ncm_vector_get (y_dup, i), 5.0e-2, 5.0e-2);

      /*
       *  printf ("[%4d] % 22.15g % 22.15g %e\n", i,
       *       ncm_vector_get (y, i),
       *       ncm_vector_get (y_dup, i),
       *       fabs (ncm_vector_get (y, i) / ncm_vector_get (y_dup, i) - 1.0));
       */
    }
  }

  ncm_serialize_free (ser);
}

void
test_ncm_fit_copy_new (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit     = test->fit;
  NcmFit *fit_dup = ncm_fit_copy_new (fit,
                                      ncm_fit_peek_likelihood (fit),
                                      ncm_fit_peek_mset (fit),
                                      ncm_fit_get_grad_type (fit));

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  ncm_fit_run (fit_dup, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit_dup, NCM_FIT_RUN_MSGS_NONE);

  {
    NcmMSet *mset       = ncm_fit_peek_mset (fit);
    NcmMSet *mset_dup   = ncm_fit_peek_mset (fit_dup);
    NcmModel *model     = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
    NcmModel *model_dup = NCM_MODEL (ncm_mset_peek (mset_dup, ncm_model_mvnd_id ()));
    NcmVector *y        = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);
    NcmVector *y_dup    = ncm_model_orig_vparam_get_vector (model_dup, NCM_MODEL_MVND_MEAN);
    guint i;

    g_assert_true (NCM_IS_FIT (fit_dup));
    g_assert_true (mset == mset_dup);
    g_assert_true (model == model_dup);

    for (i = 0; i < ncm_vector_len (y); i++)
    {
      ncm_assert_cmpdouble_e (ncm_vector_get (y, i), ==, ncm_vector_get (y_dup, i), 5.0e-2, 5.0e-2);

      /*
       *  printf ("[%4d] % 22.15g % 22.15g %e\n", i,
       *       ncm_vector_get (y, i),
       *       ncm_vector_get (y_dup, i),
       *       fabs (ncm_vector_get (y, i) / ncm_vector_get (y_dup, i) - 1.0));
       */
    }
  }

  ncm_fit_free (fit_dup);
}

void
test_ncm_fit_sub_fit_wrong_fit (TestNcmFit *test, gconstpointer pdata)
{
  /* LCOV_EXCL_START */
  if (g_test_subprocess ())
  {
    ncm_fit_set_sub_fit (test->fit, test->fit);

    return;
  }

  /* LCOV_EXCL_STOP */

  /* Reruns this same test in a subprocess */
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_failed ();
}

void
test_ncm_fit_sub_fit_wrong_mset (TestNcmFit *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmFit *fit_dup   = NCM_FIT (ncm_serialize_dup_obj (ser, G_OBJECT (test->fit)));

  /* LCOV_EXCL_START */
  if (g_test_subprocess ())
  {
    ncm_mset_remove (ncm_fit_peek_mset (fit_dup), ncm_model_mvnd_id ());
    ncm_fit_set_sub_fit (fit_dup, test->fit);

    return;
  }

  /* LCOV_EXCL_STOP */

  /* Reruns this same test in a subprocess */
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_failed ();

  ncm_serialize_free (ser);
  ncm_fit_free (fit_dup);
}

void
test_ncm_fit_sub_fit_wrong_param (TestNcmFit *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmFit *fit_dup   = NCM_FIT (ncm_serialize_dup_obj (ser, G_OBJECT (test->fit)));

  /* LCOV_EXCL_START */
  if (g_test_subprocess ())
  {
    ncm_fit_set_sub_fit (fit_dup, test->fit);

    return;
  }

  /* LCOV_EXCL_STOP */

  /* Reruns this same test in a subprocess */
  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_failed ();

  ncm_serialize_free (ser);
  ncm_fit_free (fit_dup);
}

void
test_ncm_fit_sub_fit_run (TestNcmFit *test, gconstpointer pdata)
{
  NcmMSet *mset     = ncm_fit_peek_mset (test->fit);
  NcmMSet *mset_dup = ncm_mset_shallow_copy (mset, NULL);
  NcmFit *fit_dup   = ncm_fit_copy_new (test->fit,
                                        ncm_fit_peek_likelihood (test->fit),
                                        mset_dup,
                                        ncm_fit_get_grad_type (test->fit));

  ncm_mset_param_set_ftype (mset, ncm_model_mvnd_id (), 0, NCM_PARAM_TYPE_FIXED);

  ncm_mset_param_set_all_ftype (mset_dup, NCM_PARAM_TYPE_FIXED);
  ncm_mset_param_set_ftype (mset_dup, ncm_model_mvnd_id (), 0, NCM_PARAM_TYPE_FREE);

  ncm_fit_set_sub_fit (test->fit, fit_dup);
  g_assert_true (ncm_fit_has_sub_fit (test->fit));

  ncm_fit_run (test->fit, NCM_FIT_RUN_MSGS_NONE);

  g_assert_true (ncm_fit_get_sub_fit (test->fit) == fit_dup);

  {
    NcmMSet *mset       = ncm_fit_peek_mset (test->fit);
    NcmMSet *mset_dup   = ncm_fit_peek_mset (fit_dup);
    NcmModel *model     = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
    NcmModel *model_dup = NCM_MODEL (ncm_mset_peek (mset_dup, ncm_model_mvnd_id ()));
    NcmVector *y        = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);
    NcmVector *y_dup    = ncm_model_orig_vparam_get_vector (model_dup, NCM_MODEL_MVND_MEAN);
    guint i;

    g_assert_true (NCM_IS_FIT (fit_dup));
    g_assert_false (mset == mset_dup);
    g_assert_true (model == model_dup);

    for (i = 0; i < ncm_vector_len (y); i++)
    {
      ncm_assert_cmpdouble_e (ncm_vector_get (y, i), ==, ncm_vector_get (y_dup, i), 5.0e-2, 5.0e-2);

      /*
       *  printf ("[%4d] % 22.15g % 22.15g %e\n", i,
       *       ncm_vector_get (y, i),
       *       ncm_vector_get (y_dup, i),
       *       fabs (ncm_vector_get (y, i) / ncm_vector_get (y_dup, i) - 1.0));
       */
    }
  }

  ncm_fit_free (fit_dup);
  ncm_fit_free (fit_dup);
}

/*
 * The data of test_ncm_fit_new_stall() with the first parameter profiled by a sub-fit: the
 * residuals carry the convergence error of the sub-fit, and at the minimum no step of
 * levmar:bc-dif reduces them. Its bounded driver then repeated the same iteration up to
 * the limit. Every algorithm must stop before the limit, set here to 50000 (the largest
 * number of iterations measured is 7462, of gsl:nmsimplex; levmar:bc-dif takes 5).
 */
void
test_ncm_fit_sub_fit_run_stall (TestNcmFit *test, gconstpointer pdata)
{
  ncm_fit_set_maxiter (test->fit, 50000);
  test_ncm_fit_sub_fit_run (test, pdata);
  g_assert_cmpuint (ncm_fit_state_get_niter (ncm_fit_peek_state (test->fit)), <, 50000);
}

void
test_ncm_fit_sub_fit_set (TestNcmFit *test, gconstpointer pdata)
{
  NcmMSet *mset     = ncm_fit_peek_mset (test->fit);
  NcmMSet *mset_dup = ncm_mset_shallow_copy (mset, NULL);
  NcmFit *fit_dup   = ncm_fit_copy_new (test->fit,
                                        ncm_fit_peek_likelihood (test->fit),
                                        mset_dup,
                                        ncm_fit_get_grad_type (test->fit));

  ncm_mset_param_set_ftype (mset, ncm_model_mvnd_id (), 0, NCM_PARAM_TYPE_FIXED);

  ncm_mset_param_set_all_ftype (mset_dup, NCM_PARAM_TYPE_FIXED);
  ncm_mset_param_set_ftype (mset_dup, ncm_model_mvnd_id (), 0, NCM_PARAM_TYPE_FREE);

  g_object_set (test->fit, "sub-fit", fit_dup, NULL);
  {
    NcmFit *fit_dup2 = NULL;

    g_object_get (test->fit, "sub-fit", &fit_dup2, NULL);
    g_assert_true (NCM_IS_FIT (fit_dup2));

    g_assert_true (fit_dup2 == fit_dup);
    ncm_fit_free (fit_dup2);
  }

  ncm_fit_free (fit_dup);
}

void
test_ncm_fit_sub_fit_save_mset (TestNcmFit *test, gconstpointer pdata)
{
  NcmMSet *mset     = ncm_fit_peek_mset (test->fit);
  NcmMSet *mset_dup = ncm_mset_shallow_copy (mset, NULL);
  NcmFit *fit_dup   = ncm_fit_copy_new (test->fit,
                                        ncm_fit_peek_likelihood (test->fit),
                                        mset_dup,
                                        ncm_fit_get_grad_type (test->fit));

  ncm_mset_param_set_ftype (mset, ncm_model_mvnd_id (), 0, NCM_PARAM_TYPE_FIXED);

  ncm_mset_param_set_all_ftype (mset_dup, NCM_PARAM_TYPE_FIXED);
  ncm_mset_param_set_ftype (mset_dup, ncm_model_mvnd_id (), 0, NCM_PARAM_TYPE_FREE);

  ncm_fit_set_sub_fit (test->fit, fit_dup);
  ncm_fit_run (test->fit, NCM_FIT_RUN_MSGS_NONE);

  {
    gchar **main_fmap     = ncm_mset_get_fmap (mset);
    guint main_fparam_len = ncm_mset_fparam_len (mset);
    NcmSerialize *ser     = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
    gchar *tmpfile        = g_strdup_printf ("%s/test_ncm_fit_sub_fit_save_mset_XXXXXX.mset",
                                             g_get_tmp_dir ());
    gint fd = g_mkstemp (tmpfile);
    NcmMSet *loaded_mset;
    gchar **loaded_fmap;
    guint loaded_fparam_len;
    guint i;

    g_assert_cmpint (fd, >=, 0);
    g_close (fd, NULL);

    ncm_mset_save (mset, ser, tmpfile, FALSE, NULL);
    ncm_serialize_reset (ser, TRUE);
    loaded_mset = ncm_mset_load (tmpfile, ser, NULL);

    g_assert_nonnull (loaded_mset);

    loaded_fmap       = ncm_mset_get_fmap (loaded_mset);
    loaded_fparam_len = ncm_mset_fparam_len (loaded_mset);

    g_assert_cmpuint (loaded_fparam_len, ==, main_fparam_len);

    for (i = 0; i < main_fparam_len; i++)
      g_assert_cmpstr (loaded_fmap[i], ==, main_fmap[i]);

    g_strfreev (main_fmap);
    g_strfreev (loaded_fmap);
    ncm_mset_free (loaded_mset);
    ncm_serialize_free (ser);

    g_unlink (tmpfile);
    g_free (tmpfile);
  }

  ncm_fit_free (fit_dup);
}

void
test_ncm_fit_equality_constraints (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit       = test->fit;
  NcmMSetFunc *func = NCM_MSET_FUNC (ncm_prior_gauss_param_new_name ("NcmModelMVND:mu_0", 1.0, 1.0, NULL));

  ncm_fit_add_equality_constraint (fit, func, 1.0e-5);


  if (NCM_IS_FIT_NLOPT (fit))
  {
    NcmFitNloptAlgorithm algorithm;

    g_object_get (fit, "algorithm", &algorithm, NULL);

    if (algorithm != NCM_FIT_NLOPT_LD_SLSQP)
    {
      g_test_skip ("Only NLOpt:slsqp supports equality constraints");
      ncm_mset_func_free (func);

      return;
    }

    ncm_fit_set_grad_type (fit, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  }
  else
  {
    g_test_skip ("Only NLOpt:slsqp supports equality constraints");
    ncm_mset_func_free (func);

    return;
  }

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  {
    NcmMSet *mset   = ncm_fit_peek_mset (fit);
    NcmModel *model = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
    NcmVector *ym   = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);

    ncm_assert_cmpdouble_e (ncm_vector_get (ym, 0), ==, 1.0, 5.0e-2, 5.0e-2);
  }

  g_assert_true (ncm_fit_equality_constraints_len (fit) == 1);
  {
    NcmMSetFunc *func2 = NULL;
    gdouble tol;

    ncm_fit_get_equality_constraint (fit, 0, &func2, &tol);

    g_assert_true (func == func2);
    g_assert_true (tol == 1.0e-5);
  }
  ncm_fit_remove_equality_constraints (fit);
  g_assert_true (ncm_fit_equality_constraints_len (fit) == 0);

  ncm_mset_func_free (func);
}

void
test_ncm_fit_equality_constraints_two (TestNcmFit *test, gconstpointer pdata)
{
  /* NLopt:slsqp only: two equality constraints, mu_0 = 1 and mu_1 = -0.5. */
  NcmFit *fit        = test->fit;
  NcmMSet *mset      = ncm_fit_peek_mset (fit);
  NcmMSetFunc *func0 = NCM_MSET_FUNC (ncm_prior_gauss_param_new_name ("NcmModelMVND:mu_0", 1.0, 1.0, NULL));
  NcmMSetFunc *func1 = NCM_MSET_FUNC (ncm_prior_gauss_param_new_name ("NcmModelMVND:mu_1", -0.5, 1.0, NULL));
  NcmFitNloptAlgorithm algorithm;

  if (!NCM_IS_FIT_NLOPT (fit) || (ncm_mset_fparams_len (mset) < 2))
  {
    ncm_mset_func_free (func0);
    ncm_mset_func_free (func1);

    return;
  }

  g_object_get (fit, "algorithm", &algorithm, NULL);

  if (algorithm != NCM_FIT_NLOPT_LD_SLSQP)
  {
    ncm_mset_func_free (func0);
    ncm_mset_func_free (func1);

    return;
  }

  ncm_fit_set_grad_type (fit, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  ncm_fit_add_equality_constraint (fit, func0, 1.0e-5);
  ncm_fit_add_equality_constraint (fit, func1, 1.0e-5);

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  {
    NcmModel *model = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));

    ncm_assert_cmpdouble_e (ncm_model_orig_param_get (model, 0), ==, 1.0, 5.0e-2, 5.0e-2);
    ncm_assert_cmpdouble_e (ncm_model_orig_param_get (model, 1), ==, -0.5, 5.0e-2, 5.0e-2);
  }

  ncm_mset_func_free (func0);
  ncm_mset_func_free (func1);
}

void
test_ncm_fit_inequality_constraints (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit       = test->fit;
  NcmMSetFunc *func = NCM_MSET_FUNC (ncm_prior_gauss_param_new_name ("NcmModelMVND:mu_0", 1.0, 1.0, NULL));

  ncm_fit_add_inequality_constraint (fit, func, 1.0e-5);


  if (NCM_IS_FIT_NLOPT (fit))
  {
    NcmFitNloptAlgorithm algorithm;

    g_object_get (fit, "algorithm", &algorithm, NULL);

    if (algorithm != NCM_FIT_NLOPT_LD_SLSQP)
    {
      g_test_skip ("Only NLOpt:slsqp supports equality constraints");
      ncm_mset_func_free (func);

      return;
    }

    ncm_fit_set_grad_type (fit, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  }
  else
  {
    g_test_skip ("Only NLOpt:slsqp supports equality constraints");
    ncm_mset_func_free (func);

    return;
  }

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  {
    NcmMSet *mset   = ncm_fit_peek_mset (fit);
    NcmModel *model = NCM_MODEL (ncm_mset_peek (mset, ncm_model_mvnd_id ()));
    NcmVector *ym   = ncm_model_orig_vparam_get_vector (model, NCM_MODEL_MVND_MEAN);

    ncm_assert_cmpdouble_e (ncm_vector_get (ym, 0), ==, 1.0, 5.0e-2, 5.0e-2);
  }

  g_assert_true (ncm_fit_inequality_constraints_len (fit) == 1);
  {
    NcmMSetFunc *func2 = NULL;
    gdouble tol;

    ncm_fit_get_inequality_constraint (fit, 0, &func2, &tol);

    g_assert_true (func == func2);
    g_assert_true (tol == 1.0e-5);
  }
  ncm_fit_remove_inequality_constraints (fit);
  g_assert_true (ncm_fit_inequality_constraints_len (fit) == 0);

  ncm_mset_func_free (func);
}

void
test_ncm_fit_serialize_constraints (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit        = test->fit;
  NcmSerialize *ser  = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmMSetFunc *func0 = NCM_MSET_FUNC (ncm_prior_gauss_param_new_name ("NcmModelMVND:mu_0", 1.0, 1.0, NULL));
  NcmMSetFunc *func1 = NCM_MSET_FUNC (ncm_prior_gauss_param_new_name ("NcmModelMVND:mu_1", 1.1, 1.1, NULL));
  NcmFit *fit_dup;

  ncm_fit_add_inequality_constraint (fit, func0, 1.0e-5);
  ncm_fit_add_equality_constraint (fit, func1, 1.0e-5);

  fit_dup = ncm_fit_dup (fit, ser);

  g_assert_true (ncm_fit_inequality_constraints_len (fit_dup) == 1);
  g_assert_true (ncm_fit_equality_constraints_len (fit_dup) == 1);

  {
    NcmMSetFunc *func0_dup = NULL;
    NcmMSetFunc *func1_dup = NULL;
    gdouble mu, sigma;
    gdouble tol0_dup;
    gdouble tol1_dup;
    gchar *parameter_name;
    gchar *model_ns;

    ncm_fit_get_inequality_constraint (fit_dup, 0, &func0_dup, &tol0_dup);
    ncm_fit_get_equality_constraint (fit_dup, 0, &func1_dup, &tol1_dup);

    g_assert_true (NCM_IS_MSET_FUNC (func0_dup));
    g_assert_true (NCM_IS_MSET_FUNC (func1_dup));

    g_assert_true (NCM_IS_PRIOR_GAUSS (func0_dup));
    g_assert_true (NCM_IS_PRIOR_GAUSS (func1_dup));

    g_assert_true (NCM_IS_PRIOR_GAUSS_PARAM (func0_dup));
    g_assert_true (NCM_IS_PRIOR_GAUSS_PARAM (func1_dup));

    g_object_get (func0_dup,
                  "mu", &mu,
                  "sigma", &sigma,
                  "model-ns", &model_ns,
                  "parameter-name", &parameter_name,
                  NULL);

    g_assert_true (mu == 1.0);
    g_assert_true (sigma == 1.0);
    g_assert_cmpstr (model_ns, ==, "NcmModelMVND");
    g_assert_cmpstr (parameter_name, ==, "mu_0");

    g_clear_pointer (&model_ns, g_free);
    g_clear_pointer (&parameter_name, g_free);

    g_object_get (func1_dup,
                  "mu", &mu,
                  "sigma", &sigma,
                  "model-ns", &model_ns,
                  "parameter-name", &parameter_name,
                  NULL);

    g_assert_true (mu == 1.1);
    g_assert_true (sigma == 1.1);
    g_assert_cmpstr (model_ns, ==, "NcmModelMVND");
    g_assert_cmpstr (parameter_name, ==, "mu_1");

    g_clear_pointer (&model_ns, g_free);
    g_clear_pointer (&parameter_name, g_free);

    g_assert_true (tol0_dup == 1.0e-5);
    g_assert_true (tol1_dup == 1.0e-5);
  }

  g_object_set (fit_dup,
                "equality-constraints", NULL,
                "equality-constraints-tot", NULL,
                "inequality-constraints", NULL,
                "inequality-constraints-tot", NULL,
                NULL);

  g_assert_true (ncm_fit_inequality_constraints_len (fit_dup) == 0);
  g_assert_true (ncm_fit_equality_constraints_len (fit_dup) == 0);

  ncm_fit_free (fit_dup);
}

void
test_ncm_fit_fisher_ls (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  if (!ncm_fit_is_least_squares (fit))
  {
    g_test_skip ("Only least squares fits can compute the Fisher matrix");

    return;
  }

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  ncm_fit_ls_fisher (fit);

  {
    NcmMatrix *cov         = ncm_fit_get_covar (fit);
    NcmMatrix *true_cov    = ncm_data_gauss_cov_peek_cov (NCM_DATA_GAUSS_COV (test->data_mvnd));
    const guint fparam_len = ncm_mset_fparam_len (ncm_fit_peek_mset (fit));
    guint i, j;

    g_assert_cmpfloat (ncm_matrix_cmp (cov, true_cov, 0.0), <, 1.0e-7);

    for (i = 0; i < fparam_len; i++)
    {
      const gdouble var      = ncm_fit_covar_fparam_var (fit, i);
      const gdouble sd       = ncm_fit_covar_fparam_sd (fit, i);
      const gdouble true_var = ncm_matrix_get (true_cov, i, i);
      const gdouble true_sd  = sqrt (true_var);

      g_assert_cmpfloat_with_epsilon (var, true_var, 1.0e-7);
      g_assert_cmpfloat_with_epsilon (sd, true_sd, 1.0e-7);

      g_assert_cmpfloat_with_epsilon (var, ncm_fit_covar_var (fit, ncm_model_mvnd_id (), i), 1.0e-13);
      g_assert_cmpfloat_with_epsilon (sd, ncm_fit_covar_sd (fit, ncm_model_mvnd_id (), i), 1.0e-13);

      for (j = 0; j < fparam_len; j++)
      {
        const gdouble cov_ij      = ncm_fit_covar_fparam_cov (fit, i, j);
        const gdouble cor_ij      = ncm_fit_covar_fparam_cor (fit, i, j);
        const gdouble true_cov_ij = ncm_matrix_get (true_cov, i, j);
        const gdouble true_cor_ij = true_cov_ij / (true_sd * sqrt (ncm_matrix_get (true_cov, j, j)));

        g_assert_cmpfloat_with_epsilon (cov_ij, true_cov_ij, 1.0e-7);
        g_assert_cmpfloat_with_epsilon (cor_ij, true_cor_ij, 1.0e-7);

        g_assert_cmpfloat_with_epsilon (cov_ij, ncm_fit_covar_cov (fit, ncm_model_mvnd_id (), i, ncm_model_mvnd_id (), j), 1.0e-13);
        g_assert_cmpfloat_with_epsilon (cor_ij, ncm_fit_covar_cor (fit, ncm_model_mvnd_id (), i, ncm_model_mvnd_id (), j), 1.0e-13);
      }
    }

    ncm_matrix_free (cov);
  }
}

void
test_ncm_fit_fisher_obs (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  ncm_fit_obs_fisher (fit);

  {
    NcmMatrix *cov      = ncm_fit_get_covar (fit);
    NcmMatrix *true_cov = ncm_data_gauss_cov_peek_cov (NCM_DATA_GAUSS_COV (test->data_mvnd));

    g_assert_cmpfloat (ncm_matrix_cmp (cov, true_cov, 0.0), <, TEST_NCM_FIT_FISHER_COV_RELTOL);

    ncm_matrix_free (cov);
  }

  /* Testing determinant */
  {
    const gdouble ln_det     = ncm_fit_numdiff_m2lnL_lndet_covar (fit);
    NcmMatrix *cov           = ncm_fit_get_covar (fit);
    NcmMatrix *true_cov      = ncm_data_gauss_cov_peek_cov (NCM_DATA_GAUSS_COV (test->data_mvnd));
    NcmMatrix *true_cholesky = ncm_matrix_dup (true_cov);

    ncm_matrix_cholesky_decomp (true_cholesky, 'U');

    g_assert_cmpfloat (ncm_matrix_cmp (cov, true_cov, 0.0), <, TEST_NCM_FIT_FISHER_COV_RELTOL);

    ncm_assert_cmpdouble_e (ncm_matrix_cholesky_lndet (true_cholesky), ==, ln_det, TEST_NCM_FIT_FISHER_COV_RELTOL, 0.0);

    ncm_matrix_free (cov);
    ncm_matrix_free (true_cholesky);
  }

  /* Testing error propagation */
  {
    NcmMSetFunc *func = NCM_MSET_FUNC (ncm_prior_gauss_param_new_name ("NcmModelMVND:mu_0", 0.0, 1.0, NULL));
    NcmModel *model   = NCM_MODEL (ncm_mset_peek (ncm_fit_peek_mset (fit), ncm_model_mvnd_id ()));
    const gdouble val = ncm_model_orig_vparam_get (model, NCM_MODEL_MVND_MEAN, 0);
    NcmMatrix *cov    = ncm_fit_get_covar (fit);

    gdouble f, sigma_f;

    ncm_fit_function_error (fit, func, NULL, &f, &sigma_f);

    ncm_assert_cmpdouble_e (f, ==, val, 1.0e-3, 0.0);
    ncm_assert_cmpdouble_e (sigma_f, ==, sqrt (ncm_matrix_get (cov, 0, 0)), 1.0e-3, 0.0);

    ncm_matrix_free (cov);
    ncm_mset_func_free (func);
  }
}

void
test_ncm_fit_fisher_gauss (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  ncm_fit_fisher (fit);

  {
    NcmMatrix *cov      = ncm_fit_get_covar (fit);
    NcmMatrix *true_cov = ncm_data_gauss_cov_peek_cov (NCM_DATA_GAUSS_COV (test->data_mvnd));

    g_assert_cmpfloat (ncm_matrix_cmp (cov, true_cov, 0.0), <, TEST_NCM_FIT_FISHER_COV_RELTOL);

    ncm_matrix_free (cov);
  }
}

void
test_ncm_fit_fisher_bias_gauss (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit             = test->fit;
  NcmMSet *mset           = ncm_fit_peek_mset (fit);
  NcmDataset *dataset     = ncm_likelihood_peek_dataset (ncm_fit_peek_likelihood (fit));
  const guint fparams_len = ncm_mset_fparams_len (mset);
  const guint data_n      = ncm_dataset_get_n (dataset);
  NcmVector *x            = ncm_vector_new (fparams_len);
  NcmVector *x_bf         = ncm_vector_new (fparams_len);
  NcmVector *dx           = ncm_vector_new (fparams_len);
  NcmVector *f_true       = ncm_vector_new (data_n);
  NcmRNG *rng             = ncm_rng_new (NULL);
  NcmVector *bias         = NULL;
  guint i;

  for (i = 0; i < fparams_len; i++)
  {
    ncm_vector_set (dx, i, ncm_rng_gaussian_gen (rng, 0.0, 5.0e-2));
  }

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);
  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  ncm_dataset_mean_vector (dataset, mset, f_true);

  ncm_mset_fparams_get_vector (mset, x_bf);
  ncm_vector_memcpy (x, x_bf);
  ncm_vector_sub (x, dx);

  ncm_mset_fparams_set_vector (mset, x);

  bias = ncm_fit_fisher_bias (fit, f_true);

  {
    NcmMatrix *cov      = ncm_fit_get_covar (fit);
    NcmMatrix *true_cov = ncm_data_gauss_cov_peek_cov (NCM_DATA_GAUSS_COV (test->data_mvnd));

    g_assert_cmpfloat (ncm_matrix_cmp (cov, true_cov, 0.0), <, TEST_NCM_FIT_FISHER_COV_RELTOL);

    ncm_matrix_free (cov);
  }

  {
    for (i = 0; i < fparams_len; i++)
    {
      const gdouble bias_i = ncm_vector_get (bias, i);
      const gdouble dx_i   = ncm_vector_get (dx, i);

      ncm_assert_cmpdouble_e (bias_i, ==, dx_i, TEST_NCM_FIT_FISHER_BIAS_RELTOL, TEST_NCM_FIT_FISHER_BIAS_RELTOL);
    }
  }

  ncm_vector_free (x);
  ncm_vector_free (x_bf);
  ncm_vector_free (dx);
  ncm_vector_free (f_true);
  ncm_rng_free (rng);
  ncm_vector_free (bias);
}

/* After a run, the likelihood terms are those of the final point. */
void
test_ncm_fit_run_m2lnL_v (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit         = test->fit;
  NcmMSet *mset       = ncm_fit_peek_mset (fit);
  NcmLikelihood *lh   = ncm_fit_peek_likelihood (fit);
  NcmDataset *dset    = ncm_likelihood_peek_dataset (lh);
  NcmVector *expected = ncm_vector_new (ncm_dataset_get_length (dset));
  NcmVector *m2lnL_v;
  guint i;

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  m2lnL_v = ncm_likelihood_peek_m2lnL_v (lh);
  g_assert_nonnull (m2lnL_v);
  ncm_dataset_m2lnL_vec (dset, mset, expected);

  for (i = 0; i < ncm_vector_len (expected); i++)
    ncm_assert_cmpdouble_e (ncm_vector_get (m2lnL_v, i), ==, ncm_vector_get (expected, i), 1.0e-12, 1.0e-12);

  ncm_vector_free (expected);
}

/*
 * Levmar and GSL least squares only: the minimum x1 = x2 = 1 is reached whatever
 * the scale of the other parameter. The other algorithms are not tested on Rosenbrock.
 */
void
test_ncm_fit_run_badly_scaled (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit   = test->fit;
  NcmModel *mrb = ncm_mset_peek (ncm_fit_peek_mset (fit), ncm_model_rosenbrock_id ());

  if (!NCM_IS_FIT_LEVMAR (fit) && !NCM_IS_FIT_GSL_LS (fit))
    return;

  ncm_fit_run (fit, NCM_FIT_RUN_MSGS_NONE);

  ncm_assert_cmpdouble_e (ncm_model_param_get (mrb, NCM_MODEL_ROSENBROCK_X1), ==, 1.0, 1.0e-4, 0.0);
  ncm_assert_cmpdouble_e (ncm_model_param_get (mrb, NCM_MODEL_ROSENBROCK_X2), ==, 1.0, 1.0e-4, 0.0);
}

static GString *_test_ncm_fit_log = NULL;

static void
_test_ncm_fit_log_writer (NcmFit *fit, const gchar *msg)
{
  g_string_append (_test_ncm_fit_log, msg);
}

static void
_test_ncm_fit_log_updater (NcmFit *fit, guint n)
{
}

/* Levmar only: a run cut at one iteration logs levmar's stop reason. */
void
test_ncm_fit_run_levmar_stop_reason (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  if (!NCM_IS_FIT_LEVMAR (fit))
    return;

  _test_ncm_fit_log = g_string_new (NULL);
  ncm_fit_set_logger (fit, &_test_ncm_fit_log_writer, &_test_ncm_fit_log_updater, NULL, NULL);
  ncm_fit_set_maxiter (fit, 1);

  g_assert_false (ncm_fit_run (fit, NCM_FIT_RUN_MSGS_FULL));
  g_assert_nonnull (strstr (_test_ncm_fit_log->str, "levmar: maximum number of iterations"));

  g_string_free (_test_ncm_fit_log, TRUE);
  _test_ncm_fit_log = NULL;
}

/*
 * A logged state shows the likelihood terms of the current parameters, also for the
 * least-squares fitters, whose evaluations compute only residuals: the terms are those
 * of the starting point until the state is logged after a step.
 */
void
test_ncm_fit_log_state_m2lnL_v (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit         = test->fit;
  NcmMSet *mset       = ncm_fit_peek_mset (fit);
  NcmLikelihood *lh   = ncm_fit_peek_likelihood (fit);
  NcmDataset *dset    = ncm_likelihood_peek_dataset (lh);
  NcmVector *expected = ncm_vector_new (ncm_dataset_get_length (dset));
  NcmVector *f        = ncm_vector_new (ncm_fit_state_get_data_len (ncm_fit_peek_state (fit)));
  NcmVector *m2lnL_v;
  gdouble m2lnL;
  guint i;

  ncm_fit_m2lnL_val (fit, &m2lnL);

  for (i = 0; i < ncm_mset_fparam_len (mset); i++)
    ncm_mset_fparam_set (mset, i, ncm_mset_fparam_get (mset, i) + 0.1);

  if (ncm_fit_is_least_squares (fit))
    ncm_fit_ls_f (fit, f);
  else
    ncm_fit_m2lnL_val (fit, &m2lnL);

  _test_ncm_fit_log = g_string_new (NULL);
  ncm_fit_set_logger (fit, &_test_ncm_fit_log_writer, &_test_ncm_fit_log_updater, NULL, NULL);
  ncm_fit_set_messages (fit, NCM_FIT_RUN_MSGS_FULL);
  ncm_fit_log_state (fit);

  m2lnL_v = ncm_likelihood_peek_m2lnL_v (lh);
  ncm_dataset_m2lnL_vec (dset, mset, expected);

  for (i = 0; i < ncm_vector_len (expected); i++)
    ncm_assert_cmpdouble_e (ncm_vector_get (m2lnL_v, i), ==, ncm_vector_get (expected, i), 1.0e-12, 1.0e-12);

  g_string_free (_test_ncm_fit_log, TRUE);
  _test_ncm_fit_log = NULL;
  ncm_vector_free (expected);
  ncm_vector_free (f);
}

/* The settings of the fit's NcmDiff survive ncm_fit_dup () and are shared by ncm_fit_copy_new (). */
void
test_ncm_fit_diff_dup_copy (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit       = test->fit;
  NcmDiff *diff     = ncm_fit_peek_diff (fit);
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_CLEAN_DUP);
  NcmFit *dup, *copy;
  gboolean dual_series;
  gdouble ini_h;

  g_object_set (diff, "ini-h", 1.0e-3, "dual-series", FALSE, NULL);

  dup = ncm_fit_dup (fit, ser);
  g_assert_true (ncm_fit_peek_diff (dup) != diff);
  g_object_get (ncm_fit_peek_diff (dup), "ini-h", &ini_h, "dual-series", &dual_series, NULL);
  g_assert_cmpfloat (ini_h, ==, 1.0e-3);
  g_assert_false (dual_series);

  copy = ncm_fit_copy_new (fit, ncm_fit_peek_likelihood (fit), ncm_fit_peek_mset (fit), ncm_fit_get_grad_type (fit));
  g_assert_true (ncm_fit_peek_diff (copy) == diff);

  ncm_fit_free (copy);
  ncm_fit_free (dup);
  ncm_serialize_free (ser);
}

void
test_ncm_fit_invalid_run (TestNcmFit *test, gconstpointer pdata)
{
  /*NcmFit *fit = test->fit;*/
  g_assert_not_reached ();
}

void
test_ncm_fit_free (TestNcmFit *test, gconstpointer pdata)
{
  NcmFit *fit = test->fit;

  NCM_TEST_FREE (ncm_fit_free, fit);
  NCM_TEST_FREE (ncm_data_free, NCM_DATA (test->data_mvnd));
  NCM_TEST_FREE (ncm_rng_free, test->rng);
}

