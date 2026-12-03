/***************************************************************************
 *            test_ncm_fit_covar.c
 *
 *  Wed September 30 12:00:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_ncm_fit_covar.c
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

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

/*
 * A Gaussian of width TEST_NCM_FIT_COVAR_SIGMA at mu0 in one free parameter whose scale is
 * that width: -2 ln L is (mu - mu0)^2 / sigma^2. With walls, a flat prior on
 * mu0 -+ 50 sigma is added, and -2 ln L grows like exp (8000 |mu - mu0|) beyond it.
 */
#define TEST_NCM_FIT_COVAR_SIGMA (1.0e-3)

typedef struct _TestNcmFitCovarScale
{
  NcmDataGaussCovMVND *data;
  NcmModelMVND *model;
  NcmMSet *mset;
  NcmDataset *dset;
  NcmLikelihood *lh;
} TestNcmFitCovarScale;

static void _test_ncm_fit_covar_scale_new (TestNcmFitCovarScale *test, const gdouble mu0, const gboolean walls);
static void _test_ncm_fit_covar_scale_free (TestNcmFitCovarScale *test);

static void test_ncm_fit_covar_indefinite (void);
static void test_ncm_fit_covar_ls_J_accurate (void);
static void test_ncm_fit_covar_sub_fit_accurate (void);
static void test_ncm_fit_covar_scale_step (gconstpointer pdata);
static void test_ncm_fit_covar_scale_domain (gconstpointer pdata);
static void test_ncm_fit_covar_scale_large_x (gconstpointer pdata);
static void test_ncm_fit_covar_scale_accurate (void);
static void test_ncm_fit_covar_two_params (gconstpointer pdata);
static void test_ncm_fit_covar_hessian_estimate (void);
static void test_ncm_fit_covar_hessian_estimate_spectral (void);
static void test_ncm_fit_covar_hessian_non_finite (void);
static void test_ncm_fit_covar_hessian_non_finite_subprocess (void);
static void test_ncm_fit_covar_singular (void);
static void test_ncm_fit_covar_singular_subprocess (void);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_set_nonfatal_assertions ();

  g_test_add_func ("/ncm/fit/covar/indefinite", &test_ncm_fit_covar_indefinite);
  g_test_add_func ("/ncm/fit/covar/ls_J_accurate", &test_ncm_fit_covar_ls_J_accurate);
  g_test_add_func ("/ncm/fit/covar/sub_fit_accurate", &test_ncm_fit_covar_sub_fit_accurate);
  g_test_add_data_func ("/ncm/fit/covar/scale_step", GINT_TO_POINTER (NCM_DIFF_METHOD_RICHARDSON_CENTRAL), &test_ncm_fit_covar_scale_step);
  g_test_add_data_func ("/ncm/fit/covar/spectral/scale_step", GINT_TO_POINTER (NCM_DIFF_METHOD_SPECTRAL), &test_ncm_fit_covar_scale_step);
  g_test_add_data_func ("/ncm/fit/covar/scale_domain", GINT_TO_POINTER (NCM_DIFF_METHOD_RICHARDSON_CENTRAL), &test_ncm_fit_covar_scale_domain);
  g_test_add_data_func ("/ncm/fit/covar/spectral/scale_domain", GINT_TO_POINTER (NCM_DIFF_METHOD_SPECTRAL), &test_ncm_fit_covar_scale_domain);
  g_test_add_data_func ("/ncm/fit/covar/scale_large_x", GINT_TO_POINTER (NCM_DIFF_METHOD_RICHARDSON_CENTRAL), &test_ncm_fit_covar_scale_large_x);
  g_test_add_data_func ("/ncm/fit/covar/spectral/scale_large_x", GINT_TO_POINTER (NCM_DIFF_METHOD_SPECTRAL), &test_ncm_fit_covar_scale_large_x);
  g_test_add_func ("/ncm/fit/covar/scale_accurate", &test_ncm_fit_covar_scale_accurate);
  g_test_add_data_func ("/ncm/fit/covar/two_params", GINT_TO_POINTER (NCM_DIFF_METHOD_RICHARDSON_CENTRAL), &test_ncm_fit_covar_two_params);
  g_test_add_data_func ("/ncm/fit/covar/spectral/two_params", GINT_TO_POINTER (NCM_DIFF_METHOD_SPECTRAL), &test_ncm_fit_covar_two_params);
  g_test_add_func ("/ncm/fit/covar/hessian_estimate", &test_ncm_fit_covar_hessian_estimate);
  g_test_add_func ("/ncm/fit/covar/spectral/hessian_estimate", &test_ncm_fit_covar_hessian_estimate_spectral);
  g_test_add_func ("/ncm/fit/covar/hessian_non_finite", &test_ncm_fit_covar_hessian_non_finite);
  g_test_add_func ("/ncm/fit/covar/hessian_non_finite/subprocess", &test_ncm_fit_covar_hessian_non_finite_subprocess);
  g_test_add_func ("/ncm/fit/covar/singular", &test_ncm_fit_covar_singular);
  g_test_add_func ("/ncm/fit/covar/singular/subprocess", &test_ncm_fit_covar_singular_subprocess);

  g_test_run ();
}

static void
_test_ncm_fit_covar_scale_new (TestNcmFitCovarScale *test, const gdouble mu0, const gboolean walls)
{
  const gdouble sigma = TEST_NCM_FIT_COVAR_SIGMA;
  NcmVector *mean     = ncm_vector_new (1);
  NcmMatrix *cov      = ncm_matrix_new (1, 1);

  test->data  = ncm_data_gauss_cov_mvnd_new (1);
  test->model = ncm_model_mvnd_new (1);
  test->mset  = ncm_mset_new (NCM_MODEL (test->model), NULL, NULL);
  test->dset  = ncm_dataset_new_list (test->data, NULL);
  test->lh    = ncm_likelihood_new (test->dset);

  ncm_vector_set (mean, 0, mu0);
  ncm_matrix_set (cov, 0, 0, sigma * sigma);
  ncm_data_gauss_cov_mvnd_set_cov_mean (test->data, mean, cov);

  ncm_model_param_set_upper_bound (NCM_MODEL (test->model), 0, mu0 + 50.0);
  ncm_model_param_set_lower_bound (NCM_MODEL (test->model), 0, mu0 - 50.0);
  ncm_model_param_set_scale (NCM_MODEL (test->model), 0, sigma);
  ncm_model_param_set (NCM_MODEL (test->model), 0, mu0);

  if (walls)
    ncm_likelihood_priors_take (test->lh, NCM_PRIOR (ncm_prior_flat_param_new (NCM_MODEL (test->model), 0, mu0 - 50.0 * sigma, mu0 + 50.0 * sigma, 5.0e-3)));

  ncm_mset_param_set_all_ftype (test->mset, NCM_PARAM_TYPE_FREE);

  ncm_vector_free (mean);
  ncm_matrix_free (cov);
}

static void
_test_ncm_fit_covar_scale_free (TestNcmFitCovarScale *test)
{
  ncm_likelihood_free (test->lh);
  ncm_dataset_free (test->dset);
  ncm_mset_free (test->mset);
  ncm_model_mvnd_free (test->model);
  ncm_data_gauss_cov_mvnd_free (test->data);
}

static void
test_ncm_fit_covar_indefinite (void)
{
  /*
   * -2 ln L = 0.1 [100 (x2 - x1^2)^2 + (1 - x1)^2] has, at (0.3, 1), the Hessian
   * H = [[-29, -12], [-12, 20]]: indefinite, so the covariance takes the LU fallback.
   * It must still be (H / 2)^-1, and the log-determinant -ln |det (H / 2)|.
   */
  NcmModelRosenbrock *mrb = ncm_model_rosenbrock_new ();
  NcmDataRosenbrock *drb  = ncm_data_rosenbrock_new ();
  NcmMSet *mset           = ncm_mset_new (NCM_MODEL (mrb), NULL, NULL);
  NcmDataset *dset        = ncm_dataset_new_list (drb, NULL);
  NcmLikelihood *lh       = ncm_likelihood_new (dset);
  NcmFit *fit;
  const gdouble F[2][2] = {
    {
      -14.5, -6.0
    }, {
      -6.0, 10.0
    }
  };
  const gdouble det     = F[0][0] * F[1][1] - F[0][1] * F[1][0];
  const gdouble C[2][2] = {
    {
      F[1][1] / det, -F[0][1] / det
    }, {
      -F[1][0] / det, F[0][0] / det
    }
  };
  guint i, j;

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);
  fit = ncm_fit_factory (NCM_FIT_TYPE_NLOPT, "ln-neldermead", lh, mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);

  ncm_model_param_set (NCM_MODEL (mrb), NCM_MODEL_ROSENBROCK_X1, 0.3);
  ncm_model_param_set (NCM_MODEL (mrb), NCM_MODEL_ROSENBROCK_X2, 1.0);

  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*covariance matrix not positive definite*");
  ncm_fit_obs_fisher (fit);
  g_test_assert_expected_messages ();

  for (i = 0; i < 2; i++)
    for (j = 0; j < 2; j++)
      ncm_assert_cmpdouble_e (ncm_matrix_get (ncm_fit_state_peek_covar (ncm_fit_peek_state (fit)), i, j), ==, C[i][j], 1.0e-8, 0.0);

  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*covariance matrix not positive definite*");
  ncm_assert_cmpdouble_e (ncm_fit_numdiff_m2lnL_lndet_covar (fit), ==, -log (fabs (det)), 1.0e-8, 0.0);
  g_test_assert_expected_messages ();

  ncm_fit_free (fit);
  ncm_likelihood_free (lh);
  ncm_dataset_free (dset);
  ncm_mset_free (mset);
  ncm_data_rosenbrock_free (drb);
  ncm_model_rosenbrock_free (mrb);
}

static void
test_ncm_fit_covar_ls_J_accurate (void)
{
  /* One prior on top of d data points: J is (d + 1) x d, not square. The accurate
   * Jacobian must agree with the forward one to the latter's error. */
  const guint d                  = 3;
  NcmRNG *rng                    = ncm_rng_seeded_new (NULL, 20260930);
  NcmDataGaussCovMVND *data_mvnd = ncm_data_gauss_cov_mvnd_new_full (d, 1.0e-2, 1.0, 50.0, -1.0, 1.0, rng);
  NcmModelMVND *model            = ncm_model_mvnd_new (d);
  NcmMSet *mset                  = ncm_mset_new (NCM_MODEL (model), NULL, NULL);
  NcmDataset *dset               = ncm_dataset_new_list (data_mvnd, NULL);
  NcmLikelihood *lh              = ncm_likelihood_new (dset);
  NcmMatrix *J_fo                = ncm_matrix_new (d + 1, d);
  NcmMatrix *J_ac                = ncm_matrix_new (d + 1, d);
  NcmFit *fit;
  guint i, j;

  ncm_likelihood_priors_take (lh, NCM_PRIOR (ncm_prior_gauss_param_new (NCM_MODEL (model), 0, 0.3, 0.2)));
  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);

  for (i = 0; i < d; i++)
    ncm_model_orig_param_set (NCM_MODEL (model), i, 0.1 * (i + 1.0));

  fit = ncm_fit_factory (NCM_FIT_TYPE_GSL_LS, NULL, lh, mset, NCM_FIT_GRAD_NUMDIFF_FORWARD);
  ncm_fit_ls_J (fit, J_fo);
  ncm_fit_set_grad_type (fit, NCM_FIT_GRAD_NUMDIFF_ACCURATE);
  ncm_fit_ls_J (fit, J_ac);

  for (i = 0; i < d + 1; i++)
    for (j = 0; j < d; j++)
      ncm_assert_cmpdouble_e (ncm_matrix_get (J_ac, i, j), ==, ncm_matrix_get (J_fo, i, j), 1.0e-6, 1.0e-6);

  ncm_fit_free (fit);
  ncm_matrix_free (J_fo);
  ncm_matrix_free (J_ac);
  ncm_likelihood_free (lh);
  ncm_dataset_free (dset);
  ncm_mset_free (mset);
  ncm_model_mvnd_free (model);
  ncm_data_gauss_cov_mvnd_free (data_mvnd);
  ncm_rng_free (rng);
}

static void
test_ncm_fit_covar_sub_fit_accurate (void)
{
  /*
   * The fit varies theta0 and its sub-fit profiles theta1 of a Gaussian with
   * covariance C. The profile of -2 ln L is (theta0 - y0)^2 / C00, so its gradient is
   * 2 (theta0 - y0) / C00 and its Fisher matrix 1 / C00. The accurate derivatives must
   * rerun the sub-fit at every point, as the forward and central ones do.
   */
  NcmRNG *rng                    = ncm_rng_seeded_new (NULL, 20260930);
  NcmDataGaussCovMVND *data_mvnd = ncm_data_gauss_cov_mvnd_new_full (2, 1.0e-2, 1.0, 50.0, -1.0, 1.0, rng);
  NcmModelMVND *model            = ncm_model_mvnd_new (2);
  NcmMSet *mset                  = ncm_mset_new (NCM_MODEL (model), NULL, NULL);
  NcmDataset *dset               = ncm_dataset_new_list (data_mvnd, NULL);
  NcmLikelihood *lh              = ncm_likelihood_new (dset);
  NcmVector *y                   = ncm_data_gauss_cov_peek_mean (NCM_DATA_GAUSS_COV (data_mvnd));
  NcmMatrix *C                   = ncm_data_gauss_cov_peek_cov (NCM_DATA_GAUSS_COV (data_mvnd));
  NcmVector *grad                = ncm_vector_new (1);
  const gdouble theta0           = 0.1;
  const gdouble C00              = ncm_matrix_get (C, 0, 0);
  NcmMSet *mset_sub;
  NcmFit *fit, *sub_fit;

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);
  ncm_mset_param_set_ftype (mset, ncm_model_mvnd_id (), 1, NCM_PARAM_TYPE_FIXED);
  fit = ncm_fit_factory (NCM_FIT_TYPE_NLOPT, "ln-neldermead", lh, mset, NCM_FIT_GRAD_NUMDIFF_ACCURATE);

  /* The models are shared, the free-parameter maps are not. */
  mset_sub = ncm_mset_shallow_copy (mset, NULL);
  ncm_mset_param_set_ftype (mset_sub, ncm_model_mvnd_id (), 0, NCM_PARAM_TYPE_FIXED);
  ncm_mset_param_set_ftype (mset_sub, ncm_model_mvnd_id (), 1, NCM_PARAM_TYPE_FREE);
  ncm_mset_prepare_fparam_map (mset_sub);
  sub_fit = ncm_fit_factory (NCM_FIT_TYPE_GSL_LS, NULL, lh, mset_sub, NCM_FIT_GRAD_NUMDIFF_FORWARD);
  ncm_fit_set_sub_fit (fit, sub_fit);

  g_assert_cmpuint (ncm_mset_fparams_len (mset), ==, 1);
  g_assert_cmpuint (ncm_mset_fparam_get_pi (mset, 0)->pid, ==, 0);
  g_assert_cmpuint (ncm_mset_fparams_len (mset_sub), ==, 1);
  g_assert_cmpuint (ncm_mset_fparam_get_pi (mset_sub, 0)->pid, ==, 1);

  /* theta1 away from its profile value. */
  ncm_model_orig_param_set (NCM_MODEL (model), 0, theta0);
  ncm_model_orig_param_set (NCM_MODEL (model), 1, ncm_vector_get (y, 1) + 0.5);

  ncm_fit_m2lnL_grad (fit, grad);
  ncm_assert_cmpdouble_e (ncm_vector_get (grad, 0), ==, 2.0 * (theta0 - ncm_vector_get (y, 0)) / C00, 1.0e-6, 0.0);

  ncm_fit_obs_fisher (fit);
  ncm_assert_cmpdouble_e (ncm_matrix_get (ncm_fit_state_peek_covar (ncm_fit_peek_state (fit)), 0, 0), ==, C00, 1.0e-6, 0.0);

  ncm_fit_free (fit);
  ncm_fit_free (sub_fit);
  ncm_vector_free (grad);
  ncm_likelihood_free (lh);
  ncm_dataset_free (dset);
  ncm_mset_free (mset_sub);
  ncm_mset_free (mset);
  ncm_model_mvnd_free (model);
  ncm_data_gauss_cov_mvnd_free (data_mvnd);
  ncm_rng_free (rng);
}

/*
 * The Hessian takes its steps from the scale of mu (1e-3), which keeps them between the
 * walls, and not from |mu| = 150, whose first step (1.66) is far beyond them: the
 * covariance is sigma^2 whatever the value of the parameter.
 */
static void
test_ncm_fit_covar_scale_step (gconstpointer pdata)
{
  const gdouble mu0   = 150.0;
  const gdouble sigma = TEST_NCM_FIT_COVAR_SIGMA;
  TestNcmFitCovarScale test;
  NcmFit *fit;

  _test_ncm_fit_covar_scale_new (&test, mu0, TRUE);

  fit = ncm_fit_factory (NCM_FIT_TYPE_NLOPT, "ln-neldermead", test.lh, test.mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  ncm_fit_set_fisher_diff_method (fit, GPOINTER_TO_INT (pdata));
  ncm_fit_obs_fisher (fit);

  ncm_assert_cmpdouble_e (ncm_matrix_get (ncm_fit_state_peek_covar (ncm_fit_peek_state (fit)), 0, 0), ==, sigma * sigma, 1.0e-6, 0.0);
  /* The point is restored */
  g_assert_cmpfloat (ncm_model_param_get (NCM_MODEL (test.model), 0), ==, mu0);

  ncm_fit_free (fit);
  _test_ncm_fit_covar_scale_free (&test);
}

/*
 * A domain set on the NcmDiff of the fit is in the units of the parameters: with the
 * domain mu0 -+ 10 sigma the covariance is sigma^2 (relative error measured: 2.1e-11).
 */
static void
test_ncm_fit_covar_scale_domain (gconstpointer pdata)
{
  const gdouble mu0   = 150.0;
  const gdouble sigma = TEST_NCM_FIT_COVAR_SIGMA;
  NcmVector *lb       = ncm_vector_new (1);
  NcmVector *ub       = ncm_vector_new (1);
  TestNcmFitCovarScale test;
  NcmFit *fit;

  _test_ncm_fit_covar_scale_new (&test, mu0, TRUE);

  ncm_vector_set (lb, 0, mu0 - 10.0 * sigma);
  ncm_vector_set (ub, 0, mu0 + 10.0 * sigma);

  fit = ncm_fit_factory (NCM_FIT_TYPE_NLOPT, "ln-neldermead", test.lh, test.mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  ncm_fit_set_fisher_diff_method (fit, GPOINTER_TO_INT (pdata));
  ncm_diff_set_domain (ncm_fit_peek_diff (fit), lb, ub);
  ncm_fit_obs_fisher (fit);

  ncm_assert_cmpdouble_e (ncm_matrix_get (ncm_fit_state_peek_covar (ncm_fit_peek_state (fit)), 0, 0), ==, sigma * sigma, 1.0e-8, 0.0);

  ncm_fit_free (fit);
  ncm_vector_free (lb);
  ncm_vector_free (ub);
  _test_ncm_fit_covar_scale_free (&test);
}

/*
 * The steps are exact in the parameter: at mu0 = 1e7, 1e10 scales from the origin, the
 * covariance is sigma^2 (relative error measured: 5.4e-11). The points of the spectral
 * window are rounded to the doubles at 1e7, 1.9e-6 scales apart: its relative error is
 * 7.4e-8.
 */
static void
test_ncm_fit_covar_scale_large_x (gconstpointer pdata)
{
  const gdouble mu0   = 1.0e7;
  const gdouble sigma = TEST_NCM_FIT_COVAR_SIGMA;
  TestNcmFitCovarScale test;
  NcmFit *fit;

  _test_ncm_fit_covar_scale_new (&test, mu0, FALSE);

  fit = ncm_fit_factory (NCM_FIT_TYPE_NLOPT, "ln-neldermead", test.lh, test.mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  ncm_fit_set_fisher_diff_method (fit, GPOINTER_TO_INT (pdata));
  ncm_fit_obs_fisher (fit);

  ncm_assert_cmpdouble_e (ncm_matrix_get (ncm_fit_state_peek_covar (ncm_fit_peek_state (fit)), 0, 0), ==, sigma * sigma, (GPOINTER_TO_INT (pdata) == NCM_DIFF_METHOD_SPECTRAL) ? 1.0e-6 : 1.0e-8, 0.0);
  g_assert_cmpfloat (ncm_model_param_get (NCM_MODEL (test.model), 0), ==, mu0);

  ncm_fit_free (fit);
  _test_ncm_fit_covar_scale_free (&test);
}

/*
 * The accurate gradient and least-squares Jacobian take the same steps: half a sigma from
 * mu0, between the walls, the gradient of -2 ln L is 1 / sigma (relative error measured:
 * 2.3e-11) and the derivative of the data residual (mu - mu0) / sigma is 1 / sigma (1.1e-16).
 */
static void
test_ncm_fit_covar_scale_accurate (void)
{
  const gdouble mu0   = 150.0;
  const gdouble sigma = TEST_NCM_FIT_COVAR_SIGMA;
  const gdouble mu    = mu0 + 0.5 * sigma;
  NcmVector *grad     = ncm_vector_new (1);
  NcmMatrix *J        = ncm_matrix_new (2, 1);
  TestNcmFitCovarScale test;
  NcmFit *fit;

  _test_ncm_fit_covar_scale_new (&test, mu0, TRUE);
  ncm_model_param_set (NCM_MODEL (test.model), 0, mu);

  fit = ncm_fit_factory (NCM_FIT_TYPE_GSL_LS, NULL, test.lh, test.mset, NCM_FIT_GRAD_NUMDIFF_ACCURATE);

  ncm_fit_m2lnL_grad (fit, grad);
  ncm_assert_cmpdouble_e (ncm_vector_get (grad, 0), ==, 2.0 * (mu - mu0) / (sigma * sigma), 1.0e-8, 0.0);
  g_assert_cmpfloat (ncm_model_param_get (NCM_MODEL (test.model), 0), ==, mu);

  g_assert_cmpuint (ncm_fit_state_get_data_len (ncm_fit_peek_state (fit)), ==, 2);
  ncm_fit_ls_J (fit, J);
  ncm_assert_cmpdouble_e (fabs (ncm_matrix_get (J, 0, 0)), ==, 1.0 / sigma, 1.0e-10, 0.0);
  g_assert_cmpfloat (ncm_model_param_get (NCM_MODEL (test.model), 0), ==, mu);

  ncm_fit_free (fit);
  ncm_vector_free (grad);
  ncm_matrix_free (J);
  _test_ncm_fit_covar_scale_free (&test);
}

/*
 * Two free parameters with the covariance sigma^2 [[1, 0.9], [0.9, 4]] and scales equal to
 * their widths: the covariance of ncm_fit_obs_fisher is the one of the data, for the
 * Richardson and for the spectral Hessian of NcmFit:fisher-diff-method (relative errors
 * measured: 3.1e-11 and 1.4e-13).
 */
static void
test_ncm_fit_covar_two_params (gconstpointer pdata)
{
  const gdouble sigma   = TEST_NCM_FIT_COVAR_SIGMA;
  const gdouble mu0[2]  = {150.0, -3.0};
  const gdouble C[2][2] = {
    {
      1.0, 0.9
    }, {
      0.9, 4.0
    }
  };
  NcmDataGaussCovMVND *data = ncm_data_gauss_cov_mvnd_new (2);
  NcmModelMVND *model       = ncm_model_mvnd_new (2);
  NcmMSet *mset             = ncm_mset_new (NCM_MODEL (model), NULL, NULL);
  NcmDataset *dset          = ncm_dataset_new_list (data, NULL);
  NcmLikelihood *lh         = ncm_likelihood_new (dset);
  NcmVector *mean           = ncm_vector_new (2);
  NcmMatrix *cov            = ncm_matrix_new (2, 2);
  NcmMatrix *covar;
  NcmFit *fit;
  guint i, j;

  for (i = 0; i < 2; i++)
  {
    ncm_vector_set (mean, i, mu0[i]);

    for (j = 0; j < 2; j++)
      ncm_matrix_set (cov, i, j, C[i][j] * sigma * sigma);
  }

  ncm_data_gauss_cov_mvnd_set_cov_mean (data, mean, cov);

  for (i = 0; i < 2; i++)
  {
    ncm_model_param_set_upper_bound (NCM_MODEL (model), i, mu0[i] + 50.0);
    ncm_model_param_set_lower_bound (NCM_MODEL (model), i, mu0[i] - 50.0);
    ncm_model_param_set_scale (NCM_MODEL (model), i, sqrt (C[i][i]) * sigma);
    ncm_model_param_set (NCM_MODEL (model), i, mu0[i]);
  }

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);

  fit = ncm_fit_factory (NCM_FIT_TYPE_NLOPT, "ln-neldermead", lh, mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  ncm_fit_set_fisher_diff_method (fit, GPOINTER_TO_INT (pdata));
  ncm_fit_obs_fisher (fit);

  covar = ncm_fit_state_peek_covar (ncm_fit_peek_state (fit));

  for (i = 0; i < 2; i++)
  {
    for (j = 0; j < 2; j++)
    {
      ncm_assert_cmpdouble_e (ncm_matrix_get (covar, i, j), ==, C[i][j] * sigma * sigma, 1.0e-6, 0.0);
    }

    g_assert_cmpfloat (ncm_model_param_get (NCM_MODEL (model), i), ==, mu0[i]);
  }

  ncm_fit_free (fit);
  ncm_vector_free (mean);
  ncm_matrix_free (cov);
  ncm_likelihood_free (lh);
  ncm_dataset_free (dset);
  ncm_mset_free (mset);
  ncm_model_mvnd_free (model);
  ncm_data_gauss_cov_mvnd_free (data);
}

/*
 * A scale a thousand times smaller than the width: the differences of -2 ln L are close
 * to its rounding, the error estimate of the Hessian exceeds the entry (measured: 1.64
 * times) and a warning names the parameter. The covariance is still sigma^2 (relative
 * error measured: 3.3e-7).
 */
static void
test_ncm_fit_covar_hessian_estimate (void)
{
  const gdouble sigma = TEST_NCM_FIT_COVAR_SIGMA;
  TestNcmFitCovarScale test;
  NcmFit *fit;

  _test_ncm_fit_covar_scale_new (&test, 150.0, FALSE);
  ncm_model_param_set_scale (NCM_MODEL (test.model), 0, 1.0e-3 * sigma);

  fit = ncm_fit_factory (NCM_FIT_TYPE_NLOPT, "ln-neldermead", test.lh, test.mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);

  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*error estimate of the Hessian of -2lnL with respect to `NcmModelMVND:mu_0'*");
  ncm_fit_obs_fisher (fit);
  g_test_assert_expected_messages ();

  ncm_assert_cmpdouble_e (ncm_matrix_get (ncm_fit_state_peek_covar (ncm_fit_peek_state (fit)), 0, 0), ==, sigma * sigma, 1.0e-5, 0.0);

  ncm_fit_free (fit);
  _test_ncm_fit_covar_scale_free (&test);
}

/*
 * With the spectral Hessian and a stated absolute precision of -2 ln L far above its
 * values, the error estimate exceeds the entry and the warning names
 * NcmDiff:func-abs-precision. The values have no such error and the covariance is
 * sigma^2 (relative error measured: 2.5e-12).
 */
static void
test_ncm_fit_covar_hessian_estimate_spectral (void)
{
  const gdouble sigma = TEST_NCM_FIT_COVAR_SIGMA;
  TestNcmFitCovarScale test;
  NcmFit *fit;

  _test_ncm_fit_covar_scale_new (&test, 150.0, FALSE);

  fit = ncm_fit_factory (NCM_FIT_TYPE_NLOPT, "ln-neldermead", test.lh, test.mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  ncm_fit_set_fisher_diff_method (fit, NCM_DIFF_METHOD_SPECTRAL);
  ncm_diff_set_func_abs_precision (ncm_fit_peek_diff (fit), 1.0e6);

  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*error estimate of the Hessian of -2lnL with respect to `NcmModelMVND:mu_0'*less precise than NcmDiff:func-abs-precision*");
  ncm_fit_obs_fisher (fit);
  g_test_assert_expected_messages ();

  ncm_assert_cmpdouble_e (ncm_matrix_get (ncm_fit_state_peek_covar (ncm_fit_peek_state (fit)), 0, 0), ==, sigma * sigma, 1.0e-8, 0.0);

  ncm_fit_free (fit);
  _test_ncm_fit_covar_scale_free (&test);
}

/* A scale that puts the first step beyond the walls, where -2 ln L overflows: the Hessian is not finite, an error. */
static void
test_ncm_fit_covar_hessian_non_finite (void)
{
  g_test_trap_subprocess ("/ncm/fit/covar/hessian_non_finite/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the Hessian of -2lnL with respect to `NcmModelMVND:mu_0' and `NcmModelMVND:mu_0' is*not finite at the steps*");
}

static void
test_ncm_fit_covar_hessian_non_finite_subprocess (void)
{
  TestNcmFitCovarScale test;
  NcmFit *fit;

  _test_ncm_fit_covar_scale_new (&test, 150.0, TRUE);
  ncm_model_param_set_scale (NCM_MODEL (test.model), 0, 1.0e5 * TEST_NCM_FIT_COVAR_SIGMA);

  fit = ncm_fit_factory (NCM_FIT_TYPE_NLOPT, "ln-neldermead", test.lh, test.mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);
  ncm_fit_obs_fisher (fit);
}

/* A free parameter -2 ln L does not depend on: the Fisher matrix is singular, an error after the warning that it is not positive definite. */
static void
test_ncm_fit_covar_singular (void)
{
  g_test_trap_subprocess ("/ncm/fit/covar/singular/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the Fisher matrix is singular*");
}

static void
test_ncm_fit_covar_singular_subprocess (void)
{
  NcmModelRosenbrock *mrb = ncm_model_rosenbrock_new ();
  TestNcmFitCovarScale test;
  NcmFit *fit;

  _test_ncm_fit_covar_scale_new (&test, 150.0, FALSE);
  ncm_mset_set (test.mset, NCM_MODEL (mrb), NULL);
  ncm_mset_param_set_all_ftype (test.mset, NCM_PARAM_TYPE_FREE);

  fit = ncm_fit_factory (NCM_FIT_TYPE_NLOPT, "ln-neldermead", test.lh, test.mset, NCM_FIT_GRAD_NUMDIFF_CENTRAL);

  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*covariance matrix not positive definite*");
  ncm_fit_obs_fisher (fit);
}

