/***************************************************************************
 *            test_nc_halo_model_integrator.c
 *
 *  Thu Dec 10 13:20:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_nc_halo_model_integrator.c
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

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */

#undef GSL_RANGE_CHECK_OFF
#include <numcosmo/numcosmo.h>
#include <math.h>
#include <glib.h>
#include <glib-object.h>
#include <gsl/gsl_integration.h>

/* Width in ln M of the block whose edges give the slope of the weights at M_min */
#define TEST_BLOCK (0.5 * M_LN10)

/*
 * Largest wavenumbers of the linear spectra, in 1 / Mpc. For the power-law spectrum the
 * variance reaches down to 1.6e-7 solar masses, below the M_min of every call of the tests.
 * For the two-fluid spectrum with the cut, the calibration of the filter fails at 1e5.
 */
#define TEST_KMAX_LIN (1.0e6)
#define TEST_KMAX_LIN_CUT (1.0e3)

typedef struct _TestNcHaloModelIntegrator
{
  NcHICosmo *cosmo;
  NcHaloMassFunction *mfp;
  NcHaloBias *bias;
  NcHaloMassSummary *hms;
  NcHaloDensityProfile *dp;
  NcHaloModelIntegrator *hmi;
  GArray *k;
  GArray *I_1_1;
  GArray *I_2_0;
  gsl_integration_workspace *ws;
  gdouble k_error;
} TestNcHaloModelIntegrator;

/* One of the four integrands of the reference, at fixed redshift and wavenumber */
typedef struct _TestIntegrand
{
  TestNcHaloModelIntegrator *test;
  gdouble z;
  gdouble k;
  guint which;
} TestIntegrand;

/* An error expected from the integrator: its NcHaloModelIntegratorError code and a pattern of its message */
typedef struct _TestError
{
  gint code;
  const gchar *pattern;
} TestError;

enum
{
  TEST_INTEGRAND_W_M = 0,
  TEST_INTEGRAND_W_B,
  TEST_INTEGRAND_TWO_HALO,
  TEST_INTEGRAND_ONE_HALO,
};

void test_nc_halo_model_integrator_new (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_new_cut (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_new_converted (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_new_mean_critical (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_new_Delta (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_new_fof (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_new_st_ellip (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_new_short (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_new_large_kmin (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_free (TestNcHaloModelIntegrator *test, gconstpointer pdata);

void test_nc_halo_model_integrator_reference (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_sum_rule (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_stopping_rule (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_properties (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_tables (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_tables_if_needed (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_tables_filter_range (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_tables_filter_reltol_z (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_tables_range (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_tables_line_error (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_error (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_eval_error (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_components_bias_subprocess (TestNcHaloModelIntegrator *test, gconstpointer pdata);
void test_nc_halo_model_integrator_components_powspec_subprocess (TestNcHaloModelIntegrator *test, gconstpointer pdata);

#define TEST_NC_HALO_MODEL_INTEGRATOR_ADD(name, new_func, func, data)                   \
        g_test_add ("/nc/halo_model_integrator/" name, TestNcHaloModelIntegrator, data, \
                    &new_func, &func, &test_nc_halo_model_integrator_free)

gint
main (gint argc, gchar *argv[])
{
  static const TestError error_kind     = {NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF, "nc_halo_model_integrator_eval: the mass function uses the mean mass definition and the mass summary the critical one."};
  static const TestError error_Delta    = {NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF, "nc_halo_model_integrator_eval: the mass function uses Delta = 200 (mean) and the mass summary Delta = 500 (mean)."};
  static const TestError error_fof      = {NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF, "nc_halo_model_integrator_eval: the mass function uses the friends-of-friends mass definition*"};
  static const TestError error_fraction = {NC_HALO_MODEL_INTEGRATOR_ERROR_FRACTION, "nc_halo_model_integrator_eval: the halos above *a fraction above 1 means*"};
  static const TestError error_lower    = {NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_LIMIT, "nc_halo_model_integrator_eval: the lower mass limit reached the smallest mass of the variance*"};
  static const TestError error_upper    = {NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_LIMIT, "nc_halo_model_integrator_eval: the upper mass limit reached the largest mass of the variance*"};

  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("reference", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_reference, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("reference/cut", test_nc_halo_model_integrator_new_cut, test_nc_halo_model_integrator_reference, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("reference/converted", test_nc_halo_model_integrator_new_converted, test_nc_halo_model_integrator_reference, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("sum_rule", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_sum_rule, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("sum_rule/cut", test_nc_halo_model_integrator_new_cut, test_nc_halo_model_integrator_sum_rule, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("stopping_rule", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_stopping_rule, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("stopping_rule/cut", test_nc_halo_model_integrator_new_cut, test_nc_halo_model_integrator_stopping_rule, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("properties", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_properties, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("tables", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_tables, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("tables/cut", test_nc_halo_model_integrator_new_cut, test_nc_halo_model_integrator_tables, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("tables/if_needed", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_tables_if_needed, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("tables/filter_range", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_tables_filter_range, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("tables/filter_reltol_z", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_tables_filter_reltol_z, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("tables/range", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_tables_range, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("tables/line_error", test_nc_halo_model_integrator_new_mean_critical, test_nc_halo_model_integrator_tables_line_error, NULL);

  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("components/bias", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_error,
                                     "/nc/halo_model_integrator/components/bias/subprocess:*uses another mass function than the one of the integrator*");
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("components/bias/subprocess", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_components_bias_subprocess, NULL);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("components/powspec", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_error,
                                     "/nc/halo_model_integrator/components/powspec/subprocess:*uses another power spectrum than the linear power spectrum*");
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("components/powspec/subprocess", test_nc_halo_model_integrator_new, test_nc_halo_model_integrator_components_powspec_subprocess, NULL);

  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("mass_def/kind", test_nc_halo_model_integrator_new_mean_critical, test_nc_halo_model_integrator_eval_error, &error_kind);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("mass_def/Delta", test_nc_halo_model_integrator_new_Delta, test_nc_halo_model_integrator_eval_error, &error_Delta);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("mass_def/fof", test_nc_halo_model_integrator_new_fof, test_nc_halo_model_integrator_eval_error, &error_fof);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("fraction", test_nc_halo_model_integrator_new_st_ellip, test_nc_halo_model_integrator_eval_error, &error_fraction);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("mass_range", test_nc_halo_model_integrator_new_short, test_nc_halo_model_integrator_eval_error, &error_lower);
  TEST_NC_HALO_MODEL_INTEGRATOR_ADD ("mass_range/upper", test_nc_halo_model_integrator_new_large_kmin, test_nc_halo_model_integrator_eval_error, &error_upper);

  g_test_run ();

  return 0;
}

/* The transform of the profile of a halo of mass M at redshift z and comoving wavenumber k */
static gdouble
_u (TestNcHaloModelIntegrator *test, const gdouble M, const gdouble z, const gdouble k)
{
  const gdouble c       = nc_halo_mass_summary_concentration_at_mass (test->hms, test->cosmo, M, z);
  const gdouble r_Delta = cbrt (3.0 * M / (4.0 * M_PI * nc_halo_mass_summary_Delta_rho_bg (test->hms, test->cosmo, z)));

  return nc_halo_density_profile_eval_dl_fourier (test->dp, k * (1.0 + z) * r_Delta / c, c);
}

/* w_m = (dn/dlnM) M / rho_m and w_b = w_m b at the mass exp (lnM) */
static void
_weights (TestNcHaloModelIntegrator *test, const gdouble lnM, const gdouble z, gdouble *w_m, gdouble *w_b)
{
  const gdouble rho_m = nc_hicosmo_Omega_m0h2 (test->cosmo) * ncm_c_crit_mass_density_h2_solar_mass_Mpc3 ();
  const gdouble sigma = nc_halo_mass_function_sigma_lnM (test->mfp, test->cosmo, lnM, z);

  *w_m = nc_halo_mass_function_dn_dlnM (test->mfp, test->cosmo, lnM, z) * exp (lnM) / rho_m;
  *w_b = *w_m * nc_halo_bias_eval (test->bias, test->cosmo, sigma, lnM, z);
}

static gdouble
_integrand (gdouble lnM, gpointer params)
{
  TestIntegrand *ti   = (TestIntegrand *) params;
  const gdouble rho_m = nc_hicosmo_Omega_m0h2 (ti->test->cosmo) * ncm_c_crit_mass_density_h2_solar_mass_Mpc3 ();
  gdouble w_m, w_b, u;

  _weights (ti->test, lnM, ti->z, &w_m, &w_b);

  switch (ti->which)
  {
    case TEST_INTEGRAND_W_M:

      return w_m;

    case TEST_INTEGRAND_W_B:

      return w_b;

    case TEST_INTEGRAND_TWO_HALO:
      u = _u (ti->test, exp (lnM), ti->z, ti->k);

      return w_b * u;

    default:
      u = _u (ti->test, exp (lnM), ti->z, ti->k);

      return w_m * exp (lnM) / rho_m * u * u;
  }
}

/* The integral of one integrand from lnMa to lnMb, by adaptive Gauss-Kronrod quadrature */
static gdouble
_integrate (TestNcHaloModelIntegrator *test, const guint which, const gdouble z, const gdouble k, const gdouble lnMa, const gdouble lnMb)
{
  TestIntegrand ti = {test, z, k, which};
  gsl_function F   = {&_integrand, &ti};
  gdouble res, err;

  gsl_integration_qag (&F, lnMa, lnMb, 0.0, 1.0e-11, 10000, GSL_INTEG_GAUSS61, test->ws, &res, &err);

  return res;
}

/*
 * The tail below the lower edge of a weight that is w_a there and w_b half a decade
 * above: the integral of its power-law continuation, at most the missing fraction. Writes
 * to frac the ratio of the integral of the continuation times (M / M_edge)^p to that
 * integral, slope / (slope + p), or 1 when the weight does not grow with the mass.
 */
static gdouble
_tail (const gdouble w_a, const gdouble w_b, const gdouble missing, const gdouble p, gdouble *frac)
{
  if ((w_a > 0.0) && (w_b > w_a))
  {
    const gdouble slope = log (w_b / w_a) / TEST_BLOCK;

    *frac = slope / (slope + p);

    return GSL_MIN (w_a / slope, missing);
  }

  *frac = 1.0;

  return missing;
}

/* An integrator for mfp and bias, with the linear spectrum of the variance of mfp */
static NcHaloModelIntegrator *
_test_hmi_new (NcHaloMassFunction *mfp, NcHaloBias *bias)
{
  return nc_halo_model_integrator_new (ncm_powspec_filter_peek_powspec (nc_halo_mass_function_peek_psf (mfp)), mfp, bias);
}

/*
 * The largest differences between the tables of test->hmi and the integrals computed by a
 * second integrator at the tolerance 1e-8, on 6 redshifts times 24 wavenumbers of the ranges
 * of the tables, their ends included: of I_1^1, of I_2^0 and of P = P_lin (I_1^1)^2 + I_2^0,
 * all relative. The array reads agree with the scalar reads to rounding.
 */
static void
_test_nc_halo_model_integrator_table_errors (TestNcHaloModelIntegrator *test, gdouble *err_1, gdouble *err_2, gdouble *err_P)
{
  NcHaloModelIntegrator *ref = _test_hmi_new (test->mfp, test->bias);
  const gdouble zi           = nc_halo_model_integrator_get_zi (test->hmi);
  const gdouble zf           = nc_halo_model_integrator_get_zf (test->hmi);
  const gdouble lnkmin       = log (nc_halo_model_integrator_get_kmin (test->hmi));
  const gdouble lnkmax       = log (nc_halo_model_integrator_get_kmax (test->hmi));
  const guint n_z            = 6;
  const guint n_k            = 24;
  GArray *I_1_1              = NULL;
  GArray *I_2_0              = NULL;
  GArray *pk                 = NULL;
  guint i, j;

  nc_halo_model_integrator_set_reltol (ref, 1.0e-8);
  g_array_set_size (test->k, n_k);

  for (j = 0; j < n_k; j++)
    g_array_index (test->k, gdouble, j) = exp (lnkmin + (lnkmax - lnkmin) * j / (n_k - 1.0));

  *err_1 = 0.0;
  *err_2 = 0.0;
  *err_P = 0.0;

  for (i = 0; i < n_z; i++)
  {
    const gdouble z = zi + (zf - zi) * i / (n_z - 1.0);

    nc_halo_model_integrator_eval (ref, test->cosmo, test->dp, z, test->k, &test->I_1_1, &test->I_2_0, NULL, NULL, NULL, NULL);
    nc_halo_model_integrator_eval_array (test->hmi, z, test->k, &I_1_1, &I_2_0);
    nc_halo_model_integrator_eval_pk_array (test->hmi, test->cosmo, z, test->k, &pk);

    g_assert_cmpuint (I_1_1->len, ==, n_k);
    g_assert_cmpuint (I_2_0->len, ==, n_k);
    g_assert_cmpuint (pk->len, ==, n_k);

    for (j = 0; j < n_k; j++)
    {
      const gdouble k     = g_array_index (test->k, gdouble, j);
      const gdouble tab_1 = nc_halo_model_integrator_eval_I_1_1 (test->hmi, z, k);
      const gdouble tab_2 = nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k);
      const gdouble tab_P = nc_halo_model_integrator_eval_pk (test->hmi, test->cosmo, z, k);
      const gdouble ref_1 = g_array_index (test->I_1_1, gdouble, j);
      const gdouble ref_P = ncm_powspec_eval (nc_halo_model_integrator_peek_powspec (test->hmi), NCM_MODEL (test->cosmo), z, k) * ref_1 * ref_1 +
                            g_array_index (test->I_2_0, gdouble, j);

      ncm_assert_cmpdouble_e (g_array_index (I_1_1, gdouble, j), ==, tab_1, 1.0e-12, 0.0);
      ncm_assert_cmpdouble_e (g_array_index (I_2_0, gdouble, j), ==, tab_2, 1.0e-12, 0.0);
      ncm_assert_cmpdouble_e (g_array_index (pk, gdouble, j), ==, tab_P, 1.0e-12, 0.0);

      *err_1 = MAX (*err_1, fabs (tab_1 / ref_1 - 1.0));
      *err_2 = MAX (*err_2, fabs (tab_2 / g_array_index (test->I_2_0, gdouble, j) - 1.0));
      *err_P = MAX (*err_P, fabs (tab_P / ref_P - 1.0));
    }
  }

  g_array_unref (I_1_1);
  g_array_unref (I_2_0);
  g_array_unref (pk);
  nc_halo_model_integrator_free (ref);
}

/* Creates the calculators for the primordial model, the mass function and the mass summary */
static void
_test_nc_halo_model_integrator_build (TestNcHaloModelIntegrator *test, NcHIPrim *prim, const gdouble kmin, const gdouble kmax, NcMultiplicityFunc *mulf, const gint cm, const NcHaloMassSummaryMassDef mdef, const gdouble Delta)
{
  NcHIReion *reion      = NC_HIREION (nc_hireion_camb_new ());
  NcHICosmo *cosmo      = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, prim, NULL));
  NcDistance *dist      = nc_distance_new (3.0);
  NcTransferFunc *tf    = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml    = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));
  NcmPowspecFilter *psf = ncm_powspec_filter_new (NCM_POWSPEC (ps_ml), NCM_POWSPEC_FILTER_TYPE_TOPHAT);

  ncm_powspec_set_kmin (NCM_POWSPEC (ps_ml), kmin);
  ncm_powspec_set_kmax (NCM_POWSPEC (ps_ml), kmax);

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "Omegak", 0.0, NULL);

  test->cosmo = cosmo;
  test->mfp   = nc_halo_mass_function_new (dist, psf, mulf);
  test->bias  = NC_HALO_BIAS (nc_halo_bias_tinker_new (test->mfp));

  if (cm == 0)
  {
    test->hms = NC_HALO_MASS_SUMMARY (nc_halo_cm_duffy08_new (mdef, Delta));
  }
  else
  {
    NcGrowthFunc *gf = nc_growth_func_new ();

    test->hms = NC_HALO_MASS_SUMMARY (nc_halo_cm_ludlow16_new (mdef, Delta, test->mfp, gf));
    nc_growth_func_free (gf);
  }

  test->dp    = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_nfw_new (test->hms));
  test->hmi   = _test_hmi_new (test->mfp, test->bias);
  test->k     = g_array_new (FALSE, FALSE, sizeof (gdouble));
  test->I_1_1 = NULL;
  test->I_2_0 = NULL;
  test->ws    = gsl_integration_workspace_alloc (10000);

  test->k_error = 1.0;

  ncm_model_free (NCM_MODEL (reion));
  nc_distance_free (dist);
  nc_transfer_func_free (tf);
  nc_powspec_ml_free (ps_ml);
  ncm_powspec_filter_free (psf);
}

/* A power-law spectrum, Tinker08 and Duffy08 with the same definition, 200 times the mean density */
void
test_nc_halo_model_integrator_new (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcHIPrim *prim           = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcMultiplicityFunc *mulf = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_MEAN, 200.0));

  _test_nc_halo_model_integrator_build (test, prim, 1.0e-6, TEST_KMAX_LIN, mulf, 0, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0);

  ncm_model_free (NCM_MODEL (prim));
  nc_multiplicity_func_free (mulf);
}

/*
 * A spectrum with a small-scale cut (the two-fluid primordial model with its default table
 * and w = 1e-8), Tinker08 and NcHaloCMLudlow16 with 200 times the critical density.
 */
void
test_nc_halo_model_integrator_new_cut (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcHIPrim *prim           = NC_HIPRIM (g_object_new (NC_TYPE_HIPRIM_TWO_FLUIDS, "use-default-calib", TRUE, NULL));
  NcMultiplicityFunc *mulf = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_CRITICAL, 200.0));
  gdouble lnk_min, lnk_max;

  ncm_model_param_set_by_name (NCM_MODEL (prim), "lnw", log (1.0e-8), NULL);
  nc_hiprim_get_lnk_range (prim, &lnk_min, &lnk_max);

  _test_nc_halo_model_integrator_build (test, prim, 1.01 * exp (lnk_min), TEST_KMAX_LIN_CUT, mulf, 1, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0);

  ncm_model_free (NCM_MODEL (prim));
  nc_multiplicity_func_free (mulf);
}

/*
 * A power-law spectrum, Tinker08 and NcHaloCMLudlow16 with 200 times the mean density: the
 * relation is converted from its native definition, 200 times the critical density.
 */
void
test_nc_halo_model_integrator_new_converted (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcHIPrim *prim           = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcMultiplicityFunc *mulf = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_MEAN, 200.0));

  _test_nc_halo_model_integrator_build (test, prim, 1.0e-6, TEST_KMAX_LIN, mulf, 1, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0);

  ncm_model_free (NCM_MODEL (prim));
  nc_multiplicity_func_free (mulf);
}

/* The mass function with the mean definition and the mass summary with the critical one */
void
test_nc_halo_model_integrator_new_mean_critical (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcHIPrim *prim           = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcMultiplicityFunc *mulf = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_MEAN, 200.0));

  _test_nc_halo_model_integrator_build (test, prim, 1.0e-6, TEST_KMAX_LIN, mulf, 0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0);

  ncm_model_free (NCM_MODEL (prim));
  nc_multiplicity_func_free (mulf);
}

/* The mean definition in both, with Delta = 200 in the mass function and 500 in the mass summary */
void
test_nc_halo_model_integrator_new_Delta (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcHIPrim *prim           = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcMultiplicityFunc *mulf = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_MEAN, 200.0));
  NcHaloMassSummary *hms;

  _test_nc_halo_model_integrator_build (test, prim, 1.0e-6, TEST_KMAX_LIN, mulf, 0, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0);

  hms = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 500.0));

  nc_halo_density_profile_free (test->dp);
  nc_halo_mass_summary_free (test->hms);

  test->hms = hms;
  test->dp  = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_nfw_new (hms));

  ncm_model_free (NCM_MODEL (prim));
  nc_multiplicity_func_free (mulf);
}

/* A mass function with the friends-of-friends definition */
void
test_nc_halo_model_integrator_new_fof (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcHIPrim *prim           = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcMultiplicityFunc *mulf = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_jenkins_new ());

  g_assert_cmpint (nc_multiplicity_func_get_mdef (mulf), ==, NC_MULTIPLICITY_FUNC_MASS_DEF_FOF);

  _test_nc_halo_model_integrator_build (test, prim, 1.0e-6, TEST_KMAX_LIN, mulf, 0, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0);

  ncm_model_free (NCM_MODEL (prim));
  nc_multiplicity_func_free (mulf);
}

/*
 * The elliptical-collapse bias of Sheth and Tormen with the Tinker08 mass function, whose
 * bias-weighted mass exceeds the total at low mass: 1.048 above 3.2e-5 solar masses, the
 * M_min that reltol 1e-8 gives for k = 1000 / Mpc.
 */
void
test_nc_halo_model_integrator_new_st_ellip (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  test_nc_halo_model_integrator_new (test, pdata);

  nc_halo_model_integrator_free (test->hmi);
  nc_halo_bias_free (test->bias);

  test->bias    = NC_HALO_BIAS (nc_halo_bias_st_ellip_new (test->mfp));
  test->hmi     = _test_hmi_new (test->mfp, test->bias);
  test->k_error = 1.0e3;
}

/*
 * The power-law spectrum to k = 1e3 / Mpc, whose variance reaches down to 158 solar masses,
 * above the M_min of 31.6 solar masses that reltol 1e-8 gives for k = 10 / Mpc
 */
void
test_nc_halo_model_integrator_new_short (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcHIPrim *prim           = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcMultiplicityFunc *mulf = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_MEAN, 200.0));

  _test_nc_halo_model_integrator_build (test, prim, 1.0e-6, 1.0e3, mulf, 0, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0);

  test->k_error = 10.0;

  ncm_model_free (NCM_MODEL (prim));
  nc_multiplicity_func_free (mulf);
}

/*
 * The power-law spectrum from k = 0.1 / Mpc, whose variance stops at r = 10 Mpc, below the
 * masses that hold the upper tail of the mass function
 */
void
test_nc_halo_model_integrator_new_large_kmin (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcHIPrim *prim           = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcMultiplicityFunc *mulf = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_MEAN, 200.0));

  _test_nc_halo_model_integrator_build (test, prim, 0.1, TEST_KMAX_LIN, mulf, 0, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0);

  ncm_model_free (NCM_MODEL (prim));
  nc_multiplicity_func_free (mulf);
}

void
test_nc_halo_model_integrator_free (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  gsl_integration_workspace_free (test->ws);
  g_array_unref (test->k);
  g_clear_pointer (&test->I_1_1, g_array_unref);
  g_clear_pointer (&test->I_2_0, g_array_unref);

  NCM_TEST_FREE (nc_halo_model_integrator_free, test->hmi);
  NCM_TEST_FREE (nc_halo_density_profile_free, test->dp);
  NCM_TEST_FREE (nc_halo_mass_summary_free, test->hms);
  NCM_TEST_FREE (nc_halo_bias_free, test->bias);
  NCM_TEST_FREE (nc_halo_mass_function_free, test->mfp);
  NCM_TEST_FREE (nc_hicosmo_free, test->cosmo);
}

/*
 * The two integrals against adaptive Gauss-Kronrod quadrature of the same integrands,
 * from the M_min of the call to the largest mass of the variance, with the correction
 * terms written from their definitions: the integrals of the power-law tails of the two
 * weights below M_min, and the remainder of the bias-weighted mass with u = 1. The largest
 * relative difference measured is 4.4e-11, for the spectrum with the cut.
 */
void
test_nc_halo_model_integrator_reference (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  const gdouble ks[]  = {1.0e-2, 0.3, 2.0, 10.0};
  const gdouble zs[]  = {0.0, 1.0};
  const gdouble rho_m = nc_hicosmo_Omega_m0h2 (test->cosmo) * ncm_c_crit_mass_density_h2_solar_mass_Mpc3 ();
  gdouble max_diff    = 0.0;
  gdouble lnM_top;
  guint i, j;

  /* The range of the variance is that of its grid only after a prepare */
  nc_halo_mass_function_prepare_if_needed (test->mfp, test->cosmo);
  lnM_top = nc_halo_mass_function_lnR_to_lnM (test->mfp, test->cosmo, log (ncm_powspec_filter_get_r_max (nc_halo_mass_function_peek_psf (test->mfp))));

  g_array_append_vals (test->k, ks, G_N_ELEMENTS (ks));

  for (i = 0; i < G_N_ELEMENTS (zs); i++)
  {
    const gdouble z = zs[i];
    gdouble M_min, F_m, F_b, lnM_min, ref_F_m, ref_F_b, w_m_lo, w_b_lo, w_m_hi, w_b_hi, tail_m, tail_b, frac_m, frac_b;

    nc_halo_model_integrator_eval (test->hmi, test->cosmo, test->dp, z, test->k, &test->I_1_1, &test->I_2_0, &M_min, &F_m, &F_b, NULL);

    g_assert_cmpuint (test->I_1_1->len, ==, G_N_ELEMENTS (ks));
    g_assert_cmpuint (test->I_2_0->len, ==, G_N_ELEMENTS (ks));

    lnM_min = log (M_min);
    ref_F_m = _integrate (test, TEST_INTEGRAND_W_M, z, 0.0, lnM_min, lnM_top);
    ref_F_b = _integrate (test, TEST_INTEGRAND_W_B, z, 0.0, lnM_min, lnM_top);

    max_diff = GSL_MAX (max_diff, fabs (F_m / ref_F_m - 1.0));
    max_diff = GSL_MAX (max_diff, fabs (F_b / ref_F_b - 1.0));

    _weights (test, lnM_min, z, &w_m_lo, &w_b_lo);
    _weights (test, lnM_min + TEST_BLOCK, z, &w_m_hi, &w_b_hi);

    tail_m = _tail (w_m_lo, w_m_hi, 1.0 - ref_F_m, 1.0, &frac_m);
    tail_b = _tail (w_b_lo, w_b_hi, 1.0 - ref_F_b, 2.0 / 3.0, &frac_b);

    for (j = 0; j < G_N_ELEMENTS (ks); j++)
    {
      const gdouble u_min = _u (test, M_min, z, ks[j]);
      const gdouble ref_1 = _integrate (test, TEST_INTEGRAND_TWO_HALO, z, ks[j], lnM_min, lnM_top) + (1.0 - ref_F_b) - frac_b * tail_b * (1.0 - u_min);
      const gdouble ref_2 = _integrate (test, TEST_INTEGRAND_ONE_HALO, z, ks[j], lnM_min, lnM_top) + frac_m * tail_m * M_min / rho_m * u_min * u_min;

      max_diff = GSL_MAX (max_diff, fabs (g_array_index (test->I_1_1, gdouble, j) / ref_1 - 1.0));
      max_diff = GSL_MAX (max_diff, fabs (g_array_index (test->I_2_0, gdouble, j) / ref_2 - 1.0));
    }
  }

  g_test_message ("largest relative difference: %.1e", max_diff);
  g_assert_cmpfloat (max_diff, <=, 5.0e-9);
}

/*
 * I_1^1 tends to 1 as k tends to 0: the weights of the two-halo integral sum to 1. The
 * largest |I_1^1 - 1| measured at k = 1e-5 and 1e-4 / Mpc is 1.3e-9.
 */
void
test_nc_halo_model_integrator_sum_rule (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  const gdouble ks[] = {1.0e-5, 1.0e-4};
  const gdouble zs[] = {0.0, 0.5, 1.0};
  gdouble max_diff   = 0.0;
  guint i, j;

  g_array_append_vals (test->k, ks, G_N_ELEMENTS (ks));

  for (i = 0; i < G_N_ELEMENTS (zs); i++)
  {
    nc_halo_model_integrator_eval (test->hmi, test->cosmo, test->dp, zs[i], test->k, &test->I_1_1, &test->I_2_0, NULL, NULL, NULL, NULL);

    for (j = 0; j < G_N_ELEMENTS (ks); j++)
      max_diff = GSL_MAX (max_diff, fabs (g_array_index (test->I_1_1, gdouble, j) - 1.0));
  }

  g_test_message ("largest |I_1^1 - 1|: %.1e", max_diff);
  g_assert_cmpfloat (max_diff, <=, 1.0e-7);
}

/*
 * The results at reltol 1e-6 agree with those at reltol 1e-9 to 1e-6, and a larger k_max
 * does not raise M_min. The largest relative difference measured is 1.6e-9, and 3.7e-9
 * for the spectrum with the cut: the bounds that set M_min are those of tails placed at
 * M_min, and the integrated tails leave a smaller truncation error.
 */
void
test_nc_halo_model_integrator_stopping_rule (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  const gdouble ks[] = {0.1, 1.0, 2.0};
  const gdouble zs[] = {0.0, 1.0};
  GArray *I_1_1      = NULL;
  GArray *I_2_0      = NULL;
  gdouble max_diff   = 0.0;
  guint i, j;

  for (i = 0; i < G_N_ELEMENTS (zs); i++)
  {
    gdouble M_min_low, M_min_high;

    g_array_set_size (test->k, 0);
    g_array_append_vals (test->k, ks, G_N_ELEMENTS (ks));

    nc_halo_model_integrator_set_reltol (test->hmi, 1.0e-6);
    nc_halo_model_integrator_eval (test->hmi, test->cosmo, test->dp, zs[i], test->k, &test->I_1_1, &test->I_2_0, &M_min_low, NULL, NULL, NULL);

    nc_halo_model_integrator_set_reltol (test->hmi, 1.0e-9);
    nc_halo_model_integrator_eval (test->hmi, test->cosmo, test->dp, zs[i], test->k, &I_1_1, &I_2_0, NULL, NULL, NULL, NULL);

    for (j = 0; j < G_N_ELEMENTS (ks); j++)
    {
      max_diff = GSL_MAX (max_diff, fabs (g_array_index (test->I_1_1, gdouble, j) / g_array_index (I_1_1, gdouble, j) - 1.0));
      max_diff = GSL_MAX (max_diff, fabs (g_array_index (test->I_2_0, gdouble, j) / g_array_index (I_2_0, gdouble, j) - 1.0));
    }

    {
      const gdouble k_high = 10.0;

      g_array_append_val (test->k, k_high);
    }

    nc_halo_model_integrator_set_reltol (test->hmi, 1.0e-6);
    nc_halo_model_integrator_eval (test->hmi, test->cosmo, test->dp, zs[i], test->k, &test->I_1_1, &test->I_2_0, &M_min_high, NULL, NULL, NULL);

    g_assert_cmpfloat (M_min_high, <=, M_min_low);
  }

  g_test_message ("largest relative difference: %.1e", max_diff);
  g_assert_cmpfloat (max_diff, <=, 1.0e-6);

  g_array_unref (I_1_1);
  g_array_unref (I_2_0);
}

/* The tolerance, the ranges of the tables, the bias, and a copy made through serialization */
void
test_nc_halo_model_integrator_properties (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_KEEP_SHARED);
  NcHaloModelIntegrator *hmi;

  g_assert_cmpfloat (nc_halo_model_integrator_get_reltol (test->hmi), ==, NC_HALO_MODEL_INTEGRATOR_DEFAULT_RELTOL);
  g_assert_cmpfloat (nc_halo_model_integrator_get_zi (test->hmi), ==, NC_HALO_MODEL_INTEGRATOR_DEFAULT_ZI);
  g_assert_cmpfloat (nc_halo_model_integrator_get_zf (test->hmi), ==, NC_HALO_MODEL_INTEGRATOR_DEFAULT_ZF);
  g_assert_cmpfloat (nc_halo_model_integrator_get_kmin (test->hmi), ==, NC_HALO_MODEL_INTEGRATOR_DEFAULT_KMIN);
  g_assert_cmpfloat (nc_halo_model_integrator_get_kmax (test->hmi), ==, NC_HALO_MODEL_INTEGRATOR_DEFAULT_KMAX);
  g_assert_true (nc_halo_model_integrator_peek_bias (test->hmi) == test->bias);
  g_assert_true (nc_halo_model_integrator_peek_mass_function (test->hmi) == test->mfp);
  g_assert_true (nc_halo_model_integrator_peek_powspec (test->hmi) == ncm_powspec_filter_peek_powspec (nc_halo_mass_function_peek_psf (test->mfp)));

  nc_halo_model_integrator_set_reltol (test->hmi, 1.0e-5);
  nc_halo_model_integrator_set_zi (test->hmi, 0.25);
  nc_halo_model_integrator_set_zf (test->hmi, 1.75);
  nc_halo_model_integrator_set_kmin (test->hmi, 2.0e-3);
  nc_halo_model_integrator_set_kmax (test->hmi, 3.0);

  g_assert_cmpfloat (nc_halo_model_integrator_get_reltol (test->hmi), ==, 1.0e-5);
  g_assert_cmpfloat (nc_halo_model_integrator_get_zi (test->hmi), ==, 0.25);
  g_assert_cmpfloat (nc_halo_model_integrator_get_zf (test->hmi), ==, 1.75);
  g_assert_cmpfloat (nc_halo_model_integrator_get_kmin (test->hmi), ==, 2.0e-3);
  g_assert_cmpfloat (nc_halo_model_integrator_get_kmax (test->hmi), ==, 3.0);

  hmi = NC_HALO_MODEL_INTEGRATOR (ncm_serialize_dup_obj (ser, G_OBJECT (test->hmi)));

  g_assert_true (NC_IS_HALO_MODEL_INTEGRATOR (hmi));
  g_assert_cmpfloat (nc_halo_model_integrator_get_reltol (hmi), ==, 1.0e-5);
  g_assert_cmpfloat (nc_halo_model_integrator_get_zi (hmi), ==, 0.25);
  g_assert_cmpfloat (nc_halo_model_integrator_get_zf (hmi), ==, 1.75);
  g_assert_cmpfloat (nc_halo_model_integrator_get_kmin (hmi), ==, 2.0e-3);
  g_assert_cmpfloat (nc_halo_model_integrator_get_kmax (hmi), ==, 3.0);
  g_assert_true (nc_halo_bias_peek_mass_function (nc_halo_model_integrator_peek_bias (hmi)) == nc_halo_model_integrator_peek_mass_function (hmi));
  g_assert_true (ncm_powspec_filter_peek_powspec (nc_halo_mass_function_peek_psf (nc_halo_model_integrator_peek_mass_function (hmi))) == nc_halo_model_integrator_peek_powspec (hmi));

  nc_halo_model_integrator_free (hmi);
  ncm_serialize_free (ser);
}

/*
 * The tables of a prepare against the direct computation: both integrals and P within the
 * tolerance of the tables, 1e-5, for k from 0.01 to 2 / Mpc and z from 0 to 1.5 (measured
 * 7.2e-6, 3.3e-6 and 5.5e-6; with the cut, 4.5e-6, 6.4e-6 and 4.8e-6).
 */
void
test_nc_halo_model_integrator_tables (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  gdouble err_1, err_2, err_P;

  nc_halo_model_integrator_set_reltol (test->hmi, 1.0e-5);
  nc_halo_model_integrator_set_zi (test->hmi, 0.0);
  nc_halo_model_integrator_set_zf (test->hmi, 1.5);
  nc_halo_model_integrator_set_kmin (test->hmi, 1.0e-2);
  nc_halo_model_integrator_set_kmax (test->hmi, 2.0);

  nc_halo_model_integrator_prepare (test->hmi, test->cosmo, test->dp, NULL);
  _test_nc_halo_model_integrator_table_errors (test, &err_1, &err_2, &err_P);

  g_test_message ("table errors: I_1^1 %.2e, I_2^0 %.2e, P %.2e", err_1, err_2, err_P);

  g_assert_cmpfloat (err_1, <, 1.0e-5);
  g_assert_cmpfloat (err_2, <, 1.0e-5);
  g_assert_cmpfloat (err_P, <, 1.0e-5);
}

/*
 * prepare_if_needed: nothing changes when no input changed or when the bias changed, which
 * has no record of changes; a change of the cosmology, of the profile, of the concentration
 * inside the profile, of a range or of the tolerance gives the tables of the new input.
 */
void
test_nc_halo_model_integrator_tables_if_needed (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  const gdouble z = 0.4;
  const gdouble k = 0.7;
  gdouble err_1, err_2, err_P, I_1_1, I_2_0;

  nc_halo_model_integrator_set_reltol (test->hmi, 1.0e-4);
  nc_halo_model_integrator_set_zi (test->hmi, 0.0);
  nc_halo_model_integrator_set_zf (test->hmi, 1.0);
  nc_halo_model_integrator_set_kmin (test->hmi, 1.0e-2);
  nc_halo_model_integrator_set_kmax (test->hmi, 1.0);

  nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, NULL);
  _test_nc_halo_model_integrator_table_errors (test, &err_1, &err_2, &err_P);
  g_assert_cmpfloat (MAX (MAX (err_1, err_2), err_P), <, 1.0e-4);

  I_1_1 = nc_halo_model_integrator_eval_I_1_1 (test->hmi, z, k);
  I_2_0 = nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k);

  nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, NULL);
  g_assert_cmpfloat (nc_halo_model_integrator_eval_I_1_1 (test->hmi, z, k), ==, I_1_1);
  g_assert_cmpfloat (nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k), ==, I_2_0);

  /* The bias has no record of changes: prepare_if_needed keeps the tables, prepare rebuilds them */
  {
    gdouble B;

    g_object_get (test->bias, "B", &B, NULL);
    nc_halo_bias_tinker_set_B (NC_HALO_BIAS_TINKER (test->bias), 1.1 * B);

    nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, NULL);
    g_assert_cmpfloat (nc_halo_model_integrator_eval_I_1_1 (test->hmi, z, k), ==, I_1_1);

    /* B 10% larger changes I_1^1 by 6.4e-4 here, against the tolerance 1e-4 of the tables */
    nc_halo_model_integrator_prepare (test->hmi, test->cosmo, test->dp, NULL);
    g_assert_cmpfloat (fabs (nc_halo_model_integrator_eval_I_1_1 (test->hmi, z, k) / I_1_1 - 1.0), >, 3.0e-4);

    nc_halo_bias_tinker_set_B (NC_HALO_BIAS_TINKER (test->bias), B);
    nc_halo_model_integrator_prepare (test->hmi, test->cosmo, test->dp, NULL);
  }

  ncm_model_param_set_by_name (NCM_MODEL (test->cosmo), "Omegac", 0.30, NULL);
  nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, NULL);
  _test_nc_halo_model_integrator_table_errors (test, &err_1, &err_2, &err_P);
  g_assert_cmpfloat (MAX (MAX (err_1, err_2), err_P), <, 1.0e-4);
  g_assert_cmpfloat (fabs (nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k) / I_2_0 - 1.0), >, 1.0e-2);

  /* Another profile, with a mass summary of constant concentration, then a change of that concentration */
  {
    NcHaloMassSummary *hms_c  = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0));
    NcHaloDensityProfile *dp  = test->dp;
    NcHaloDensityProfile *dpc = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_nfw_new (hms_c));

    ncm_model_orig_param_set (NCM_MODEL (hms_c), NC_HALO_CM_PARAM_C_DELTA, 5.0);
    test->dp = dpc;

    nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, NULL);
    _test_nc_halo_model_integrator_table_errors (test, &err_1, &err_2, &err_P);
    g_assert_cmpfloat (MAX (MAX (err_1, err_2), err_P), <, 1.0e-4);

    I_2_0 = nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k);

    ncm_model_orig_param_set (NCM_MODEL (hms_c), NC_HALO_CM_PARAM_C_DELTA, 7.0);

    nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, NULL);
    _test_nc_halo_model_integrator_table_errors (test, &err_1, &err_2, &err_P);
    g_assert_cmpfloat (MAX (MAX (err_1, err_2), err_P), <, 1.0e-4);
    g_assert_cmpfloat (fabs (nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k) / I_2_0 - 1.0), >, 1.0e-2);

    test->dp = dp;
    ncm_model_free (NCM_MODEL (dpc));
    ncm_model_free (NCM_MODEL (hms_c));
  }

  nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, NULL);

  /* Each of a range and the tolerance alone gives new tables */
  I_2_0 = nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k);
  nc_halo_model_integrator_set_kmax (test->hmi, 3.0);
  nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, NULL);
  g_assert_cmpfloat (nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k), !=, I_2_0);

  I_2_0 = nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k);
  nc_halo_model_integrator_set_zf (test->hmi, 1.5);
  nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, NULL);
  g_assert_cmpfloat (nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k), !=, I_2_0);

  I_2_0 = nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k);
  nc_halo_model_integrator_set_reltol (test->hmi, 1.0e-5);
  nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, NULL);
  g_assert_cmpfloat (nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k), !=, I_2_0);
  _test_nc_halo_model_integrator_table_errors (test, &err_1, &err_2, &err_P);
  g_assert_cmpfloat (MAX (MAX (err_1, err_2), err_P), <, 1.0e-5);
}

/*
 * A mass function prepared before the tables, with its filter at the default redshift
 * range: the tables to z = 8 equal those of objects that were never prepared.
 */
void
test_nc_halo_model_integrator_tables_filter_range (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  TestNcHaloModelIntegrator fresh;
  const gdouble z = 7.0;
  const gdouble k = 0.5;
  gdouble psf_zf;
  guint i;

  nc_halo_mass_function_prepare (test->mfp, test->cosmo);
  g_object_get (nc_halo_mass_function_peek_psf (test->mfp), "zf", &psf_zf, NULL);
  g_assert_cmpfloat (psf_zf, <, z);

  test_nc_halo_model_integrator_new (&fresh, NULL);

  for (i = 0; i < 2; i++)
  {
    NcHaloModelIntegrator *hmi = (i == 0) ? test->hmi : fresh.hmi;

    nc_halo_model_integrator_set_reltol (hmi, 1.0e-4);
    nc_halo_model_integrator_set_zi (hmi, 0.0);
    nc_halo_model_integrator_set_zf (hmi, 8.0);
    nc_halo_model_integrator_set_kmin (hmi, 1.0e-2);
    nc_halo_model_integrator_set_kmax (hmi, 1.0);
  }

  nc_halo_model_integrator_prepare (test->hmi, test->cosmo, test->dp, NULL);
  nc_halo_model_integrator_prepare (fresh.hmi, fresh.cosmo, fresh.dp, NULL);

  g_assert_cmpfloat (nc_halo_model_integrator_eval_I_1_1 (test->hmi, z, k), ==, nc_halo_model_integrator_eval_I_1_1 (fresh.hmi, z, k));
  g_assert_cmpfloat (nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k), ==, nc_halo_model_integrator_eval_I_2_0 (fresh.hmi, z, k));

  test_nc_halo_model_integrator_free (&fresh, NULL);
}

/*
 * A mass function prepared before the tables, with its filter at the default tolerance in
 * z. A prepare whose line tolerance, a tenth of the tolerance of the tables, is above the
 * tolerance of the filter keeps it; a tighter one lowers it to the line tolerance, and
 * the tables then equal those of objects whose filter had that tolerance from the start.
 * The tolerance of the table of the transform of the profile follows the same rule with
 * 1e-3 of the line tolerance.
 */
void
test_nc_halo_model_integrator_tables_filter_reltol_z (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcmPowspecFilter *psf        = nc_halo_mass_function_peek_psf (test->mfp);
  const gdouble reltol_z       = ncm_powspec_filter_get_reltol_z (psf);
  const gdouble reltol         = 1.0e-7;
  const gdouble line_reltol    = 0.1 * reltol;
  const gdouble fourier_reltol = nc_halo_density_profile_get_fourier_reltol (test->dp);
  const gdouble z              = 0.7;
  const gdouble k              = 0.5;
  TestNcHaloModelIntegrator fresh;

  g_assert_cmpfloat (reltol_z, >, line_reltol);
  g_assert_cmpfloat (reltol_z, <, 0.1 * 1.0e-4);
  g_assert_cmpfloat (fourier_reltol, >, 1.0e-3 * line_reltol);
  g_assert_cmpfloat (fourier_reltol, <=, 1.0e-3 * 0.1 * 1.0e-4);

  nc_halo_mass_function_prepare (test->mfp, test->cosmo);

  test_nc_halo_model_integrator_new (&fresh, NULL);
  ncm_powspec_filter_set_reltol_z (nc_halo_mass_function_peek_psf (fresh.mfp), line_reltol);

  nc_halo_model_integrator_set_kmin (test->hmi, 1.0e-2);
  nc_halo_model_integrator_set_kmin (fresh.hmi, 1.0e-2);

  nc_halo_model_integrator_set_reltol (test->hmi, 1.0e-4);
  nc_halo_model_integrator_prepare (test->hmi, test->cosmo, test->dp, NULL);
  g_assert_cmpfloat (ncm_powspec_filter_get_reltol_z (psf), ==, reltol_z);
  g_assert_cmpfloat (nc_halo_density_profile_get_fourier_reltol (test->dp), ==, fourier_reltol);

  nc_halo_model_integrator_set_reltol (test->hmi, reltol);
  nc_halo_model_integrator_set_reltol (fresh.hmi, reltol);
  nc_halo_model_integrator_prepare (test->hmi, test->cosmo, test->dp, NULL);
  nc_halo_model_integrator_prepare (fresh.hmi, fresh.cosmo, fresh.dp, NULL);
  g_assert_cmpfloat (ncm_powspec_filter_get_reltol_z (psf), ==, line_reltol);
  g_assert_cmpfloat (nc_halo_density_profile_get_fourier_reltol (test->dp), ==, 1.0e-3 * line_reltol);

  g_assert_cmpfloat (nc_halo_model_integrator_eval_I_1_1 (test->hmi, z, k), ==, nc_halo_model_integrator_eval_I_1_1 (fresh.hmi, z, k));
  g_assert_cmpfloat (nc_halo_model_integrator_eval_I_2_0 (test->hmi, z, k), ==, nc_halo_model_integrator_eval_I_2_0 (fresh.hmi, z, k));

  test_nc_halo_model_integrator_free (&fresh, NULL);
}

/*
 * A prepare with an empty range of z sets the range error; with the range restored the
 * next prepare_if_needed builds the tables.
 */
void
test_nc_halo_model_integrator_tables_range (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  const gdouble k = 0.1;
  GError *error   = NULL;

  g_assert_cmpstr (g_quark_to_string (NC_HALO_MODEL_INTEGRATOR_ERROR), ==, "nc-halo-model-integrator-error");

  nc_halo_model_integrator_set_reltol (test->hmi, 1.0e-4);
  nc_halo_model_integrator_set_kmin (test->hmi, 1.0e-2);
  nc_halo_model_integrator_set_zi (test->hmi, 1.0);
  nc_halo_model_integrator_set_zf (test->hmi, 0.5);

  nc_halo_model_integrator_prepare (test->hmi, test->cosmo, test->dp, &error);
  g_assert_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_RANGE);
  g_assert_true (g_pattern_match_simple ("nc_halo_model_integrator_prepare: the ranges of the tables must satisfy zi < zf and 0 < kmin < kmax*", error->message));
  g_clear_error (&error);

  nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, &error);
  g_assert_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_RANGE);
  g_assert_true (g_pattern_match_simple ("nc_halo_model_integrator_prepare_if_needed: nc_halo_model_integrator_prepare: the ranges*", error->message));
  g_clear_error (&error);

  nc_halo_model_integrator_set_zi (test->hmi, 0.0);
  nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, &error);
  g_assert_no_error (error);

  /* The tables of the restored range, to their tolerance 1e-4 */
  g_array_append_val (test->k, k);
  nc_halo_model_integrator_eval (test->hmi, test->cosmo, test->dp, 0.25, test->k, &test->I_1_1, &test->I_2_0, NULL, NULL, NULL, &error);
  g_assert_no_error (error);
  g_assert_cmpfloat (fabs (nc_halo_model_integrator_eval_I_1_1 (test->hmi, 0.25, k) / g_array_index (test->I_1_1, gdouble, 0) - 1.0), <, 1.0e-4);
  g_assert_cmpfloat (fabs (nc_halo_model_integrator_eval_I_2_0 (test->hmi, 0.25, k) / g_array_index (test->I_2_0, gdouble, 0) - 1.0), <, 1.0e-4);
}

/*
 * An error of a line of fixed redshift, here the mass definitions, reaches the caller of
 * prepare with its code, and the next prepare_if_needed prepares again instead of keeping
 * the tables of the failed prepare.
 */
void
test_nc_halo_model_integrator_tables_line_error (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  GError *error = NULL;

  nc_halo_model_integrator_prepare (test->hmi, test->cosmo, test->dp, &error);
  g_assert_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF);
  g_assert_true (g_pattern_match_simple ("nc_halo_model_integrator_prepare: the mass function uses the mean mass definition and the mass summary the critical one.", error->message));
  g_clear_error (&error);

  nc_halo_model_integrator_prepare_if_needed (test->hmi, test->cosmo, test->dp, &error);
  g_assert_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF);
  g_clear_error (&error);
}

/* pdata is "path of the subprocess:pattern of its error message" */
void
test_nc_halo_model_integrator_error (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  gchar **parts = g_strsplit ((const gchar *) pdata, ":", 2);

  g_test_trap_subprocess (parts[0], 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr (parts[1]);

  g_strfreev (parts);
}

/* pdata is the TestError that the call at the wavenumber k_error of the fixture sets */
void
test_nc_halo_model_integrator_eval_error (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  const TestError *te = (const TestError *) pdata;
  GError *error       = NULL;

  g_array_append_val (test->k, test->k_error);

  nc_halo_model_integrator_eval (test->hmi, test->cosmo, test->dp, 0.0, test->k, &test->I_1_1, &test->I_2_0, NULL, NULL, NULL, &error);

  g_assert_error (error, NC_HALO_MODEL_INTEGRATOR_ERROR, te->code);
  g_assert_true (g_pattern_match_simple (te->pattern, error->message));
  g_clear_error (&error);
}

/* A bias on another mass function, with the same filter */
void
test_nc_halo_model_integrator_components_bias_subprocess (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcmPowspecFilter *psf    = nc_halo_mass_function_peek_psf (test->mfp);
  NcDistance *dist         = nc_distance_new (3.0);
  NcMultiplicityFunc *mulf = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_MEAN, 200.0));
  NcHaloMassFunction *mfp  = nc_halo_mass_function_new (dist, psf, mulf);
  NcHaloBias *bias         = NC_HALO_BIAS (nc_halo_bias_tinker_new (mfp));

  nc_halo_model_integrator_new (ncm_powspec_filter_peek_powspec (psf), test->mfp, bias);
}

/* A linear spectrum other than the one of the variance */
void
test_nc_halo_model_integrator_components_powspec_subprocess (TestNcHaloModelIntegrator *test, gconstpointer pdata)
{
  NcTransferFunc *tf = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));

  nc_halo_model_integrator_new (NCM_POWSPEC (ps_ml), test->mfp, test->bias);
}

