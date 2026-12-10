/***************************************************************************
 *            test_nc_halo_cm_ludlow16.c
 *
 *  Thu Dec 10 11:20:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_nc_halo_cm_ludlow16.c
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
#include <gsl/gsl_sf_erf.h>

/* Linear collapse threshold of the relation */
#define TEST_DELTA_SC (1.686)
/* Relative width of the bracket of the root: 100 times the tolerance of the search in ln c */
#define TEST_ROOT_WIDTH (1.0e-10)

typedef struct _TestNcHaloCMLudlow16
{
  NcHICosmo *cosmo;
  NcHaloMassFunction *mfp;
  NcGrowthFunc *gf;
  NcHaloCMLudlow16 *hcml;
  NcHaloDensityProfile *einasto;
} TestNcHaloCMLudlow16;

void test_nc_halo_cm_ludlow16_new (TestNcHaloCMLudlow16 *test, gconstpointer pdata);
void test_nc_halo_cm_ludlow16_new_cut (TestNcHaloCMLudlow16 *test, gconstpointer pdata);
void test_nc_halo_cm_ludlow16_free (TestNcHaloCMLudlow16 *test, gconstpointer pdata);

void test_nc_halo_cm_ludlow16_equations (TestNcHaloCMLudlow16 *test, gconstpointer pdata);
void test_nc_halo_cm_ludlow16_equations_params (TestNcHaloCMLudlow16 *test, gconstpointer pdata);
void test_nc_halo_cm_ludlow16_fitting_formula (TestNcHaloCMLudlow16 *test, gconstpointer pdata);
void test_nc_halo_cm_ludlow16_cut_spectrum (TestNcHaloCMLudlow16 *test, gconstpointer pdata);
void test_nc_halo_cm_ludlow16_serialize (TestNcHaloCMLudlow16 *test, gconstpointer pdata);
void test_nc_halo_cm_ludlow16_mass_def (TestNcHaloCMLudlow16 *test, gconstpointer pdata);
void test_nc_halo_cm_ludlow16_mass_def_subprocess (TestNcHaloCMLudlow16 *test, gconstpointer pdata);
void test_nc_halo_cm_ludlow16_Delta (TestNcHaloCMLudlow16 *test, gconstpointer pdata);
void test_nc_halo_cm_ludlow16_Delta_subprocess (TestNcHaloCMLudlow16 *test, gconstpointer pdata);

#define TEST_NC_HALO_CM_LUDLOW16_ADD(name, new_func, func)                    \
        g_test_add ("/nc/halo_cm_ludlow16/" name, TestNcHaloCMLudlow16, NULL, \
                    &new_func, &func, &test_nc_halo_cm_ludlow16_free)

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  TEST_NC_HALO_CM_LUDLOW16_ADD ("equations", test_nc_halo_cm_ludlow16_new, test_nc_halo_cm_ludlow16_equations);
  TEST_NC_HALO_CM_LUDLOW16_ADD ("equations/params", test_nc_halo_cm_ludlow16_new, test_nc_halo_cm_ludlow16_equations_params);
  TEST_NC_HALO_CM_LUDLOW16_ADD ("fitting_formula", test_nc_halo_cm_ludlow16_new, test_nc_halo_cm_ludlow16_fitting_formula);
  TEST_NC_HALO_CM_LUDLOW16_ADD ("cut_spectrum", test_nc_halo_cm_ludlow16_new_cut, test_nc_halo_cm_ludlow16_cut_spectrum);
  TEST_NC_HALO_CM_LUDLOW16_ADD ("serialize", test_nc_halo_cm_ludlow16_new, test_nc_halo_cm_ludlow16_serialize);
  TEST_NC_HALO_CM_LUDLOW16_ADD ("mass_def", test_nc_halo_cm_ludlow16_new, test_nc_halo_cm_ludlow16_mass_def);
  TEST_NC_HALO_CM_LUDLOW16_ADD ("mass_def/subprocess", test_nc_halo_cm_ludlow16_new, test_nc_halo_cm_ludlow16_mass_def_subprocess);
  TEST_NC_HALO_CM_LUDLOW16_ADD ("Delta", test_nc_halo_cm_ludlow16_new, test_nc_halo_cm_ludlow16_Delta);
  TEST_NC_HALO_CM_LUDLOW16_ADD ("Delta/subprocess", test_nc_halo_cm_ludlow16_new, test_nc_halo_cm_ludlow16_Delta_subprocess);

  g_test_run ();

  return 0;
}

/* M_-2 / M_200 = m (1) / m (c), with m (x) the mass of the Einasto profile inside x r_-2 */
static gdouble
_mass_ratio (TestNcHaloCMLudlow16 *test, const gdouble c)
{
  return nc_halo_density_profile_eval_dl_spher_mass (test->einasto, 1.0) / nc_halo_density_profile_eval_dl_spher_mass (test->einasto, c);
}

/* The redshift above z at which E^2 = E2_target, by bisection in ln (1 + z) */
static gdouble
_collapse_redshift (TestNcHaloCMLudlow16 *test, const gdouble z, const gdouble E2_target)
{
  gdouble lnx_lo = log1p (z);
  gdouble lnx_hi = lnx_lo + 1.0;
  guint i;

  while (nc_hicosmo_E2 (test->cosmo, expm1 (lnx_hi)) < E2_target)
    lnx_hi += 1.0;

  for (i = 0; i < 200; i++)
  {
    const gdouble lnx = 0.5 * (lnx_lo + lnx_hi);

    if (nc_hicosmo_E2 (test->cosmo, expm1 (lnx)) < E2_target)
      lnx_lo = lnx;
    else
      lnx_hi = lnx;
  }

  return expm1 (0.5 * (lnx_lo + lnx_hi));
}

/*
 * The difference between the two sides of the collapsed-mass condition for the
 * concentration c of a halo of mass M at redshift z, relative to M_-2 / M: with z_-2 from
 * E^2 (z_-2) = E^2 (z) 200 c^3 (M_-2 / M) / C, the value
 * erfc ((delta_sc (z_-2) - delta_sc (z)) / sqrt (2 (sigma^2 (f M) - sigma^2 (M)))) / (M_-2 / M) - 1.
 */
static gdouble
_equations_residual (TestNcHaloCMLudlow16 *test, const gdouble M, const gdouble z, const gdouble c)
{
  const gdouble f       = ncm_model_param_get_by_name (NCM_MODEL (test->hcml), "f", NULL);
  const gdouble C       = ncm_model_param_get_by_name (NCM_MODEL (test->hcml), "C", NULL);
  const gdouble mu      = _mass_ratio (test, c);
  const gdouble z_m2    = _collapse_redshift (test, z, nc_hicosmo_E2 (test->cosmo, z) * 200.0 * c * c * c * mu / C);
  const gdouble sigma_f = nc_halo_mass_function_sigma_lnM (test->mfp, test->cosmo, log (f * M), 0.0);
  const gdouble sigma_M = nc_halo_mass_function_sigma_lnM (test->mfp, test->cosmo, log (M), 0.0);
  const gdouble D0      = nc_growth_func_eval (test->gf, test->cosmo, 0.0);
  const gdouble delta   = TEST_DELTA_SC * D0 * (1.0 / nc_growth_func_eval (test->gf, test->cosmo, z_m2) - 1.0 / nc_growth_func_eval (test->gf, test->cosmo, z));

  return gsl_sf_erfc (delta / sqrt (2.0 * (sigma_f * sigma_f - sigma_M * sigma_M))) / mu - 1.0;
}

/*
 * c (nu) of Ludlow et al. (2016), Eqs. (C1) to (C6), the fitting formula of the relation
 * for the Planck cosmology, with the growth factor of their Eqs. (C10) to (C12).
 */
static gdouble
_fitting_formula (const gdouble nu, const gdouble z, const gdouble Omega_m0)
{
  const gdouble a        = 1.0 / (1.0 + z);
  const gdouble Omega_Lz = (1.0 - Omega_m0) / (1.0 - Omega_m0 + Omega_m0 * gsl_pow_3 (1.0 + z));
  const gdouble Omega_mz = 1.0 - Omega_Lz;
  const gdouble Psi_z    = pow (Omega_mz, 4.0 / 7.0) - Omega_Lz + (1.0 + 0.5 * Omega_mz) * (1.0 + Omega_Lz / 70.0);
  const gdouble Psi_0    = pow (Omega_m0, 4.0 / 7.0) - (1.0 - Omega_m0) + (1.0 + 0.5 * Omega_m0) * (1.0 + (1.0 - Omega_m0) / 70.0);
  const gdouble D        = Omega_mz / Omega_m0 * Psi_0 / Psi_z * a;
  const gdouble c0       = 3.395 * pow (1.0 + z, -0.215);
  const gdouble beta     = 0.307 * pow (1.0 + z, 0.540);
  const gdouble gamma1   = 0.628 * pow (1.0 + z, -0.047);
  const gdouble gamma2   = 0.317 * pow (1.0 + z, -0.893);
  const gdouble nu0      = (4.135 - 0.564 / a - 0.210 / (a * a) + 0.0557 / gsl_pow_3 (a) - 0.00348 / gsl_pow_4 (a)) / D;

  return c0 * pow (nu / nu0, -gamma1) * pow (1.0 + pow (nu / nu0, 1.0 / beta), -beta * (gamma2 - gamma1));
}

/* Creates the calculators for the primordial model prim and the spectrum range [kmin, kmax] */
static void
_test_nc_halo_cm_ludlow16_build (TestNcHaloCMLudlow16 *test, NcHIPrim *prim, const gdouble kmin, const gdouble kmax)
{
  NcHIReion *reion          = NC_HIREION (nc_hireion_camb_new ());
  NcHICosmo *cosmo          = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, prim, NULL));
  NcDistance *dist          = nc_distance_new (3.0);
  NcTransferFunc *tf        = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml        = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));
  NcmPowspecFilter *psf     = ncm_powspec_filter_new (NCM_POWSPEC (ps_ml), NCM_POWSPEC_FILTER_TYPE_TOPHAT);
  NcMultiplicityFunc *mulf  = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_CRITICAL, 200.0));
  NcHaloMassSummary *hms_ei = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0));

  ncm_powspec_set_kmin (NCM_POWSPEC (ps_ml), kmin);
  ncm_powspec_set_kmax (NCM_POWSPEC (ps_ml), kmax);

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "Omegak", 0.0, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "H0", 67.3, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "Omegac", 0.266, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "Omegab", 0.049, NULL);

  test->cosmo   = cosmo;
  test->mfp     = nc_halo_mass_function_new (dist, psf, mulf);
  test->gf      = nc_growth_func_new ();
  test->hcml    = nc_halo_cm_ludlow16_new (test->mfp, test->gf);
  test->einasto = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_einasto_new (hms_ei));

  ncm_model_param_set_by_name (NCM_MODEL (test->einasto), "alpha", 0.18, NULL);

  nc_halo_mass_function_prepare (test->mfp, cosmo);
  nc_growth_func_prepare (test->gf, cosmo);

  ncm_model_free (NCM_MODEL (reion));
  nc_distance_free (dist);
  nc_transfer_func_free (tf);
  nc_powspec_ml_free (ps_ml);
  ncm_powspec_filter_free (psf);
  nc_multiplicity_func_free (mulf);
  nc_halo_mass_summary_free (hms_ei);
}

void
test_nc_halo_cm_ludlow16_new (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  NcHIPrim *prim = NC_HIPRIM (nc_hiprim_power_law_new ());

  ncm_model_param_set_by_name (NCM_MODEL (prim), "n_SA", 0.96, NULL);

  _test_nc_halo_cm_ludlow16_build (test, prim, 1.0e-6, 1.0e3);

  ncm_model_free (NCM_MODEL (prim));
}

/* A primordial spectrum with a cut: the two-fluid model with its default table and w = 1e-8 */
void
test_nc_halo_cm_ludlow16_new_cut (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  NcHIPrim *prim = NC_HIPRIM (g_object_new (NC_TYPE_HIPRIM_TWO_FLUIDS, "use-default-calib", TRUE, NULL));
  gdouble lnk_min, lnk_max;

  ncm_model_param_set_by_name (NCM_MODEL (prim), "lnw", log (1.0e-8), NULL);
  nc_hiprim_get_lnk_range (prim, &lnk_min, &lnk_max);

  _test_nc_halo_cm_ludlow16_build (test, prim, 1.01 * exp (lnk_min), 1.0e3);

  ncm_model_free (NCM_MODEL (prim));
}

void
test_nc_halo_cm_ludlow16_free (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  NCM_TEST_FREE (nc_halo_density_profile_free, test->einasto);
  NCM_TEST_FREE (nc_halo_cm_ludlow16_free, test->hcml);
  NCM_TEST_FREE (nc_growth_func_free, test->gf);
  NCM_TEST_FREE (nc_halo_mass_function_free, test->mfp);
  NCM_TEST_FREE (nc_hicosmo_free, test->cosmo);
}

/*
 * The concentration is the root of the density and collapsed-mass conditions of the
 * relation: their residual changes sign between c (1 - w) and c (1 + w), w =
 * TEST_ROOT_WIDTH, for masses from 1e6 to 1e15.5 solar masses and redshifts up to 3.
 */
void
test_nc_halo_cm_ludlow16_equations (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  gdouble max_res = 0.0;
  guint i;

  for (i = 0; i < 200; i++)
  {
    const gdouble M = exp10 (g_test_rand_double_range (6.0, 15.5));
    const gdouble z = g_test_rand_double_range (0.0, 3.0);
    const gdouble c = nc_halo_mass_summary_concentration_at_mass (NC_HALO_MASS_SUMMARY (test->hcml), test->cosmo, M, z);

    g_assert_true (gsl_finite (c));
    g_assert_cmpfloat (c, >, 1.0);
    g_assert_cmpfloat (_equations_residual (test, M, z, c * (1.0 - TEST_ROOT_WIDTH)), >, 0.0);
    g_assert_cmpfloat (_equations_residual (test, M, z, c * (1.0 + TEST_ROOT_WIDTH)), <, 0.0);

    max_res = GSL_MAX (max_res, fabs (_equations_residual (test, M, z, c)));
  }

  g_test_message ("largest residual: %.1e", max_res);
}

/* The same test with f in [0.005, 0.1] and C in [300, 1000] */
void
test_nc_halo_cm_ludlow16_equations_params (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  gdouble max_res = 0.0;
  guint i;

  for (i = 0; i < 200; i++)
  {
    const gdouble M = exp10 (g_test_rand_double_range (6.0, 15.5));
    const gdouble z = g_test_rand_double_range (0.0, 3.0);
    gdouble c;

    ncm_model_param_set_by_name (NCM_MODEL (test->hcml), "f", g_test_rand_double_range (0.005, 0.1), NULL);
    ncm_model_param_set_by_name (NCM_MODEL (test->hcml), "C", g_test_rand_double_range (300.0, 1000.0), NULL);

    c = nc_halo_mass_summary_concentration_at_mass (NC_HALO_MASS_SUMMARY (test->hcml), test->cosmo, M, z);

    g_assert_true (gsl_finite (c));
    g_assert_cmpfloat (_equations_residual (test, M, z, c * (1.0 - TEST_ROOT_WIDTH)), >, 0.0);
    g_assert_cmpfloat (_equations_residual (test, M, z, c * (1.0 + TEST_ROOT_WIDTH)), <, 0.0);

    max_res = GSL_MAX (max_res, fabs (_equations_residual (test, M, z, c)));
  }

  g_test_message ("largest residual: %.1e", max_res);
}

/*
 * The fitting formula that Ludlow et al. (2016) give for this relation in the Planck
 * cosmology, at the same peak height nu = delta_sc (z) / sigma (M). They quote residuals
 * of the formula typically below 3%; the largest difference measured in the 12 values is
 * 3.8%.
 */
void
test_nc_halo_cm_ludlow16_fitting_formula (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  const gdouble log10M[] = {8.0, 10.0, 12.0, 13.0, 14.0, 15.0};
  const gdouble zs[]     = {0.0, 1.0};
  const gdouble Omega_m0 = nc_hicosmo_Omega_m0 (test->cosmo);
  const gdouble D0       = nc_growth_func_eval (test->gf, test->cosmo, 0.0);
  gdouble max_diff       = 0.0;
  guint i, j;

  for (i = 0; i < G_N_ELEMENTS (zs); i++)
  {
    for (j = 0; j < G_N_ELEMENTS (log10M); j++)
    {
      const gdouble z     = zs[i];
      const gdouble M     = exp10 (log10M[j]);
      const gdouble sigma = nc_halo_mass_function_sigma_lnM (test->mfp, test->cosmo, log (M), 0.0);
      const gdouble nu    = TEST_DELTA_SC * D0 / (nc_growth_func_eval (test->gf, test->cosmo, z) * sigma);
      const gdouble c     = nc_halo_mass_summary_concentration_at_mass (NC_HALO_MASS_SUMMARY (test->hcml), test->cosmo, M, z);

      max_diff = GSL_MAX (max_diff, fabs (c / _fitting_formula (nu, z, Omega_m0) - 1.0));
    }
  }

  g_test_message ("largest relative difference: %.1e", max_diff);
  g_assert_cmpfloat (max_diff, <=, 5.0e-2);
}

/*
 * A spectrum with a small-scale cut: the concentration has a maximum in mass, and at low
 * mass it tends to the smallest concentration, the root of 200 c^3 M_-2 / M = C. Measured:
 * 1.9141 at 1e6 solar masses against 1.8836, a difference of 1.6%.
 */
void
test_nc_halo_cm_ludlow16_cut_spectrum (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  NcHaloMassSummary *hms = NC_HALO_MASS_SUMMARY (test->hcml);
  const gdouble C        = ncm_model_param_get_by_name (NCM_MODEL (test->hcml), "C", NULL);
  const gdouble c_low    = nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, 1.0e6, 0.0);
  const gdouble c_mid    = nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, 1.0e13, 0.0);
  const gdouble c_high   = nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, 1.0e15, 0.0);
  gdouble c_lo           = 1.0;
  gdouble c_hi           = 10.0;
  guint i;

  for (i = 0; i < 200; i++)
  {
    const gdouble c = 0.5 * (c_lo + c_hi);

    if (200.0 * c * c * c * _mass_ratio (test, c) < C)
      c_lo = c;
    else
      c_hi = c;
  }

  g_test_message ("c: %.6f at 1e6, %.6f at 1e13, %.6f at 1e15; smallest concentration %.6f", c_low, c_mid, c_high, c_lo);

  g_assert_cmpfloat (c_mid, >, c_low);
  g_assert_cmpfloat (c_mid, >, c_high);
  g_assert_cmpfloat (c_low, >=, c_lo * (1.0 - 1.0e-9));
  g_assert_cmpfloat (fabs (c_low / c_lo - 1.0), <=, 3.0e-2);
}

/* A copy made through serialization returns the same concentrations */
void
test_nc_halo_cm_ludlow16_serialize (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  NcmSerialize *ser      = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcHaloCMLudlow16 *hcml = NC_HALO_CM_LUDLOW16 (ncm_serialize_dup_obj (ser, G_OBJECT (test->hcml)));
  guint i;

  g_assert_true (NC_IS_HALO_CM_LUDLOW16 (hcml));

  for (i = 0; i < 10; i++)
  {
    const gdouble M = exp10 (g_test_rand_double_range (8.0, 15.0));
    const gdouble z = g_test_rand_double_range (0.0, 2.0);
    const gdouble c = nc_halo_mass_summary_concentration_at_mass (NC_HALO_MASS_SUMMARY (test->hcml), test->cosmo, M, z);
    const gdouble d = nc_halo_mass_summary_concentration_at_mass (NC_HALO_MASS_SUMMARY (hcml), test->cosmo, M, z);

    ncm_assert_cmpdouble_e (c, ==, d, 1.0e-12, 0.0);
  }

  nc_halo_cm_ludlow16_free (hcml);
  ncm_serialize_free (ser);
}

void
test_nc_halo_cm_ludlow16_mass_def (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/halo_cm_ludlow16/mass_def/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*defined for the critical mass definition*");
}

void
test_nc_halo_cm_ludlow16_mass_def_subprocess (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  g_object_new (NC_TYPE_HALO_CM_LUDLOW16,
                "mass-function", test->mfp,
                "growth-function", test->gf,
                "mass-def", NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN,
                "Delta", 200.0,
                NULL);
}

void
test_nc_halo_cm_ludlow16_Delta (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/halo_cm_ludlow16/Delta/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*defined for Delta = 200*");
}

void
test_nc_halo_cm_ludlow16_Delta_subprocess (TestNcHaloCMLudlow16 *test, gconstpointer pdata)
{
  g_object_new (NC_TYPE_HALO_CM_LUDLOW16,
                "mass-function", test->mfp,
                "growth-function", test->gf,
                "mass-def", NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL,
                "Delta", 500.0,
                NULL);
}

