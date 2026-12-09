/***************************************************************************
 *            test_nc_hireion_power_law.c
 *
 *  Tue December 08 20:00:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_nc_hireion_power_law.c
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
#include <gsl/gsl_integration.h>

typedef struct _TestNcHIReionPowerLaw
{
  NcHIReion *reion;
  NcHICosmo *cosmo;
} TestNcHIReionPowerLaw;

void test_nc_hireion_power_law_new (TestNcHIReionPowerLaw *test, gconstpointer pdata);
void test_nc_hireion_power_law_free (TestNcHIReionPowerLaw *test, gconstpointer pdata);

void test_nc_hireion_power_law_serialize (TestNcHIReionPowerLaw *test, gconstpointer pdata);
void test_nc_hireion_power_law_Xe (TestNcHIReionPowerLaw *test, gconstpointer pdata);
void test_nc_hireion_power_law_helium (TestNcHIReionPowerLaw *test, gconstpointer pdata);
void test_nc_hireion_power_law_valid (TestNcHIReionPowerLaw *test, gconstpointer pdata);
void test_nc_hireion_power_law_tau (TestNcHIReionPowerLaw *test, gconstpointer pdata);
void test_nc_hireion_power_law_cbe_seager (TestNcHIReionPowerLaw *test, gconstpointer pdata);
void test_nc_hireion_power_law_cbe_tau_size (TestNcHIReionPowerLaw *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add ("/nc/hireion/power_law/serialize", TestNcHIReionPowerLaw, NULL,
              &test_nc_hireion_power_law_new,
              &test_nc_hireion_power_law_serialize,
              &test_nc_hireion_power_law_free);
  g_test_add ("/nc/hireion/power_law/Xe", TestNcHIReionPowerLaw, NULL,
              &test_nc_hireion_power_law_new,
              &test_nc_hireion_power_law_Xe,
              &test_nc_hireion_power_law_free);
  g_test_add ("/nc/hireion/power_law/helium", TestNcHIReionPowerLaw, NULL,
              &test_nc_hireion_power_law_new,
              &test_nc_hireion_power_law_helium,
              &test_nc_hireion_power_law_free);
  g_test_add ("/nc/hireion/power_law/valid", TestNcHIReionPowerLaw, NULL,
              &test_nc_hireion_power_law_new,
              &test_nc_hireion_power_law_valid,
              &test_nc_hireion_power_law_free);
  g_test_add ("/nc/hireion/power_law/tau", TestNcHIReionPowerLaw, NULL,
              &test_nc_hireion_power_law_new,
              &test_nc_hireion_power_law_tau,
              &test_nc_hireion_power_law_free);
  g_test_add ("/nc/hireion/power_law/cbe_seager", TestNcHIReionPowerLaw, NULL,
              &test_nc_hireion_power_law_new,
              &test_nc_hireion_power_law_cbe_seager,
              &test_nc_hireion_power_law_free);
  g_test_add ("/nc/hireion/power_law/cbe_tau_size", TestNcHIReionPowerLaw, NULL,
              &test_nc_hireion_power_law_new,
              &test_nc_hireion_power_law_cbe_tau_size,
              &test_nc_hireion_power_law_free);

  g_test_run ();
}

/* Integrand of the reionization optical depth in lambda, without the recombination X_e. */
static gdouble
_test_nc_hireion_power_law_dtau_dlambda (gdouble lambda, gpointer data)
{
  TestNcHIReionPowerLaw *test = (TestNcHIReionPowerLaw *) data;

  return nc_hireion_get_Xe (test->reion, test->cosmo, lambda, 0.0) * nc_recomb_dtau_dlambda_Xe (test->cosmo, lambda);
}

void
test_nc_hireion_power_law_new (TestNcHIReionPowerLaw *test, gconstpointer pdata)
{
  NcHIReion *reion = NC_HIREION (nc_hireion_power_law_new ());
  NcHIPrim *prim   = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, prim, NULL));

  g_assert_true (NC_IS_HIREION_POWER_LAW (reion));
  g_assert_true (NC_IS_HIREION (reion));

  test->reion = reion;
  test->cosmo = cosmo;

  nc_hiprim_free (prim);
}

void
test_nc_hireion_power_law_free (TestNcHIReionPowerLaw *test, gconstpointer pdata)
{
  nc_hireion_free (test->reion);
  NCM_TEST_FREE (nc_hicosmo_free, test->cosmo);
}

void
test_nc_hireion_power_law_serialize (TestNcHIReionPowerLaw *test, gconstpointer pdata)
{
  NcmModel *model   = NCM_MODEL (test->reion);
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmModel *model_dup;
  gdouble HeIII_reion_delta;
  gboolean HeII_reionized;
  guint i;

  ncm_assert_cmpdouble (ncm_model_orig_param_get (model, NC_HIREION_POWER_LAW_Z_END), ==, NC_HIREION_POWER_LAW_DEFAULT_Z_END);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (model, NC_HIREION_POWER_LAW_ALPHA), ==, NC_HIREION_POWER_LAW_DEFAULT_ALPHA);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (model, NC_HIREION_POWER_LAW_Z_EARLY), ==, NC_HIREION_POWER_LAW_DEFAULT_Z_EARLY);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (model, NC_HIREION_POWER_LAW_HEIII_Z), ==, NC_HIREION_POWER_LAW_DEFAULT_HEIII_Z);

  ncm_model_orig_param_set (model, NC_HIREION_POWER_LAW_Z_END, 7.25);
  ncm_model_orig_param_set (model, NC_HIREION_POWER_LAW_ALPHA, 4.5);
  ncm_model_orig_param_set (model, NC_HIREION_POWER_LAW_Z_EARLY, 23.0);
  ncm_model_orig_param_set (model, NC_HIREION_POWER_LAW_HEIII_Z, 3.0);
  g_object_set (model, "HeIII-reion-delta", 0.75, "HeII-reionized", FALSE, NULL);

  model_dup = NCM_MODEL (ncm_serialize_dup_obj (ser, G_OBJECT (model)));

  g_assert_true (NC_IS_HIREION_POWER_LAW (model_dup));

  for (i = 0; i < NC_HIREION_POWER_LAW_SPARAM_LEN; i++)
    ncm_assert_cmpdouble (ncm_model_orig_param_get (model_dup, i), ==, ncm_model_orig_param_get (model, i));

  g_object_get (model_dup, "HeIII-reion-delta", &HeIII_reion_delta, "HeII-reionized", &HeII_reionized, NULL);
  ncm_assert_cmpdouble (HeIII_reion_delta, ==, 0.75);
  g_assert_false (HeII_reionized);

  ncm_model_free (model_dup);
  ncm_serialize_free (ser);
}

void
test_nc_hireion_power_law_Xe (TestNcHIReionPowerLaw *test, gconstpointer pdata)
{
  NcmModel *model         = NCM_MODEL (test->reion);
  const gdouble z_end     = 6.5;
  const gdouble alpha     = 5.0;
  const gdouble z_early   = 22.0;
  const gdouble Xe_recomb = 2.0e-4;
  const gdouble XHe       = nc_hicosmo_XHe (test->cosmo);
  guint i;

  ncm_model_orig_param_set (model, NC_HIREION_POWER_LAW_Z_END, z_end);
  ncm_model_orig_param_set (model, NC_HIREION_POWER_LAW_ALPHA, alpha);
  ncm_model_orig_param_set (model, NC_HIREION_POWER_LAW_Z_EARLY, z_early);
  g_object_set (model, "HeII-reionized", FALSE, NULL);

  ncm_assert_cmpdouble (nc_hireion_get_init_x (test->reion, test->cosmo), ==, 1.0 + z_early);

  /* Below z_end hydrogen and singly ionized helium are fully ionized. */
  ncm_assert_cmpdouble_e (nc_hireion_get_Xe (test->reion, test->cosmo, 0.0, Xe_recomb), ==, 1.0 + XHe, 1.0e-15, 0.0);
  ncm_assert_cmpdouble_e (nc_hireion_get_Xe (test->reion, test->cosmo, -log1p (z_end), Xe_recomb), ==, 1.0 + XHe, 1.0e-13, 0.0);

  /* From z_early up X_e is the recombination value. */
  ncm_assert_cmpdouble_e (nc_hireion_get_Xe (test->reion, test->cosmo, -log1p (z_early), Xe_recomb), ==, Xe_recomb, 1.0e-13, 0.0);
  ncm_assert_cmpdouble (nc_hireion_get_Xe (test->reion, test->cosmo, -log1p (30.0), Xe_recomb), ==, Xe_recomb);

  /* Between them X_e follows the power law, which also gives continuity at both ends. */
  for (i = 0; i <= 100; i++)
  {
    const gdouble z = z_end + (z_early - z_end) * i / 100.0;
    const gdouble p = pow ((z_early - z) / (z_early - z_end), alpha);

    ncm_assert_cmpdouble_e (nc_hireion_get_Xe (test->reion, test->cosmo, -log1p (z), Xe_recomb), ==,
                            Xe_recomb + (1.0 + XHe - Xe_recomb) * p, 1.0e-11, 1.0e-15);
  }
}

void
test_nc_hireion_power_law_helium (TestNcHIReionPowerLaw *test, gconstpointer pdata)
{
  NcmModel *model    = NCM_MODEL (test->reion);
  const gdouble XHe  = nc_hicosmo_XHe (test->cosmo);
  const gdouble z_He = ncm_model_orig_param_get (model, NC_HIREION_POWER_LAW_HEIII_Z);

  /* The second helium reionization adds X_He below z_He and half of it at z_He. */
  ncm_assert_cmpdouble_e (nc_hireion_get_Xe (test->reion, test->cosmo, 0.0, 0.0), ==, 1.0 + 2.0 * XHe, 1.0e-5, 0.0);
  ncm_assert_cmpdouble_e (nc_hireion_get_Xe (test->reion, test->cosmo, -log1p (z_He), 0.0), ==, 1.0 + 1.5 * XHe, 1.0e-13, 0.0);

  /* A property set after the first evaluation changes the next one. */
  g_object_set (model, "HeII-reionized", FALSE, NULL);
  ncm_assert_cmpdouble_e (nc_hireion_get_Xe (test->reion, test->cosmo, 0.0, 0.0), ==, 1.0 + XHe, 1.0e-15, 0.0);

  g_object_set (model, "HeII-reionized", TRUE, "HeIII-reion-delta", 2.0, NULL);
  ncm_assert_cmpdouble_e (nc_hireion_get_Xe (test->reion, test->cosmo, -log1p (z_He + 1.0), 0.0), ==,
                          1.0 + XHe + XHe / (1.0 + exp (1.0)), 1.0e-13, 0.0);
}

void
test_nc_hireion_power_law_valid (TestNcHIReionPowerLaw *test, gconstpointer pdata)
{
  NcmModel *model = NCM_MODEL (test->reion);

  g_assert_true (ncm_model_params_valid (model));

  ncm_model_orig_param_set (model, NC_HIREION_POWER_LAW_Z_END, 20.0);
  g_assert_false (ncm_model_params_valid (model));

  ncm_model_orig_param_set (model, NC_HIREION_POWER_LAW_Z_END, 25.0);
  g_assert_false (ncm_model_params_valid (model));

  ncm_model_orig_param_set (model, NC_HIREION_POWER_LAW_Z_EARLY, 30.0);
  g_assert_true (ncm_model_params_valid (model));
}

void
test_nc_hireion_power_law_tau (TestNcHIReionPowerLaw *test, gconstpointer pdata)
{
  NcmModel *model               = NCM_MODEL (test->reion);
  const gdouble z_end           = ncm_model_orig_param_get (model, NC_HIREION_POWER_LAW_Z_END);
  const gdouble z_early         = ncm_model_orig_param_get (model, NC_HIREION_POWER_LAW_Z_EARLY);
  gsl_integration_workspace *ws = gsl_integration_workspace_alloc (1000);
  gdouble tau0, tau1, err;
  gsl_function F;

  F.function = &_test_nc_hireion_power_law_dtau_dlambda;
  F.params   = test;

  /*
   * nc_hireion_get_tau integrates across the derivative discontinuity at z_end. The
   * reference integrates the two smooth ranges separately.
   */
  gsl_integration_qag (&F, -log1p (z_early), -log1p (z_end), 0.0, 1.0e-11, 1000, GSL_INTEG_GAUSS61, ws, &tau0, &err);
  gsl_integration_qag (&F, -log1p (z_end), 0.0, 0.0, 1.0e-11, 1000, GSL_INTEG_GAUSS61, ws, &tau1, &err);

  g_assert_cmpfloat (nc_hireion_get_tau (test->reion, test->cosmo), >, 0.0);
  ncm_assert_cmpdouble_e (nc_hireion_get_tau (test->reion, test->cosmo), ==, -(tau0 + tau1), 1.0e-7, 0.0);

  gsl_integration_workspace_free (ws);
}

void
test_nc_hireion_power_law_cbe_seager (TestNcHIReionPowerLaw *test, gconstpointer pdata)
{
  NcRecomb *seager         = NC_RECOMB (nc_recomb_seager_new ());
  NcRecomb *cbe            = NC_RECOMB (nc_recomb_cbe_new ());
  const gdouble z_a[]      = {0.0, 2.0, 3.5, 5.0, 7.0, 8.0, 10.0, 12.0, 15.0, 25.0};
  const gdouble lambda_end = -log1p (ncm_model_orig_param_get (NCM_MODEL (test->reion), NC_HIREION_POWER_LAW_Z_END));
  const gdouble lambda_18  = -log1p (18.0);
  guint i;

  nc_recomb_prepare_if_needed (seager, test->cosmo);
  nc_recomb_prepare_if_needed (cbe, test->cosmo);

  /*
   * CLASS evaluates this model through the reionization callback of NcCBE. The
   * tolerance 3e-5 was set from the largest measured difference, 5.5e-6 at z = 25.
   */
  for (i = 0; i < G_N_ELEMENTS (z_a); i++)
  {
    const gdouble lambda = -log1p (z_a[i]);

    ncm_assert_cmpdouble_e (nc_recomb_Xe (cbe, test->cosmo, lambda), ==, nc_recomb_Xe (seager, test->cosmo, lambda), 3.0e-5, 0.0);
  }

  /*
   * At z = 18 the power law is 4% of the recombination X_e and the CLASS table has
   * its largest steps: 4.7e-5 measured.
   */
  ncm_assert_cmpdouble_e (nc_recomb_Xe (cbe, test->cosmo, lambda_18), ==, nc_recomb_Xe (seager, test->cosmo, lambda_18), 2.0e-4, 0.0);

  /*
   * At z_end the derivative of X_e is discontinuous and the CLASS table is a spline:
   * 5.8e-3 measured at the default reionization-sampling.
   */
  ncm_assert_cmpdouble_e (nc_recomb_Xe (cbe, test->cosmo, lambda_end), ==, nc_recomb_Xe (seager, test->cosmo, lambda_end), 2.0e-2, 0.0);

  nc_recomb_free (seager);
  nc_recomb_free (cbe);
}

void
test_nc_hireion_power_law_cbe_tau_size (TestNcHIReionPowerLaw *test, gconstpointer pdata)
{
  NcHIReion *reion_camb = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim *prim        = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo_camb = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion_camb, prim, NULL));
  NcCBE *cbe            = nc_cbe_new ();
  guint tau_size_pl, tau_size_camb;
  gdouble tau;

  ncm_model_orig_param_set (NCM_MODEL (test->reion), NC_HIREION_POWER_LAW_Z_END, 18.0);
  ncm_model_orig_param_set (NCM_MODEL (test->reion), NC_HIREION_POWER_LAW_ALPHA, 3.0);
  tau = nc_hireion_get_tau (test->reion, test->cosmo);
  ncm_model_orig_param_set (NCM_MODEL (reion_camb), NC_HIREION_CAMB_HII_HEII_Z,
                            nc_hireion_camb_calc_z_from_tau (NC_HIREION_CAMB (reion_camb), cosmo_camb, tau));

  g_object_set (nc_cbe_peek_precision (cbe), "reionization-sampling", 1.0e-3, NULL);
  nc_cbe_set_target_Cls (cbe, NC_DATA_CMB_TYPE_TT);
  nc_cbe_set_scalar_lmax (cbe, 32);

  nc_cbe_prepare (cbe, test->cosmo);
  tau_size_pl = nc_cbe_get_perturb_tau_size (cbe);

  nc_cbe_prepare (cbe, cosmo_camb);
  tau_size_camb = nc_cbe_get_perturb_tau_size (cbe);

  /*
   * The number of source time samples of the power-law history (z_end 18, alpha 3,
   * z_early 20) stays below twice that of the tanh history with the same optical depth.
   * X_e rises to full ionization within 2 in z below the start of the CLASS reionization
   * table. Measured at reionization-sampling 1e-3: 919 against 628 with linear
   * interpolation above that start; 12762 with a spline across the coarse
   * recombination nodes there.
   */
  g_assert_cmpuint (tau_size_pl, <, 2 * tau_size_camb);

  nc_cbe_free (cbe);
  nc_hicosmo_free (cosmo_camb);
  nc_hireion_free (reion_camb);
  nc_hiprim_free (prim);
}

