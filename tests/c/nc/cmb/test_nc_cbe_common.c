/***************************************************************************
 *            test_nc_cbe.c
 *
 *  Thu January 05 19:23:54 2017
 *  Copyright  2017  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Sandro Dias Pinto Vitenti 2017 <vitenti@uel.br>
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
 * Models and checks shared by the NcCBE test executables; see
 * test_nc_cbe_common.h.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

#include "test_nc_cbe_common.h"

#define TEST_NC_CBE_MODEL_LEN 8

static void test_nc_cbe_lcdm_new (TestNcCBE *test, gconstpointer pdata);
static void test_nc_cbe_xcdm_new (TestNcCBE *test, gconstpointer pdata);
static void test_nc_cbe_mnu_lcdm_new (TestNcCBE *test, gconstpointer pdata);
static void test_nc_cbe_mnu_xcdm_new (TestNcCBE *test, gconstpointer pdata);

static void test_nc_cbe_flat_lcdm_new (TestNcCBE *test, gconstpointer pdata);
static void test_nc_cbe_flat_xcdm_new (TestNcCBE *test, gconstpointer pdata);
static void test_nc_cbe_flat_mnu_lcdm_new (TestNcCBE *test, gconstpointer pdata);
static void test_nc_cbe_flat_mnu_xcdm_new (TestNcCBE *test, gconstpointer pdata);

static void test_nc_cbe_pad_new (TestNcCBE *test, gconstpointer pdata);

void test_nc_cbe_free (TestNcCBE *test, gconstpointer pdata);
void test_nc_cbe_compare_bg (TestNcCBE *test, gconstpointer pdata);
void test_nc_cbe_traps (TestNcCBE *test, gconstpointer pdata);
static void test_nc_cbe_perturb_tau_size_unprepared (TestNcCBE *test, gconstpointer pdata);

static const TestNcCBEFunc models[TEST_NC_CBE_MODEL_LEN] =
{
  { test_nc_cbe_lcdm_new,          "lcdm",          NULL },
  { test_nc_cbe_xcdm_new,          "xcdm",          NULL },
  { test_nc_cbe_mnu_lcdm_new,      "lcdm/mnu",      NULL },
  { test_nc_cbe_mnu_xcdm_new,      "xcdm/mnu",      NULL },
  { test_nc_cbe_flat_lcdm_new,     "lcdm/flat",     NULL },
  { test_nc_cbe_flat_xcdm_new,     "xcdm/flat",     NULL },
  { test_nc_cbe_flat_mnu_lcdm_new, "lcdm/flat/mnu", NULL },
  { test_nc_cbe_flat_mnu_xcdm_new, "xcdm/flat/mnu", NULL },
};

gint
test_nc_cbe_main (gint argc, gchar *argv[], const TestNcCBEFunc *tests,
                  guint n_tests, gboolean with_traps)
{
  guint i, j;

  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  for (i = 0; i < TEST_NC_CBE_MODEL_LEN; i++)
  {
    for (j = 0; j < n_tests; j++)
    {
      gchar *path = g_strdup_printf ("/nc/cbe/%s/%s", models[i].name, tests[j].name);

      g_test_add (path, TestNcCBE, models[i].pdata, models[i].func, tests[j].func, &test_nc_cbe_free);

      g_free (path);
    }
  }

  if (with_traps)
  {
    g_test_add ("/nc/cbe/traps", TestNcCBE, NULL,
                &test_nc_cbe_lcdm_new,
                &test_nc_cbe_traps,
                &test_nc_cbe_free);

    g_test_add ("/nc/cbe/invalid/model/subprocess", TestNcCBE, NULL,
                &test_nc_cbe_pad_new,
                &test_nc_cbe_compare_bg,
                &test_nc_cbe_free);

    g_test_add ("/nc/cbe/perturb_tau_size/unprepared/subprocess", TestNcCBE, NULL,
                &test_nc_cbe_lcdm_new,
                &test_nc_cbe_perturb_tau_size_unprepared,
                &test_nc_cbe_free);
  }

  return g_test_run ();
}

void
test_nc_cbe_xcdm_new (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = nc_cbe_new ();
  NcHIReion *reion = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim  *prim  = NC_HIPRIM  (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, prim, NULL));

  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "w", -1.1, NULL);

  test->cbe    = cbe;
  test->cosmo  = cosmo;
  test->ntests = 1000;

  g_assert_true (cbe != NULL);
  g_assert_true (NC_IS_CBE (cbe));

  g_assert_true (NC_IS_HICOSMO (cosmo));
  g_assert_true (NC_IS_HIREION (reion));
  g_assert_true (NC_IS_HIPRIM  (prim));
}

/*
 * Builds an NcHICosmo of @obj_ser's type/plain-properties with @reion/@prim
 * already attached via their construction-only typed slots -- submodels
 * can no longer be attached with ncm_model_add_submodel() after
 * construction, so they must be referenced inline as named instances in
 * the same construction string.
 */
static NcHICosmo *
_test_nc_cbe_cosmo_new (const gchar *obj_ser, NcHIReion *reion, NcHIPrim *prim)
{
  NcmSerialize *lser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  GString *full_ser  = g_string_new (obj_ser);
  NcHICosmo *cosmo;

  ncm_serialize_set (lser, reion, "reion", FALSE);
  ncm_serialize_set (lser, prim, "prim", FALSE);

  if (full_ser->str[full_ser->len - 1] == '}')
  {
    /* @obj_ser already has a non-empty property dict -- splice into it
     * instead of appending a second, syntactically-separate one. */
    g_string_truncate (full_ser, full_ser->len - 1);
    g_string_append (full_ser, ", ");
  }
  else
  {
    g_string_append (full_ser, "{");
  }

  g_string_append_printf (full_ser,
                          "'reion':<('%s[reion]', @a{sv} {})>, 'prim':<('%s[prim]', @a{sv} {})>}",
                          G_OBJECT_TYPE_NAME (reion), G_OBJECT_TYPE_NAME (prim));

  cosmo = NC_HICOSMO (ncm_serialize_from_string (lser, full_ser->str));

  g_string_free (full_ser, TRUE);
  ncm_serialize_free (lser);

  return cosmo;
}

void
test_nc_cbe_mnu_lcdm_new (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = nc_cbe_new ();
  NcHIReion *reion = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim  *prim  = NC_HIPRIM  (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = _test_nc_cbe_cosmo_new ("NcHICosmoDEXcdm{'w' : <-1.0>, 'massnu-length' : <1>, 'massnu' : <[0.6]>}", reion, prim);

  g_assert_true (cosmo != NULL);
  g_assert_true (NC_IS_HICOSMO (cosmo));

  test->cbe    = cbe;
  test->cosmo  = cosmo;
  test->ntests = 1000;

  g_assert_true (cbe != NULL);
  g_assert_true (NC_IS_CBE (cbe));

  g_assert_true (NC_IS_HICOSMO (cosmo));
  g_assert_true (NC_IS_HIREION (reion));
  g_assert_true (NC_IS_HIPRIM  (prim));
}

void
test_nc_cbe_mnu_xcdm_new (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = nc_cbe_new ();
  NcHIReion *reion = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim  *prim  = NC_HIPRIM  (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = _test_nc_cbe_cosmo_new ("NcHICosmoDEXcdm{'w' : <-1.1>, 'massnu-length' : <1>, 'massnu' : <[0.6]>}", reion, prim);

  g_assert_true (cosmo != NULL);
  g_assert_true (NC_IS_HICOSMO (cosmo));

  test->cbe    = cbe;
  test->cosmo  = cosmo;
  test->ntests = 1000;

  g_assert_true (cbe != NULL);
  g_assert_true (NC_IS_CBE (cbe));

  g_assert_true (NC_IS_HICOSMO (cosmo));
  g_assert_true (NC_IS_HIREION (reion));
  g_assert_true (NC_IS_HIPRIM  (prim));
}

void
test_nc_cbe_flat_lcdm_new (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = nc_cbe_new ();
  NcHIReion *reion = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim  *prim  = NC_HIPRIM  (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = _test_nc_cbe_cosmo_new ("NcHICosmoDEXcdm{'w' : <-1.0>}", reion, prim);

  g_assert_true (cosmo != NULL);
  g_assert_true (NC_IS_HICOSMO (cosmo));

  test->cbe    = cbe;
  test->cosmo  = cosmo;
  test->ntests = 1000;

  g_assert_true (cbe != NULL);
  g_assert_true (NC_IS_CBE (cbe));

  g_assert_true (NC_IS_HICOSMO (cosmo));
  g_assert_true (NC_IS_HIREION (reion));
  g_assert_true (NC_IS_HIPRIM  (prim));

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_X, 0.0);
}

void
test_nc_cbe_flat_xcdm_new (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = nc_cbe_new ();
  NcHIReion *reion = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim  *prim  = NC_HIPRIM  (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = _test_nc_cbe_cosmo_new ("NcHICosmoDEXcdm{'w' : <-1.1>}", reion, prim);

  g_assert_true (cosmo != NULL);
  g_assert_true (NC_IS_HICOSMO (cosmo));

  test->cbe    = cbe;
  test->cosmo  = cosmo;
  test->ntests = 1000;

  g_assert_true (cbe != NULL);
  g_assert_true (NC_IS_CBE (cbe));

  g_assert_true (NC_IS_HICOSMO (cosmo));
  g_assert_true (NC_IS_HIREION (reion));
  g_assert_true (NC_IS_HIPRIM  (prim));

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_X, 0.0);
}

void
test_nc_cbe_flat_mnu_lcdm_new (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = nc_cbe_new ();
  NcHIReion *reion = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim  *prim  = NC_HIPRIM  (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = _test_nc_cbe_cosmo_new ("NcHICosmoDEXcdm{'w' : <-1.0>, 'massnu-length' : <1>, 'massnu' : <[0.6]>}", reion, prim);

  g_assert_true (cosmo != NULL);
  g_assert_true (NC_IS_HICOSMO (cosmo));

  test->cbe    = cbe;
  test->cosmo  = cosmo;
  test->ntests = 1000;

  g_assert_true (cbe != NULL);
  g_assert_true (NC_IS_CBE (cbe));

  g_assert_true (NC_IS_HICOSMO (cosmo));
  g_assert_true (NC_IS_HIREION (reion));
  g_assert_true (NC_IS_HIPRIM  (prim));

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_X, 0.0);
}

void
test_nc_cbe_flat_mnu_xcdm_new (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = nc_cbe_new ();
  NcHIReion *reion = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim  *prim  = NC_HIPRIM  (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = _test_nc_cbe_cosmo_new ("NcHICosmoDEXcdm{'w' : <-1.1>, 'massnu-length' : <1>, 'massnu' : <[0.6]>}", reion, prim);

  g_assert_true (cosmo != NULL);
  g_assert_true (NC_IS_HICOSMO (cosmo));

  test->cbe    = cbe;
  test->cosmo  = cosmo;
  test->ntests = 1000;

  g_assert_true (cbe != NULL);
  g_assert_true (NC_IS_CBE (cbe));

  g_assert_true (NC_IS_HICOSMO (cosmo));
  g_assert_true (NC_IS_HIREION (reion));
  g_assert_true (NC_IS_HIPRIM  (prim));

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_X, 0.0);
}

void
test_nc_cbe_sanity (TestNcCBE *test, gconstpointer pdata)
{
  nc_cbe_ref (test->cbe);
  nc_cbe_free (test->cbe);

  {
    NcCBE *cbe = nc_cbe_ref (test->cbe);

    nc_cbe_clear (&cbe);
    g_assert_true (cbe == NULL);
  }

  g_assert_true (NC_IS_CBE (test->cbe));
}

void
test_nc_cbe_serialize (TestNcCBE *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);

  gchar *cbe_ser = ncm_serialize_to_string (ser, G_OBJECT (test->cbe), TRUE);

  nc_cbe_free (test->cbe);

  test->cbe = NC_CBE (ncm_serialize_from_string (ser, cbe_ser));

  g_free (cbe_ser);

  g_assert_true (NC_IS_CBE (test->cbe));

  test_nc_cbe_compare_bg (test, pdata);
}

void
test_nc_cbe_calc_ps (TestNcCBE *test, gconstpointer pdata)
{
  nc_cbe_set_calc_transfer (test->cbe, TRUE);
  nc_cbe_set_max_matter_pk_z (test->cbe, 1.0);

  nc_cbe_prepare (test->cbe, test->cosmo);
  nc_cbe_prepare_if_needed (test->cbe, test->cosmo);

  ncm_model_state_mark_outdated (NCM_MODEL (test->cosmo));
  nc_cbe_prepare_if_needed (test->cbe, test->cosmo);

  {
    NcmSpline2d *ps = nc_cbe_get_matter_ps (test->cbe);

    ncm_spline2d_free (ps);

    nc_cbe_get_sigma8 (test->cbe);
  }
}

void
test_nc_cbe_prec (TestNcCBE *test, gconstpointer pdata)
{
  NcCBEPrecision *cbe_prec = nc_cbe_precision_new ();

  nc_cbe_precision_ref (cbe_prec);
  nc_cbe_precision_free (cbe_prec);

  {
    NcCBEPrecision *cbe_prec0 = nc_cbe_precision_ref (cbe_prec);

    nc_cbe_precision_clear (&cbe_prec0);

    g_assert_true (cbe_prec0 == NULL);
  }

  nc_cbe_precision_assert_default (cbe_prec);

  /* The pspec default of a data file is NULL, which selects the existing file in the
   * NumCosmo data directory; NULL set later and a file that does not exist (with a
   * warning) select the same file. */
  {
    const gchar *file_props[] = {
      "sBBN-file", "hyrec-Alpha-inf-file", "hyrec-R-inf-file", "hyrec-two-photon-tables-file"
    };
    guint i;

    for (i = 0; i < G_N_ELEMENTS (file_props); i++)
    {
      GParamSpec *pspec   = g_object_class_find_property (G_OBJECT_GET_CLASS (cbe_prec), file_props[i]);
      gchar *default_file = NULL;
      gchar *file         = NULL;

      g_assert_nonnull (pspec);
      g_assert_null (G_PARAM_SPEC_STRING (pspec)->default_value);

      g_object_get (cbe_prec, file_props[i], &default_file, NULL);
      g_assert_true (g_file_test (default_file, G_FILE_TEST_EXISTS));

      g_test_expect_message (G_LOG_DOMAIN, G_LOG_LEVEL_WARNING, "*not found, using default.*");
      g_object_set (cbe_prec, file_props[i], "/nonexistent/numcosmo/test_nc_cbe.dat", NULL);
      g_test_assert_expected_messages ();

      g_object_get (cbe_prec, file_props[i], &file, NULL);
      g_assert_cmpstr (file, ==, default_file);
      g_free (file);

      g_object_set (cbe_prec, file_props[i], NULL, NULL);
      g_object_get (cbe_prec, file_props[i], &file, NULL);
      g_assert_cmpstr (file, ==, default_file);

      g_free (default_file);
      g_free (file);
    }
  }

  {
    NcCBE *cbe = nc_cbe_prec_new (cbe_prec);

    nc_cbe_free (cbe);
  }

  NCM_TEST_FREE (nc_cbe_precision_free, cbe_prec);
}

void
test_nc_cbe_thermodyn (TestNcCBE *test, gconstpointer pdata)
{
  nc_cbe_thermodyn_prepare (test->cbe, test->cosmo);
  nc_cbe_thermodyn_prepare_if_needed (test->cbe, test->cosmo);

  ncm_model_state_mark_outdated (NCM_MODEL (test->cosmo));
  nc_cbe_thermodyn_prepare_if_needed (test->cbe, test->cosmo);

  {
    NcmSpline *Xe = nc_cbe_thermodyn_get_Xe (test->cbe);

    ncm_spline_free (Xe);

    nc_cbe_thermodyn_v_tau_max_z (test->cbe);
    nc_cbe_thermodyn_z_d (test->cbe);
  }
}

void
test_nc_cbe_Cls (TestNcCBE *test, gconstpointer pdata)
{
  const guint lmax = 128;
  NcmVector *PP    = ncm_vector_new (lmax + 1);
  NcmVector *TT    = ncm_vector_new (lmax + 1);
  NcmVector *EE    = ncm_vector_new (lmax + 1);
  NcmVector *BB    = ncm_vector_new (lmax + 1);
  NcmVector *TE    = ncm_vector_new (lmax + 1);

  nc_cbe_set_target_Cls (test->cbe,
                         NC_DATA_CMB_TYPE_TT |
                         NC_DATA_CMB_TYPE_EE |
                         NC_DATA_CMB_TYPE_BB |
                         NC_DATA_CMB_TYPE_TE |
                         NC_DATA_CMB_TYPE_PHIPHI);

  nc_cbe_set_lensed_Cls (test->cbe, TRUE);
  nc_cbe_set_tensor (test->cbe, TRUE);

  nc_cbe_set_scalar_lmax (test->cbe, 1024);

  nc_cbe_prepare_if_needed (test->cbe, test->cosmo);
  nc_cbe_get_all_Cls (test->cbe, PP, TT, EE, BB, TE);

  ncm_vector_free (PP);
  ncm_vector_free (TT);
  ncm_vector_free (EE);
  ncm_vector_free (BB);
  ncm_vector_free (TE);
}

void
test_nc_cbe_reion_callback_Cls (TestNcCBE *test, gconstpointer pdata)
{
  const guint lmax = 32;
  NcCBE *cbe_cb    = nc_cbe_new ();
  NcmVector *PP    = ncm_vector_new (lmax + 1);
  NcmVector *BB    = ncm_vector_new (lmax + 1);
  NcmVector *TT[2];
  NcmVector *EE[2];
  NcmVector *TE[2];
  guint i, l;

  nc_cbe_set_reion_callback (cbe_cb, TRUE);

  /*
   * The source time grid of CLASS depends on the redshift grid of its thermodynamics
   * table, which differs between the reio_camb scheme and the callback. At the default
   * perturb-sampling-stepsize 0.1 this moves the low-ell C_ell by 5e-4; the comparison
   * needs the step 0.01.
   */
  for (i = 0; i < 2; i++)
  {
    NcCBE *cbe = (i == 0) ? test->cbe : cbe_cb;

    TT[i] = ncm_vector_new (lmax + 1);
    EE[i] = ncm_vector_new (lmax + 1);
    TE[i] = ncm_vector_new (lmax + 1);

    g_object_set (nc_cbe_peek_precision (cbe), "perturb-sampling-stepsize", 0.01, NULL);
    nc_cbe_set_target_Cls (cbe, NC_DATA_CMB_TYPE_TT | NC_DATA_CMB_TYPE_EE | NC_DATA_CMB_TYPE_TE);
    nc_cbe_set_scalar_lmax (cbe, lmax);

    nc_cbe_prepare (cbe, test->cosmo);
    nc_cbe_get_all_Cls (cbe, PP, TT[i], EE[i], BB, TE[i]);
  }

  /* The tolerance 2e-4 was set from the largest measured difference, 5.1e-5 in TE. */
  for (l = 2; l <= lmax; l++)
  {
    const gdouble TT_l = ncm_vector_get (TT[0], l);
    const gdouble EE_l = ncm_vector_get (EE[0], l);

    ncm_assert_cmpdouble_e (ncm_vector_get (TT[1], l), ==, TT_l, 2.0e-4, 0.0);
    ncm_assert_cmpdouble_e (ncm_vector_get (EE[1], l), ==, EE_l, 2.0e-4, 0.0);
    g_assert_cmpfloat (fabs (ncm_vector_get (TE[1], l) - ncm_vector_get (TE[0], l)), <, 2.0e-4 * sqrt (TT_l * EE_l));
  }

  for (i = 0; i < 2; i++)
  {
    ncm_vector_free (TT[i]);
    ncm_vector_free (EE[i]);
    ncm_vector_free (TE[i]);
  }

  ncm_vector_free (PP);
  ncm_vector_free (BB);
  nc_cbe_free (cbe_cb);
}

void
test_nc_cbe_lcdm_new (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = nc_cbe_new ();
  NcHIReion *reion = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim  *prim  = NC_HIPRIM  (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, prim, NULL));

  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "w", -1.0, NULL);

  test->cbe    = cbe;
  test->cosmo  = cosmo;
  test->ntests = 1000;

  g_assert_true (cbe != NULL);
  g_assert_true (NC_IS_CBE (cbe));

  g_assert_true (NC_IS_HICOSMO (cosmo));
  g_assert_true (NC_IS_HIREION (reion));
  g_assert_true (NC_IS_HIPRIM  (prim));
}

void
test_nc_cbe_pad_new (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = nc_cbe_new ();
  NcHIReion *reion = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim  *prim  = NC_HIPRIM  (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = _test_nc_cbe_cosmo_new ("NcHICosmoDEPad", reion, prim);

  g_assert_true (cosmo != NULL);
  g_assert_true (NC_IS_HICOSMO (cosmo));

  test->cbe    = cbe;
  test->cosmo  = cosmo;
  test->ntests = 1000;

  g_assert_true (cbe != NULL);
  g_assert_true (NC_IS_CBE (cbe));

  g_assert_true (NC_IS_HICOSMO (cosmo));
  g_assert_true (NC_IS_HIREION (reion));
  g_assert_true (NC_IS_HIPRIM  (prim));
}

void
test_nc_cbe_free (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = test->cbe;
  NcHICosmo *cosmo = test->cosmo;

  NCM_TEST_FREE (nc_cbe_free, cbe);
  NCM_TEST_FREE (nc_hicosmo_free, cosmo);
}

void
test_nc_cbe_compare_bg (TestNcCBE *test, gconstpointer pdata)
{
  NcCBE *cbe       = test->cbe;
  NcHICosmo *cosmo = test->cosmo;

  /*guint ntests     = test->ntests;*/

  nc_cbe_prepare (cbe, cosmo);
  {
    const gdouble err = nc_cbe_compare_bg (cbe, cosmo, FALSE);

    g_assert_cmpfloat (err, <, 1.0e-4);
    nc_cbe_compare_bg (cbe, cosmo, FALSE);
  }
}

void
test_nc_cbe_traps (TestNcCBE *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/cbe/invalid/model/subprocess", 0, 0);
  g_test_trap_assert_failed ();

  g_test_trap_subprocess ("/nc/cbe/perturb_tau_size/unprepared/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the last preparation did not compute the perturbations*");
}

static void
test_nc_cbe_perturb_tau_size_unprepared (TestNcCBE *test, gconstpointer pdata)
{
  nc_cbe_get_perturb_tau_size (test->cbe);
}

