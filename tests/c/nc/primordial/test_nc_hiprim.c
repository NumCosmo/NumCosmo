/***************************************************************************
 *            test_nc_hiprim.c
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
 * #NcHIPrimPowerLaw is defined by two closed forms, with x = ln(k/k*),
 *
 *   ln P_SA(k) = ln A_s + (n_s - 1) x + sum_j n_run_j x^(j+2) / (j+2)!,
 *   P_T(k) = r A_s (k/k*)^n_T,
 *
 * so the spectra are checked against those rather than against themselves. The tensor
 * side had no test at all: it is reached in production only when CLASS is handed a
 * primordial model through nc_cbe_set_prim(), which is an acceptance-tier run, and the
 * evaluation itself needs none of that.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

#define TEST_LN10E10ASA 3.1
#define TEST_T_SA_RATIO 0.15
#define TEST_N_SA 0.96
#define TEST_N_T (-0.02)
#define TEST_N_RUN_0 (-0.012)
#define TEST_N_RUN_1 (0.004)

/* The serialized forms written by NumCosmo before n_run existed (master a4079e7d6). */
#define TEST_OLD_STRING                                                                                 \
        "('NcHIPrimPowerLaw', {'sparam-array': <@a{i(sa{sv})} {}>, 'submodel-array': <@a(sa{sv}) []>, " \
        "'k-pivot': <0.050000000000000003>, 'ln10e10ASA': <3.1000000000000001>, "                       \
        "'T-SA-ratio': <0.14999999999999999>, 'n-SA': <0.95999999999999996>, 'n-T': <-0.02>, "          \
        "'ln10e10ASA-fit': <false>, 'T-SA-ratio-fit': <false>, 'n-SA-fit': <false>, 'n-T-fit': <false>})"
#define TEST_OLD_YAML                         \
        "NcHIPrimPowerLaw:\n"                 \
        "  sparam-array: {}\n"                \
        "  submodel-array: []\n"              \
        "  k-pivot: 0.050000000000000003\n"   \
        "  ln10e10ASA: 3.1000000000000001\n"  \
        "  T-SA-ratio: 0.14999999999999999\n" \
        "  n-SA: 0.95999999999999996\n"       \
        "  n-T: -0.02\n"                      \
        "  ln10e10ASA-fit: false\n"           \
        "  T-SA-ratio-fit: false\n"           \
        "  n-SA-fit: false\n"                 \
        "  n-T-fit: false\n"

typedef struct _TestNcHIPrim
{
  NcHIPrim *prim;
} TestNcHIPrim;

static void test_nc_hiprim_new (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_new_running (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_new_bpl (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_free (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_spectra (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_amplitudes (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_impl (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_lnk_range (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_lnk_breaks_none (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_lnk_breaks_bpl (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_serialize (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_no_running (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_running_spectra (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_running_names (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_running_serialize (TestNcHIPrim *test, gconstpointer pdata);
static void test_nc_hiprim_old_format (TestNcHIPrim *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_set_nonfatal_assertions ();

  g_test_add ("/nc/hiprim/power_law/spectra", TestNcHIPrim, NULL,
              &test_nc_hiprim_new, &test_nc_hiprim_spectra, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/amplitudes", TestNcHIPrim, NULL,
              &test_nc_hiprim_new, &test_nc_hiprim_amplitudes, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/impl", TestNcHIPrim, NULL,
              &test_nc_hiprim_new, &test_nc_hiprim_impl, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/lnk_range", TestNcHIPrim, NULL,
              &test_nc_hiprim_new, &test_nc_hiprim_lnk_range, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/lnk_breaks", TestNcHIPrim, NULL,
              &test_nc_hiprim_new, &test_nc_hiprim_lnk_breaks_none, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/running/lnk_breaks", TestNcHIPrim, NULL,
              &test_nc_hiprim_new_running, &test_nc_hiprim_lnk_breaks_none, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/bpl/lnk_breaks", TestNcHIPrim, NULL,
              &test_nc_hiprim_new_bpl, &test_nc_hiprim_lnk_breaks_bpl, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/serialize", TestNcHIPrim, NULL,
              &test_nc_hiprim_new, &test_nc_hiprim_serialize, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/running/none", TestNcHIPrim, NULL,
              &test_nc_hiprim_new, &test_nc_hiprim_no_running, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/running/spectra", TestNcHIPrim, NULL,
              &test_nc_hiprim_new_running, &test_nc_hiprim_running_spectra, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/running/names", TestNcHIPrim, NULL,
              &test_nc_hiprim_new_running, &test_nc_hiprim_running_names, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/running/serialize", TestNcHIPrim, NULL,
              &test_nc_hiprim_new_running, &test_nc_hiprim_running_serialize, &test_nc_hiprim_free);
  g_test_add ("/nc/hiprim/power_law/old_format", TestNcHIPrim, NULL,
              &test_nc_hiprim_new, &test_nc_hiprim_old_format, &test_nc_hiprim_free);

  g_test_run ();
}

static void
test_nc_hiprim_new (TestNcHIPrim *test, gconstpointer pdata)
{
  NcHIPrimPowerLaw *pl = nc_hiprim_power_law_new ();
  NcHIPrim *prim       = NC_HIPRIM (pl);

  ncm_model_orig_param_set (NCM_MODEL (prim), NC_HIPRIM_POWER_LAW_LN10E10ASA, TEST_LN10E10ASA);
  ncm_model_orig_param_set (NCM_MODEL (prim), NC_HIPRIM_POWER_LAW_T_SA_RATIO, TEST_T_SA_RATIO);
  ncm_model_orig_param_set (NCM_MODEL (prim), NC_HIPRIM_POWER_LAW_N_SA,       TEST_N_SA);
  ncm_model_orig_param_set (NCM_MODEL (prim), NC_HIPRIM_POWER_LAW_N_T,        TEST_N_T);

  test->prim = prim;

  g_assert_true (NC_IS_HIPRIM (prim));
  g_assert_true (NC_IS_HIPRIM_POWER_LAW (prim));
}

/* Two running coefficients: the running and the running of the running. */
static void
test_nc_hiprim_new_running (TestNcHIPrim *test, gconstpointer pdata)
{
  NcHIPrim *prim = g_object_new (NC_TYPE_HIPRIM_POWER_LAW, "n-run-length", 2, NULL);

  ncm_model_orig_param_set (NCM_MODEL (prim), NC_HIPRIM_POWER_LAW_LN10E10ASA, TEST_LN10E10ASA);
  ncm_model_orig_param_set (NCM_MODEL (prim), NC_HIPRIM_POWER_LAW_T_SA_RATIO, TEST_T_SA_RATIO);
  ncm_model_orig_param_set (NCM_MODEL (prim), NC_HIPRIM_POWER_LAW_N_SA,       TEST_N_SA);
  ncm_model_orig_param_set (NCM_MODEL (prim), NC_HIPRIM_POWER_LAW_N_T,        TEST_N_T);
  ncm_model_orig_vparam_set (NCM_MODEL (prim), NC_HIPRIM_POWER_LAW_N_RUN, 0, TEST_N_RUN_0);
  ncm_model_orig_vparam_set (NCM_MODEL (prim), NC_HIPRIM_POWER_LAW_N_RUN, 1, TEST_N_RUN_1);

  test->prim = prim;

  g_assert_true (NC_IS_HIPRIM_POWER_LAW (prim));
}

static void
test_nc_hiprim_new_bpl (TestNcHIPrim *test, gconstpointer pdata)
{
  test->prim = NC_HIPRIM (nc_hiprim_bpl_new ());

  g_assert_true (NC_IS_HIPRIM_BPL (test->prim));
}

static void
test_nc_hiprim_free (TestNcHIPrim *test, gconstpointer pdata)
{
  NCM_TEST_FREE (nc_hiprim_free, test->prim);
}

/* Both spectra against their closed forms, over a range of k around the pivot. */
static void
test_nc_hiprim_spectra (TestNcHIPrim *test, gconstpointer pdata)
{
  const gdouble lnk_pivot = nc_hiprim_get_lnk_pivot (test->prim);
  guint i;

  ncm_assert_cmpdouble_e (nc_hiprim_get_k_pivot (test->prim), ==, exp (lnk_pivot), 1.0e-14, 0.0);

  for (i = 0; i <= 16; i++)
  {
    const gdouble lnk   = lnk_pivot - 4.0 + 0.5 * i;
    const gdouble ln_ka = lnk - lnk_pivot;
    const gdouble lnSA  = (TEST_N_SA - 1.0) * ln_ka + TEST_LN10E10ASA - 10.0 * M_LN10;
    const gdouble lnT   = TEST_N_T * ln_ka + TEST_LN10E10ASA - 10.0 * M_LN10 + log (TEST_T_SA_RATIO);

    ncm_assert_cmpdouble_e (nc_hiprim_lnSA_powspec_lnk (test->prim, lnk), ==, lnSA, 1.0e-13, 0.0);
    ncm_assert_cmpdouble_e (nc_hiprim_lnT_powspec_lnk (test->prim, lnk), ==, lnT, 1.0e-13, 0.0);

    /* The linear forms are the exponentials of the logarithmic ones. */
    ncm_assert_cmpdouble_e (nc_hiprim_SA_powspec_k (test->prim, exp (lnk)), ==, exp (lnSA), 1.0e-12, 0.0);
    ncm_assert_cmpdouble_e (nc_hiprim_T_powspec_k (test->prim, exp (lnk)), ==, exp (lnT), 1.0e-12, 0.0);
  }
}

/* The amplitudes are the spectra at the pivot, and their ratio is the parameter that
 * sets it -- which is the definition of r. */
static void
test_nc_hiprim_amplitudes (TestNcHIPrim *test, gconstpointer pdata)
{
  const gdouble k_pivot = nc_hiprim_get_k_pivot (test->prim);
  const gdouble SA      = nc_hiprim_SA_Ampl (test->prim);
  const gdouble T       = nc_hiprim_T_Ampl (test->prim);

  ncm_assert_cmpdouble_e (SA, ==, nc_hiprim_SA_powspec_k (test->prim, k_pivot), 1.0e-13, 0.0);
  ncm_assert_cmpdouble_e (T, ==, nc_hiprim_T_powspec_k (test->prim, k_pivot), 1.0e-13, 0.0);
  ncm_assert_cmpdouble_e (nc_hiprim_T_SA_ratio (test->prim), ==, TEST_T_SA_RATIO, 1.0e-12, 0.0);
  ncm_assert_cmpdouble_e (T / SA, ==, TEST_T_SA_RATIO, 1.0e-12, 0.0);
}

/* CLASS asks the model whether it implements the tensor spectrum before installing the
 * callback that reads it; a model that answered wrongly would be accepted and then
 * evaluated through a vfunc it does not have. */
static void
test_nc_hiprim_impl (TestNcHIPrim *test, gconstpointer pdata)
{
  g_assert_true (ncm_model_check_impl_opt (NCM_MODEL (test->prim), NC_HIPRIM_IMPL_lnSA_powspec_lnk));
  g_assert_true (ncm_model_check_impl_opt (NCM_MODEL (test->prim), NC_HIPRIM_IMPL_lnT_powspec_lnk));
}

/* The power law is defined for every k, so it keeps the unbounded default range. */
static void
test_nc_hiprim_lnk_range (TestNcHIPrim *test, gconstpointer pdata)
{
  gdouble lnk_min, lnk_max;

  nc_hiprim_get_lnk_range (test->prim, &lnk_min, &lnk_max);

  g_assert_cmpfloat (lnk_min, ==, -G_MAXDOUBLE);
  g_assert_cmpfloat (lnk_max, ==, G_MAXDOUBLE);
}

/* A power law, with or without running, is smooth: the default, no break point. The array is
 * created when the pointer is NULL and resized when it is not. */
static void
test_nc_hiprim_lnk_breaks_none (TestNcHIPrim *test, gconstpointer pdata)
{
  GArray *lnk_breaks = NULL;
  const gdouble x    = 1.0;

  nc_hiprim_get_lnk_breaks (test->prim, &lnk_breaks);

  g_assert_nonnull (lnk_breaks);
  g_assert_cmpuint (lnk_breaks->len, ==, 0);

  g_array_append_val (lnk_breaks, x);

  {
    GArray *same = lnk_breaks;

    nc_hiprim_get_lnk_breaks (test->prim, &lnk_breaks);

    g_assert_true (lnk_breaks == same);
    g_assert_cmpuint (lnk_breaks->len, ==, 0);
  }

  g_array_unref (lnk_breaks);
}

/* The broken power law has one break point, ln k_b: the scalar ln spectrum is continuous
 * there and its slope in ln k is larger by delta below it. Both slopes are exact differences
 * of a function linear on each side. */
static void
test_nc_hiprim_lnk_breaks_bpl (TestNcHIPrim *test, gconstpointer pdata)
{
  NcmModel *model     = NCM_MODEL (test->prim);
  const gdouble lnk_b = -6.5;
  const gdouble delta = 0.75;
  GArray *lnk_breaks  = g_array_new (FALSE, FALSE, sizeof (gdouble));
  const gdouble x[3]  = {1.0, 2.0, 3.0};

  ncm_model_orig_param_set (model, NC_HIPRIM_BPL_LNKB, lnk_b);
  ncm_model_orig_param_set (model, NC_HIPRIM_BPL_DELTA, delta);

  g_array_append_vals (lnk_breaks, x, 3);
  nc_hiprim_get_lnk_breaks (test->prim, &lnk_breaks);

  g_assert_cmpuint (lnk_breaks->len, ==, 1);
  g_assert_cmpfloat (g_array_index (lnk_breaks, gdouble, 0), ==, lnk_b);

  {
    const gdouble f_b     = nc_hiprim_lnSA_powspec_lnk (test->prim, lnk_b);
    const gdouble slope_l = f_b - nc_hiprim_lnSA_powspec_lnk (test->prim, lnk_b - 1.0);
    const gdouble slope_r = nc_hiprim_lnSA_powspec_lnk (test->prim, lnk_b + 1.0) - f_b;

    ncm_assert_cmpdouble_e (nc_hiprim_lnSA_powspec_lnk (test->prim, lnk_b - 1.0e-13), ==, f_b, 1.0e-13, 0.0);
    ncm_assert_cmpdouble_e (slope_l - slope_r, ==, delta, 1.0e-13, 0.0);
  }

  g_array_unref (lnk_breaks);

  {
    GArray *created = NULL;

    nc_hiprim_get_lnk_breaks (test->prim, &created);

    g_assert_cmpuint (created->len, ==, 1);
    g_assert_cmpfloat (g_array_index (created, gdouble, 0), ==, lnk_b);

    g_array_unref (created);
  }
}

static void
test_nc_hiprim_serialize (TestNcHIPrim *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_KEEP_SHARED);
  NcHIPrim *dup     = NC_HIPRIM (ncm_serialize_dup_obj (ser, G_OBJECT (test->prim)));
  const gdouble lnk = nc_hiprim_get_lnk_pivot (test->prim) + 1.0;

  g_assert_true (G_OBJECT_TYPE (dup) == G_OBJECT_TYPE (test->prim));

  ncm_assert_cmpdouble_e (nc_hiprim_lnSA_powspec_lnk (dup, lnk), ==,
                          nc_hiprim_lnSA_powspec_lnk (test->prim, lnk), 1.0e-15, 0.0);
  ncm_assert_cmpdouble_e (nc_hiprim_lnT_powspec_lnk (dup, lnk), ==,
                          nc_hiprim_lnT_powspec_lnk (test->prim, lnk), 1.0e-15, 0.0);

  nc_hiprim_free (dup);
  ncm_serialize_free (ser);
}

/* Without the construction property the model has no running parameter, so existing
 * experiments keep their parameter count and the closed form of the spectra test. */
static void
test_nc_hiprim_no_running (TestNcHIPrim *test, gconstpointer pdata)
{
  g_assert_cmpuint (ncm_model_vparam_len (NCM_MODEL (test->prim), NC_HIPRIM_POWER_LAW_N_RUN), ==, 0);
  g_assert_cmpuint (ncm_model_len (NCM_MODEL (test->prim)), ==, NC_HIPRIM_POWER_LAW_SPARAM_LEN);
}

/* The scalar spectrum against its closed form with two running coefficients; the
 * tensor spectrum and the amplitude at the pivot do not depend on them. */
static void
test_nc_hiprim_running_spectra (TestNcHIPrim *test, gconstpointer pdata)
{
  const gdouble lnk_pivot = nc_hiprim_get_lnk_pivot (test->prim);
  guint i;

  for (i = 0; i <= 16; i++)
  {
    const gdouble lnk  = lnk_pivot - 4.0 + 0.5 * i;
    const gdouble x    = lnk - lnk_pivot;
    const gdouble lnSA = (TEST_N_SA - 1.0) * x + TEST_N_RUN_0 * x * x / 2.0 + TEST_N_RUN_1 * x * x * x / 6.0 +
                         TEST_LN10E10ASA - 10.0 * M_LN10;
    const gdouble lnT = TEST_N_T * x + TEST_LN10E10ASA - 10.0 * M_LN10 + log (TEST_T_SA_RATIO);

    ncm_assert_cmpdouble_e (nc_hiprim_lnSA_powspec_lnk (test->prim, lnk), ==, lnSA, 1.0e-13, 0.0);
    ncm_assert_cmpdouble_e (nc_hiprim_lnT_powspec_lnk (test->prim, lnk), ==, lnT, 1.0e-13, 0.0);
  }

  ncm_assert_cmpdouble_e (nc_hiprim_SA_Ampl (test->prim), ==, exp (TEST_LN10E10ASA - 10.0 * M_LN10), 1.0e-13, 0.0);

  /* With one coefficient only the quadratic term remains. */
  {
    NcHIPrim *prim1   = g_object_new (NC_TYPE_HIPRIM_POWER_LAW, "n-run-length", 1, NULL);
    const gdouble x   = 1.5;
    const gdouble lnk = lnk_pivot + x;

    ncm_model_orig_param_set (NCM_MODEL (prim1), NC_HIPRIM_POWER_LAW_LN10E10ASA, TEST_LN10E10ASA);
    ncm_model_orig_param_set (NCM_MODEL (prim1), NC_HIPRIM_POWER_LAW_N_SA, TEST_N_SA);
    ncm_model_orig_vparam_set (NCM_MODEL (prim1), NC_HIPRIM_POWER_LAW_N_RUN, 0, TEST_N_RUN_0);

    ncm_assert_cmpdouble_e (nc_hiprim_lnSA_powspec_lnk (prim1, lnk), ==,
                            (TEST_N_SA - 1.0) * x + TEST_N_RUN_0 * x * x / 2.0 + TEST_LN10E10ASA - 10.0 * M_LN10,
                            1.0e-13, 0.0);

    nc_hiprim_free (prim1);
  }
}

/* The elements are the parameters n_run_0 and n_run_1, after the scalar parameters, so
 * a fit or a catalog addresses them by name. */
static void
test_nc_hiprim_running_names (TestNcHIPrim *test, gconstpointer pdata)
{
  NcmModel *model = NCM_MODEL (test->prim);
  guint i0, i1;

  g_assert_cmpuint (ncm_model_vparam_len (model, NC_HIPRIM_POWER_LAW_N_RUN), ==, 2);
  g_assert_cmpuint (ncm_model_len (model), ==, NC_HIPRIM_POWER_LAW_SPARAM_LEN + 2);

  g_assert_true (ncm_model_param_index_from_name (model, "n_run_0", &i0, NULL));
  g_assert_true (ncm_model_param_index_from_name (model, "n_run_1", &i1, NULL));
  g_assert_cmpuint (i0, ==, NC_HIPRIM_POWER_LAW_SPARAM_LEN);
  g_assert_cmpuint (i1, ==, NC_HIPRIM_POWER_LAW_SPARAM_LEN + 1);
  ncm_assert_cmpdouble_e (ncm_model_orig_param_get (model, i0), ==, TEST_N_RUN_0, 1.0e-15, 0.0);
  ncm_assert_cmpdouble_e (ncm_model_orig_param_get (model, i1), ==, TEST_N_RUN_1, 1.0e-15, 0.0);
}

/* The length and the coefficients survive serialization. */
static void
test_nc_hiprim_running_serialize (TestNcHIPrim *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_KEEP_SHARED);
  NcHIPrim *dup     = NC_HIPRIM (ncm_serialize_dup_obj (ser, G_OBJECT (test->prim)));
  const gdouble lnk = nc_hiprim_get_lnk_pivot (test->prim) + 2.0;

  g_assert_cmpuint (ncm_model_vparam_len (NCM_MODEL (dup), NC_HIPRIM_POWER_LAW_N_RUN), ==, 2);
  ncm_assert_cmpdouble_e (ncm_model_orig_vparam_get (NCM_MODEL (dup), NC_HIPRIM_POWER_LAW_N_RUN, 1), ==,
                          TEST_N_RUN_1, 1.0e-15, 0.0);
  ncm_assert_cmpdouble_e (nc_hiprim_lnSA_powspec_lnk (dup, lnk), ==,
                          nc_hiprim_lnSA_powspec_lnk (test->prim, lnk), 1.0e-15, 0.0);

  nc_hiprim_free (dup);
  ncm_serialize_free (ser);
}

/* Experiment files and catalogs written before n_run existed load with no running and
 * give the spectrum of the fixture, which has the same parameters. */
static void
test_nc_hiprim_old_format (TestNcHIPrim *test, gconstpointer pdata)
{
  NcmSerialize *ser   = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcHIPrim *from_str  = NC_HIPRIM (ncm_serialize_from_string (ser, TEST_OLD_STRING));
  NcHIPrim *from_yaml = NC_HIPRIM (ncm_serialize_from_yaml (ser, TEST_OLD_YAML));
  const gdouble lnk   = nc_hiprim_get_lnk_pivot (test->prim) + 2.0;

  g_assert_true (NC_IS_HIPRIM_POWER_LAW (from_str));
  g_assert_true (NC_IS_HIPRIM_POWER_LAW (from_yaml));
  g_assert_cmpuint (ncm_model_vparam_len (NCM_MODEL (from_str), NC_HIPRIM_POWER_LAW_N_RUN), ==, 0);
  g_assert_cmpuint (ncm_model_vparam_len (NCM_MODEL (from_yaml), NC_HIPRIM_POWER_LAW_N_RUN), ==, 0);

  ncm_assert_cmpdouble_e (nc_hiprim_lnSA_powspec_lnk (from_str, lnk), ==,
                          nc_hiprim_lnSA_powspec_lnk (test->prim, lnk), 1.0e-15, 0.0);
  ncm_assert_cmpdouble_e (nc_hiprim_lnSA_powspec_lnk (from_yaml, lnk), ==,
                          nc_hiprim_lnSA_powspec_lnk (test->prim, lnk), 1.0e-15, 0.0);

  nc_hiprim_free (from_str);
  nc_hiprim_free (from_yaml);
  ncm_serialize_free (ser);
}

