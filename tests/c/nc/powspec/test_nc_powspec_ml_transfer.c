/***************************************************************************
 *            test_nc_powspec_ml_transfer.c
 *
 *  Thu Dec 10 19:40:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Sandro Dias Pinto Vitenti 2026 <vitenti@uel.br>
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
 * A table case: the transfer function and the primordial model by their serialized names,
 * the bound of |P / P_src - 1| on the whole table and the bound of the error of
 * d ln P / d ln k for k from 1e-4 to 1e2 / Mpc.
 */
typedef struct _TestNcPowspecMLTransferCase
{
  const gchar *name;
  const gchar *tf;
  const gchar *prim;
  gdouble tol;
  gdouble slope_tol;
} TestNcPowspecMLTransferCase;

typedef struct _TestNcPowspecMLTransfer
{
  NcHICosmo *cosmo;
  NcHIPrim *prim;
  NcmPowspec *ps;
} TestNcPowspecMLTransfer;

/* A power law that declares five break points, out of order, two equal and two outside the table */
#define TEST_TYPE_HIPRIM_BREAKS (test_hiprim_breaks_get_type ())

typedef struct _TestHIPrimBreaks
{
  NcHIPrimPowerLaw parent_instance;
} TestHIPrimBreaks;

typedef struct _TestHIPrimBreaksClass
{
  NcHIPrimPowerLawClass parent_class;
} TestHIPrimBreaksClass;

GType test_hiprim_breaks_get_type (void) G_GNUC_CONST;

G_DEFINE_TYPE (TestHIPrimBreaks, test_hiprim_breaks, NC_TYPE_HIPRIM_POWER_LAW)

#define TEST_BREAK_LOW (-4.0)
#define TEST_BREAK_HIGH (1.5)

/* A power law defined for k from 1e-4 to 1e2 / Mpc only */
#define TEST_TYPE_HIPRIM_RANGE (test_hiprim_range_get_type ())

typedef struct _TestHIPrimRange
{
  NcHIPrimPowerLaw parent_instance;
} TestHIPrimRange;

typedef struct _TestHIPrimRangeClass
{
  NcHIPrimPowerLawClass parent_class;
} TestHIPrimRangeClass;

GType test_hiprim_range_get_type (void) G_GNUC_CONST;

G_DEFINE_TYPE (TestHIPrimRange, test_hiprim_range, NC_TYPE_HIPRIM_POWER_LAW)

#define TEST_RANGE_LNK_MIN (-4.0 * M_LN10)
#define TEST_RANGE_LNK_MAX (2.0 * M_LN10)

/*
 * The measured errors are printed by the table test with --verbose.
 * Value: the bound of the smooth spectra is the tolerance of the table, 1e-9; they measure
 * 2.8e-12 to 4.8e-11. With baryons the acoustic oscillation of Eisenstein-Hu is below the
 * tolerance above 17 / Mpc and is not resolved there: 1.2e-9 to 1.8e-9 in value, bound
 * 1e-8, and 1.6e-6 in slope, bound 1e-4.
 * Slope: the bounds of the smooth spectra are about 100 times the measured errors: 1.6e-10
 * to 2.9e-10 (bound 2e-8), 8.8e-10 for the broken power law and 1.0e-9 for BBKS (bound
 * 1e-7), 3.5e-9 for the smooth broken power law (bound 3.5e-7).
 */
static TestNcPowspecMLTransferCase cases[] = {
  {"eh/power_law",            "NcTransferFuncEH",         "NcHIPrimPowerLaw", 1.0e-8, 1.0e-4},
  {"eh_no_baryon/power_law",  "NcTransferFuncEHNoBaryon", "NcHIPrimPowerLaw", 1.0e-9, 2.0e-8},
  {"bbks/power_law",          "NcTransferFuncBBKS",       "NcHIPrimPowerLaw", 1.0e-9, 1.0e-7},
  {"eh_no_baryon/atan",       "NcTransferFuncEHNoBaryon", "NcHIPrimAtan",     1.0e-9, 2.0e-8},
  {"eh_no_baryon/expc",       "NcTransferFuncEHNoBaryon", "NcHIPrimExpc",     1.0e-9, 2.0e-8},
  {"eh_no_baryon/sbpl",       "NcTransferFuncEHNoBaryon", "NcHIPrimSBPL",     1.0e-9, 3.5e-7},
  {"eh_no_baryon/bpl",        "NcTransferFuncEHNoBaryon", "NcHIPrimBPL",      1.0e-9, 1.0e-7},
  {"eh_no_baryon/break_list", "NcTransferFuncEHNoBaryon", "TestHIPrimBreaks", 1.0e-9, 2.0e-8},
};

/* The two cases of the continuation outside the table: the whole table, and a table cut by the primordial model */
static TestNcPowspecMLTransferCase outside_cases[] = {
  {"outside/full",  "NcTransferFuncEHNoBaryon", "NcHIPrimPowerLaw", 0.0, 0.0},
  {"outside/range", "NcTransferFuncEHNoBaryon", "TestHIPrimRange",  0.0, 0.0},
};

static gdouble _test_lnp_src (TestNcPowspecMLTransfer *test, const gdouble lnk);
static gdouble _test_slope_src (TestNcPowspecMLTransfer *test, const gdouble lnk);
static gdouble _test_value_error (TestNcPowspecMLTransfer *test);
static gdouble _test_slope_error (TestNcPowspecMLTransfer *test);

static void test_nc_powspec_ml_transfer_new (TestNcPowspecMLTransfer *test, gconstpointer pdata);
static void test_nc_powspec_ml_transfer_free (TestNcPowspecMLTransfer *test, gconstpointer pdata);

static void test_nc_powspec_ml_transfer_table (TestNcPowspecMLTransfer *test, gconstpointer pdata);
static void test_nc_powspec_ml_transfer_reads (TestNcPowspecMLTransfer *test, gconstpointer pdata);
static void test_nc_powspec_ml_transfer_break_bpl (TestNcPowspecMLTransfer *test, gconstpointer pdata);
static void test_nc_powspec_ml_transfer_break_list (TestNcPowspecMLTransfer *test, gconstpointer pdata);
static void test_nc_powspec_ml_transfer_outside (TestNcPowspecMLTransfer *test, gconstpointer pdata);
static void test_nc_powspec_ml_transfer_zero_traps (void);
static void test_nc_powspec_ml_transfer_zero_subprocess (void);

gint
main (gint argc, gchar *argv[])
{
  guint i;

  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_type_ensure (TEST_TYPE_HIPRIM_BREAKS);
  g_type_ensure (TEST_TYPE_HIPRIM_RANGE);

  for (i = 0; i < G_N_ELEMENTS (cases); i++)
  {
    gchar *path = g_strdup_printf ("/nc/powspec/ml/transfer/table/%s", cases[i].name);

    g_test_add (path, TestNcPowspecMLTransfer, &cases[i], &test_nc_powspec_ml_transfer_new,
                &test_nc_powspec_ml_transfer_table, &test_nc_powspec_ml_transfer_free);
    g_free (path);
  }

  g_test_add ("/nc/powspec/ml/transfer/reads", TestNcPowspecMLTransfer, &cases[6], &test_nc_powspec_ml_transfer_new,
              &test_nc_powspec_ml_transfer_reads, &test_nc_powspec_ml_transfer_free);
  g_test_add ("/nc/powspec/ml/transfer/break/bpl", TestNcPowspecMLTransfer, &cases[6], &test_nc_powspec_ml_transfer_new,
              &test_nc_powspec_ml_transfer_break_bpl, &test_nc_powspec_ml_transfer_free);
  g_test_add ("/nc/powspec/ml/transfer/break/list", TestNcPowspecMLTransfer, &cases[7], &test_nc_powspec_ml_transfer_new,
              &test_nc_powspec_ml_transfer_break_list, &test_nc_powspec_ml_transfer_free);

  for (i = 0; i < G_N_ELEMENTS (outside_cases); i++)
  {
    gchar *path = g_strdup_printf ("/nc/powspec/ml/transfer/%s", outside_cases[i].name);

    g_test_add (path, TestNcPowspecMLTransfer, &outside_cases[i], &test_nc_powspec_ml_transfer_new,
                &test_nc_powspec_ml_transfer_outside, &test_nc_powspec_ml_transfer_free);
    g_free (path);
  }

  g_test_add_func ("/nc/powspec/ml/transfer/zero/traps", &test_nc_powspec_ml_transfer_zero_traps);
  g_test_add_func ("/nc/powspec/ml/transfer/zero/subprocess", &test_nc_powspec_ml_transfer_zero_subprocess);

  g_test_run ();
}

static void
_test_hiprim_breaks_lnk_breaks (NcHIPrim *prim, GArray **lnk_breaks)
{
  const gdouble breaks[5] = {50.0, TEST_BREAK_HIGH, TEST_BREAK_LOW, TEST_BREAK_LOW, -50.0};

  if (*lnk_breaks == NULL)
    *lnk_breaks = g_array_new (FALSE, FALSE, sizeof (gdouble));

  g_array_set_size (*lnk_breaks, 0);
  g_array_append_vals (*lnk_breaks, breaks, 5);
}

static void
test_hiprim_breaks_init (TestHIPrimBreaks *prim)
{
}

static void
test_hiprim_breaks_class_init (TestHIPrimBreaksClass *klass)
{
  NcmModelClass *model_class = NCM_MODEL_CLASS (klass);

  ncm_model_class_set_name_nick (model_class, "Power law with declared break points", "TestHIPrimBreaks");
  ncm_model_class_add_params (model_class, 0, 0, 1);
  ncm_model_class_check_params_info (model_class);

  NC_HIPRIM_CLASS (klass)->lnk_breaks = &_test_hiprim_breaks_lnk_breaks;
}

static void
_test_hiprim_range_lnk_range (NcHIPrim *prim, gdouble *lnk_min, gdouble *lnk_max)
{
  *lnk_min = TEST_RANGE_LNK_MIN;
  *lnk_max = TEST_RANGE_LNK_MAX;
}

static void
test_hiprim_range_init (TestHIPrimRange *prim)
{
}

static void
test_hiprim_range_class_init (TestHIPrimRangeClass *klass)
{
  NcmModelClass *model_class = NCM_MODEL_CLASS (klass);

  ncm_model_class_set_name_nick (model_class, "Power law defined on a range of wavenumbers", "TestHIPrimRange");
  ncm_model_class_add_params (model_class, 0, 0, 1);
  ncm_model_class_check_params_info (model_class);

  NC_HIPRIM_CLASS (klass)->lnk_range = &_test_hiprim_range_lnk_range;
}

/* ln P at z = 0 from the functions the table is made of */
static gdouble
_test_lnp_src (TestNcPowspecMLTransfer *test, const gdouble lnk)
{
  NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (test->ps);
  NcGrowthFunc *gf            = nc_powspec_ml_transfer_peek_gf (ps_mlt);
  NcTransferFunc *tf          = nc_powspec_ml_transfer_peek_tf (ps_mlt);
  const gdouble k             = exp (lnk);
  const gdouble T             = nc_transfer_func_eval (tf, test->cosmo, k / nc_hicosmo_h (test->cosmo));
  const gdouble D0            = nc_growth_func_eval (gf, test->cosmo, 0.0);
  const gdouble Pm_k2Pzeta    = (2.0 * M_PI * M_PI) * gsl_pow_2 ((2.0 / 5.0) * nc_growth_func_get_dust_norma_Da0 (gf) / nc_hicosmo_Omega_m0 (test->cosmo)) *
                                gsl_pow_4 (nc_hicosmo_RH_Mpc (test->cosmo));

  return lnk + nc_hiprim_lnSA_powspec_lnk (test->prim, lnk) + log (Pm_k2Pzeta * gsl_pow_2 (T * D0));
}

/* Five-point central difference with step 1e-4, shorter than the acoustic period up to 1e2 / Mpc */
static gdouble
_test_slope_src (TestNcPowspecMLTransfer *test, const gdouble lnk)
{
  const gdouble dx = 1.0e-4;
  const gdouble d1 = _test_lnp_src (test, lnk + dx) - _test_lnp_src (test, lnk - dx);
  const gdouble d2 = _test_lnp_src (test, lnk + 2.0 * dx) - _test_lnp_src (test, lnk - 2.0 * dx);

  return (8.0 * d1 - d2) / (12.0 * dx);
}

/* The largest |P / P_src - 1| at z = 0 on 8000 points of the whole table, 1e-8 to 1e8 / Mpc */
static gdouble
_test_value_error (TestNcPowspecMLTransfer *test)
{
  const guint n = 8000;
  gdouble err   = 0.0;
  guint i;

  for (i = 0; i < n; i++)
  {
    const gdouble lnk = (-8.0 + 16.0 * (i + 0.5) / n) * M_LN10;
    const gdouble P   = ncm_powspec_eval (test->ps, NCM_MODEL (test->cosmo), 0.0, exp (lnk));

    g_assert_true (gsl_finite (P));
    err = MAX (err, fabs (P / exp (_test_lnp_src (test, lnk)) - 1.0));
  }

  return err;
}

/*
 * The largest error of d ln P / d ln k at z = 0 on 2000 points from 1e-4 to 1e2 / Mpc, leaving
 * out the points whose difference stencil reaches a break point of the primordial model.
 */
static gdouble
_test_slope_error (TestNcPowspecMLTransfer *test)
{
  const guint n      = 2000;
  GArray *lnk_breaks = NULL;
  gdouble err        = 0.0;
  guint i, j;

  nc_hiprim_get_lnk_breaks (test->prim, &lnk_breaks);

  for (i = 0; i < n; i++)
  {
    const gdouble lnk = (-4.0 + 6.0 * (i + 0.5) / n) * M_LN10;
    const gdouble k   = exp (lnk);
    gboolean at_break = FALSE;

    for (j = 0; j < lnk_breaks->len; j++)
      at_break = at_break || (fabs (lnk - g_array_index (lnk_breaks, gdouble, j)) < 1.0e-3);

    if (!at_break)
    {
      const gdouble slope = ncm_powspec_deriv_k (test->ps, NCM_MODEL (test->cosmo), 0.0, k) * k / ncm_powspec_eval (test->ps, NCM_MODEL (test->cosmo), 0.0, k);

      err = MAX (err, fabs (slope - _test_slope_src (test, lnk)));
    }
  }

  g_array_unref (lnk_breaks);

  return err;
}

static void
test_nc_powspec_ml_transfer_new (TestNcPowspecMLTransfer *test, gconstpointer pdata)
{
  const TestNcPowspecMLTransferCase *c = pdata;
  NcHIReion *reion                     = NC_HIREION (nc_hireion_camb_new ());
  NcTransferFunc *tf                   = NC_TRANSFER_FUNC (ncm_serialize_global_from_string (c->tf));

  test->prim  = NC_HIPRIM (ncm_serialize_global_from_string (c->prim));
  test->cosmo = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, test->prim, NULL));
  test->ps    = NCM_POWSPEC (nc_powspec_ml_transfer_new (tf));

  g_assert_true (NC_IS_POWSPEC_ML_TRANSFER (test->ps));

  nc_transfer_func_free (tf);
  ncm_model_free (NCM_MODEL (reion));
}

static void
test_nc_powspec_ml_transfer_free (TestNcPowspecMLTransfer *test, gconstpointer pdata)
{
  NCM_TEST_FREE (ncm_powspec_free, test->ps);
  NCM_TEST_FREE (ncm_model_free, NCM_MODEL (test->cosmo));
  NCM_TEST_FREE (ncm_model_free, NCM_MODEL (test->prim));
}

/*
 * The table against the functions it is made of: the value on the whole table and the slope,
 * after the first prepare and after a second one with another cosmology, which places
 * another number of knots.
 */
static void
test_nc_powspec_ml_transfer_table (TestNcPowspecMLTransfer *test, gconstpointer pdata)
{
  const TestNcPowspecMLTransferCase *c = pdata;
  NcmModel *model                      = NCM_MODEL (test->cosmo);
  guint Nz[2], Nk[2];
  guint i;

  for (i = 0; i < 2; i++)
  {
    gdouble err, slope_err;

    if (i == 1)
    {
      ncm_model_param_set_by_name (model, "H0", 64.0, NULL);
      ncm_model_param_set_by_name (model, "Omegac", 0.31, NULL);
      ncm_model_param_set_by_name (model, "Omegab", 0.06, NULL);
    }

    ncm_powspec_prepare (test->ps, model);
    ncm_powspec_get_nknots (test->ps, &Nz[i], &Nk[i]);

    err       = _test_value_error (test);
    slope_err = _test_slope_error (test);

    g_test_message ("%s, prepare %u: %u knots, value error %.2e, slope error %.2e", c->name, i, Nk[i], err, slope_err);

    g_assert_cmpuint (Nz[i], >, 0);
    g_assert_cmpuint (Nk[i], >, 8);
    g_assert_cmpfloat (err, <, c->tol);
    g_assert_cmpfloat (slope_err, <, c->slope_tol);
  }
}

/* ncm_powspec_eval_vec and ncm_powspec_deriv_z against ncm_powspec_eval, on both sides of a break point */
static void
test_nc_powspec_ml_transfer_reads (TestNcPowspecMLTransfer *test, gconstpointer pdata)
{
  NcmModel *model = NCM_MODEL (test->cosmo);
  const guint n   = 64;
  NcmVector *kv   = ncm_vector_new (n);
  NcmVector *Pkv  = ncm_vector_new (n);
  guint i, j;

  ncm_powspec_prepare (test->ps, model);

  for (i = 0; i < n; i++)
    ncm_vector_set (kv, i, exp ((-7.0 + 14.0 * i / (n - 1.0)) * M_LN10));

  for (j = 0; j < 3; j++)
  {
    const gdouble z  = 0.1 + 0.9 * j;
    const gdouble dz = 1.0e-3;

    ncm_powspec_eval_vec (test->ps, model, z, kv, Pkv);

    for (i = 0; i < n; i++)
    {
      const gdouble k    = ncm_vector_get (kv, i);
      const gdouble P    = ncm_powspec_eval (test->ps, model, z, k);
      const gdouble fd_z = (8.0 * (ncm_powspec_eval (test->ps, model, z + dz, k) - ncm_powspec_eval (test->ps, model, z - dz, k)) -
                            (ncm_powspec_eval (test->ps, model, z + 2.0 * dz, k) - ncm_powspec_eval (test->ps, model, z - 2.0 * dz, k))) / (12.0 * dz);

      g_assert_cmpfloat (P, >, 0.0);
      g_assert_cmpfloat (ncm_vector_get (Pkv, i), ==, P);
      ncm_assert_cmpdouble_e (ncm_powspec_deriv_z (test->ps, model, z, k), ==, fd_z, 1.0e-7, 0.0);
    }
  }

  ncm_vector_free (kv);
  ncm_vector_free (Pkv);
}

/*
 * The broken power law: P is continuous at the break point, where both B-splines interpolate
 * it (the two values 1e-13 below and above differ by 3.1e-13, the change of P itself), the
 * value at the break point is that of the B-spline above it, and d ln P / d ln k is larger by
 * delta below it (measured to 4.2e-11). The same object prepared next for a power law
 * holds one B-spline again.
 */
static void
test_nc_powspec_ml_transfer_break_bpl (TestNcPowspecMLTransfer *test, gconstpointer pdata)
{
  NcmModel *model     = NCM_MODEL (test->cosmo);
  const gdouble delta = ncm_model_orig_param_get (NCM_MODEL (test->prim), NC_HIPRIM_BPL_DELTA);
  const gdouble k_b   = exp (ncm_model_orig_param_get (NCM_MODEL (test->prim), NC_HIPRIM_BPL_LNKB));
  const gdouble k_l   = k_b * (1.0 - 1.0e-13);
  const gdouble k_r   = k_b * (1.0 + 1.0e-13);
  guint Nz, Nk_bpl, Nk_pl;

  ncm_powspec_prepare (test->ps, model);
  ncm_powspec_get_nknots (test->ps, &Nz, &Nk_bpl);

  {
    const gdouble P_l     = ncm_powspec_eval (test->ps, model, 0.0, k_l);
    const gdouble P_r     = ncm_powspec_eval (test->ps, model, 0.0, k_r);
    const gdouble slope_l = ncm_powspec_deriv_k (test->ps, model, 0.0, k_l) * k_l / P_l;
    const gdouble slope_r = ncm_powspec_deriv_k (test->ps, model, 0.0, k_r) * k_r / P_r;

    g_test_message ("P_l / P_r - 1 = %.2e, slope_l - slope_r - delta = %.2e", P_l / P_r - 1.0, slope_l - slope_r - delta);

    ncm_assert_cmpdouble_e (P_l, ==, P_r, 1.0e-11, 0.0);
    ncm_assert_cmpdouble_e (slope_l - slope_r, ==, delta, 5.0e-9, 0.0);
    ncm_assert_cmpdouble_e (ncm_powspec_eval (test->ps, model, 0.0, k_b), ==, P_r, 1.0e-12, 0.0);
  }

  {
    NcHIReion *reion      = NC_HIREION (nc_hireion_camb_new ());
    NcHIPrim *prim_pl     = NC_HIPRIM (nc_hiprim_power_law_new ());
    NcHICosmo *cosmo_pl   = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, prim_pl, NULL));
    NcHICosmo *cosmo_bpl  = test->cosmo;
    NcHIPrim *prim_bpl    = test->prim;
    const gdouble slope_l = ncm_powspec_deriv_k (test->ps, NCM_MODEL (cosmo_pl), 0.0, k_l);

    ncm_powspec_prepare (test->ps, NCM_MODEL (cosmo_pl));
    ncm_powspec_get_nknots (test->ps, &Nz, &Nk_pl);

    g_assert_true (gsl_finite (slope_l));
    g_assert_cmpuint (Nk_pl, <, Nk_bpl);

    test->cosmo = cosmo_pl;
    test->prim  = prim_pl;

    g_assert_cmpfloat (_test_value_error (test), <, 1.0e-9);

    test->cosmo = cosmo_bpl;
    test->prim  = prim_bpl;

    ncm_model_free (NCM_MODEL (cosmo_pl));
    ncm_model_free (NCM_MODEL (prim_pl));
    ncm_model_free (NCM_MODEL (reion));
  }
}

/*
 * Break points declared out of order, twice and outside the table: the table has one B-spline
 * per interval between the two that are inside, so more knots than for the same spectrum
 * without break points, and the same values to the tolerance of the table.
 */
static void
test_nc_powspec_ml_transfer_break_list (TestNcPowspecMLTransfer *test, gconstpointer pdata)
{
  NcHIReion *reion    = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim *prim_pl   = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo_pl = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, prim_pl, NULL));
  NcTransferFunc *tf  = nc_powspec_ml_transfer_peek_tf (NC_POWSPEC_ML_TRANSFER (test->ps));
  NcmPowspec *ps_pl   = NCM_POWSPEC (nc_powspec_ml_transfer_new (tf));
  const gdouble dlnk  = 1.0e-13;
  guint Nz, Nk, Nk_pl;
  guint i;

  ncm_powspec_prepare (test->ps, NCM_MODEL (test->cosmo));
  ncm_powspec_prepare (ps_pl, NCM_MODEL (cosmo_pl));

  ncm_powspec_get_nknots (test->ps, &Nz, &Nk);
  ncm_powspec_get_nknots (ps_pl, &Nz, &Nk_pl);

  g_assert_cmpuint (Nk, >, Nk_pl + 16);

  for (i = 0; i < 400; i++)
  {
    const gdouble k = exp ((-8.0 + 16.0 * (i + 0.5) / 400.0) * M_LN10);

    ncm_assert_cmpdouble_e (ncm_powspec_eval (test->ps, NCM_MODEL (test->cosmo), 0.0, k), ==,
                            ncm_powspec_eval (ps_pl, NCM_MODEL (cosmo_pl), 0.0, k), 1.0e-9, 0.0);
  }

  for (i = 0; i < 2; i++)
  {
    const gdouble lnk_b = (i == 0) ? TEST_BREAK_LOW : TEST_BREAK_HIGH;

    ncm_assert_cmpdouble_e (ncm_powspec_eval (test->ps, NCM_MODEL (test->cosmo), 0.0, exp (lnk_b - dlnk)), ==,
                            ncm_powspec_eval (test->ps, NCM_MODEL (test->cosmo), 0.0, exp (lnk_b + dlnk)), 1.0e-11, 0.0);
  }

  ncm_powspec_free (ps_pl);
  ncm_model_free (NCM_MODEL (cosmo_pl));
  ncm_model_free (NCM_MODEL (prim_pl));
  ncm_model_free (NCM_MODEL (reion));
}

/*
 * Outside the table ln P is a line in ln k: positive spectrum, value and slope continuous at
 * each end of the table, the same slope at every point outside, and deriv_z, eval_vec and
 * eval in agreement there. The ends are those of the primordial model when it has a range,
 * and 1e-8 and 1e8 / Mpc otherwise.
 */
static void
test_nc_powspec_ml_transfer_outside (TestNcPowspecMLTransfer *test, gconstpointer pdata)
{
  NcmModel *model = NCM_MODEL (test->cosmo);
  NcmVector *kv   = ncm_vector_new (2);
  NcmVector *Pkv  = ncm_vector_new (2);
  gdouble lnk_end[2];
  guint e;

  nc_hiprim_get_lnk_range (test->prim, &lnk_end[0], &lnk_end[1]);
  lnk_end[0] = MAX (lnk_end[0], -8.0 * M_LN10);
  lnk_end[1] = MIN (lnk_end[1], +8.0 * M_LN10);

  ncm_powspec_prepare (test->ps, model);

  for (e = 0; e < 2; e++)
  {
    const gdouble out     = (e == 0) ? -1.0 : 1.0;
    const gdouble k_in    = exp (lnk_end[e] - out * 1.0e-9);
    const gdouble k_out   = exp (lnk_end[e] + out * 1.0e-9);
    const gdouble k_1     = exp (lnk_end[e] + out * 2.0);
    const gdouble k_2     = exp (lnk_end[e] + out * 9.0);
    const gdouble P_in    = ncm_powspec_eval (test->ps, model, 0.0, k_in);
    const gdouble P_out   = ncm_powspec_eval (test->ps, model, 0.0, k_out);
    const gdouble P_1     = ncm_powspec_eval (test->ps, model, 0.0, k_1);
    const gdouble P_2     = ncm_powspec_eval (test->ps, model, 0.0, k_2);
    const gdouble s_in    = ncm_powspec_deriv_k (test->ps, model, 0.0, k_in) * k_in / P_in;
    const gdouble s_out   = ncm_powspec_deriv_k (test->ps, model, 0.0, k_out) * k_out / P_out;
    const gdouble s_1     = ncm_powspec_deriv_k (test->ps, model, 0.0, k_1) * k_1 / P_1;
    const gdouble s_2     = ncm_powspec_deriv_k (test->ps, model, 0.0, k_2) * k_2 / P_2;
    const gdouble s_chord = log (P_2 / P_1) / log (k_2 / k_1);
    const gdouble z       = 0.7;
    const gdouble dz      = 1.0e-3;
    const gdouble fd_z    = (8.0 * (ncm_powspec_eval (test->ps, model, z + dz, k_2) - ncm_powspec_eval (test->ps, model, z - dz, k_2)) -
                             (ncm_powspec_eval (test->ps, model, z + 2.0 * dz, k_2) - ncm_powspec_eval (test->ps, model, z - 2.0 * dz, k_2))) / (12.0 * dz);

    g_test_message ("end %u: ln P_out - ln P_in %.2e, s_out - s_in %.2e, slope %.6f", e, log (P_out / P_in), s_out - s_in, s_out);

    g_assert_true (gsl_finite (P_1) && gsl_finite (P_2));
    g_assert_cmpfloat (P_1, >, 0.0);
    g_assert_cmpfloat (P_2, >, 0.0);

    /* Across the end, 2e-9 apart in ln k: P changes by the slope times that distance */
    ncm_assert_cmpdouble_e (log (P_out / P_in), ==, out * 2.0e-9 * s_out, 0.0, 1.0e-13);
    /* The slope is continuous at the end: measured differences up to 3.7e-11 */
    ncm_assert_cmpdouble_e (s_in, ==, s_out, 0.0, 1.0e-8);

    ncm_assert_cmpdouble_e (s_1, ==, s_out, 1.0e-13, 0.0);
    ncm_assert_cmpdouble_e (s_2, ==, s_out, 1.0e-13, 0.0);
    ncm_assert_cmpdouble_e (s_chord, ==, s_out, 1.0e-12, 0.0);

    ncm_assert_cmpdouble_e (ncm_powspec_deriv_z (test->ps, model, z, k_2), ==, fd_z, 1.0e-7, 0.0);

    ncm_vector_set (kv, 0, k_1);
    ncm_vector_set (kv, 1, k_2);
    ncm_powspec_eval_vec (test->ps, model, 0.0, kv, Pkv);

    g_assert_cmpfloat (ncm_vector_get (Pkv, 0), ==, P_1);
    g_assert_cmpfloat (ncm_vector_get (Pkv, 1), ==, P_2);
  }

  ncm_vector_free (kv);
  ncm_vector_free (Pkv);
}

/* A primordial spectrum that is zero in double precision inside the table stops the prepare */
static void
test_nc_powspec_ml_transfer_zero_traps (void)
{
  g_test_trap_subprocess ("/nc/powspec/ml/transfer/zero/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the logarithm of the power spectrum is not finite*");
}

static void
test_nc_powspec_ml_transfer_zero_subprocess (void)
{
  NcHIReion *reion   = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim *prim     = NC_HIPRIM (nc_hiprim_atan_new ());
  NcHICosmo *cosmo   = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, prim, NULL));
  NcTransferFunc *tf = nc_transfer_func_eh_no_baryon_new ();
  NcmPowspec *ps     = NCM_POWSPEC (nc_powspec_ml_transfer_new (tf));

  /* P_prim is proportional to (k / k_c)^lambda below k_c, zero in double precision at 1e-8 / Mpc */
  ncm_model_param_set_by_name (NCM_MODEL (prim), "c2", 0.0, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (prim), "lambda", 60.0, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (prim), "lnkc", 1.0, NULL);

  ncm_powspec_prepare (ps, NCM_MODEL (cosmo));
}

