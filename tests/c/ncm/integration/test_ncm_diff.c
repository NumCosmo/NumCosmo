/***************************************************************************
 *            test_ncm_diff.c
 *
 *  Wed July 26 12:04:44 2017
 *  Copyright  2017  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_ncm_diff.c
 *
 * Copyright (C) 2017 - Sandro Dias Pinto Vitenti
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <string.h>
#include <glib.h>
#include <glib-object.h>

typedef struct _TestNcmDiff
{
  NcmDiff *diff;
  guint ntests;
} TestNcmDiff;

/*
 * 1 to M
 * ALL
 */
typedef struct _TestNcmDiffAll
{
  gdouble w_sin;
  gdouble w_asin;
  gdouble w_tan;
  gdouble w_exp;
  gdouble w_log;
  gdouble w_poly3[4];
  gdouble w_plaw;
} TestNcmDiffAll;

/* Counts the evaluations of the function it wraps. */
typedef struct _TestNcmDiffCount
{
  NcmDiffFunc1to1 f;
  gdouble w;
  guint n;
} TestNcmDiffCount;

/* exp (x) recording the extreme points it was evaluated at. */
typedef struct _TestNcmDiffDom
{
  gdouble xmin;
  gdouble xmax;
} TestNcmDiffDom;

/*
 * A point x0 and the scales s of its two coordinates, with the largest offset
 * |x - x0| / s of each coordinate over the evaluations.
 */
typedef struct _TestNcmDiffScaled
{
  gdouble x0[2];
  gdouble s[2];
  gdouble umax[2];
} TestNcmDiffScaled;

/* Bits of the test data: a zero coordinate per point, and the spectral function under test. */
#define TEST_NCM_DIFF_ZERO (1 << 0)
#define TEST_NCM_DIFF_SPECTRAL (1 << 1)

typedef struct _TestNcmDiffThread
{
  NcmDiff *diff;
  GArray *expected;
  gboolean all_equal;
} TestNcmDiffThread;

typedef struct _TestNcmDiffNested
{
  NcmDiff *diff;
  NcmDiffWork *work;
  NcmVector *df;
} TestNcmDiffNested;

typedef struct _TestNcmDiffRandomCall
{
  guint method;
  guint dim;
  guint nvar;
  gdouble x[4];
} TestNcmDiffRandomCall;

void test_ncm_diff_new (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_free (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_misc (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_property_minima (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_log_tables (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_rf_d1_1_to_1_sin (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d1_1_to_1_sin (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d2_1_to_1_sin (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_rf_d1_1_to_1_asin (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d1_1_to_1_asin (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d2_1_to_1_asin (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_rf_d1_1_to_1_tan (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d1_1_to_1_tan (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d2_1_to_1_tan (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_rf_d1_1_to_1_exp (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d1_1_to_1_exp (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d2_1_to_1_exp (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_rf_d1_1_to_1_log (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d1_1_to_1_log (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d2_1_to_1_log (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_rf_d1_1_to_1_poly3 (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d1_1_to_1_poly3 (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d2_1_to_1_poly3 (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_rf_d1_1_to_1_plaw (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d1_1_to_1_plaw (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d2_1_to_1_plaw (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_rf_d1_1_to_M_all (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d1_1_to_M_all (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d2_1_to_M_all (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_rf_d1_N_to_1_all (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d1_N_to_1_all (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d2_N_to_1_all (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rf_Hessian_N_to_1_all (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rf_Hessian_N_to_1_rosenbrock (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_1_to_1_tiny_x (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_1_to_1_tiny_x_domain (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_1_to_1_func_abs_precision (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_1_to_1_extreme_x (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rf_Hessian_N_to_1_tiny_x (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rf_Hessian_N_to_1_zero_cross (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_domain_half_line (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_domain_log (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_domain_interval (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_domain_second_step (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_domain_spectral_fallback (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_domain_Hessian (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_domain_narrow (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_domain_Hessian_upper (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_domain_dual (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_domain_narrow_subprocess (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_rf_d1_N_to_M_all (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d1_N_to_M_all (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_rc_d2_N_to_M_all (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_scaled_all (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_scaled_domain (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_scaled_length (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_scaled_length_subprocess (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_scaled_value (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_scaled_value_subprocess (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_scaled_spectral (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_sc_Hessian (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_sc_Hessian_one (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_sc_Hessian_domain (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_sc_Hessian_unresolved (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_sc_Hessian_edge (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_sc_Hessian_window (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_sc_Hessian_narrow (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_traps (TestNcmDiff *test, gconstpointer pdata);
void test_ncm_diff_invalid_st (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_new_single (TestNcmDiff *test, gconstpointer pdata);

void test_ncm_diff_work_ref (void);
void test_ncm_diff_work_threads (void);
void test_ncm_diff_work_ws (void);
void test_ncm_diff_work_ws_length (void);
void test_ncm_diff_work_ws_length_subprocess (void);
void test_ncm_diff_work_in_use (void);
void test_ncm_diff_work_in_use_subprocess (void);
void test_ncm_diff_work_random (void);
static void _test_ncm_diff_add (const gchar *path, gconstpointer pdata, void (*test_func) (TestNcmDiff *test, gconstpointer pdata));
static void _test_ncm_diff_add_sc (const gchar *path, const gint flags, void (*test_func) (TestNcmDiff *test, gconstpointer pdata));

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_set_nonfatal_assertions ();

  _test_ncm_diff_add ("/ncm/diff/property_minima", NULL, &test_ncm_diff_property_minima);

  _test_ncm_diff_add ("/ncm/diff/misc", NULL, &test_ncm_diff_misc);

  _test_ncm_diff_add ("/ncm/diff/log_tables", NULL, &test_ncm_diff_log_tables);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/1_to_1/sin", NULL, &test_ncm_diff_rf_d1_1_to_1_sin);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/1_to_1/sin", NULL, &test_ncm_diff_rc_d1_1_to_1_sin);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/1_to_1/sin", NULL, &test_ncm_diff_rc_d2_1_to_1_sin);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/1_to_1/asin", NULL, &test_ncm_diff_rf_d1_1_to_1_asin);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/1_to_1/asin", NULL, &test_ncm_diff_rc_d1_1_to_1_asin);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/1_to_1/asin", NULL, &test_ncm_diff_rc_d2_1_to_1_asin);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/1_to_1/tan", NULL, &test_ncm_diff_rf_d1_1_to_1_tan);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/1_to_1/tan", NULL, &test_ncm_diff_rc_d1_1_to_1_tan);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/1_to_1/tan", NULL, &test_ncm_diff_rc_d2_1_to_1_tan);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/1_to_1/exp", NULL, &test_ncm_diff_rf_d1_1_to_1_exp);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/1_to_1/exp", NULL, &test_ncm_diff_rc_d1_1_to_1_exp);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/1_to_1/exp", NULL, &test_ncm_diff_rc_d2_1_to_1_exp);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/1_to_1/log", NULL, &test_ncm_diff_rf_d1_1_to_1_log);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/1_to_1/log", NULL, &test_ncm_diff_rc_d1_1_to_1_log);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/1_to_1/log", NULL, &test_ncm_diff_rc_d2_1_to_1_log);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/1_to_1/poly3", NULL, &test_ncm_diff_rf_d1_1_to_1_poly3);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/1_to_1/poly3", NULL, &test_ncm_diff_rc_d1_1_to_1_poly3);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/1_to_1/poly3", NULL, &test_ncm_diff_rc_d2_1_to_1_poly3);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/1_to_1/plaw", NULL, &test_ncm_diff_rf_d1_1_to_1_plaw);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/1_to_1/plaw", NULL, &test_ncm_diff_rc_d1_1_to_1_plaw);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/1_to_1/plaw", NULL, &test_ncm_diff_rc_d2_1_to_1_plaw);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/1_to_M/all", NULL, &test_ncm_diff_rf_d1_1_to_M_all);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/1_to_M/all", NULL, &test_ncm_diff_rc_d1_1_to_M_all);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/1_to_M/all", NULL, &test_ncm_diff_rc_d2_1_to_M_all);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/N_to_1/all", NULL, &test_ncm_diff_rf_d1_N_to_1_all);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/N_to_1/zero", GINT_TO_POINTER (TEST_NCM_DIFF_ZERO), &test_ncm_diff_rf_d1_N_to_1_all);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/N_to_1/all", NULL, &test_ncm_diff_rc_d1_N_to_1_all);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/N_to_1/zero", GINT_TO_POINTER (TEST_NCM_DIFF_ZERO), &test_ncm_diff_rc_d1_N_to_1_all);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/N_to_1/all", NULL, &test_ncm_diff_rc_d2_N_to_1_all);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/N_to_1/zero", GINT_TO_POINTER (TEST_NCM_DIFF_ZERO), &test_ncm_diff_rc_d2_N_to_1_all);

  _test_ncm_diff_add ("/ncm/diff/rf/Hessian/N_to_1/all", NULL, &test_ncm_diff_rf_Hessian_N_to_1_all);

  _test_ncm_diff_add ("/ncm/diff/rf/Hessian/N_to_1/zero", GINT_TO_POINTER (TEST_NCM_DIFF_ZERO), &test_ncm_diff_rf_Hessian_N_to_1_all);

  _test_ncm_diff_add ("/ncm/diff/rf/Hessian/N_to_1/rosenbrock", NULL, &test_ncm_diff_rf_Hessian_N_to_1_rosenbrock);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/N_to_M/all", NULL, &test_ncm_diff_rf_d1_N_to_M_all);

  _test_ncm_diff_add ("/ncm/diff/rf/d1/N_to_M/zero", GINT_TO_POINTER (TEST_NCM_DIFF_ZERO), &test_ncm_diff_rf_d1_N_to_M_all);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/N_to_M/all", NULL, &test_ncm_diff_rc_d1_N_to_M_all);

  _test_ncm_diff_add ("/ncm/diff/rc/d1/N_to_M/zero", GINT_TO_POINTER (TEST_NCM_DIFF_ZERO), &test_ncm_diff_rc_d1_N_to_M_all);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/N_to_M/all", NULL, &test_ncm_diff_rc_d2_N_to_M_all);

  _test_ncm_diff_add ("/ncm/diff/rc/d2/N_to_M/zero", GINT_TO_POINTER (TEST_NCM_DIFF_ZERO), &test_ncm_diff_rc_d2_N_to_M_all);

  _test_ncm_diff_add ("/ncm/diff/1_to_1/tiny_x", NULL, &test_ncm_diff_1_to_1_tiny_x);

  _test_ncm_diff_add ("/ncm/diff/1_to_1/extreme_x", NULL, &test_ncm_diff_1_to_1_extreme_x);

  _test_ncm_diff_add ("/ncm/diff/1_to_1/tiny_x/domain", NULL, &test_ncm_diff_1_to_1_tiny_x_domain);

  _test_ncm_diff_add ("/ncm/diff/1_to_1/func_abs_precision", NULL, &test_ncm_diff_1_to_1_func_abs_precision);

  _test_ncm_diff_add ("/ncm/diff/rf/Hessian/N_to_1/tiny_x", NULL, &test_ncm_diff_rf_Hessian_N_to_1_tiny_x);

  _test_ncm_diff_add ("/ncm/diff/rf/Hessian/N_to_1/zero_cross", NULL, &test_ncm_diff_rf_Hessian_N_to_1_zero_cross);

  _test_ncm_diff_add ("/ncm/diff/domain/half_line", NULL, &test_ncm_diff_domain_half_line);

  _test_ncm_diff_add ("/ncm/diff/domain/log", NULL, &test_ncm_diff_domain_log);

  _test_ncm_diff_add ("/ncm/diff/domain/interval", NULL, &test_ncm_diff_domain_interval);

  _test_ncm_diff_add ("/ncm/diff/domain/second_step", NULL, &test_ncm_diff_domain_second_step);

  _test_ncm_diff_add ("/ncm/diff/domain/spectral_fallback", NULL, &test_ncm_diff_domain_spectral_fallback);

  _test_ncm_diff_add ("/ncm/diff/domain/Hessian", NULL, &test_ncm_diff_domain_Hessian);

  _test_ncm_diff_add ("/ncm/diff/domain/Hessian/upper", NULL, &test_ncm_diff_domain_Hessian_upper);

  _test_ncm_diff_add ("/ncm/diff/domain/dual", NULL, &test_ncm_diff_domain_dual);

  _test_ncm_diff_add ("/ncm/diff/domain/narrow", NULL, &test_ncm_diff_domain_narrow);

  _test_ncm_diff_add ("/ncm/diff/domain/narrow/subprocess", NULL, &test_ncm_diff_domain_narrow_subprocess);

  _test_ncm_diff_add ("/ncm/diff/scaled/all", NULL, &test_ncm_diff_scaled_all);

  _test_ncm_diff_add ("/ncm/diff/scaled/domain", NULL, &test_ncm_diff_scaled_domain);

  _test_ncm_diff_add ("/ncm/diff/scaled/length", NULL, &test_ncm_diff_scaled_length);

  _test_ncm_diff_add ("/ncm/diff/scaled/length/subprocess", NULL, &test_ncm_diff_scaled_length_subprocess);

  _test_ncm_diff_add ("/ncm/diff/scaled/value", NULL, &test_ncm_diff_scaled_value);

  _test_ncm_diff_add ("/ncm/diff/scaled/value/subprocess", NULL, &test_ncm_diff_scaled_value_subprocess);

  _test_ncm_diff_add ("/ncm/diff/scaled/spectral", NULL, &test_ncm_diff_scaled_spectral);

  _test_ncm_diff_add ("/ncm/diff/sc/Hessian/N_to_1/reltol", NULL, &test_ncm_diff_sc_Hessian);

  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/1_to_1/sin", 0, &test_ncm_diff_rc_d1_1_to_1_sin);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/1_to_1/sin", 0, &test_ncm_diff_rc_d2_1_to_1_sin);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/1_to_1/asin", 0, &test_ncm_diff_rc_d1_1_to_1_asin);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/1_to_1/asin", 0, &test_ncm_diff_rc_d2_1_to_1_asin);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/1_to_1/tan", 0, &test_ncm_diff_rc_d1_1_to_1_tan);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/1_to_1/tan", 0, &test_ncm_diff_rc_d2_1_to_1_tan);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/1_to_1/exp", 0, &test_ncm_diff_rc_d1_1_to_1_exp);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/1_to_1/exp", 0, &test_ncm_diff_rc_d2_1_to_1_exp);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/1_to_1/log", 0, &test_ncm_diff_rc_d1_1_to_1_log);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/1_to_1/log", 0, &test_ncm_diff_rc_d2_1_to_1_log);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/1_to_1/poly3", 0, &test_ncm_diff_rc_d1_1_to_1_poly3);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/1_to_1/poly3", 0, &test_ncm_diff_rc_d2_1_to_1_poly3);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/1_to_1/plaw", 0, &test_ncm_diff_rc_d1_1_to_1_plaw);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/1_to_1/plaw", 0, &test_ncm_diff_rc_d2_1_to_1_plaw);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/1_to_M/all", 0, &test_ncm_diff_rc_d1_1_to_M_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/N_to_1/all", 0, &test_ncm_diff_rc_d1_N_to_1_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/N_to_1/zero", TEST_NCM_DIFF_ZERO, &test_ncm_diff_rc_d1_N_to_1_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/N_to_M/all", 0, &test_ncm_diff_rc_d1_N_to_M_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d1/N_to_M/zero", TEST_NCM_DIFF_ZERO, &test_ncm_diff_rc_d1_N_to_M_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/1_to_M/all", 0, &test_ncm_diff_rc_d2_1_to_M_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/N_to_1/all", 0, &test_ncm_diff_rc_d2_N_to_1_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/N_to_1/zero", TEST_NCM_DIFF_ZERO, &test_ncm_diff_rc_d2_N_to_1_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/N_to_M/all", 0, &test_ncm_diff_rc_d2_N_to_M_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/d2/N_to_M/zero", TEST_NCM_DIFF_ZERO, &test_ncm_diff_rc_d2_N_to_M_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/Hessian/N_to_1/all", 0, &test_ncm_diff_rf_Hessian_N_to_1_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/Hessian/N_to_1/zero", TEST_NCM_DIFF_ZERO, &test_ncm_diff_rf_Hessian_N_to_1_all);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/Hessian/N_to_1/rosenbrock", 0, &test_ncm_diff_rf_Hessian_N_to_1_rosenbrock);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/Hessian/N_to_1/tiny_x", 0, &test_ncm_diff_rf_Hessian_N_to_1_tiny_x);
  _test_ncm_diff_add_sc ("/ncm/diff/sc/Hessian/N_to_1/zero_cross", 0, &test_ncm_diff_rf_Hessian_N_to_1_zero_cross);

  _test_ncm_diff_add ("/ncm/diff/sc/Hessian/N_to_1/one", NULL, &test_ncm_diff_sc_Hessian_one);

  _test_ncm_diff_add ("/ncm/diff/sc/Hessian/N_to_1/domain", NULL, &test_ncm_diff_sc_Hessian_domain);

  _test_ncm_diff_add ("/ncm/diff/sc/Hessian/N_to_1/unresolved", NULL, &test_ncm_diff_sc_Hessian_unresolved);

  _test_ncm_diff_add ("/ncm/diff/sc/Hessian/N_to_1/edge", NULL, &test_ncm_diff_sc_Hessian_edge);

  _test_ncm_diff_add_sc ("/ncm/diff/sc/Hessian/N_to_1/window", 0, &test_ncm_diff_sc_Hessian_window);

  _test_ncm_diff_add ("/ncm/diff/sc/Hessian/N_to_1/narrow", NULL, &test_ncm_diff_sc_Hessian_narrow);

  _test_ncm_diff_add ("/ncm/diff/traps", NULL, &test_ncm_diff_traps);

  _test_ncm_diff_add ("/ncm/diff/invalid/st/subprocess", NULL, &test_ncm_diff_invalid_st);

  g_test_add_func ("/ncm/diff/work/ref", &test_ncm_diff_work_ref);
  g_test_add_func ("/ncm/diff/work/threads", &test_ncm_diff_work_threads);
  g_test_add_func ("/ncm/diff/work/ws", &test_ncm_diff_work_ws);
  g_test_add_func ("/ncm/diff/work/ws/length", &test_ncm_diff_work_ws_length);
  g_test_add_func ("/ncm/diff/work/ws/length/subprocess", &test_ncm_diff_work_ws_length_subprocess);
  g_test_add_func ("/ncm/diff/work/in_use", &test_ncm_diff_work_in_use);
  g_test_add_func ("/ncm/diff/work/in_use/subprocess", &test_ncm_diff_work_in_use_subprocess);
  g_test_add_func ("/ncm/diff/work/random", &test_ncm_diff_work_random);

  g_test_run ();
}

void
test_ncm_diff_new (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = ncm_diff_new ();

  test->diff = diff;

  g_assert_true (test->diff != NULL);
  g_assert_true (NCM_IS_DIFF (test->diff));
}

void
test_ncm_diff_free (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;

  NCM_TEST_FREE (ncm_diff_free, diff);
}

/* The single-ladder scheme, the default before the dual one. */
void
test_ncm_diff_new_single (TestNcmDiff *test, gconstpointer pdata)
{
  test_ncm_diff_new (test, pdata);
  ncm_diff_set_dual_series (test->diff, FALSE);
}

/*
 * Adds a test twice: with the default scheme at path, and with the single
 * ladder at the same path under /ncm/diff/single.
 */
static void
_test_ncm_diff_add (const gchar *path, gconstpointer pdata, void (*test_func) (TestNcmDiff *test, gconstpointer pdata))
{
  gchar *single_path = g_strconcat ("/ncm/diff/single", path + strlen ("/ncm/diff"), NULL);

  g_test_add_vtable (path, sizeof (TestNcmDiff), pdata,
                     (GTestFixtureFunc) & test_ncm_diff_new, (GTestFixtureFunc) test_func, (GTestFixtureFunc) & test_ncm_diff_free);
  g_test_add_vtable (single_path, sizeof (TestNcmDiff), pdata,
                     (GTestFixtureFunc) & test_ncm_diff_new_single, (GTestFixtureFunc) test_func, (GTestFixtureFunc) & test_ncm_diff_free);

  g_free (single_path);
}

/*
 * The spectral function in place of the Richardson one of a test, selected by the
 * TEST_NCM_DIFF_SPECTRAL bit of the test data: sc_d1 and sc_d2 for rc_d1 and rc_d2, and
 * sc_Hessian for rf_Hessian.
 */
static gdouble
_test_ncm_diff_c_d1_1_to_1 (gconstpointer pdata, NcmDiff *diff, const gdouble x, NcmDiffFunc1to1 f, gpointer user_data, gdouble *err)
{
  return (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_SPECTRAL) ? ncm_diff_sc_d1_1_to_1 (diff, x, f, user_data, err) : ncm_diff_rc_d1_1_to_1 (diff, x, f, user_data, err);
}

static gdouble
_test_ncm_diff_c_d2_1_to_1 (gconstpointer pdata, NcmDiff *diff, const gdouble x, NcmDiffFunc1to1 f, gpointer user_data, gdouble *err)
{
  return (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_SPECTRAL) ? ncm_diff_sc_d2_1_to_1 (diff, x, f, user_data, err) : ncm_diff_rc_d2_1_to_1 (diff, x, f, user_data, err);
}

static GArray *
_test_ncm_diff_c_d1_1_to_M (gconstpointer pdata, NcmDiff *diff, const gdouble x, const guint dim, NcmDiffFunc1toM f, gpointer user_data, GArray **Eerr)
{
  return (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_SPECTRAL) ? ncm_diff_sc_d1_1_to_M (diff, x, dim, f, user_data, Eerr) : ncm_diff_rc_d1_1_to_M (diff, x, dim, f, user_data, Eerr);
}

static GArray *
_test_ncm_diff_c_d2_1_to_M (gconstpointer pdata, NcmDiff *diff, const gdouble x, const guint dim, NcmDiffFunc1toM f, gpointer user_data, GArray **Eerr)
{
  return (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_SPECTRAL) ? ncm_diff_sc_d2_1_to_M (diff, x, dim, f, user_data, Eerr) : ncm_diff_rc_d2_1_to_M (diff, x, dim, f, user_data, Eerr);
}

static GArray *
_test_ncm_diff_c_d1_N_to_1 (gconstpointer pdata, NcmDiff *diff, GArray *x_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr)
{
  return (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_SPECTRAL) ? ncm_diff_sc_d1_N_to_1 (diff, x_a, f, user_data, Eerr) : ncm_diff_rc_d1_N_to_1 (diff, x_a, f, user_data, Eerr);
}

static GArray *
_test_ncm_diff_c_d2_N_to_1 (gconstpointer pdata, NcmDiff *diff, GArray *x_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr)
{
  return (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_SPECTRAL) ? ncm_diff_sc_d2_N_to_1 (diff, x_a, f, user_data, Eerr) : ncm_diff_rc_d2_N_to_1 (diff, x_a, f, user_data, Eerr);
}

static GArray *
_test_ncm_diff_c_d1_N_to_M (gconstpointer pdata, NcmDiff *diff, GArray *x_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr)
{
  return (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_SPECTRAL) ? ncm_diff_sc_d1_N_to_M (diff, x_a, dim, f, user_data, Eerr) : ncm_diff_rc_d1_N_to_M (diff, x_a, dim, f, user_data, Eerr);
}

static GArray *
_test_ncm_diff_c_d2_N_to_M (gconstpointer pdata, NcmDiff *diff, GArray *x_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr)
{
  return (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_SPECTRAL) ? ncm_diff_sc_d2_N_to_M (diff, x_a, dim, f, user_data, Eerr) : ncm_diff_rc_d2_N_to_M (diff, x_a, dim, f, user_data, Eerr);
}

static GArray *
_test_ncm_diff_Hessian_N_to_1 (gconstpointer pdata, NcmDiff *diff, GArray *x_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr)
{
  return (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_SPECTRAL) ? ncm_diff_sc_Hessian_N_to_1 (diff, x_a, f, user_data, Eerr) : ncm_diff_rf_Hessian_N_to_1 (diff, x_a, f, user_data, Eerr);
}

/* Adds a test of the spectral functions, which do not depend on NcmDiff:dual-series, with one fixture. */
static void
_test_ncm_diff_add_sc (const gchar *path, const gint flags, void (*test_func) (TestNcmDiff *test, gconstpointer pdata))
{
  g_test_add_vtable (path, sizeof (TestNcmDiff), GINT_TO_POINTER (flags | TEST_NCM_DIFF_SPECTRAL),
                     (GTestFixtureFunc) & test_ncm_diff_new, (GTestFixtureFunc) test_func, (GTestFixtureFunc) & test_ncm_diff_free);
}

/* Every property accepts the minimum its specification documents. */
void
test_ncm_diff_property_minima (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = g_object_new (NCM_TYPE_DIFF,
                                "max-order", 1,
                                "richardson-step", 1.1,
                                "func-precision", 0.5 * GSL_DBL_EPSILON,
                                "trunc-change-ratio", 1.1,
                                "ini-h", GSL_DBL_EPSILON,
                                "func-abs-precision", 0.0,
                                NULL);

  g_assert_cmpuint (ncm_diff_get_max_order (diff), ==, 1);
  g_assert_cmpfloat (ncm_diff_get_richardson_step (diff), ==, 1.1);
  g_assert_cmpfloat (ncm_diff_get_func_precision (diff), ==, 0.5 * GSL_DBL_EPSILON);
  g_assert_cmpfloat (ncm_diff_get_trunc_change_ratio (diff), ==, 1.1);
  g_assert_cmpfloat (ncm_diff_get_ini_h (diff), ==, GSL_DBL_EPSILON);
  g_assert_cmpfloat (ncm_diff_get_func_abs_precision (diff), ==, 0.0);

  ncm_diff_free (diff);
}

void
test_ncm_diff_misc (TestNcmDiff *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_KEEP_SHARED);
  NcmDiff *diff     = NULL;

  g_assert_true (test->diff != NULL);
  g_assert_true (NCM_IS_DIFF (test->diff));

  diff = NCM_DIFF (ncm_serialize_dup_obj (ser, G_OBJECT (test->diff)));
  ncm_diff_ref (diff);
  ncm_diff_free (diff);
  ncm_diff_clear (&diff);

  ncm_serialize_free (ser);

  {
    guint max_order = ncm_diff_get_max_order (test->diff);

    ncm_diff_set_max_order (test->diff, max_order);
    ncm_diff_set_max_order (test->diff, max_order + 2);
    ncm_diff_set_max_order (test->diff, max_order - 2);
  }

  {
    const gdouble rs = ncm_diff_get_richardson_step (test->diff);
    guint max_order  = ncm_diff_get_max_order (test->diff);

    ncm_diff_set_richardson_step (test->diff, rs * 2.0);
    ncm_diff_set_richardson_step (test->diff, rs * 1.1);
    ncm_diff_set_max_order (test->diff, max_order);
    ncm_diff_set_max_order (test->diff, max_order + 2);
    ncm_diff_set_max_order (test->diff, max_order - 2);
  }

  test_ncm_diff_rf_d1_1_to_1_sin (test, pdata);
}

void
test_ncm_diff_log_tables (TestNcmDiff *test, gconstpointer pdata)
{
  if (g_test_subprocess ())
  {
    ncm_diff_log_central_tables (test->diff);
    ncm_diff_log_forward_tables (test->diff);
    ncm_diff_log_backward_tables (test->diff);

    return;
  }

  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_passed ();
}

/*
 * SIN
 */
static gdouble
_test_ncm_diff_sin (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return sin (x * w_ptr[0]);
}

static gdouble
_test_ncm_diff_dsin (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return w_ptr[0] * cos (x * w_ptr[0]);
}

static gdouble
_test_ncm_diff_d2sin (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return -gsl_pow_2 (w_ptr[0]) * sin (x * w_ptr[0]);
}

/*
 * ASIN
 */
static gdouble
_test_ncm_diff_asin (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return asin (x * w_ptr[0]);
}

static gdouble
_test_ncm_diff_dasin (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return w_ptr[0] / sqrt (1.0 - gsl_pow_2 (x * w_ptr[0]));
}

static gdouble
_test_ncm_diff_d2asin (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return gsl_pow_3 (w_ptr[0]) * x / gsl_pow_3 (sqrt (1.0 - gsl_pow_2 (x * w_ptr[0])));
}

/*
 * TAN
 */
static gdouble
_test_ncm_diff_tan (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return tan (x * w_ptr[0]);
}

static gdouble
_test_ncm_diff_dtan (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return w_ptr[0] / gsl_pow_2 (cos (x * w_ptr[0]));
}

static gdouble
_test_ncm_diff_d2tan (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return 2.0 * gsl_pow_2 (w_ptr[0]) * tan (x * w_ptr[0]) / gsl_pow_2 (cos (x * w_ptr[0]));
}

/*
 * EXP
 */
static gdouble
_test_ncm_diff_exp (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return exp (x * w_ptr[0]);
}

static gdouble
_test_ncm_diff_dexp (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return w_ptr[0] * exp (x * w_ptr[0]);
}

static gdouble
_test_ncm_diff_d2exp (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return gsl_pow_2 (w_ptr[0]) * exp (x * w_ptr[0]);
}

/*
 * LOG
 */

/* sin (w x + 1): of order one at a tiny x, unlike sin (w x). */
static gdouble
_test_ncm_diff_sin1 (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return sin (x * w_ptr[0] + 1.0);
}

static gdouble
_test_ncm_diff_dsin1 (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return w_ptr[0] * cos (x * w_ptr[0] + 1.0);
}

static gdouble
_test_ncm_diff_d2sin1 (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return -gsl_pow_2 (w_ptr[0]) * sin (x * w_ptr[0] + 1.0);
}

static gdouble
_test_ncm_diff_log (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return log (x * w_ptr[0]);
}

static gdouble
_test_ncm_diff_dlog (const gdouble x, gpointer userdata)
{
  return 1.0 / x;
}

static gdouble
_test_ncm_diff_d2log (const gdouble x, gpointer userdata)
{
  return -1.0 / gsl_pow_2 (x);
}

/*
 * POLY3
 */
static gdouble
_test_ncm_diff_poly3 (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return w_ptr[0] + x * w_ptr[1] + x * x * w_ptr[2] + x * x * x * w_ptr[3];
}

static gdouble
_test_ncm_diff_dpoly3 (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return w_ptr[1] + 2.0 * x * w_ptr[2] + 3.0 * x * x * w_ptr[3];
}

static gdouble
_test_ncm_diff_d2poly3 (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return 2.0 * w_ptr[2] + 6.0 * x * w_ptr[3];
}

/*
 * PLAW
 */
static gdouble
_test_ncm_diff_plaw (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return pow (x, w_ptr[0]);
}

static gdouble
_test_ncm_diff_dplaw (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return w_ptr[0] * pow (x, w_ptr[0] - 1.0);
}

static gdouble
_test_ncm_diff_d2plaw (const gdouble x, gpointer userdata)
{
  gdouble *w_ptr = (gdouble *) userdata;

  return w_ptr[0] * (w_ptr[0] - 1.0) * pow (x, w_ptr[0] - 2.0);
}

static void
_test_ncm_diff_all (const gdouble x, NcmVector *y, gpointer userdata)
{
  TestNcmDiffAll *arg = (TestNcmDiffAll *) userdata;

  g_assert_cmpuint (ncm_vector_len (y), ==, 7);

  ncm_vector_set (y, 0, _test_ncm_diff_sin   (x, &arg->w_sin));
  ncm_vector_set (y, 1, _test_ncm_diff_asin  (x, &arg->w_asin));
  ncm_vector_set (y, 2, _test_ncm_diff_tan   (x, &arg->w_tan));
  ncm_vector_set (y, 3, _test_ncm_diff_exp   (x, &arg->w_exp));
  ncm_vector_set (y, 4, _test_ncm_diff_log   (x, &arg->w_log));
  ncm_vector_set (y, 5, _test_ncm_diff_poly3 (x,  arg->w_poly3));
  ncm_vector_set (y, 6, _test_ncm_diff_plaw  (x, &arg->w_plaw));
}

static GArray *
_test_ncm_diff_dall (const gdouble x, gpointer userdata)
{
  TestNcmDiffAll *arg = (TestNcmDiffAll *) userdata;
  GArray *y_a         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  NcmVector *y        = NULL;

  g_array_set_size (y_a, 7);
  y = ncm_vector_new_array (y_a);

  ncm_vector_set (y, 0, _test_ncm_diff_dsin   (x, &arg->w_sin));
  ncm_vector_set (y, 1, _test_ncm_diff_dasin  (x, &arg->w_asin));
  ncm_vector_set (y, 2, _test_ncm_diff_dtan   (x, &arg->w_tan));
  ncm_vector_set (y, 3, _test_ncm_diff_dexp   (x, &arg->w_exp));
  ncm_vector_set (y, 4, _test_ncm_diff_dlog   (x, &arg->w_log));
  ncm_vector_set (y, 5, _test_ncm_diff_dpoly3 (x,  arg->w_poly3));
  ncm_vector_set (y, 6, _test_ncm_diff_dplaw  (x, &arg->w_plaw));

  ncm_vector_free (y);

  return y_a;
}

static GArray *
_test_ncm_diff_d2all (const gdouble x, gpointer userdata)
{
  TestNcmDiffAll *arg = (TestNcmDiffAll *) userdata;
  GArray *y_a         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  NcmVector *y        = NULL;

  g_array_set_size (y_a, 7);
  y = ncm_vector_new_array (y_a);

  ncm_vector_set (y, 0, _test_ncm_diff_d2sin   (x, &arg->w_sin));
  ncm_vector_set (y, 1, _test_ncm_diff_d2asin  (x, &arg->w_asin));
  ncm_vector_set (y, 2, _test_ncm_diff_d2tan   (x, &arg->w_tan));
  ncm_vector_set (y, 3, _test_ncm_diff_d2exp   (x, &arg->w_exp));
  ncm_vector_set (y, 4, _test_ncm_diff_d2log   (x, &arg->w_log));
  ncm_vector_set (y, 5, _test_ncm_diff_d2poly3 (x,  arg->w_poly3));
  ncm_vector_set (y, 6, _test_ncm_diff_d2plaw  (x, &arg->w_plaw));

  ncm_vector_free (y);

  return y_a;
}

/*
 * N to 1
 * ALL
 */
static gdouble
_test_ncm_diff_N_to_1_all (NcmVector *x, gpointer userdata)
{
  gdouble *w = (gdouble *) userdata;

  g_assert_cmpuint (ncm_vector_len (x), ==, 3);

  {
    const gdouble v1 = ncm_vector_get (x, 0);
    const gdouble v2 = ncm_vector_get (x, 1);
    const gdouble v3 = ncm_vector_get (x, 2);

    return sin (v1 * v2 * w[0]) * exp (v3 * w[1]);
  }
}

static GArray *
_test_ncm_diff_N_to_1_dall (GArray *x_a, gpointer userdata)
{
  gdouble *w   = (gdouble *) userdata;
  GArray *y_a  = g_array_new (FALSE, FALSE, sizeof (gdouble));
  NcmVector *y = NULL;

  g_array_set_size (y_a, 3);
  y = ncm_vector_new_array (y_a);

  g_assert_cmpuint (x_a->len, ==, 3);

  {
    const gdouble v1 = g_array_index (x_a, gdouble, 0);
    const gdouble v2 = g_array_index (x_a, gdouble, 1);
    const gdouble v3 = g_array_index (x_a, gdouble, 2);

    ncm_vector_set (y, 0, v2 * w[0] * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 1, v1 * w[0] * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 2,      w[1] * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
  }

  ncm_vector_free (y);

  return y_a;
}

static GArray *
_test_ncm_diff_N_to_1_d2all (GArray *x_a, gpointer userdata)
{
  gdouble *w   = (gdouble *) userdata;
  GArray *y_a  = g_array_new (FALSE, FALSE, sizeof (gdouble));
  NcmVector *y = NULL;

  g_array_set_size (y_a, 3);
  y = ncm_vector_new_array (y_a);

  g_assert_cmpuint (x_a->len, ==, 3);

  {
    const gdouble v1 = g_array_index (x_a, gdouble, 0);
    const gdouble v2 = g_array_index (x_a, gdouble, 1);
    const gdouble v3 = g_array_index (x_a, gdouble, 2);

    ncm_vector_set (y, 0, -gsl_pow_2 (v2 * w[0]) * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 1, -gsl_pow_2 (v1 * w[0]) * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 2,       gsl_pow_2 (w[1]) * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
  }

  ncm_vector_free (y);

  return y_a;
}

static GArray *
_test_ncm_diff_N_to_1_Hessian_all (GArray *x_a, gpointer userdata)
{
  gdouble *w   = (gdouble *) userdata;
  GArray *y_a  = g_array_new (FALSE, FALSE, sizeof (gdouble));
  NcmMatrix *y = NULL;

  g_array_set_size (y_a, 3 * 3);
  y = ncm_matrix_new_array (y_a, 3);

  g_assert_cmpuint (x_a->len, ==, 3);

  {
    const gdouble v1 = g_array_index (x_a, gdouble, 0);
    const gdouble v2 = g_array_index (x_a, gdouble, 1);
    const gdouble v3 = g_array_index (x_a, gdouble, 2);

    ncm_matrix_set (y, 0, 0, -gsl_pow_2 (v2 * w[0]) * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_matrix_set (y, 0, 1, -w[0] * exp (v3 * w[1]) * (w[0] * v1 * v2 * sin (v1 * v2 * w[0]) - cos (v1 * v2 * w[0])));
    ncm_matrix_set (y, 0, 2, w[0] * w[1] * v2 * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));

    ncm_matrix_set (y, 1, 0, -w[0] * exp (v3 * w[1]) * (w[0] * v1 * v2 * sin (v1 * v2 * w[0]) - cos (v1 * v2 * w[0])));
    ncm_matrix_set (y, 1, 1, -gsl_pow_2 (v1 * w[0]) * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_matrix_set (y, 1, 2, w[0] * w[1] * v1 * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));

    ncm_matrix_set (y, 2, 0, w[0] * w[1] * v2 * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_matrix_set (y, 2, 1, w[0] * w[1] * v1 * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_matrix_set (y, 2, 2,       gsl_pow_2 (w[1]) * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
  }

  ncm_matrix_free (y);

  return y_a;
}

static gdouble
_test_ncm_diff_rosenbrock (NcmVector *x, gpointer userdata)
{
  const gdouble x1 = ncm_vector_get (x, 0);
  const gdouble x2 = ncm_vector_get (x, 1);

  return 0.1 * (100.0 * gsl_pow_2 (x2 - x1 * x1) + gsl_pow_2 (1.0 - x1));
}

static gdouble
_test_ncm_diff_exp12 (NcmVector *x, gpointer userdata)
{
  return exp (ncm_vector_get (x, 0) + 2.0 * ncm_vector_get (x, 1));
}

/* A separable quadratic of width 1.0e-3 plus a constant: its cross derivative is exactly zero. */
static gdouble
_test_ncm_diff_quad_offset (NcmVector *x, gpointer userdata)
{
  const gdouble x1 = ncm_vector_get (x, 0);
  const gdouble x2 = ncm_vector_get (x, 1);

  return (x1 * x1 + x2 * x2) / 1.0e-6 - 36.0;
}

/*
 * N to M
 * ALL
 */
static void
_test_ncm_diff_N_to_M_all (NcmVector *x, NcmVector *y, gpointer userdata)
{
  gdouble *w = (gdouble *) userdata;

  g_assert_cmpuint (ncm_vector_len (x), ==, 3);
  g_assert_cmpuint (ncm_vector_len (y), ==, 3);

  {
    const gdouble v1 = ncm_vector_get (x, 0);
    const gdouble v2 = ncm_vector_get (x, 1);
    const gdouble v3 = ncm_vector_get (x, 2);

    ncm_vector_set (y, 0, sin (v1 * v2 * w[0]) * exp (+v3 * w[1]));
    ncm_vector_set (y, 1, cos (v1 * v2 * w[0]) * exp (+v3 * w[1]));
    ncm_vector_set (y, 2, cos (v1 * v2 * w[0]) * exp (-v3 * w[1]));
  }
}

static GArray *
_test_ncm_diff_N_to_M_dall (GArray *x_a, gpointer userdata)
{
  gdouble *w   = (gdouble *) userdata;
  GArray *y_a  = g_array_new (FALSE, FALSE, sizeof (gdouble));
  NcmVector *y = NULL;

  g_array_set_size (y_a, 3 * 3);
  y = ncm_vector_new_array (y_a);

  g_assert_cmpuint (x_a->len, ==, 3);

  {
    const gdouble v1 = g_array_index (x_a, gdouble, 0);
    const gdouble v2 = g_array_index (x_a, gdouble, 1);
    const gdouble v3 = g_array_index (x_a, gdouble, 2);

    ncm_vector_set (y, 0, v2 * w[0] * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 3, v1 * w[0] * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 6,      w[1] * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));

    ncm_vector_set (y, 1, -v2 * w[0] * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 4, -v1 * w[0] * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 7,       w[1] * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));

    ncm_vector_set (y, 2, -v2 * w[0] * sin (v1 * v2 * w[0]) * exp (-v3 * w[1]));
    ncm_vector_set (y, 5, -v1 * w[0] * sin (v1 * v2 * w[0]) * exp (-v3 * w[1]));
    ncm_vector_set (y, 8,     -w[1] * cos (v1 * v2 * w[0]) * exp (-v3 * w[1]));
  }

  ncm_vector_free (y);

  return y_a;
}

static GArray *
_test_ncm_diff_N_to_M_d2all (GArray *x_a, gpointer userdata)
{
  gdouble *w   = (gdouble *) userdata;
  GArray *y_a  = g_array_new (FALSE, FALSE, sizeof (gdouble));
  NcmVector *y = NULL;

  g_array_set_size (y_a, 3 * 3);
  y = ncm_vector_new_array (y_a);

  g_assert_cmpuint (x_a->len, ==, 3);

  {
    const gdouble v1 = g_array_index (x_a, gdouble, 0);
    const gdouble v2 = g_array_index (x_a, gdouble, 1);
    const gdouble v3 = g_array_index (x_a, gdouble, 2);

    ncm_vector_set (y, 0, -gsl_pow_2 (v2 * w[0]) * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 3, -gsl_pow_2 (v1 * w[0]) * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 6,       gsl_pow_2 (w[1]) * sin (v1 * v2 * w[0]) * exp (v3 * w[1]));

    ncm_vector_set (y, 1, -gsl_pow_2 (v2 * w[0]) * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 4, -gsl_pow_2 (v1 * w[0]) * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));
    ncm_vector_set (y, 7,       gsl_pow_2 (w[1]) * cos (v1 * v2 * w[0]) * exp (v3 * w[1]));

    ncm_vector_set (y, 2, -gsl_pow_2 (v2 * w[0]) * cos (v1 * v2 * w[0]) * exp (-v3 * w[1]));
    ncm_vector_set (y, 5, -gsl_pow_2 (v1 * w[0]) * cos (v1 * v2 * w[0]) * exp (-v3 * w[1]));
    ncm_vector_set (y, 8,       gsl_pow_2 (w[1]) * cos (v1 * v2 * w[0]) * exp (-v3 * w[1]));
  }

  ncm_vector_free (y);

  return y_a;
}

/*
 * END FUNCS
 */

/*
 * SIN
 */
void
test_ncm_diff_rf_d1_1_to_1_sin (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0, 5.0);
    const gdouble x   = g_test_rand_double_range (-100.0, 100.0);
    const gdouble df  = ncm_diff_rf_d1_1_to_1 (diff, x, &_test_ncm_diff_sin, &w, &err);
    const gdouble Adf = _test_ncm_diff_dsin (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d1_1_to_1_sin (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0, 5.0);
    const gdouble x   = g_test_rand_double_range (-100.0, 100.0);
    const gdouble df  = _test_ncm_diff_c_d1_1_to_1 (pdata, diff, x, &_test_ncm_diff_sin, &w, &err);
    const gdouble Adf = _test_ncm_diff_dsin (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d2_1_to_1_sin (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0, 5.0);
    const gdouble x   = g_test_rand_double_range (-100.0, 100.0);
    const gdouble df  = _test_ncm_diff_c_d2_1_to_1 (pdata, diff, x, &_test_ncm_diff_sin, &w, &err);
    const gdouble Adf = _test_ncm_diff_d2sin (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

/*
 * ASIN
 */
void
test_ncm_diff_rf_d1_1_to_1_asin (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-2, 1.0);
    const gdouble x   = g_test_rand_double_range (-0.95, 0.95);
    const gdouble df  = ncm_diff_rf_d1_1_to_1 (diff, x, &_test_ncm_diff_asin, &w, &err);
    const gdouble Adf = _test_ncm_diff_dasin (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d1_1_to_1_asin (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  gint nerr     = 1500;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-2, 1.0);
    const gdouble x   = g_test_rand_double_range (-0.95, 0.95);
    const gdouble df  = _test_ncm_diff_c_d1_1_to_1 (pdata, diff, x, &_test_ncm_diff_asin, &w, &err);
    const gdouble Adf = _test_ncm_diff_dasin (x, &w);

    if (((err == 0.0) || gsl_isnan (err)) && nerr)
    {
      nerr--;
      g_test_skip ("Unable to estimate error.");
      continue;
    }

    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d2_1_to_1_asin (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  gint nerr     = 5;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-2, 1.0);
    const gdouble x   = g_test_rand_double_range (-0.95, 0.95);
    const gdouble df  = _test_ncm_diff_c_d2_1_to_1 (pdata, diff, x, &_test_ncm_diff_asin, &w, &err);
    const gdouble Adf = _test_ncm_diff_d2asin (x, &w);

    /* printf ("%d %d % 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", i, nerr, err, x, w, df, Adf); */

    if (((err == 0.0) || gsl_isnan (err)) && nerr)
    {
      nerr--;
      g_test_skip ("Unable to estimate error.");
      continue;
    }

    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

/*
 * TAN
 */
void
test_ncm_diff_rf_d1_1_to_1_tan (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;

  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-1, 0.5 * M_PI);
    const gdouble x   = g_test_rand_double_range (-1.0, 1.0);
    const gdouble df  = ncm_diff_rc_d1_1_to_1 (diff, x, &_test_ncm_diff_tan, &w, &err);
    const gdouble Adf = _test_ncm_diff_dtan (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d1_1_to_1_tan (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-1, 0.5 * M_PI);
    const gdouble x   = g_test_rand_double_range (-1.0, 1.0);
    const gdouble df  = _test_ncm_diff_c_d1_1_to_1 (pdata, diff, x, &_test_ncm_diff_tan, &w, &err);
    const gdouble Adf = _test_ncm_diff_dtan (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d2_1_to_1_tan (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  gint nerr     = 5;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-1, 0.5 * M_PI);
    const gdouble x   = g_test_rand_double_range (-1.0, 1.0);
    const gdouble df  = _test_ncm_diff_c_d2_1_to_1 (pdata, diff, x, &_test_ncm_diff_tan, &w, &err);
    const gdouble Adf = _test_ncm_diff_d2tan (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    if (((err == 0.0) || gsl_isnan (err)) && nerr)
    {
      nerr--;
      g_test_skip ("Unable to estimate error.");
      continue;
    }

    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

/*
 * EXP
 */
void
test_ncm_diff_rf_d1_1_to_1_exp (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;

  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-3, 1.0e2);
    const gdouble x   = g_test_rand_double_range (-1.0, 1.0);
    const gdouble df  = ncm_diff_rc_d1_1_to_1 (diff, x, &_test_ncm_diff_exp, &w, &err);
    const gdouble Adf = _test_ncm_diff_dexp (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d1_1_to_1_exp (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-3, 1.0e2);
    const gdouble x   = g_test_rand_double_range (-1.0, 1.0);
    const gdouble df  = _test_ncm_diff_c_d1_1_to_1 (pdata, diff, x, &_test_ncm_diff_exp, &w, &err);
    const gdouble Adf = _test_ncm_diff_dexp (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d2_1_to_1_exp (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-3, 1.0e2);
    const gdouble x   = g_test_rand_double_range (-1.0, 1.0);
    const gdouble df  = _test_ncm_diff_c_d2_1_to_1 (pdata, diff, x, &_test_ncm_diff_exp, &w, &err);
    const gdouble Adf = _test_ncm_diff_d2exp (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

/*
 * LOG
 */
void
test_ncm_diff_rf_d1_1_to_1_log (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;

  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-3, 1.0e2);
    const gdouble x   = g_test_rand_double_range (1.0e-5, 1.0e5);
    const gdouble df  = ncm_diff_rc_d1_1_to_1 (diff, x, &_test_ncm_diff_log, &w, &err);
    const gdouble Adf = _test_ncm_diff_dlog (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d1_1_to_1_log (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-3, 1.0e2);
    const gdouble x   = g_test_rand_double_range (1.0e-5, 1.0e5);
    const gdouble df  = _test_ncm_diff_c_d1_1_to_1 (pdata, diff, x, &_test_ncm_diff_log, &w, &err);
    const gdouble Adf = _test_ncm_diff_dlog (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d2_1_to_1_log (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-3, 1.0e2);
    const gdouble x   = g_test_rand_double_range (1.0e-5, 1.0e5);
    const gdouble df  = _test_ncm_diff_c_d2_1_to_1 (pdata, diff, x, &_test_ncm_diff_log, &w, &err);
    const gdouble Adf = _test_ncm_diff_d2log (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

/*
 * POLY3
 */
void
test_ncm_diff_rf_d1_1_to_1_poly3 (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;

  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w[4]      = {g_test_rand_double_range (-1.0e2, 1.0e2), g_test_rand_double_range (-1.0e2, 1.0e2), g_test_rand_double_range (-1.0e2, 1.0e2), g_test_rand_double_range (-1.0e2, 1.0e2)};
    const gdouble x   = g_test_rand_double_range (-1.0e3, 1.0e3);
    const gdouble df  = ncm_diff_rc_d1_1_to_1 (diff, x, &_test_ncm_diff_poly3, w, &err);
    const gdouble Adf = _test_ncm_diff_dpoly3 (x, w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d1_1_to_1_poly3 (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w[4]      = {g_test_rand_double_range (-1.0e2, 1.0e2), g_test_rand_double_range (-1.0e2, 1.0e2), g_test_rand_double_range (-1.0e2, 1.0e2), g_test_rand_double_range (-1.0e2, 1.0e2)};
    const gdouble x   = g_test_rand_double_range (-1.0e3, 1.0e3);
    const gdouble df  = _test_ncm_diff_c_d1_1_to_1 (pdata, diff, x, &_test_ncm_diff_poly3, w, &err);
    const gdouble Adf = _test_ncm_diff_dpoly3 (x, w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d2_1_to_1_poly3 (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w[4]      = {g_test_rand_double_range (-1.0e2, 1.0e2), g_test_rand_double_range (-1.0e2, 1.0e2), g_test_rand_double_range (-1.0e2, 1.0e2), g_test_rand_double_range (-1.0e2, 1.0e2)};
    const gdouble x   = g_test_rand_double_range (-1.0e3, 1.0e3);
    const gdouble df  = _test_ncm_diff_c_d2_1_to_1 (pdata, diff, x, &_test_ncm_diff_poly3, w, &err);
    const gdouble Adf = _test_ncm_diff_d2poly3 (x, w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

/*
 * PLAW
 */
void
test_ncm_diff_rf_d1_1_to_1_plaw (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;

  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-3, 1.0e1);
    const gdouble x   = g_test_rand_double_range (1.0e-3, 1.0e3);
    const gdouble df  = ncm_diff_rc_d1_1_to_1 (diff, x, &_test_ncm_diff_plaw, &w, &err);
    const gdouble Adf = _test_ncm_diff_dplaw (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d1_1_to_1_plaw (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-3, 1.0e1);
    const gdouble x   = g_test_rand_double_range (1.0e-3, 1.0e3);
    const gdouble df  = _test_ncm_diff_c_d1_1_to_1 (pdata, diff, x, &_test_ncm_diff_plaw, &w, &err);
    const gdouble Adf = _test_ncm_diff_dplaw (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

void
test_ncm_diff_rc_d2_1_to_1_plaw (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble err   = 0.0;
  guint ntests  = 1000;
  guint i;

  for (i = 0; i < ntests; i++)
  {
    gdouble w         = g_test_rand_double_range (1.0e-3, 1.0e1);
    const gdouble x   = g_test_rand_double_range (1.0e-3, 1.0e3);
    const gdouble df  = _test_ncm_diff_c_d2_1_to_1 (pdata, diff, x, &_test_ncm_diff_plaw, &w, &err);
    const gdouble Adf = _test_ncm_diff_d2plaw (x, &w);

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", x, Adf, df, df / Adf - 1.0, err);*/
    ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
  }
}

/*
 * 1 to M
 * ALL
 */
void
test_ncm_diff_rf_d1_1_to_M_all (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  GArray *err_a = NULL;
  guint ntests  = 1000;
  gint nerr     = 5;
  guint i, j;

  for (i = 0; i < ntests; i++)
  {
    TestNcmDiffAll arg =
    {
      g_test_rand_double_range (-100.0,       100.0),
      g_test_rand_double_range (-0.95,         0.95),
      g_test_rand_double_range (-0.5 * M_PI,   0.5 * M_PI),
      g_test_rand_double_range (-100.0,       100.0),
      g_test_rand_double_range (1.0e-3,    1.0e3),
      {
        g_test_rand_double_range (-1.0e2, 1.0e2),
        g_test_rand_double_range (-1.0e2, 1.0e2),
        g_test_rand_double_range (-1.0e2, 1.0e2),
        g_test_rand_double_range (-1.0e2, 1.0e2)
      },
      g_test_rand_double_range (1.0e-3,    1.0e2),
    };
    const gdouble x = g_test_rand_double_range (1.0e-3, 1.0);
    GArray *df_a    = ncm_diff_rf_d1_1_to_M (diff, x, 7, &_test_ncm_diff_all, &arg, &err_a);
    GArray *Adf_a   = _test_ncm_diff_dall (x, &arg);

    for (j = 0; j < 7; j++)
    {
      const gdouble df  = g_array_index (df_a,  gdouble, j);
      const gdouble Adf = g_array_index (Adf_a, gdouble, j);
      const gdouble err = g_array_index (err_a, gdouble, j);

      /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g\n", x, df, Adf, err);*/

      if (((err == 0.0) || gsl_isnan (err)) && nerr)
      {
        nerr--;
        g_test_skip ("Unable to estimate error.");
        continue;
      }

      ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
    }

    g_array_unref (df_a);
    g_array_unref (Adf_a);
    g_array_unref (err_a);
  }
}

void
test_ncm_diff_rc_d1_1_to_M_all (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  GArray *err_a = NULL;
  guint ntests  = 1000;
  gint nerr     = 5;
  guint i, j;

  for (i = 0; i < ntests; i++)
  {
    TestNcmDiffAll arg =
    {
      g_test_rand_double_range (-100.0,       100.0),
      g_test_rand_double_range (-0.95,         0.95),
      g_test_rand_double_range (-0.5 * M_PI,   0.5 * M_PI),
      g_test_rand_double_range (-100.0,       100.0),
      g_test_rand_double_range (1.0e-3,    1.0e3),
      {
        g_test_rand_double_range (-1.0e2, 1.0e2),
        g_test_rand_double_range (-1.0e2, 1.0e2),
        g_test_rand_double_range (-1.0e2, 1.0e2),
        g_test_rand_double_range (-1.0e2, 1.0e2)
      },
      g_test_rand_double_range (1.0e-3,    1.0e2),
    };
    const gdouble x = g_test_rand_double_range (1.0e-3, 1.0);
    GArray *df_a    = _test_ncm_diff_c_d1_1_to_M (pdata, diff, x, 7, &_test_ncm_diff_all, &arg, &err_a);
    GArray *Adf_a   = _test_ncm_diff_dall (x, &arg);

    for (j = 0; j < 7; j++)
    {
      const gdouble df  = g_array_index (df_a,  gdouble, j);
      const gdouble Adf = g_array_index (Adf_a, gdouble, j);
      const gdouble err = g_array_index (err_a, gdouble, j);

      if (((err == 0.0) || gsl_isnan (err)) && nerr)
      {
        nerr--;
        g_test_skip ("Unable to estimate error.");
        continue;
      }

      ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
    }

    g_array_unref (df_a);
    g_array_unref (Adf_a);
    g_array_unref (err_a);
  }
}

void
test_ncm_diff_rc_d2_1_to_M_all (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  GArray *err_a = NULL;
  guint ntests  = 1000;
  gint nerr     = 5;
  guint i, j;

  for (i = 0; i < ntests; i++)
  {
    TestNcmDiffAll arg =
    {
      g_test_rand_double_range (-100.0,       100.0),
      g_test_rand_double_range (-0.95,         0.95),
      g_test_rand_double_range (-0.5 * M_PI,   0.5 * M_PI),
      g_test_rand_double_range (-100.0,       100.0),
      g_test_rand_double_range (1.0e-3,    1.0e3),
      {
        g_test_rand_double_range (-1.0e2, 1.0e2),
        g_test_rand_double_range (-1.0e2, 1.0e2),
        g_test_rand_double_range (-1.0e2, 1.0e2),
        g_test_rand_double_range (-1.0e2, 1.0e2)
      },
      g_test_rand_double_range (1.0e-3,    1.0e2),
    };
    const gdouble x = g_test_rand_double_range (1.0e-3, 1.0);
    GArray *df_a    = _test_ncm_diff_c_d2_1_to_M (pdata, diff, x, 7, &_test_ncm_diff_all, &arg, &err_a);
    GArray *Adf_a   = _test_ncm_diff_d2all (x, &arg);

    for (j = 0; j < 7; j++)
    {
      const gdouble df  = g_array_index (df_a,  gdouble, j);
      const gdouble Adf = g_array_index (Adf_a, gdouble, j);
      const gdouble err = g_array_index (err_a, gdouble, j);

      /*printf ("[%2u %2d] % 22.15g % 22.15g % 22.15g % 22.15g % 22.15g\n", j, nerr, x, Adf, df, df / Adf - 1.0, err);*/
      if (((err == 0.0) || gsl_isnan (err)) && nerr)
      {
        nerr--;
        g_test_skip ("Unable to estimate error.");
        continue;
      }

      ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
    }

    g_array_unref (df_a);
    g_array_unref (Adf_a);
    g_array_unref (err_a);
  }
}

/*
 * N to 1
 * ALL
 */
void
test_ncm_diff_rf_d1_N_to_1_all (TestNcmDiff *test, gconstpointer pdata)
{
  /* With pdata set, coordinate i % 3 of the i-th point is zero. */
  const gboolean zero = (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_ZERO) != 0;
  NcmDiff *diff       = test->diff;
  GArray *x_a         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a       = NULL;
  guint ntests        = 1000;
  guint i, j;

  g_array_set_size (x_a, 3);

  for (i = 0; i < ntests; i++)
  {
    gdouble w[3] =
    {
      g_test_rand_double_range (-10.0,         10.0),
      g_test_rand_double_range (-0.99,         0.99),
      g_test_rand_double_range (-0.5 * M_PI,   0.5 * M_PI)
    };

    const gdouble v1 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v2 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v3 = g_test_rand_double_range (-1.0, 1.0);

    g_array_index (x_a, gdouble, 0) = v1;
    g_array_index (x_a, gdouble, 1) = v2;
    g_array_index (x_a, gdouble, 2) = v3;

    if (zero)
      g_array_index (x_a, gdouble, i % 3) = 0.0;

    {
      GArray *df_a  = ncm_diff_rf_d1_N_to_1 (diff, x_a, &_test_ncm_diff_N_to_1_all, w, &err_a);
      GArray *Adf_a = _test_ncm_diff_N_to_1_dall (x_a, w);
      gdouble scale = 0.0;

      for (j = 0; j < x_a->len; j++)
        scale = GSL_MAX (scale, fabs (g_array_index (Adf_a, gdouble, j)));

      for (j = 0; j < x_a->len; j++)
      {
        const gdouble df  = g_array_index (df_a,  gdouble, j);
        const gdouble Adf = g_array_index (Adf_a, gdouble, j);
        const gdouble err = g_array_index (err_a, gdouble, j);

        ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);

        /*
         * The error estimate of the zero coordinate must stay informative; the
         * other coordinates have steps of ini_h times their size.
         */
        if (zero && (j == i % 3))
          g_assert_cmpfloat (err, <=, 0.1 * scale);
      }

      g_array_unref (df_a);
      g_array_unref (Adf_a);
      g_array_unref (err_a);
    }
  }

  g_array_unref (x_a);
}

void
test_ncm_diff_rc_d1_N_to_1_all (TestNcmDiff *test, gconstpointer pdata)
{
  /* With pdata set, coordinate i % 3 of the i-th point is zero. */
  const gboolean zero = (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_ZERO) != 0;
  NcmDiff *diff       = test->diff;
  GArray *x_a         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a       = NULL;
  guint ntests        = 1000;
  guint i, j;
  gint nerr = 5;

  g_array_set_size (x_a, 3);

  for (i = 0; i < ntests; i++)
  {
    gdouble w[3] =
    {
      g_test_rand_double_range (-10.0,         10.0),
      g_test_rand_double_range (-0.99,         0.99),
      g_test_rand_double_range (-0.5 * M_PI,   0.5 * M_PI)
    };

    const gdouble v1 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v2 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v3 = g_test_rand_double_range (-1.0, 1.0);

    g_array_index (x_a, gdouble, 0) = v1;
    g_array_index (x_a, gdouble, 1) = v2;
    g_array_index (x_a, gdouble, 2) = v3;

    if (zero)
      g_array_index (x_a, gdouble, i % 3) = 0.0;

    {
      GArray *df_a  = _test_ncm_diff_c_d1_N_to_1 (pdata, diff, x_a, &_test_ncm_diff_N_to_1_all, w, &err_a);
      GArray *Adf_a = _test_ncm_diff_N_to_1_dall (x_a, w);
      gdouble scale = 0.0;

      for (j = 0; j < x_a->len; j++)
        scale = GSL_MAX (scale, fabs (g_array_index (Adf_a, gdouble, j)));

      for (j = 0; j < x_a->len; j++)
      {
        const gdouble df  = g_array_index (df_a,  gdouble, j);
        const gdouble Adf = g_array_index (Adf_a, gdouble, j);
        const gdouble err = g_array_index (err_a, gdouble, j);

        if (!zero && ((err == 0.0) || gsl_isnan (err)) && nerr)
        {
          nerr--;
          g_test_skip ("Unable to estimate error.");
          continue;
        }

        ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);

        /*
         * The error estimate of the zero coordinate must stay informative; the
         * other coordinates have steps of ini_h times their size.
         */
        if (zero && (j == i % 3))
          g_assert_cmpfloat (err, <=, 0.1 * scale);
      }

      g_array_unref (df_a);
      g_array_unref (Adf_a);
      g_array_unref (err_a);
    }
  }

  g_array_unref (x_a);
}

void
test_ncm_diff_rc_d2_N_to_1_all (TestNcmDiff *test, gconstpointer pdata)
{
  /* With pdata set, coordinate i % 3 of the i-th point is zero. */
  const gboolean zero = (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_ZERO) != 0;
  NcmDiff *diff       = test->diff;
  GArray *x_a         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a       = NULL;
  guint ntests        = 1000;
  gint nerr           = 5;
  guint i, j;

  g_array_set_size (x_a, 3);

  for (i = 0; i < ntests; i++)
  {
    gdouble w[3] =
    {
      g_test_rand_double_range (-10.0,         10.0),
      g_test_rand_double_range (-0.99,         0.99),
      g_test_rand_double_range (-0.5 * M_PI,   0.5 * M_PI)
    };

    const gdouble v1 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v2 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v3 = g_test_rand_double_range (-1.0, 1.0);

    g_array_index (x_a, gdouble, 0) = v1;
    g_array_index (x_a, gdouble, 1) = v2;
    g_array_index (x_a, gdouble, 2) = v3;

    if (zero)
      g_array_index (x_a, gdouble, i % 3) = 0.0;

    {
      GArray *df_a  = _test_ncm_diff_c_d2_N_to_1 (pdata, diff, x_a, &_test_ncm_diff_N_to_1_all, w, &err_a);
      GArray *Adf_a = _test_ncm_diff_N_to_1_d2all (x_a, w);
      gdouble scale = 0.0;

      /*
       * At a zero coordinate the second derivatives vanish by symmetry; the
       * estimate is measured against the curvature amplitude, the derivatives
       * without their sine factor. A curvature below 1.0e-4 of f is within the
       * padded cancellation error of the initial step and cannot be known to 10 %.
       */
      {
        const gdouble x1  = g_array_index (x_a, gdouble, 0);
        const gdouble x2  = g_array_index (x_a, gdouble, 1);
        const gdouble x3  = g_array_index (x_a, gdouble, 2);
        const gdouble amp = GSL_MAX (gsl_pow_2 (x2 * w[0]), GSL_MAX (gsl_pow_2 (x1 * w[0]), gsl_pow_2 (w[1])));

        scale = GSL_MAX (amp, 1.0e-4) * exp (x3 * w[1]);
      }

      for (j = 0; j < x_a->len; j++)
        scale = GSL_MAX (scale, fabs (g_array_index (Adf_a, gdouble, j)));

      for (j = 0; j < x_a->len; j++)
      {
        const gdouble df  = g_array_index (df_a,  gdouble, j);
        const gdouble Adf = g_array_index (Adf_a, gdouble, j);
        const gdouble err = g_array_index (err_a, gdouble, j);

        if (!zero && ((err == 0.0) || gsl_isnan (err)) && nerr)
        {
          nerr--;
          g_test_skip ("Unable to estimate error.");
          continue;
        }

        ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);

        /*
         * The error estimate of the zero coordinate must stay informative; the
         * other coordinates have steps of ini_h times their size.
         */
        if (zero && (j == i % 3))
          g_assert_cmpfloat (err, <=, 0.1 * scale);
      }

      g_array_unref (df_a);
      g_array_unref (Adf_a);
      g_array_unref (err_a);
    }
  }

  g_array_unref (x_a);
}

void
test_ncm_diff_rf_Hessian_N_to_1_all (TestNcmDiff *test, gconstpointer pdata)
{
  /* With pdata set, coordinate i % 3 of the i-th point is zero. */
  const gboolean zero = (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_ZERO) != 0;
  NcmDiff *diff       = test->diff;
  GArray *x_a         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a       = NULL;
  guint ntests        = 1000;
  guint nerr          = 0;
  guint i, j;

  g_array_set_size (x_a, 3);

  for (i = 0; i < ntests; i++)
  {
    gdouble w[3] =
    {
      g_test_rand_double_range (-10.0,         10.0),
      g_test_rand_double_range (-0.99,         0.99),
      g_test_rand_double_range (-0.5 * M_PI,   0.5 * M_PI)
    };

    const gdouble v1 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v2 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v3 = g_test_rand_double_range (-1.0, 1.0);

    g_array_index (x_a, gdouble, 0) = v1;
    g_array_index (x_a, gdouble, 1) = v2;
    g_array_index (x_a, gdouble, 2) = v3;

    if (zero)
      g_array_index (x_a, gdouble, i % 3) = 0.0;

    {
      GArray *df_a  = _test_ncm_diff_Hessian_N_to_1 (pdata, diff, x_a, &_test_ncm_diff_N_to_1_all, w, &err_a);
      GArray *Adf_a = _test_ncm_diff_N_to_1_Hessian_all (x_a, w);
      gdouble scale = 0.0;

      for (j = 0; j < x_a->len * x_a->len; j++)
        scale = GSL_MAX (scale, fabs (g_array_index (Adf_a, gdouble, j)));

      for (j = 0; j < x_a->len * x_a->len; j++)
      {
        const gdouble df  = g_array_index (df_a,  gdouble, j);
        const gdouble Adf = g_array_index (Adf_a, gdouble, j);
        const gdouble err = g_array_index (err_a, gdouble, j);

/*
 *       printf ("[%u, %u] (% 22.15g % 22.15g % 22.15g) % 22.15g % 22.15g % 22.15g % 22.15g [% 22.15g % 22.15g % 22.15g]\n",
 *               j / 3, j % 3, v1, v2, v3, Adf, df, df - Adf, err,
 *               w[0], w[1], w[2]);
 */
        if ((fabs (df - Adf) > err) && (nerr < 10))
          nerr++;
        else
          ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);

        /* The error estimate must stay informative at a zero coordinate. */
        if (zero)
          g_assert_cmpfloat (err, <=, 0.1 * scale);
      }

      g_array_unref (df_a);
      g_array_unref (Adf_a);
      g_array_unref (err_a);
    }
  }

  g_array_unref (x_a);
}

void
test_ncm_diff_rf_Hessian_N_to_1_rosenbrock (TestNcmDiff *test, gconstpointer pdata)
{
  /*
   * The Hessian of 0.1 [100 (x2 - x1^2)^2 + (1 - x1)^2] is
   * [[120 x1^2 - 40 x2 + 0.2, -40 x1], [-40 x1, 20]]; at points with a zero
   * coordinate the curvature along x2 dominates the mixed term.
   */
  const gdouble pts[3][2] = {
    {
      0.0, 1.0
    }, {
      0.0, 0.0
    }, {
      1.0, 0.0
    }
  };
  NcmDiff *diff = test->diff;
  GArray *x_a   = g_array_new (FALSE, FALSE, sizeof (gdouble));
  guint i, j;

  g_array_set_size (x_a, 2);

  for (i = 0; i < 3; i++)
  {
    const gdouble x1   = pts[i][0];
    const gdouble x2   = pts[i][1];
    const gdouble H[4] = {
      120.0 * x1 * x1 - 40.0 * x2 + 0.2, -40.0 * x1, -40.0 * x1, 20.0
    };
    GArray *err_a = NULL;
    GArray *df_a;
    gdouble scale = 0.0;

    g_array_index (x_a, gdouble, 0) = x1;
    g_array_index (x_a, gdouble, 1) = x2;

    df_a = _test_ncm_diff_Hessian_N_to_1 (pdata, diff, x_a, &_test_ncm_diff_rosenbrock, NULL, &err_a);

    for (j = 0; j < 4; j++)
      scale = GSL_MAX (scale, fabs (H[j]));

    for (j = 0; j < 4; j++)
    {
      const gdouble err = g_array_index (err_a, gdouble, j);

      ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, j), ==, H[j], 0.0, err);
      g_assert_cmpfloat (err, <=, 0.1 * scale);
    }

    g_array_unref (df_a);
    g_array_unref (err_a);
  }

  g_array_unref (x_a);
}

/*
 * N to M
 * ALL
 */
void
test_ncm_diff_rf_d1_N_to_M_all (TestNcmDiff *test, gconstpointer pdata)
{
  /* With pdata set, coordinate i % 3 of the i-th point is zero. */
  const gboolean zero = (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_ZERO) != 0;
  NcmDiff *diff       = test->diff;
  GArray *x_a         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a       = NULL;
  guint ntests        = 1000;
  gint nerr           = 5;
  guint i, j;

  g_array_set_size (x_a, 3);

  for (i = 0; i < ntests; i++)
  {
    gdouble w[3] =
    {
      g_test_rand_double_range (-100.0,       100.0),
      g_test_rand_double_range (-0.99,         0.99),
      g_test_rand_double_range (-0.5 * M_PI,   0.5 * M_PI)
    };

    const gdouble v1 = g_test_rand_double_range (-10.0, 10.0);
    const gdouble v2 = g_test_rand_double_range (-10.0, 10.0);
    const gdouble v3 = g_test_rand_double_range (-10.0, 10.0);

    g_array_index (x_a, gdouble, 0) = v1;
    g_array_index (x_a, gdouble, 1) = v2;
    g_array_index (x_a, gdouble, 2) = v3;

    if (zero)
      g_array_index (x_a, gdouble, i % 3) = 0.0;

    {
      const guint dim = 3;
      GArray *df_a    = ncm_diff_rf_d1_N_to_M (diff, x_a, dim, &_test_ncm_diff_N_to_M_all, w, &err_a);
      GArray *Adf_a   = _test_ncm_diff_N_to_M_dall (x_a, w);
      gdouble scale   = 0.0;

      for (j = 0; j < x_a->len * dim; j++)
        scale = GSL_MAX (scale, fabs (g_array_index (Adf_a, gdouble, j)));

      for (j = 0; j < x_a->len * dim; j++)
      {
        const gdouble df  = g_array_index (df_a,  gdouble, j);
        const gdouble Adf = g_array_index (Adf_a, gdouble, j);
        const gdouble err = g_array_index (err_a, gdouble, j);

        if (!zero && ((err == 0.0) || gsl_isnan (err)) && nerr)
        {
          nerr--;
          g_test_skip ("Unable to estimate error.");
          continue;
        }

        ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);

        /*
         * The error estimate of the zero coordinate must stay informative; the
         * other coordinates have steps of ini_h times their size.
         */
        if (zero && (j / dim == i % 3))
          g_assert_cmpfloat (err, <=, 0.1 * scale);
      }

      g_array_unref (df_a);
      g_array_unref (Adf_a);
      g_array_unref (err_a);
    }
  }

  g_array_unref (x_a);
}

void
test_ncm_diff_rc_d1_N_to_M_all (TestNcmDiff *test, gconstpointer pdata)
{
  /* With pdata set, coordinate i % 3 of the i-th point is zero. */
  const gboolean zero = (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_ZERO) != 0;
  NcmDiff *diff       = test->diff;
  GArray *x_a         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a       = NULL;
  guint ntests        = 1000;
  gint nerr           = 5;
  guint i, j;

  g_array_set_size (x_a, 3);

  for (i = 0; i < ntests; i++)
  {
    gdouble w[3] =
    {
      g_test_rand_double_range (-10.0,         10.0),
      g_test_rand_double_range (-0.99,         0.99),
      g_test_rand_double_range (-0.5 * M_PI,   0.5 * M_PI)
    };

    const gdouble v1 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v2 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v3 = g_test_rand_double_range (-1.0, 1.0);

    g_array_index (x_a, gdouble, 0) = v1;
    g_array_index (x_a, gdouble, 1) = v2;
    g_array_index (x_a, gdouble, 2) = v3;

    if (zero)
      g_array_index (x_a, gdouble, i % 3) = 0.0;

    {
      const guint dim = 3;
      GArray *df_a    = _test_ncm_diff_c_d1_N_to_M (pdata, diff, x_a, dim, &_test_ncm_diff_N_to_M_all, w, &err_a);
      GArray *Adf_a   = _test_ncm_diff_N_to_M_dall (x_a, w);
      gdouble scale   = 0.0;

      for (j = 0; j < x_a->len * dim; j++)
        scale = GSL_MAX (scale, fabs (g_array_index (Adf_a, gdouble, j)));

      for (j = 0; j < x_a->len * dim; j++)
      {
        const gdouble df  = g_array_index (df_a,  gdouble, j);
        const gdouble Adf = g_array_index (Adf_a, gdouble, j);
        const gdouble err = g_array_index (err_a, gdouble, j);

        if (!zero && ((err == 0.0) || gsl_isnan (err)) && nerr)
        {
          nerr--;
          g_test_skip ("Unable to estimate error.");
          continue;
        }

        ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);

        /*
         * The error estimate of the zero coordinate must stay informative; the
         * other coordinates have steps of ini_h times their size.
         */
        if (zero && (j / dim == i % 3))
          g_assert_cmpfloat (err, <=, 0.1 * scale);
      }

      g_array_unref (df_a);
      g_array_unref (Adf_a);
      g_array_unref (err_a);
    }
  }

  g_array_unref (x_a);
}

void
test_ncm_diff_rc_d2_N_to_M_all (TestNcmDiff *test, gconstpointer pdata)
{
  /* With pdata set, coordinate i % 3 of the i-th point is zero. */
  const gboolean zero = (GPOINTER_TO_INT (pdata) & TEST_NCM_DIFF_ZERO) != 0;
  NcmDiff *diff       = test->diff;
  GArray *x_a         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a       = NULL;
  guint ntests        = 1000;
  gint nerr           = 15;
  guint i, j;

  g_array_set_size (x_a, 3);

  for (i = 0; i < ntests; i++)
  {
    gdouble w[3] =
    {
      g_test_rand_double_range (-1.0,          1.0),
      g_test_rand_double_range (-0.99,         0.99),
      g_test_rand_double_range (-0.5 * M_PI,   0.5 * M_PI)
    };

    const gdouble v1 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v2 = g_test_rand_double_range (-1.0, 1.0);
    const gdouble v3 = g_test_rand_double_range (-1.0, 1.0);

    g_array_index (x_a, gdouble, 0) = v1;
    g_array_index (x_a, gdouble, 1) = v2;
    g_array_index (x_a, gdouble, 2) = v3;

    if (zero)
      g_array_index (x_a, gdouble, i % 3) = 0.0;

    {
      const guint dim = 3;
      GArray *df_a    = _test_ncm_diff_c_d2_N_to_M (pdata, diff, x_a, dim, &_test_ncm_diff_N_to_M_all, w, &err_a);
      GArray *Adf_a   = _test_ncm_diff_N_to_M_d2all (x_a, w);
      gdouble scale   = 0.0;

      /*
       * At a zero coordinate the second derivatives vanish by symmetry; the
       * estimate is measured against the curvature amplitude, the derivatives
       * without their sine and cosine factors. A curvature below 1.0e-4 of f
       * is within the padded cancellation error of the initial step and cannot be
       * known to 10 %.
       */
      {
        const gdouble x1  = g_array_index (x_a, gdouble, 0);
        const gdouble x2  = g_array_index (x_a, gdouble, 1);
        const gdouble x3  = g_array_index (x_a, gdouble, 2);
        const gdouble amp = GSL_MAX (gsl_pow_2 (x2 * w[0]), GSL_MAX (gsl_pow_2 (x1 * w[0]), gsl_pow_2 (w[1])));

        scale = GSL_MAX (amp, 1.0e-4) * exp (fabs (x3 * w[1]));
      }

      for (j = 0; j < x_a->len * dim; j++)
        scale = GSL_MAX (scale, fabs (g_array_index (Adf_a, gdouble, j)));

      for (j = 0; j < x_a->len * dim; j++)
      {
        const gdouble df  = g_array_index (df_a,  gdouble, j);
        const gdouble Adf = g_array_index (Adf_a, gdouble, j);
        const gdouble err = g_array_index (err_a, gdouble, j);

        /*printf ("(% 22.15g % 22.15g % 22.15g) % 22.15g % 22.15g % 22.15g\n", v1, v2, v3, df, Adf, err);*/
        if (!zero && ((err == 0.0) || gsl_isnan (err)) && nerr)
        {
          nerr--;
          g_test_skip ("Unable to estimate error.");
          continue;
        }

        ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);

        /*
         * The error estimate of the zero coordinate must stay informative; the
         * other coordinates have steps of ini_h times their size.
         */
        if (zero && (j / dim == i % 3))
          g_assert_cmpfloat (err, <=, 0.1 * scale);
      }

      g_array_unref (df_a);
      g_array_unref (Adf_a);
      g_array_unref (err_a);
    }
  }

  g_array_unref (x_a);
}

/*
 * A tiny nonzero x gives a step ini_h |x| far below the scale of a function
 * of order one there: the quotients are cancellation noise. The derivative
 * must still come out inside an informative estimate.
 */
void
test_ncm_diff_1_to_1_tiny_x (TestNcmDiff *test, gconstpointer pdata)
{
  typedef gdouble (*Method) (NcmDiff *, const gdouble, NcmDiffFunc1to1, gpointer, gdouble *);

  const Method methods[5] = {
    &ncm_diff_rf_d1_1_to_1, &ncm_diff_rc_d1_1_to_1, &ncm_diff_rc_d2_1_to_1,
    &ncm_diff_sc_d1_1_to_1, &ncm_diff_sc_d2_1_to_1
  };
  const gchar *names[5]             = {"rf_d1", "rc_d1", "rc_d2", "sc_d1", "sc_d2"};
  const NcmDiffFunc1to1 funcs[2]    = {&_test_ncm_diff_exp, &_test_ncm_diff_sin1};
  const NcmDiffFunc1to1 exact[2][5] = {
    {&_test_ncm_diff_dexp, &_test_ncm_diff_dexp, &_test_ncm_diff_d2exp, &_test_ncm_diff_dexp, &_test_ncm_diff_d2exp},
    {&_test_ncm_diff_dsin1, &_test_ncm_diff_dsin1, &_test_ncm_diff_d2sin1, &_test_ncm_diff_dsin1, &_test_ncm_diff_d2sin1}
  };
  const gdouble x0s[3] = {1.0e-4, 1.0e-8, 1.0e-12};
  NcmDiff *diff        = test->diff;
  gdouble w            = 1.0;
  guint m, k, n;

  for (m = 0; m < G_N_ELEMENTS (methods); m++)
  {
    for (k = 0; k < 2; k++)
    {
      for (n = 0; n < 3; n++)
      {
        gdouble err       = 0.0;
        const gdouble df  = methods[m](diff, x0s[n], funcs[k], &w, &err);
        const gdouble Adf = exact[k][m](x0s[n], &w);

        g_test_message ("%s f%u x = %.0e: % .15e exact % .15e err %.2e", names[m], k, x0s[n], df, Adf, err);
        ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
        g_assert_cmpfloat (err, <=, 1.0e-3 * fabs (Adf));
      }
    }
  }
}

static gdouble
_test_ncm_diff_counted (const gdouble x, gpointer userdata)
{
  TestNcmDiffCount *cnt = (TestNcmDiffCount *) userdata;

  cnt->n++;

  return cnt->f (x, &cnt->w);
}

/*
 * The coordinates closest to zero the step formula meets: the step moved up
 * from ini_h |x| must stay finite, and the spectral search must reach the
 * scale of f in a bounded number of evaluations.
 */
void
test_ncm_diff_1_to_1_extreme_x (TestNcmDiff *test, gconstpointer pdata)
{
  typedef gdouble (*Method) (NcmDiff *, const gdouble, NcmDiffFunc1to1, gpointer, gdouble *);

  const Method methods[5] = {
    &ncm_diff_rf_d1_1_to_1, &ncm_diff_rc_d1_1_to_1, &ncm_diff_rc_d2_1_to_1,
    &ncm_diff_sc_d1_1_to_1, &ncm_diff_sc_d2_1_to_1
  };
  const gchar *names[5]             = {"rf_d1", "rc_d1", "rc_d2", "sc_d1", "sc_d2"};
  const gboolean spectral[5]        = {FALSE, FALSE, FALSE, TRUE, TRUE};
  const NcmDiffFunc1to1 funcs[2]    = {&_test_ncm_diff_exp, &_test_ncm_diff_sin1};
  const NcmDiffFunc1to1 exact[2][5] = {
    {&_test_ncm_diff_dexp, &_test_ncm_diff_dexp, &_test_ncm_diff_d2exp, &_test_ncm_diff_dexp, &_test_ncm_diff_d2exp},
    {&_test_ncm_diff_dsin1, &_test_ncm_diff_dsin1, &_test_ncm_diff_d2sin1, &_test_ncm_diff_dsin1, &_test_ncm_diff_d2sin1}
  };
  const gdouble x0s[2] = {1.0e-160, 1.0e-300};
  NcmDiff *diff        = test->diff;
  guint m, k, n;

  for (m = 0; m < G_N_ELEMENTS (methods); m++)
  {
    for (k = 0; k < 2; k++)
    {
      for (n = 0; n < 2; n++)
      {
        TestNcmDiffCount cnt = {funcs[k], 1.0, 0};
        gdouble err          = 0.0;
        const gdouble df     = methods[m](diff, x0s[n], &_test_ncm_diff_counted, &cnt, &err);
        const gdouble Adf    = exact[k][m](x0s[n], &cnt.w);

        g_test_message ("%s f%u x = %.0e: % .15e exact % .15e err %.2e evals %u", names[m], k, x0s[n], df, Adf, err, cnt.n);
        ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
        g_assert_cmpfloat (err, <=, 1.0e-3 * fabs (Adf));

        if (spectral[m])
          g_assert_cmpuint (cnt.n, <, 300);
      }
    }
  }
}

/*
 * Functions whose scale is x itself are fine at a tiny x and have no
 * values on the other side of zero; any larger step must not spoil them.
 */
void
test_ncm_diff_1_to_1_tiny_x_domain (TestNcmDiff *test, gconstpointer pdata)
{
  typedef gdouble (*Method) (NcmDiff *, const gdouble, NcmDiffFunc1to1, gpointer, gdouble *);

  const Method methods[3]           = {&ncm_diff_rf_d1_1_to_1, &ncm_diff_rc_d1_1_to_1, &ncm_diff_rc_d2_1_to_1};
  const NcmDiffFunc1to1 funcs[2]    = {&_test_ncm_diff_log, &_test_ncm_diff_plaw};
  const NcmDiffFunc1to1 exact[2][3] = {
    {&_test_ncm_diff_dlog, &_test_ncm_diff_dlog, &_test_ncm_diff_d2log},
    {&_test_ncm_diff_dplaw, &_test_ncm_diff_dplaw, &_test_ncm_diff_d2plaw}
  };
  const gdouble x0s[2] = {1.0e-6, 1.0e-10};
  gdouble w[2]         = {1.0, 0.5};
  NcmDiff *diff        = test->diff;
  guint m, k, n;

  for (m = 0; m < 3; m++)
  {
    for (k = 0; k < 2; k++)
    {
      for (n = 0; n < 2; n++)
      {
        gdouble err       = 0.0;
        const gdouble df  = methods[m](diff, x0s[n], funcs[k], &w[k], &err);
        const gdouble Adf = exact[k][m](x0s[n], &w[k]);

        ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
        g_assert_cmpfloat (err, <=, 1.0e-3 * fabs (Adf));
      }
    }
  }
}

/* ln (1 + x) evaluated as written: 1 + x rounds, an absolute error of eps / 2. */
static gdouble
_test_ncm_diff_log1p_naive (const gdouble x, gpointer userdata)
{
  return log (1.0 + x);
}

/*
 * ln (1 + x) for x from 1e-10 to 1: its values carry an absolute error of
 * eps / 2, far above eps |f| at small x. With that precision stated every
 * estimate covers the error.
 */
void
test_ncm_diff_1_to_1_func_abs_precision (TestNcmDiff *test, gconstpointer pdata)
{
  typedef gdouble (*Method) (NcmDiff *, const gdouble, NcmDiffFunc1to1, gpointer, gdouble *);

  const Method methods[3] = {&ncm_diff_rf_d1_1_to_1, &ncm_diff_rc_d1_1_to_1, &ncm_diff_rc_d2_1_to_1};
  const guint orders[3]   = {1, 1, 2};
  NcmDiff *diff           = test->diff;
  gdouble prec            = 0.0;
  guint ntests            = 1000;
  guint m, i;

  g_assert_cmpfloat (ncm_diff_get_func_abs_precision (diff), ==, 0.0);
  g_object_set (diff, "func-abs-precision", 0.5 * GSL_DBL_EPSILON, NULL);
  g_object_get (diff, "func-abs-precision", &prec, NULL);
  g_assert_cmpfloat (prec, ==, 0.5 * GSL_DBL_EPSILON);

  for (m = 0; m < G_N_ELEMENTS (methods); m++)
  {
    for (i = 0; i < ntests; i++)
    {
      const gdouble x   = exp (g_test_rand_double_range (log (1.0e-10), 0.0));
      const gdouble Adf = (orders[m] == 1) ? 1.0 / (1.0 + x) : -1.0 / gsl_pow_2 (1.0 + x);
      gdouble err       = 0.0;
      const gdouble df  = methods[m](diff, x, &_test_ncm_diff_log1p_naive, NULL, &err);

      ncm_assert_cmpdouble_e (df, ==, Adf, 0.0, err);
    }
  }

  ncm_diff_set_func_abs_precision (diff, 0.0);
}

/* exp (x1 + 2 x2) at tiny coordinates: H = exp (x1 + 2 x2) [[1, 2], [2, 4]]. */
void
test_ncm_diff_rf_Hessian_N_to_1_tiny_x (TestNcmDiff *test, gconstpointer pdata)
{
  const gdouble pts[3][2] = {
    {
      1.0e-8, 1.0e-12
    }, {
      1.0e-4, 1.0
    }, {
      1.0e-12, 0.0
    }
  };
  NcmDiff *diff = test->diff;
  GArray *x_a   = g_array_new (FALSE, FALSE, sizeof (gdouble));
  guint i, j;

  g_array_set_size (x_a, 2);

  for (i = 0; i < 3; i++)
  {
    const gdouble e    = exp (pts[i][0] + 2.0 * pts[i][1]);
    const gdouble H[4] = {e, 2.0 * e, 2.0 * e, 4.0 * e};
    GArray *err_a      = NULL;
    GArray *df_a;

    g_array_index (x_a, gdouble, 0) = pts[i][0];
    g_array_index (x_a, gdouble, 1) = pts[i][1];

    df_a = _test_ncm_diff_Hessian_N_to_1 (pdata, diff, x_a, &_test_ncm_diff_exp12, NULL, &err_a);

    for (j = 0; j < 4; j++)
    {
      const gdouble err = g_array_index (err_a, gdouble, j);

      g_test_message ("point %u entry %u: % .15e exact % .15e err %.2e", i, j, g_array_index (df_a, gdouble, j), H[j], err);
      ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, j), ==, H[j], 0.0, err);
      g_assert_cmpfloat (err, <=, 1.0e-3 * H[j]);
    }

    g_array_unref (df_a);
    g_array_unref (err_a);
  }

  g_array_unref (x_a);
}

/*
 * (x1^2 + x2^2) / 1.0e-6 - 36 at the origin: H = [[2.0e6, 0], [0, 2.0e6]]. The quotients of
 * the cross term are exactly zero or rounding noise of the constant, at first steps that are
 * powers of two (the default 2^-6.5) and at steps that are not. The cross entry must be zero
 * within its error, and the error at most 1.0e-3 of the diagonal (measured: 4.0e-5 with the
 * dual series, at ini-h 2^-6.5 1.0e-3).
 */
void
test_ncm_diff_rf_Hessian_N_to_1_zero_cross (TestNcmDiff *test, gconstpointer pdata)
{
  const gdouble ini_h[4] = {ncm_diff_get_ini_h (test->diff), 0x1.6a09e667f3bcdp-7 * 1.0e-3, 1.1e-5, 1.3e-5};
  NcmDiff *diff          = test->diff;
  GArray *x_a            = g_array_new (FALSE, TRUE, sizeof (gdouble));
  guint i;

  g_array_set_size (x_a, 2);

  for (i = 0; i < 4; i++)
  {
    GArray *err_a = NULL;
    GArray *df_a;

    ncm_diff_set_ini_h (diff, ini_h[i]);
    df_a = _test_ncm_diff_Hessian_N_to_1 (pdata, diff, x_a, &_test_ncm_diff_quad_offset, NULL, &err_a);

    g_test_message ("ini-h %.17g: H00 % .15e +- %.2e H01 % .15e +- %.2e", ini_h[i],
                    g_array_index (df_a, gdouble, 0), g_array_index (err_a, gdouble, 0),
                    g_array_index (df_a, gdouble, 1), g_array_index (err_a, gdouble, 1));

    ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, 0), ==, 2.0e6, 0.0, g_array_index (err_a, gdouble, 0));
    ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, 3), ==, 2.0e6, 0.0, g_array_index (err_a, gdouble, 3));
    g_assert_cmpfloat (fabs (g_array_index (df_a, gdouble, 1)), <=, g_array_index (err_a, gdouble, 1));
    g_assert_cmpfloat (g_array_index (err_a, gdouble, 1), <=, 1.0e-3 * 2.0e6);
    g_assert_cmpfloat (g_array_index (df_a, gdouble, 1), ==, g_array_index (df_a, gdouble, 2));

    g_array_unref (df_a);
    g_array_unref (err_a);
  }

  g_array_unref (x_a);
}

static gdouble
_test_ncm_diff_exp_dom (const gdouble x, gpointer userdata)
{
  TestNcmDiffDom *dom = (TestNcmDiffDom *) userdata;

  dom->xmin = GSL_MIN (dom->xmin, x);
  dom->xmax = GSL_MAX (dom->xmax, x);

  return exp (x);
}

static gdouble
_test_ncm_diff_exp12_dom (NcmVector *x, gpointer userdata)
{
  TestNcmDiffDom *dom = (TestNcmDiffDom *) userdata;
  const gdouble x1    = ncm_vector_get (x, 0);

  dom->xmin = GSL_MIN (dom->xmin, x1);
  dom->xmax = GSL_MAX (dom->xmax, x1);

  return exp (x1 + 2.0 * ncm_vector_get (x, 1));
}

/* Sets a one-dimensional domain [lb, ub] on the differentiator. */
static void
_test_ncm_diff_set_domain_1d (NcmDiff *diff, const gdouble lb, const gdouble ub)
{
  NcmVector *lb_v = ncm_vector_new (1);
  NcmVector *ub_v = ncm_vector_new (1);

  ncm_vector_set (lb_v, 0, lb);
  ncm_vector_set (ub_v, 0, ub);
  ncm_diff_set_domain (diff, lb_v, ub_v);

  ncm_vector_free (lb_v);
  ncm_vector_free (ub_v);
}

/*
 * exp on [0, inf) at a tiny x: the central step cannot grow without leaving
 * the domain, so the scheme falls back to a forward difference, with one
 * warning per call unless they are off; the result is informative.
 */
void
test_ncm_diff_domain_half_line (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff        = test->diff;
  const gdouble x0s[2] = {1.0e-8, 1.0e-12};
  TestNcmDiffDom dom   = {GSL_POSINF, GSL_NEGINF};
  gdouble w            = 1.0;
  guint pass, n;

  _test_ncm_diff_set_domain_1d (diff, 0.0, GSL_POSINF);

  for (pass = 0; pass < 2; pass++)
  {
    const gboolean warn = (pass == 0);

    ncm_diff_set_domain_warnings (diff, warn);

    for (n = 0; n < 2; n++)
    {
      gdouble err1 = 0.0, err2 = 0.0, df1, df2;

      if (warn)
        g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff*domain*");

      df1 = ncm_diff_rc_d1_1_to_1 (diff, x0s[n], &_test_ncm_diff_exp_dom, &dom, &err1);

      if (warn)
        g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff*domain*");

      df2 = ncm_diff_rc_d2_1_to_1 (diff, x0s[n], &_test_ncm_diff_exp_dom, &dom, &err2);

      g_test_assert_expected_messages ();
      g_assert_cmpfloat (dom.xmin, >=, 0.0);

      ncm_assert_cmpdouble_e (df1, ==, _test_ncm_diff_dexp (x0s[n], &w), 0.0, err1);
      g_assert_cmpfloat (err1, <=, 1.0e-3 * _test_ncm_diff_dexp (x0s[n], &w));
      ncm_assert_cmpdouble_e (df2, ==, _test_ncm_diff_d2exp (x0s[n], &w), 0.0, err2);
      g_assert_cmpfloat (err2, <=, 1.0e-3 * _test_ncm_diff_d2exp (x0s[n], &w));
    }
  }

  ncm_diff_clear_domain (diff);
}

/* log on [0, inf): its scale is x itself, central stays inside, no fallback. */
void
test_ncm_diff_domain_log (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff        = test->diff;
  const gdouble x0s[2] = {1.0e-6, 1.0e-3};
  gdouble w            = 1.0;
  guint n;

  _test_ncm_diff_set_domain_1d (diff, 0.0, GSL_POSINF);

  for (n = 0; n < 2; n++)
  {
    gdouble err1 = 0.0, err2 = 0.0;
    const gdouble df1 = ncm_diff_rc_d1_1_to_1 (diff, x0s[n], &_test_ncm_diff_log, &w, &err1);
    const gdouble df2 = ncm_diff_rc_d2_1_to_1 (diff, x0s[n], &_test_ncm_diff_log, &w, &err2);

    ncm_assert_cmpdouble_e (df1, ==, _test_ncm_diff_dlog (x0s[n], &w), 0.0, err1);
    g_assert_cmpfloat (err1, <=, 1.0e-3 * fabs (_test_ncm_diff_dlog (x0s[n], &w)));
    ncm_assert_cmpdouble_e (df2, ==, _test_ncm_diff_d2log (x0s[n], &w), 0.0, err2);
    g_assert_cmpfloat (err2, <=, 1.0e-3 * fabs (_test_ncm_diff_d2log (x0s[n], &w)));
  }

  ncm_diff_clear_domain (diff);
}

/*
 * exp on [1, 2]: near the lower edge the fallback is forward, near the upper
 * one backward, in the middle central stays central and nothing is warned.
 */
void
test_ncm_diff_domain_interval (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff        = test->diff;
  const gdouble x0s[3] = {1.0 + 1.0e-8, 2.0 - 1.0e-8, 1.5};
  TestNcmDiffDom dom   = {GSL_POSINF, GSL_NEGINF};
  gdouble w            = 1.0;
  guint n;

  _test_ncm_diff_set_domain_1d (diff, 1.0, 2.0);

  for (n = 0; n < 3; n++)
  {
    const gboolean edge = (n < 2);
    gdouble err1        = 0.0, err2 = 0.0, df1, df2;

    if (edge)
      g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, (n == 0) ? "*NcmDiff*domain*forward*" : "*NcmDiff*domain*backward*");

    df1 = ncm_diff_rc_d1_1_to_1 (diff, x0s[n], &_test_ncm_diff_exp_dom, &dom, &err1);

    if (edge)
      g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, (n == 0) ? "*NcmDiff*domain*forward*" : "*NcmDiff*domain*backward*");

    df2 = ncm_diff_rc_d2_1_to_1 (diff, x0s[n], &_test_ncm_diff_exp_dom, &dom, &err2);

    g_test_assert_expected_messages ();
    g_assert_cmpfloat (dom.xmin, >=, 1.0);
    g_assert_cmpfloat (dom.xmax, <=, 2.0);

    ncm_assert_cmpdouble_e (df1, ==, _test_ncm_diff_dexp (x0s[n], &w), 0.0, err1);
    g_assert_cmpfloat (err1, <=, 1.0e-3 * _test_ncm_diff_dexp (x0s[n], &w));
    ncm_assert_cmpdouble_e (df2, ==, _test_ncm_diff_d2exp (x0s[n], &w), 0.0, err2);
    g_assert_cmpfloat (err2, <=, 1.0e-3 * _test_ncm_diff_d2exp (x0s[n], &w));
  }

  ncm_diff_clear_domain (diff);
}

/* Both points of a one-sided second difference must stay in the domain. */
void
test_ncm_diff_domain_second_step (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  guint dual, side;

  ncm_diff_set_richardson_step (diff, 3.0);
  ncm_diff_set_domain_warnings (diff, FALSE);

  for (dual = 0; dual < 2; dual++)
  {
    ncm_diff_set_dual_series (diff, dual);

    for (side = 0; side < 2; side++)
    {
      const gdouble lo   = side ? -0.01 : 0.0;
      const gdouble hi   = side ? 0.0 : 0.01;
      TestNcmDiffDom dom = {GSL_POSINF, GSL_NEGINF};
      gdouble err, value;

      _test_ncm_diff_set_domain_1d (diff, lo, hi);
      value = ncm_diff_rc_d2_1_to_1 (diff, 0.0, &_test_ncm_diff_exp_dom, &dom, &err);
      g_assert_cmpfloat (dom.xmin, >=, lo);
      g_assert_cmpfloat (dom.xmax, <=, hi);
      ncm_assert_cmpdouble_e (value, ==, 1.0, 0.0, err);
    }
  }

  ncm_diff_clear_domain (diff);
}

/*
 * exp on [0, 1] at x = 1e-12: no symmetric window fits, the spectral call
 * falls back to Richardson, which falls back to a forward difference; both
 * are warned about, nothing with domain-warnings off.
 */
void
test_ncm_diff_domain_spectral_fallback (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff      = test->diff;
  const gdouble x0   = 1.0e-12;
  TestNcmDiffDom dom = {GSL_POSINF, GSL_NEGINF};
  guint pass;

  _test_ncm_diff_set_domain_1d (diff, 0.0, 1.0);

  for (pass = 0; pass < 2; pass++)
  {
    const gboolean warn = (pass == 0);
    gdouble err         = 0.0;
    gdouble df;

    ncm_diff_set_domain_warnings (diff, warn);

    if (warn)
    {
      g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff*spectral*Richardson*");
      g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff*domain*");
    }

    df = ncm_diff_sc_d1_1_to_1 (diff, x0, &_test_ncm_diff_exp_dom, &dom, &err);
    g_test_assert_expected_messages ();

    g_assert_cmpfloat (dom.xmin, >=, 0.0);
    g_assert_cmpfloat (dom.xmax, <=, 1.0);
    ncm_assert_cmpdouble_e (df, ==, exp (x0), 0.0, err);
    g_assert_cmpfloat (err, <=, 1.0e-3);
  }

  ncm_diff_clear_domain (diff);
}

/*
 * exp (x1 + 2 x2) with x1 on [0, inf) at x1 = 1e-8: only the diagonal along
 * x1 is central and falls back, one warning; the cross term is forward.
 */
void
test_ncm_diff_domain_Hessian (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff      = test->diff;
  NcmVector *lb_v    = ncm_vector_new (2);
  NcmVector *ub_v    = ncm_vector_new (2);
  GArray *x_a        = g_array_new (FALSE, FALSE, sizeof (gdouble));
  const gdouble e    = exp (1.0e-8 + 2.0);
  const gdouble H[4] = {e, 2.0 * e, 2.0 * e, 4.0 * e};
  TestNcmDiffDom dom = {GSL_POSINF, GSL_NEGINF};
  GArray *err_a      = NULL;
  GArray *df_a;
  guint j;

  ncm_vector_set (lb_v, 0, 0.0);
  ncm_vector_set (lb_v, 1, GSL_NEGINF);
  ncm_vector_set (ub_v, 0, GSL_POSINF);
  ncm_vector_set (ub_v, 1, GSL_POSINF);
  ncm_diff_set_domain (diff, lb_v, ub_v);

  g_array_set_size (x_a, 2);
  g_array_index (x_a, gdouble, 0) = 1.0e-8;
  g_array_index (x_a, gdouble, 1) = 1.0;

  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff*domain*");
  df_a = ncm_diff_rf_Hessian_N_to_1 (diff, x_a, &_test_ncm_diff_exp12_dom, &dom, &err_a);
  g_test_assert_expected_messages ();
  g_assert_cmpfloat (dom.xmin, >=, 0.0);

  for (j = 0; j < 4; j++)
  {
    const gdouble err = g_array_index (err_a, gdouble, j);

    ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, j), ==, H[j], 0.0, err);
    g_assert_cmpfloat (err, <=, 1.0e-3 * H[j]);
  }

  ncm_diff_clear_domain (diff);
  g_array_unref (df_a);
  g_array_unref (err_a);
  g_array_unref (x_a);
  ncm_vector_free (lb_v);
  ncm_vector_free (ub_v);
}

/*
 * exp (x1 + 2 x2) with x1 on (-inf, 0] at x1 = -1e-8: the diagonal along x1
 * falls back from central to backward and the cross term from forward to
 * backward, two warnings; no point has x1 > 0.
 */
void
test_ncm_diff_domain_Hessian_upper (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff      = test->diff;
  NcmVector *lb_v    = ncm_vector_new (2);
  NcmVector *ub_v    = ncm_vector_new (2);
  GArray *x_a        = g_array_new (FALSE, FALSE, sizeof (gdouble));
  const gdouble e    = exp (-1.0e-8 + 2.0);
  const gdouble H[4] = {e, 2.0 * e, 2.0 * e, 4.0 * e};
  TestNcmDiffDom dom = {GSL_POSINF, GSL_NEGINF};
  GArray *err_a      = NULL;
  GArray *df_a;
  guint j;

  ncm_vector_set (lb_v, 0, GSL_NEGINF);
  ncm_vector_set (lb_v, 1, GSL_NEGINF);
  ncm_vector_set (ub_v, 0, 0.0);
  ncm_vector_set (ub_v, 1, GSL_POSINF);
  ncm_diff_set_domain (diff, lb_v, ub_v);

  g_array_set_size (x_a, 2);
  g_array_index (x_a, gdouble, 0) = -1.0e-8;
  g_array_index (x_a, gdouble, 1) = 1.0;

  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff*domain*central*backward*");
  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff*domain*forward*backward*");
  df_a = ncm_diff_rf_Hessian_N_to_1 (diff, x_a, &_test_ncm_diff_exp12_dom, &dom, &err_a);
  g_test_assert_expected_messages ();
  g_assert_cmpfloat (dom.xmax, <=, 0.0);

  for (j = 0; j < 4; j++)
  {
    const gdouble err = g_array_index (err_a, gdouble, j);

    ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, j), ==, H[j], 0.0, err);
    g_assert_cmpfloat (err, <=, 1.0e-3 * H[j]);
  }

  ncm_diff_clear_domain (diff);
  g_array_unref (df_a);
  g_array_unref (err_a);
  g_array_unref (x_a);
  ncm_vector_free (lb_v);
  ncm_vector_free (ub_v);
}

/* The half-line case with the dual-series scheme: same fallback, same bounds. */
void
test_ncm_diff_domain_dual (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff      = test->diff;
  TestNcmDiffDom dom = {GSL_POSINF, GSL_NEGINF};
  const gdouble x0   = 1.0e-8;
  gdouble w          = 1.0;
  gdouble err1       = 0.0, err2 = 0.0, df1, df2;

  ncm_diff_set_dual_series (diff, TRUE);
  _test_ncm_diff_set_domain_1d (diff, 0.0, GSL_POSINF);

  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff*domain*");
  df1 = ncm_diff_rc_d1_1_to_1 (diff, x0, &_test_ncm_diff_exp_dom, &dom, &err1);
  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff*domain*");
  df2 = ncm_diff_rc_d2_1_to_1 (diff, x0, &_test_ncm_diff_exp_dom, &dom, &err2);
  g_test_assert_expected_messages ();

  g_assert_cmpfloat (dom.xmin, >=, 0.0);
  ncm_assert_cmpdouble_e (df1, ==, _test_ncm_diff_dexp (x0, &w), 0.0, err1);
  g_assert_cmpfloat (err1, <=, 1.0e-3 * _test_ncm_diff_dexp (x0, &w));
  ncm_assert_cmpdouble_e (df2, ==, _test_ncm_diff_d2exp (x0, &w), 0.0, err2);
  g_assert_cmpfloat (err2, <=, 1.0e-3 * _test_ncm_diff_d2exp (x0, &w));

  ncm_diff_set_dual_series (diff, FALSE);
  ncm_diff_clear_domain (diff);
}

/* A domain too narrow for any useful step is an error, not a warning. */
void
test_ncm_diff_domain_narrow (TestNcmDiff *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/diff/domain/narrow/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*NcmDiff*domain*");
}

void
test_ncm_diff_domain_narrow_subprocess (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble w     = 1.0;
  gdouble err   = 0.0;

  _test_ncm_diff_set_domain_1d (diff, 1.0, 1.0 + 1.0e-13);
  ncm_diff_rc_d1_1_to_1 (diff, 1.0 + 5.0e-14, &_test_ncm_diff_exp, &w, &err);
}

/* The offsets u_i = (x_i - x0_i) / s_i of an evaluation, recorded in umax. */
static void
_test_ncm_diff_scaled_u (NcmVector *x, TestNcmDiffScaled *sc, gdouble *u)
{
  guint i;

  for (i = 0; i < 2; i++)
  {
    u[i]        = (ncm_vector_get (x, i) - sc->x0[i]) / sc->s[i];
    sc->umax[i] = GSL_MAX (sc->umax[i], fabs (u[i]));
  }
}

/* exp (u1 + u2 / 2): gradient (1 / s1, 1 / (2 s2)), Hessian [[1 / s1^2, 1 / (2 s1 s2)], [., 1 / (4 s2^2)]] at u = 0. */
static gdouble
_test_ncm_diff_scaled_N_to_1 (NcmVector *x, gpointer userdata)
{
  gdouble u[2];

  _test_ncm_diff_scaled_u (x, (TestNcmDiffScaled *) userdata, u);

  return exp (u[0] + 0.5 * u[1]);
}

/*
 * (exp (u1 + u2 / 2), sin (u1 - u2 + 1)): at u = 0 the second component has the first
 * derivatives (cos (1) / s1, -cos (1) / s2) and the second derivatives -sin (1) / s_i^2.
 */
static void
_test_ncm_diff_scaled_N_to_M (NcmVector *x, NcmVector *y, gpointer userdata)
{
  gdouble u[2];

  _test_ncm_diff_scaled_u (x, (TestNcmDiffScaled *) userdata, u);

  ncm_vector_set (y, 0, exp (u[0] + 0.5 * u[1]));
  ncm_vector_set (y, 1, sin (u[0] - u[1] + 1.0));
}

/*
 * The seven scaled functions at points whose coordinates say nothing about the scale of f:
 * a large coordinate with a small scale, a zero coordinate, |x| / s = 1.0e10, and a tiny
 * coordinate. Every derivative must be inside its error estimate, the estimate at most
 * max_err of the derivative, and the largest offset of each coordinate between the initial
 * step ini-h s and the move-up guard rs^3 ini-h s. The bounds max_err are the largest
 * estimates measured, with the single ladder: 4.8e-4, 1.1e-1 (the offsets of the second
 * point are multiples of 1.9e-6, the spacing of the doubles at 1.0e7 over s) and 4.8e-4,
 * all three of the Hessian. The functions are numbered: 0 rf_d1_N_to_1, 1 rc_d1_N_to_1,
 * 2 rc_d2_N_to_1, 3 rf_Hessian_N_to_1, 4 rf_d1_N_to_M, 5 rc_d1_N_to_M, 6 rc_d2_N_to_M.
 */
void
test_ncm_diff_scaled_all (TestNcmDiff *test, gconstpointer pdata)
{
  TestNcmDiffScaled cases[3] = {
    {
      {
        150.0, 0.0
      }, {
        1.0e-3, 2.0
      }, {
        0.0, 0.0
      }
    },
    {
      {
        1.0e7, 1.0e7
      }, {
        1.0e-3, 1.0e-3
      }, {
        0.0, 0.0
      }
    },
    {
      {
        -3.0e-9, 4.0e5
      }, {
        1.0e-12, 10.0
      }, {
        0.0, 0.0
      }
    },
  };
  const gdouble max_err[3] = {1.0e-3, 5.0e-1, 1.0e-3};
  NcmDiff *diff            = test->diff;
  const gdouble ini_h      = ncm_diff_get_ini_h (diff);
  const gdouble guard      = ini_h * gsl_pow_3 (ncm_diff_get_richardson_step (diff));
  GArray *x_a              = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *scale_a          = g_array_new (FALSE, FALSE, sizeof (gdouble));
  guint c, i, m;

  g_array_set_size (x_a, 2);
  g_array_set_size (scale_a, 2);

  for (c = 0; c < 3; c++)
  {
    TestNcmDiffScaled *sc    = &cases[c];
    const gdouble s1         = sc->s[0];
    const gdouble s2         = sc->s[1];
    const gdouble grad[2]    = {1.0 / s1, 0.5 / s2};
    const gdouble d2[2]      = {1.0 / (s1 * s1), 0.25 / (s2 * s2)};
    const gdouble hess[4]    = {1.0 / (s1 * s1), 0.5 / (s1 * s2), 0.5 / (s1 * s2), 0.25 / (s2 * s2)};
    const gdouble jac[4]     = {1.0 / s1, cos (1.0) / s1, 0.5 / s2, -cos (1.0) / s2};
    const gdouble jac2[4]    = {1.0 / (s1 * s1), -sin (1.0) / (s1 * s1), 0.25 / (s2 * s2), -sin (1.0) / (s2 * s2)};
    const gdouble *exacts[7] = {grad, grad, d2, hess, jac, jac, jac2};

    for (i = 0; i < 2; i++)
    {
      g_array_index (x_a, gdouble, i)     = sc->x0[i];
      g_array_index (scale_a, gdouble, i) = sc->s[i];
    }

    for (m = 0; m < 7; m++)
    {
      const gdouble *exact = exacts[m];
      const guint n        = (m < 3) ? 2 : 4;
      GArray *err_a        = NULL;
      GArray *df_a         = NULL;

      sc->umax[0] = 0.0;
      sc->umax[1] = 0.0;

      switch (m)
      {
        case 0:
          df_a = ncm_diff_rf_d1_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, sc, &err_a);
          break;
        case 1:
          df_a = ncm_diff_rc_d1_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, sc, &err_a);
          break;
        case 2:
          df_a = ncm_diff_rc_d2_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, sc, &err_a);
          break;
        case 3:
          df_a = ncm_diff_rf_Hessian_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, sc, &err_a);
          break;
        case 4:
          df_a = ncm_diff_rf_d1_N_to_M_scaled (diff, x_a, scale_a, 2, &_test_ncm_diff_scaled_N_to_M, sc, &err_a);
          break;
        case 5:
          df_a = ncm_diff_rc_d1_N_to_M_scaled (diff, x_a, scale_a, 2, &_test_ncm_diff_scaled_N_to_M, sc, &err_a);
          break;
        default:
          df_a = ncm_diff_rc_d2_N_to_M_scaled (diff, x_a, scale_a, 2, &_test_ncm_diff_scaled_N_to_M, sc, &err_a);
          break;
      }

      g_assert_cmpuint (df_a->len, ==, n);
      g_assert_cmpuint (err_a->len, ==, n);

      for (i = 0; i < n; i++)
      {
        const gdouble err = g_array_index (err_a, gdouble, i);

        g_test_message ("case %u function %u entry %u: % .15e exact % .15e err %.2e", c, m, i, g_array_index (df_a, gdouble, i), exact[i], err);
        ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, i), ==, exact[i], 0.0, err);
        g_assert_cmpfloat (err, <=, max_err[c] * fabs (exact[i]));
      }

      for (i = 0; i < 2; i++)
      {
        g_assert_cmpfloat (sc->umax[i], >=, 0.99 * ini_h);
        g_assert_cmpfloat (sc->umax[i], <=, 1.01 * guard);
      }

      g_array_unref (df_a);
      g_array_unref (err_a);
    }
  }

  g_array_unref (x_a);
  g_array_unref (scale_a);
}

/*
 * The domain keeps the units of the coordinates when scales are given: with the domain
 * x0 -+ 0.02 s, inside the move-up guard 0.088 s, no evaluation leaves it and the
 * Hessian is inside its error estimate.
 */
void
test_ncm_diff_scaled_domain (TestNcmDiff *test, gconstpointer pdata)
{
  TestNcmDiffScaled sc = {
    {
      150.0, 0.0
    }, {
      1.0e-3, 2.0
    }, {
      0.0, 0.0
    }
  };
  const gdouble hess[4] = {1.0e6, 0.25e3, 0.25e3, 0.0625};
  NcmDiff *diff         = test->diff;
  NcmVector *lb         = ncm_vector_new (2);
  NcmVector *ub         = ncm_vector_new (2);
  GArray *x_a           = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *scale_a       = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a         = NULL;
  GArray *df_a;
  guint i;

  g_array_append_vals (x_a, sc.x0, 2);
  g_array_append_vals (scale_a, sc.s, 2);

  for (i = 0; i < 2; i++)
  {
    ncm_vector_set (lb, i, sc.x0[i] - 0.02 * sc.s[i]);
    ncm_vector_set (ub, i, sc.x0[i] + 0.02 * sc.s[i]);
  }

  ncm_diff_set_domain (diff, lb, ub);
  ncm_diff_set_domain_warnings (diff, FALSE);

  df_a = ncm_diff_rf_Hessian_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, &sc, &err_a);

  for (i = 0; i < 4; i++)
    ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, i), ==, hess[i], 0.0, g_array_index (err_a, gdouble, i));

  for (i = 0; i < 2; i++)
  {
    g_assert_cmpfloat (sc.umax[i], >, 0.0);
    g_assert_cmpfloat (sc.umax[i], <=, 0.02);
  }

  ncm_diff_clear_domain (diff);
  g_array_unref (df_a);
  g_array_unref (err_a);
  g_array_unref (x_a);
  g_array_unref (scale_a);
  ncm_vector_free (lb);
  ncm_vector_free (ub);
}

/*
 * The five scaled spectral functions at the points of /ncm/diff/scaled/all. Every
 * derivative must be inside its error estimate, the estimate at most max_err of the
 * derivative, and the largest offset of each coordinate between the initial half-width
 * ini-h s and the largest window spectral-window s. The functions are numbered:
 * 0 sc_d1_N_to_1, 1 sc_d2_N_to_1, 2 sc_Hessian_N_to_1, 3 sc_d1_N_to_M, 4 sc_d2_N_to_M.
 * The bounds max_err are per point and per kind: first derivatives, second derivatives
 * along one coordinate, Hessian. The largest estimates measured are 3.2e-7, 5.5e-5 and
 * 2.7e-5 at the first point, 1.2e-2, 1.7 and 3.9e-2 at the second, and 2.3e-7, 3.0e-5
 * and 4.1e-6 at the third. At the second point the offsets are multiples of 1.9e-6, the
 * spacing of the doubles at 1.0e7 over s, and the estimate of a second derivative along
 * one coordinate is larger than the derivative. Without the rounding of the points in
 * the noise estimate of NcmSpectralDiff2D the Hessian there is 0 with an estimate of
 * 0.09 of the exact entry.
 */
void
test_ncm_diff_scaled_spectral (TestNcmDiff *test, gconstpointer pdata)
{
  TestNcmDiffScaled cases[3] = {
    {
      {
        150.0, 0.0
      }, {
        1.0e-3, 2.0
      }, {
        0.0, 0.0
      }
    },
    {
      {
        1.0e7, 1.0e7
      }, {
        1.0e-3, 1.0e-3
      }, {
        0.0, 0.0
      }
    },
    {
      {
        -3.0e-9, 4.0e5
      }, {
        1.0e-12, 10.0
      }, {
        0.0, 0.0
      }
    },
  };
  const gdouble max_err[3][3] = {
    {
      1.0e-6, 2.0e-4, 1.0e-4
    }, {
      5.0e-2, 5.0, 2.0e-1
    }, {
      1.0e-6, 1.0e-4, 2.0e-5
    }
  };
  const guint kind[5]  = {0, 1, 2, 0, 1};
  NcmDiff *diff        = test->diff;
  const gdouble ini_h  = ncm_diff_get_ini_h (diff);
  const gdouble window = ncm_diff_get_spectral_window (diff);
  GArray *x_a          = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *scale_a      = g_array_new (FALSE, FALSE, sizeof (gdouble));
  guint c, i, m;

  g_array_set_size (x_a, 2);
  g_array_set_size (scale_a, 2);

  for (c = 0; c < 3; c++)
  {
    TestNcmDiffScaled *sc    = &cases[c];
    const gdouble s1         = sc->s[0];
    const gdouble s2         = sc->s[1];
    const gdouble grad[2]    = {1.0 / s1, 0.5 / s2};
    const gdouble d2[2]      = {1.0 / (s1 * s1), 0.25 / (s2 * s2)};
    const gdouble hess[4]    = {1.0 / (s1 * s1), 0.5 / (s1 * s2), 0.5 / (s1 * s2), 0.25 / (s2 * s2)};
    const gdouble jac[4]     = {1.0 / s1, cos (1.0) / s1, 0.5 / s2, -cos (1.0) / s2};
    const gdouble jac2[4]    = {1.0 / (s1 * s1), -sin (1.0) / (s1 * s1), 0.25 / (s2 * s2), -sin (1.0) / (s2 * s2)};
    const gdouble *exacts[5] = {grad, d2, hess, jac, jac2};

    for (i = 0; i < 2; i++)
    {
      g_array_index (x_a, gdouble, i)     = sc->x0[i];
      g_array_index (scale_a, gdouble, i) = sc->s[i];
    }

    for (m = 0; m < 5; m++)
    {
      const gdouble *exact = exacts[m];
      const guint n        = (m < 2) ? 2 : 4;
      GArray *err_a        = NULL;
      GArray *df_a         = NULL;

      sc->umax[0] = 0.0;
      sc->umax[1] = 0.0;

      switch (m)
      {
        case 0:
          df_a = ncm_diff_sc_d1_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, sc, &err_a);
          break;
        case 1:
          df_a = ncm_diff_sc_d2_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, sc, &err_a);
          break;
        case 2:
          df_a = ncm_diff_sc_Hessian_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, sc, &err_a);
          break;
        case 3:
          df_a = ncm_diff_sc_d1_N_to_M_scaled (diff, x_a, scale_a, 2, &_test_ncm_diff_scaled_N_to_M, sc, &err_a);
          break;
        default:
          df_a = ncm_diff_sc_d2_N_to_M_scaled (diff, x_a, scale_a, 2, &_test_ncm_diff_scaled_N_to_M, sc, &err_a);
          break;
      }

      g_assert_cmpuint (df_a->len, ==, n);
      g_assert_cmpuint (err_a->len, ==, n);

      for (i = 0; i < n; i++)
      {
        const gdouble err = g_array_index (err_a, gdouble, i);

        g_test_message ("case %u function %u entry %u: % .15e exact % .15e err %.2e", c, m, i, g_array_index (df_a, gdouble, i), exact[i], err);
        ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, i), ==, exact[i], 0.0, err);
        g_assert_cmpfloat (err, <=, max_err[c][kind[m]] * fabs (exact[i]));
      }

      for (i = 0; i < 2; i++)
      {
        g_assert_cmpfloat (sc->umax[i], >=, 0.99 * ini_h);
        g_assert_cmpfloat (sc->umax[i], <=, 1.01 * window);
      }

      g_array_unref (df_a);
      g_array_unref (err_a);
    }
  }

  g_array_unref (x_a);
  g_array_unref (scale_a);
}

/* exp (0.3 x0 - 0.2 x1) + x1 x2^2 + sin (x0 x2); n_eval counts the evaluations. */
static gdouble
_test_ncm_diff_sc_Hessian_f (NcmVector *x, gpointer userdata)
{
  guint *n_eval    = (guint *) userdata;
  const gdouble x0 = ncm_vector_get (x, 0);
  const gdouble x1 = ncm_vector_get (x, 1);
  const gdouble x2 = ncm_vector_get (x, 2);

  n_eval[0]++;

  return exp (0.3 * x0 - 0.2 * x1) + x1 * x2 * x2 + sin (x0 * x2);
}

/*
 * The spectral Hessian of a function of three variables is inside its error estimates,
 * symmetric, and with NcmDiff:spectral-reltol 1.0e-4 takes fewer evaluations and has
 * estimates within ten times the tolerance.
 */
void
test_ncm_diff_sc_Hessian (TestNcmDiff *test, gconstpointer pdata)
{
  const gdouble p[3]    = {0.4, -0.7, 1.3};
  const gdouble e       = exp (0.3 * p[0] - 0.2 * p[1]);
  const gdouble s       = sin (p[0] * p[2]);
  const gdouble c       = cos (p[0] * p[2]);
  const gdouble hess[9] = {
    0.09 * e - p[2] * p[2] * s, -0.06 * e, c - p[0] * p[2] * s,
    -0.06 * e, 0.04 * e, 2.0 * p[2],
    c - p[0] * p[2] * s, 2.0 * p[2], 2.0 * p[1] - p[0] * p[0] * s
  };
  const gdouble reltol[2] = {0.0, 1.0e-4};
  NcmDiff *diff           = test->diff;
  GArray *x_a             = g_array_new (FALSE, FALSE, sizeof (gdouble));
  guint n_eval[2]         = {0, 0};
  gdouble max_err[2]      = {0.0, 0.0};
  guint r, i, j;

  g_array_append_vals (x_a, p, 3);

  g_assert_cmpfloat (ncm_diff_get_spectral_reltol (diff), ==, 0.0);

  for (r = 0; r < 2; r++)
  {
    GArray *err_a = NULL;
    GArray *df_a;

    ncm_diff_set_spectral_reltol (diff, reltol[r]);
    g_assert_cmpfloat (ncm_diff_get_spectral_reltol (diff), ==, reltol[r]);

    df_a = ncm_diff_sc_Hessian_N_to_1 (diff, x_a, &_test_ncm_diff_sc_Hessian_f, &n_eval[r], &err_a);

    g_assert_cmpuint (df_a->len, ==, 9);
    g_assert_cmpuint (err_a->len, ==, 9);

    for (i = 0; i < 3; i++)
    {
      for (j = 0; j < 3; j++)
      {
        const gdouble H_ij = g_array_index (df_a, gdouble, i * 3 + j);
        const gdouble E_ij = g_array_index (err_a, gdouble, i * 3 + j);
        const gdouble S_ij = sqrt (fabs (hess[i * 3 + i] * hess[j * 3 + j]));

        g_test_message ("reltol %g entry %u %u: % .15e exact % .15e err %.2e", reltol[r], i, j, H_ij, hess[i * 3 + j], E_ij);
        ncm_assert_cmpdouble_e (H_ij, ==, hess[i * 3 + j], 0.0, E_ij);
        g_assert_cmpfloat (H_ij, ==, g_array_index (df_a, gdouble, j * 3 + i));

        max_err[r] = GSL_MAX (max_err[r], E_ij / S_ij);
      }
    }

    g_array_unref (df_a);
    g_array_unref (err_a);
  }

  /* The property is read back, and the errors are optional. */
  {
    gdouble spectral_reltol = 0.0;
    GArray *df_a;

    g_object_get (diff, "spectral-reltol", &spectral_reltol, NULL);
    g_assert_cmpfloat (spectral_reltol, ==, reltol[1]);

    df_a = ncm_diff_sc_Hessian_N_to_1 (diff, x_a, &_test_ncm_diff_sc_Hessian_f, &n_eval[1], NULL);
    g_assert_cmpuint (df_a->len, ==, 9);
    g_array_unref (df_a);
  }

  /* Measured: estimates 5.5e-10 and 4.1e-5 of sqrt (|H_ii H_jj|), 1220 and 516 evaluations. */
  g_assert_cmpfloat (max_err[0], <, 1.0e-8);
  g_assert_cmpfloat (max_err[1], <, 1.0e-3);
  g_assert_cmpuint (n_eval[1], <, n_eval[0]);

  ncm_diff_set_spectral_reltol (diff, 0.0);
  g_array_unref (x_a);
}

/* The function _test_ncm_diff_exp of the first coordinate. */
static gdouble
_test_ncm_diff_exp_x0 (NcmVector *x, gpointer userdata)
{
  return _test_ncm_diff_exp (ncm_vector_get (x, 0), userdata);
}

/* For one variable the spectral Hessian is the spectral second derivative. */
void
test_ncm_diff_sc_Hessian_one (TestNcmDiff *test, gconstpointer pdata)
{
  NcmDiff *diff = test->diff;
  gdouble w     = 1.0;
  GArray *x_a   = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a = NULL;
  GArray *df_a;
  gdouble d2, err;

  g_array_set_size (x_a, 1);
  g_array_index (x_a, gdouble, 0) = 0.3;

  df_a = ncm_diff_sc_Hessian_N_to_1 (diff, x_a, &_test_ncm_diff_exp_x0, &w, &err_a);
  d2   = ncm_diff_sc_d2_1_to_1 (diff, 0.3, &_test_ncm_diff_exp, &w, &err);

  g_assert_cmpuint (df_a->len, ==, 1);
  g_assert_cmpuint (err_a->len, ==, 1);
  g_assert_cmpfloat (g_array_index (df_a, gdouble, 0), ==, d2);
  g_assert_cmpfloat (g_array_index (err_a, gdouble, 0), ==, err);
  ncm_assert_cmpdouble_e (d2, ==, exp (0.3), 0.0, err);

  g_array_unref (df_a);
  g_array_unref (err_a);
  g_array_unref (x_a);
}

/*
 * With the domain x0 -+ 0.02 s the boxes of the spectral Hessian have half-widths of at
 * most half the room, 0.01 s: no evaluation is farther from the point, and the Hessian is
 * inside its error estimate.
 */
void
test_ncm_diff_sc_Hessian_domain (TestNcmDiff *test, gconstpointer pdata)
{
  TestNcmDiffScaled sc = {
    {
      150.0, 0.0
    }, {
      1.0e-3, 2.0
    }, {
      0.0, 0.0
    }
  };
  const gdouble hess[4] = {1.0e6, 0.25e3, 0.25e3, 0.0625};
  NcmDiff *diff         = test->diff;
  NcmVector *lb         = ncm_vector_new (2);
  NcmVector *ub         = ncm_vector_new (2);
  GArray *x_a           = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *scale_a       = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a         = NULL;
  GArray *df_a;
  guint i;

  g_array_append_vals (x_a, sc.x0, 2);
  g_array_append_vals (scale_a, sc.s, 2);

  for (i = 0; i < 2; i++)
  {
    ncm_vector_set (lb, i, sc.x0[i] - 0.02 * sc.s[i]);
    ncm_vector_set (ub, i, sc.x0[i] + 0.02 * sc.s[i]);
  }

  ncm_diff_set_domain (diff, lb, ub);

  df_a = ncm_diff_sc_Hessian_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, &sc, &err_a);

  for (i = 0; i < 4; i++)
  {
    ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, i), ==, hess[i], 0.0, g_array_index (err_a, gdouble, i));
  }

  for (i = 0; i < 2; i++)
  {
    g_assert_cmpfloat (sc.umax[i], >, 0.0);
    g_assert_cmpfloat (sc.umax[i], <=, 0.01 * (1.0 + 1.0e-6));
  }

  ncm_diff_clear_domain (diff);
  g_array_unref (df_a);
  g_array_unref (err_a);
  g_array_unref (x_a);
  g_array_unref (scale_a);
  ncm_vector_free (lb);
  ncm_vector_free (ub);
}

/* x0^2 + x1^2 plus a deterministic function of the point of absolute value at most 1.0e-3. */
static gdouble
_test_ncm_diff_rough (NcmVector *x, gpointer userdata)
{
  const gdouble x0 = ncm_vector_get (x, 0);
  const gdouble x1 = ncm_vector_get (x, 1);
  const gdouble h  = sin (12.9898e3 * x0 + 78.233e3 * x1 + 0.5) * 43758.5453;

  return x0 * x0 + x1 * x1 + 1.0e-3 * (2.0 * (h - floor (h)) - 1.0);
}

/*
 * Values with an error of 1.0e-3 that NcmDiff:func-abs-precision does not state leave
 * the changes between levels above the noise estimates on every box: the
 * NcmSpectralDiff2D of the pair ends unresolved, and the call warns, naming the pair, and
 * returns the Richardson Hessian.
 */
void
test_ncm_diff_sc_Hessian_unresolved (TestNcmDiff *test, gconstpointer pdata)
{
  const gdouble p[2] = {1.0, 0.5};
  NcmDiff *diff      = test->diff;
  GArray *x_a        = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a      = NULL;
  GArray *err_rf_a   = NULL;
  GArray *df_a, *df_rf_a;
  guint i;

  g_array_append_vals (x_a, p, 2);

  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff: no spectral Hessian, coordinates 0 and 1*falling back to the Richardson Hessian*");
  df_a = ncm_diff_sc_Hessian_N_to_1 (diff, x_a, &_test_ncm_diff_rough, NULL, &err_a);
  g_test_assert_expected_messages ();

  df_rf_a = ncm_diff_rf_Hessian_N_to_1 (diff, x_a, &_test_ncm_diff_rough, NULL, &err_rf_a);

  g_assert_cmpuint (df_a->len, ==, 4);

  for (i = 0; i < 4; i++)
  {
    g_assert_cmpfloat (g_array_index (df_a, gdouble, i), ==, g_array_index (df_rf_a, gdouble, i));
    g_assert_cmpfloat (g_array_index (err_a, gdouble, i), ==, g_array_index (err_rf_a, gdouble, i));
  }

  g_array_unref (df_a);
  g_array_unref (err_a);
  g_array_unref (df_rf_a);
  g_array_unref (err_rf_a);
  g_array_unref (x_a);
}

/*
 * A point on an edge of the domain has no box: the call warns and returns the Richardson
 * Hessian, which takes one-sided steps there.
 */
void
test_ncm_diff_sc_Hessian_edge (TestNcmDiff *test, gconstpointer pdata)
{
  TestNcmDiffScaled sc = {
    {
      0.5, 0.25
    }, {
      1.0, 1.0
    }, {
      0.0, 0.0
    }
  };
  const gdouble hess[4] = {1.0, 0.5, 0.5, 0.25};
  NcmDiff *diff         = test->diff;
  NcmVector *lb         = ncm_vector_new (2);
  NcmVector *ub         = ncm_vector_new (2);
  GArray *x_a           = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a         = NULL;
  GArray *df_a;
  guint i;

  g_array_append_vals (x_a, sc.x0, 2);

  ncm_vector_set (lb, 0, 0.5);
  ncm_vector_set (lb, 1, GSL_NEGINF);
  ncm_vector_set (ub, 0, GSL_POSINF);
  ncm_vector_set (ub, 1, GSL_POSINF);

  ncm_diff_set_domain (diff, lb, ub);

  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff: no spectral Hessian, coordinate 0 at*is on an edge of its domain*falling back to the Richardson Hessian*");
  g_test_expect_message ("NUMCOSMO", G_LOG_LEVEL_WARNING, "*NcmDiff*domain*forward*");
  df_a = ncm_diff_sc_Hessian_N_to_1 (diff, x_a, &_test_ncm_diff_scaled_N_to_1, &sc, &err_a);
  g_test_assert_expected_messages ();

  for (i = 0; i < 4; i++)
    ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, i), ==, hess[i], 0.0, g_array_index (err_a, gdouble, i));

  ncm_diff_clear_domain (diff);
  g_array_unref (df_a);
  g_array_unref (err_a);
  g_array_unref (x_a);
  ncm_vector_free (lb);
  ncm_vector_free (ub);
}

/*
 * A domain that does not limit the boxes causes no fallback: with values of stated
 * precision 1.0e-3 and NcmDiff:spectral-window 1 the boxes have half-widths 1 and the
 * estimates are above 1.0e-3 of the derivatives. The Hessian [[2, 0], [0, 2]] is the
 * spectral one, inside its estimates, with no warning.
 */
void
test_ncm_diff_sc_Hessian_window (TestNcmDiff *test, gconstpointer pdata)
{
  const gdouble p[2]    = {1.0, 0.5};
  const gdouble hess[4] = {2.0, 0.0, 0.0, 2.0};
  NcmDiff *diff         = test->diff;
  NcmVector *lb         = ncm_vector_new (2);
  NcmVector *ub         = ncm_vector_new (2);
  GArray *x_a           = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a         = NULL;
  GArray *df_a;
  guint i;

  g_array_append_vals (x_a, p, 2);
  ncm_vector_set_all (lb, -1.0e4);
  ncm_vector_set_all (ub, 1.0e4);

  ncm_diff_set_domain (diff, lb, ub);
  ncm_diff_set_func_abs_precision (diff, 1.0e-3);
  ncm_diff_set_spectral_window (diff, 1.0);

  df_a = ncm_diff_sc_Hessian_N_to_1 (diff, x_a, &_test_ncm_diff_rough, NULL, &err_a);

  for (i = 0; i < 4; i++)
  {
    g_test_message ("entry %u: % .15e exact % .15e err %.2e", i, g_array_index (df_a, gdouble, i), hess[i], g_array_index (err_a, gdouble, i));
    ncm_assert_cmpdouble_e (g_array_index (df_a, gdouble, i), ==, hess[i], 0.0, g_array_index (err_a, gdouble, i));
    g_assert_cmpfloat (g_array_index (err_a, gdouble, i), >, 1.0e-3 * 2.0);
  }

  ncm_diff_set_spectral_window (diff, 256.0);
  ncm_diff_set_func_abs_precision (diff, 0.0);
  ncm_diff_clear_domain (diff);
  g_array_unref (df_a);
  g_array_unref (err_a);
  g_array_unref (x_a);
  ncm_vector_free (lb);
  ncm_vector_free (ub);
}

/*
 * A domain of 2.0e-7 around a point at 1.0e3 limits the boxes to half-widths of 1.0e-7,
 * where the rounding of the points leaves estimates above 1.0e-3 of the derivatives: the
 * call returns the Richardson Hessian, here with the scales 1.0e-7, whose steps fit in
 * the domain.
 */
void
test_ncm_diff_sc_Hessian_narrow (TestNcmDiff *test, gconstpointer pdata)
{
  TestNcmDiffScaled sc = {
    {
      1.0e3, 1.0e3
    }, {
      1.0, 1.0
    }, {
      0.0, 0.0
    }
  };
  NcmDiff *diff    = test->diff;
  NcmVector *lb    = ncm_vector_new (2);
  NcmVector *ub    = ncm_vector_new (2);
  GArray *x_a      = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *scale_a  = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *err_a    = NULL;
  GArray *err_rf_a = NULL;
  GArray *df_a, *df_rf_a;
  guint i;

  g_array_append_vals (x_a, sc.x0, 2);
  g_array_set_size (scale_a, 2);
  g_array_index (scale_a, gdouble, 0) = 1.0e-7;
  g_array_index (scale_a, gdouble, 1) = 1.0e-7;
  ncm_vector_set_all (lb, 1.0e3 - 2.0e-7);
  ncm_vector_set_all (ub, 1.0e3 + 2.0e-7);

  ncm_diff_set_domain (diff, lb, ub);
  ncm_diff_set_domain_warnings (diff, FALSE);

  df_a    = ncm_diff_sc_Hessian_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, &sc, &err_a);
  df_rf_a = ncm_diff_rf_Hessian_N_to_1_scaled (diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, &sc, &err_rf_a);

  for (i = 0; i < 4; i++)
  {
    g_assert_cmpfloat (g_array_index (df_a, gdouble, i), ==, g_array_index (df_rf_a, gdouble, i));
    g_assert_cmpfloat (g_array_index (err_a, gdouble, i), ==, g_array_index (err_rf_a, gdouble, i));
  }

  ncm_diff_clear_domain (diff);
  g_array_unref (df_a);
  g_array_unref (err_a);
  g_array_unref (df_rf_a);
  g_array_unref (err_rf_a);
  g_array_unref (x_a);
  g_array_unref (scale_a);
  ncm_vector_free (lb);
  ncm_vector_free (ub);
}

void
test_ncm_diff_scaled_length (TestNcmDiff *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/diff/scaled/length/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*ncm_diff_rf_d1_N_to_1_scaled: 1 scales for 2 coordinates*");
}

void
test_ncm_diff_scaled_length_subprocess (TestNcmDiff *test, gconstpointer pdata)
{
  TestNcmDiffScaled sc = {
    {
      150.0, 0.0
    }, {
      1.0e-3, 2.0
    }, {
      0.0, 0.0
    }
  };
  GArray *x_a     = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *scale_a = g_array_new (FALSE, FALSE, sizeof (gdouble));

  g_array_append_vals (x_a, sc.x0, 2);
  g_array_append_vals (scale_a, sc.s, 1);

  ncm_diff_rf_d1_N_to_1_scaled (test->diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, &sc, NULL);
}

void
test_ncm_diff_scaled_value (TestNcmDiff *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/diff/scaled/value/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*ncm_diff_rf_Hessian_N_to_1_scaled: the scale of coordinate 1 is*scales must be positive and finite*");
}

void
test_ncm_diff_scaled_value_subprocess (TestNcmDiff *test, gconstpointer pdata)
{
  TestNcmDiffScaled sc = {
    {
      150.0, 0.0
    }, {
      1.0e-3, 0.0
    }, {
      0.0, 0.0
    }
  };
  GArray *x_a     = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *scale_a = g_array_new (FALSE, FALSE, sizeof (gdouble));

  g_array_append_vals (x_a, sc.x0, 2);
  g_array_append_vals (scale_a, sc.s, 2);

  ncm_diff_rf_Hessian_N_to_1_scaled (test->diff, x_a, scale_a, &_test_ncm_diff_scaled_N_to_1, &sc, NULL);
}

void
test_ncm_diff_traps (TestNcmDiff *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/diff/invalid/st/subprocess", 0, 0);
  g_test_trap_assert_failed ();
}

void
test_ncm_diff_invalid_st (TestNcmDiff *test, gconstpointer pdata)
{
  g_assert_not_reached ();
}

/* A copy of a workspace is the same workspace with one more reference; clearing the
 * last reference frees it and sets the pointer to NULL */
void
test_ncm_diff_work_ref (void)
{
  NcmDiffWork *work  = ncm_diff_work_new ();
  NcmDiffWork *work2 = ncm_diff_work_ref (work);
  NcmDiffWork *work3 = g_boxed_copy (NCM_TYPE_DIFF_WORK, work);

  g_assert_true (work2 == work);
  g_assert_true (work3 == work);

  g_boxed_free (NCM_TYPE_DIFF_WORK, work3);
  ncm_diff_work_unref (work2);
  ncm_diff_work_clear (&work);
  g_assert_null (work);
}

static void
_test_ncm_diff_thread_f (const gdouble x, NcmVector *y, gpointer user_data)
{
  guint i;

  for (i = 0; i < ncm_vector_len (y); i++)
    ncm_vector_set (y, i, exp ((0.1 + 0.05 * i) * x) * sin ((1.0 + 0.1 * i) * x));
}

static gpointer
_test_ncm_diff_thread_run (gpointer data)
{
  TestNcmDiffThread *td = data;
  guint k, i;

  for (k = 0; k < 200; k++)
  {
    GArray *d = ncm_diff_rc_d2_1_to_M (td->diff, 0.7, 8, &_test_ncm_diff_thread_f, NULL, NULL);

    for (i = 0; i < d->len; i++)
      td->all_equal = td->all_equal && (g_array_index (d, gdouble, i) == g_array_index (td->expected, gdouble, i));

    g_array_unref (d);
  }

  return NULL;
}

/* Threads sharing one NcmDiff take separate workspaces from its pool: every concurrent call
 * returns exactly the serial result */
void
test_ncm_diff_work_threads (void)
{
  NcmDiff *diff    = ncm_diff_new ();
  GArray *expected = ncm_diff_rc_d2_1_to_M (diff, 0.7, 8, &_test_ncm_diff_thread_f, NULL, NULL);
  TestNcmDiffThread td[4];
  GThread *threads[4];
  guint t;

  for (t = 0; t < 4; t++)
  {
    td[t].diff      = diff;
    td[t].expected  = expected;
    td[t].all_equal = TRUE;
    threads[t]      = g_thread_new ("ncm-diff-work", &_test_ncm_diff_thread_run, &td[t]);
  }

  for (t = 0; t < 4; t++)
  {
    g_thread_join (threads[t]);
    g_assert_true (td[t].all_equal);
  }

  g_array_unref (expected);
  ncm_diff_free (diff);
}

/* One workspace reused across dimensions, dual and single series: the _ws calls return
 * exactly the values and errors of the GArray calls */
void
test_ncm_diff_work_ws (void)
{
  NcmDiffWork *work  = ncm_diff_work_new ();
  const guint dims[] = {8, 3, 8};
  gint dual;

  for (dual = 1; dual >= 0; dual--)
  {
    NcmDiff *diff = ncm_diff_new ();
    guint n, order;

    ncm_diff_set_dual_series (diff, dual);

    for (n = 0; n < G_N_ELEMENTS (dims); n++)
    {
      const guint dim  = dims[n];
      const gdouble x  = 0.3 + 0.2 * n;
      NcmVector *df    = ncm_vector_new (dim);
      NcmVector *err   = ncm_vector_new (dim);
      NcmVector *df_ne = ncm_vector_new (dim);

      for (order = 1; order <= 2; order++)
      {
        GArray *Eerr = NULL;
        GArray *ref  = (order == 1) ? ncm_diff_rc_d1_1_to_M (diff, x, dim, &_test_ncm_diff_thread_f, NULL, &Eerr)
                                    : ncm_diff_rc_d2_1_to_M (diff, x, dim, &_test_ncm_diff_thread_f, NULL, &Eerr);
        guint i;

        if (order == 1)
        {
          ncm_diff_rc_d1_1_to_M_ws (diff, work, x, dim, &_test_ncm_diff_thread_f, NULL, df, err);
          ncm_diff_rc_d1_1_to_M_ws (diff, work, x, dim, &_test_ncm_diff_thread_f, NULL, df_ne, NULL);
        }
        else
        {
          ncm_diff_rc_d2_1_to_M_ws (diff, work, x, dim, &_test_ncm_diff_thread_f, NULL, df, err);
          ncm_diff_rc_d2_1_to_M_ws (diff, work, x, dim, &_test_ncm_diff_thread_f, NULL, df_ne, NULL);
        }

        for (i = 0; i < dim; i++)
        {
          g_assert_cmpfloat (ncm_vector_get (df, i), ==, g_array_index (ref, gdouble, i));
          g_assert_cmpfloat (ncm_vector_get (err, i), ==, g_array_index (Eerr, gdouble, i));
          g_assert_cmpfloat (ncm_vector_get (df_ne, i), ==, g_array_index (ref, gdouble, i));
        }

        g_array_unref (ref);
        g_array_unref (Eerr);
      }

      ncm_vector_free (df);
      ncm_vector_free (err);
      ncm_vector_free (df_ne);
    }

    ncm_diff_free (diff);
  }

  ncm_diff_work_unref (work);
}

void
test_ncm_diff_work_ws_length (void)
{
  g_test_trap_subprocess ("/ncm/diff/work/ws/length/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*output vectors must have dim = 4 entries*");
}

void
test_ncm_diff_work_ws_length_subprocess (void)
{
  NcmDiff *diff     = ncm_diff_new ();
  NcmDiffWork *work = ncm_diff_work_new ();
  NcmVector *df     = ncm_vector_new (3);

  ncm_diff_rc_d1_1_to_M_ws (diff, work, 0.5, 4, &_test_ncm_diff_thread_f, NULL, df, NULL);
}

/* A function that differentiates with the workspace its own derivative is using */
static void
_test_ncm_diff_nested_f (const gdouble x, NcmVector *y, gpointer user_data)
{
  TestNcmDiffNested *nd = user_data;

  ncm_diff_rc_d1_1_to_M_ws (nd->diff, nd->work, x, 1, &_test_ncm_diff_thread_f, NULL, nd->df, NULL);
  ncm_vector_set (y, 0, ncm_vector_get (nd->df, 0));
}

void
test_ncm_diff_work_in_use (void)
{
  g_test_trap_subprocess ("/ncm/diff/work/in_use/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*NcmDiffWork is in use by another call*");
}

void
test_ncm_diff_work_in_use_subprocess (void)
{
  TestNcmDiffNested nd = {ncm_diff_new (), ncm_diff_work_new (), ncm_vector_new (1)};
  NcmVector *df        = ncm_vector_new (1);

  ncm_diff_rc_d1_1_to_M_ws (nd.diff, nd.work, 0.5, 1, &_test_ncm_diff_nested_f, &nd, df, NULL);
}

static void
_test_ncm_diff_random_NtoM (NcmVector *x, NcmVector *y, gpointer user_data)
{
  gdouble s = 0.0;
  guint a, i;

  for (a = 0; a < ncm_vector_len (x); a++)
    s += (a + 1.0) * ncm_vector_get (x, a);

  for (i = 0; i < ncm_vector_len (y); i++)
    ncm_vector_set (y, i, exp ((0.1 + 0.03 * i) * s) * sin ((1.0 + 0.1 * i) * s));
}

static gdouble
_test_ncm_diff_random_Nto1 (NcmVector *x, gpointer user_data)
{
  gdouble r = 0.0;
  guint a;

  for (a = 0; a < ncm_vector_len (x); a++)
    r += sin ((a + 1.0) * ncm_vector_get (x, a));

  return r * exp (ncm_vector_get (x, 0));
}

static gdouble
_test_ncm_diff_random_1to1 (const gdouble x, gpointer user_data)
{
  return exp (sin (x)) * (1.0 + x * x);
}

/* The values, then the errors, of one call: one method per driver */
static GArray *
_test_ncm_diff_random_run (NcmDiff *diff, NcmDiffWork *work, const TestNcmDiffRandomCall *c)
{
  GArray *x_a = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *out = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *d   = NULL;
  GArray *e   = NULL;

  g_array_append_vals (x_a, c->x, c->nvar);

  switch (c->method)
  {
    case 0:
      d = ncm_diff_rc_d1_N_to_M (diff, x_a, c->dim, &_test_ncm_diff_random_NtoM, NULL, &e);
      break;
    case 1:
      d = ncm_diff_rf_Hessian_N_to_1 (diff, x_a, &_test_ncm_diff_random_Nto1, NULL, &e);
      break;
    case 2:
      d = ncm_diff_sc_d2_N_to_M (diff, x_a, c->dim, &_test_ncm_diff_random_NtoM, NULL, &e);
      break;
    case 3:
    {
      gdouble err;
      const gdouble v = ncm_diff_rc_d2_1_to_1 (diff, c->x[0], &_test_ncm_diff_random_1to1, NULL, &err);

      g_array_append_val (out, v);
      g_array_append_val (out, err);
      break;
    }
    default:
    {
      NcmVector *dv = ncm_vector_new (c->dim);
      NcmVector *ev = ncm_vector_new (c->dim);
      guint i;

      ncm_diff_rc_d2_1_to_M_ws (diff, work, c->x[0], c->dim, &_test_ncm_diff_thread_f, NULL, dv, ev);

      for (i = 0; i < c->dim; i++)
      {
        const gdouble dvi = ncm_vector_get (dv, i);

        g_array_append_val (out, dvi);
      }

      for (i = 0; i < c->dim; i++)
      {
        const gdouble evi = ncm_vector_get (ev, i);

        g_array_append_val (out, evi);
      }

      ncm_vector_free (dv);
      ncm_vector_free (ev);
      break;
    }
  }

  if (d != NULL)
  {
    g_array_append_vals (out, d->data, d->len);
    g_array_append_vals (out, e->data, e->len);
    g_array_unref (d);
    g_array_unref (e);
  }

  g_array_unref (x_a);

  return out;
}

/*
 * Random calls on one long-lived NcmDiff and NcmDiffWork, whose dual-series setting and
 * domain change between calls, against the same calls on a fresh NcmDiff and NcmDiffWork:
 * state a reused workspace carries from earlier calls must not change any value or error.
 */
void
test_ncm_diff_work_random (void)
{
  NcmRNG *rng       = ncm_rng_seeded_new (NULL, 4242);
  NcmDiff *diff     = ncm_diff_new ();
  NcmDiffWork *work = ncm_diff_work_new ();
  NcmVector *lb     = ncm_vector_new (4);
  NcmVector *ub     = ncm_vector_new (4);
  guint k;

  ncm_vector_set_all (lb, 0.25);
  ncm_vector_set_all (ub, 1.25);
  ncm_diff_set_domain_warnings (diff, FALSE);

  for (k = 0; k < 300; k++)
  {
    const gboolean dual   = ncm_rng_uniform_int_gen (rng, 2);
    const gboolean domain = ncm_rng_uniform_int_gen (rng, 2);
    NcmDiff *fresh        = ncm_diff_new ();
    NcmDiffWork *fresh_w  = ncm_diff_work_new ();
    TestNcmDiffRandomCall c;
    GArray *r1, *r2;
    guint a;

    c.method = ncm_rng_uniform_int_gen (rng, 5);
    c.dim    = 1 + ncm_rng_uniform_int_gen (rng, 32);
    c.nvar   = ((c.method == 3) || (c.method == 4)) ? 1 : 1 + ncm_rng_uniform_int_gen (rng, 4);

    for (a = 0; a < 4; a++)
      c.x[a] = (ncm_rng_uniform_int_gen (rng, 4) == 0) ? 0.251 : ncm_rng_uniform_gen (rng, 0.3, 1.2);

    ncm_diff_set_dual_series (diff, dual);
    ncm_diff_set_dual_series (fresh, dual);
    ncm_diff_set_domain_warnings (fresh, FALSE);

    if (domain)
    {
      ncm_diff_set_domain (diff, lb, ub);
      ncm_diff_set_domain (fresh, lb, ub);
    }
    else
    {
      ncm_diff_clear_domain (diff);
    }

    r1 = _test_ncm_diff_random_run (diff, work, &c);
    r2 = _test_ncm_diff_random_run (fresh, fresh_w, &c);

    g_assert_cmpuint (r1->len, ==, r2->len);
    g_assert_true (memcmp (r1->data, r2->data, sizeof (gdouble) * r1->len) == 0);

    g_array_unref (r1);
    g_array_unref (r2);
    ncm_diff_work_unref (fresh_w);
    ncm_diff_free (fresh);
  }

  ncm_vector_free (lb);
  ncm_vector_free (ub);
  ncm_diff_work_unref (work);
  ncm_diff_free (diff);
  ncm_rng_free (rng);
}

