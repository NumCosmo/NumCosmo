/***************************************************************************
 *            test_ncm_spectral_diff2d.c
 *
 *  Wed Dec 02 2026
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
#include <string.h>
#include <glib.h>
#include <glib-object.h>

#define TEST_PEAK_WIDTH (0.05)
#define TEST_NOISE (1.0e-6)

/*
 * The functions differentiated by the tests. TEST_FUNC_QUADRATIC is
 * 3 + 2 x - y + 1.5 x^2 + 0.7 x y - 2 y^2; TEST_FUNC_SMOOTH is exp (x / 2) sin (x + 2 y);
 * TEST_FUNC_NOISY is the quadratic plus a deterministic function of the point with
 * absolute value at most TEST_NOISE; TEST_FUNC_PEAK is 1 / (1 + (x^2 + y^2) / w^2) with
 * w = TEST_PEAK_WIDTH; TEST_FUNC_LOG is log (x + 0.5) + y^2, not finite for x <= -0.5;
 * TEST_FUNC_NAN is not finite at any point; TEST_FUNC_ORIGIN is 1 at the origin and not
 * finite at any other point; TEST_FUNC_KINK is |x| + y^2; TEST_FUNC_ROUGH is x^2 + y^2
 * plus a deterministic function of the point with absolute value at most 1.0e-3;
 * TEST_FUNC_BAND is TEST_FUNC_SMOOTH, not finite for 0.9 < x < 0.95. n_values counts the
 * values asked for and first_non_finite is its value at the first one that is not finite.
 */
typedef enum _TestFuncKind
{
  TEST_FUNC_QUADRATIC,
  TEST_FUNC_SMOOTH,
  TEST_FUNC_NOISY,
  TEST_FUNC_PEAK,
  TEST_FUNC_LOG,
  TEST_FUNC_NAN,
  TEST_FUNC_ORIGIN,
  TEST_FUNC_KINK,
  TEST_FUNC_ROUGH,
  TEST_FUNC_BAND,
} TestFuncKind;

typedef struct _TestFunc
{
  TestFuncKind kind;
  guint n_values;
  guint first_non_finite;
} TestFunc;

typedef struct _TestNcmSpectralDiff2D
{
  NcmSpectralDiff2D *sd;
} TestNcmSpectralDiff2D;

/* A test that aborts in a subprocess with a message that matches stderr */
typedef struct _TestTrap
{
  const gchar *name;

  void (*func) (TestNcmSpectralDiff2D *test, gconstpointer pdata);

  const gchar *stderr_pattern;
} TestTrap;

void test_ncm_spectral_diff2d_new (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_free (TestNcmSpectralDiff2D *test, gconstpointer pdata);

void test_ncm_spectral_diff2d_properties (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_serialize (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_quadratic (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_smooth (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_noisy (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_peak (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_non_finite_box (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_non_finite_level (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_non_finite_error (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_unresolved (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_unresolved_estimates (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_spacing (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_reuse (TestNcmSpectralDiff2D *test, gconstpointer pdata);

void test_ncm_spectral_diff2d_traps (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_reltol_subprocess (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_max_level_subprocess (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_point_subprocess (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_half_width_subprocess (TestNcmSpectralDiff2D *test, gconstpointer pdata);
void test_ncm_spectral_diff2d_abs_prec_subprocess (TestNcmSpectralDiff2D *test, gconstpointer pdata);

static const TestTrap traps[] = {
  {"reltol", &test_ncm_spectral_diff2d_reltol_subprocess, "*ncm_spectral_diff2d_set_reltol: 2 is outside [0, 1]*"},
  {"max_level", &test_ncm_spectral_diff2d_max_level_subprocess, "*ncm_spectral_diff2d_set_max_level: 7 is outside [2, 6]*"},
  {"point", &test_ncm_spectral_diff2d_point_subprocess, "*the point (nan, 0) is not finite*"},
  {"half_width", &test_ncm_spectral_diff2d_half_width_subprocess, "*the half-widths (1, 0) are not positive and finite*"},
  {"abs_prec", &test_ncm_spectral_diff2d_abs_prec_subprocess, "*the absolute precision -1 is not non-negative and finite*"},
};

#define TEST_NCM_SPECTRAL_DIFF2D_ADD(name, func)                               \
        g_test_add ("/ncm/spectral_diff2d/" name, TestNcmSpectralDiff2D, NULL, \
                    &test_ncm_spectral_diff2d_new, &func, &test_ncm_spectral_diff2d_free)

gint
main (gint argc, gchar *argv[])
{
  guint t;

  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  TEST_NCM_SPECTRAL_DIFF2D_ADD ("properties", test_ncm_spectral_diff2d_properties);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("serialize", test_ncm_spectral_diff2d_serialize);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("quadratic", test_ncm_spectral_diff2d_quadratic);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("smooth", test_ncm_spectral_diff2d_smooth);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("noisy", test_ncm_spectral_diff2d_noisy);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("peak", test_ncm_spectral_diff2d_peak);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("non_finite/box", test_ncm_spectral_diff2d_non_finite_box);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("non_finite/level", test_ncm_spectral_diff2d_non_finite_level);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("non_finite/error", test_ncm_spectral_diff2d_non_finite_error);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("unresolved", test_ncm_spectral_diff2d_unresolved);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("unresolved/estimates", test_ncm_spectral_diff2d_unresolved_estimates);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("spacing", test_ncm_spectral_diff2d_spacing);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("reuse", test_ncm_spectral_diff2d_reuse);
  TEST_NCM_SPECTRAL_DIFF2D_ADD ("traps", test_ncm_spectral_diff2d_traps);

  for (t = 0; t < G_N_ELEMENTS (traps); t++)
  {
    gchar *path = g_strdup_printf ("/ncm/spectral_diff2d/traps/%s/subprocess", traps[t].name);

    g_test_add (path, TestNcmSpectralDiff2D, NULL,
                &test_ncm_spectral_diff2d_new, traps[t].func, &test_ncm_spectral_diff2d_free);
    g_free (path);
  }

  g_test_run ();

  return 0;
}

static gdouble
_quadratic (gdouble x, gdouble y)
{
  return 3.0 + 2.0 * x - y + 1.5 * x * x + 0.7 * x * y - 2.0 * y * y;
}

/* The function of the kind of user_data at (x, y) */
static gdouble
_func (gdouble x, gdouble y, gpointer user_data)
{
  TestFunc *f = (TestFunc *) user_data;

  f->n_values++;

  switch (f->kind)
  {
    case TEST_FUNC_QUADRATIC:

      return _quadratic (x, y);

    case TEST_FUNC_SMOOTH:

      return exp (0.5 * x) * sin (x + 2.0 * y);

    case TEST_FUNC_BAND:

      if ((x > 0.9) && (x < 0.95))
      {
        if (f->first_non_finite == 0)
          f->first_non_finite = f->n_values;

        return GSL_NAN;
      }

      return exp (0.5 * x) * sin (x + 2.0 * y);

    case TEST_FUNC_NOISY:
    {
      const gdouble h = sin (12.9898e3 * x + 78.233e3 * y + 0.5) * 43758.5453;

      return _quadratic (x, y) + TEST_NOISE * (2.0 * (h - floor (h)) - 1.0);
    }
    case TEST_FUNC_PEAK:

      return 1.0 / (1.0 + (x * x + y * y) / (TEST_PEAK_WIDTH * TEST_PEAK_WIDTH));

    case TEST_FUNC_LOG:

      return ((x > -0.5) ? log (x + 0.5) : GSL_NAN) + y * y;

    case TEST_FUNC_NAN:

      return GSL_NAN;

    case TEST_FUNC_ORIGIN:

      return ((x == 0.0) && (y == 0.0)) ? 1.0 : GSL_NAN;

    case TEST_FUNC_KINK:

      return fabs (x) + y * y;

    case TEST_FUNC_ROUGH:
    {
      const gdouble h = sin (12.9898e3 * x + 78.233e3 * y + 0.5) * 43758.5453;

      return x * x + y * y + 1.0e-3 * (2.0 * (h - floor (h)) - 1.0);
    }

    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */

      return 0.0; /* LCOV_EXCL_LINE */
  }
}

/* The second derivatives xx, xy, yy of the kinds that have them */
static void
_func_derivs (TestFuncKind kind, gdouble x, gdouble y, gdouble *d)
{
  switch (kind)
  {
    case TEST_FUNC_QUADRATIC:
    case TEST_FUNC_NOISY:
      d[0] = 3.0;
      d[1] = 0.7;
      d[2] = -4.0;
      break;
    case TEST_FUNC_SMOOTH:
    case TEST_FUNC_BAND:
    {
      const gdouble e = exp (0.5 * x);
      const gdouble u = x + 2.0 * y;

      d[0] = e * (cos (u) - 0.75 * sin (u));
      d[1] = e * (cos (u) - 2.0 * sin (u));
      d[2] = -4.0 * e * sin (u);
      break;
    }
    case TEST_FUNC_PEAK:
      g_assert_true ((x == 0.0) && (y == 0.0));
      d[0] = -2.0 / (TEST_PEAK_WIDTH * TEST_PEAK_WIDTH);
      d[1] = 0.0;
      d[2] = -2.0 / (TEST_PEAK_WIDTH * TEST_PEAK_WIDTH);
      break;
    case TEST_FUNC_LOG:
      d[0] = -1.0 / ((x + 0.5) * (x + 0.5));
      d[1] = 0.0;
      d[2] = 2.0;
      break;
    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */
      break;                   /* LCOV_EXCL_LINE */
  }
}

/*
 * Computes the derivatives of the kind at (x, y) and asserts that the call has no error,
 * that the number of values agrees with the count of the function and that each
 * derivative is within its estimated error of the exact one. Returns the number of values
 * and stores the largest estimated error, in units of sqrt (|F_xx F_yy|) of the exact
 * derivatives, in max_err.
 */
static guint
_eval_check (TestNcmSpectralDiff2D *test, TestFuncKind kind, gdouble x, gdouble y, gdouble Rx, gdouble Ry, gdouble abs_prec, gdouble *max_err)
{
  TestFunc f    = {kind, 0, 0};
  GArray *deriv = NULL;
  GArray *err   = NULL;
  GError *error = NULL;
  guint n_eval  = 0;
  gdouble exact[3];
  guint c;

  ncm_spectral_diff2d_eval (test->sd, &_func, x, y, Rx, Ry, abs_prec, &f, &deriv, &err, &n_eval, &error);

  g_assert_no_error (error);
  g_assert_cmpuint (deriv->len, ==, 3);
  g_assert_cmpuint (err->len, ==, 3);
  g_assert_cmpuint (n_eval, ==, f.n_values);

  _func_derivs (kind, x, y, exact);

  max_err[0] = 0.0;

  for (c = 0; c < 3; c++)
  {
    const gdouble d_c = g_array_index (deriv, gdouble, c);
    const gdouble e_c = g_array_index (err, gdouble, c);

    g_assert_true (gsl_finite (d_c));
    g_assert_cmpfloat (e_c, >, 0.0);
    g_assert_cmpfloat (fabs (d_c - exact[c]), <=, e_c);

    if (g_test_verbose ())
      g_test_message ("kind %d deriv %u: % 22.15g exact % 22.15g error % .2e estimate % .2e values %u", kind, c, d_c, exact[c], fabs (d_c - exact[c]), e_c, n_eval);

    max_err[0] = GSL_MAX (max_err[0], e_c / sqrt (fabs (exact[0] * exact[2])));
  }

  g_array_unref (deriv);
  g_array_unref (err);

  return n_eval;
}

void
test_ncm_spectral_diff2d_new (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  test->sd = ncm_spectral_diff2d_new ();

  g_assert_true (NCM_IS_SPECTRAL_DIFF2D (test->sd));
}

void
test_ncm_spectral_diff2d_free (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  NCM_TEST_FREE (ncm_spectral_diff2d_free, test->sd);
}

void
test_ncm_spectral_diff2d_properties (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  g_assert_cmpfloat (ncm_spectral_diff2d_get_reltol (test->sd), ==, 0.0);
  g_assert_cmpuint (ncm_spectral_diff2d_get_max_level (test->sd), ==, 4);
  g_assert_cmpuint (ncm_spectral_diff2d_get_max_halvings (test->sd), ==, 30);

  ncm_spectral_diff2d_set_reltol (test->sd, 1.0e-5);
  ncm_spectral_diff2d_set_max_level (test->sd, 5);
  ncm_spectral_diff2d_set_max_halvings (test->sd, 7);

  g_assert_cmpfloat (ncm_spectral_diff2d_get_reltol (test->sd), ==, 1.0e-5);
  g_assert_cmpuint (ncm_spectral_diff2d_get_max_level (test->sd), ==, 5);
  g_assert_cmpuint (ncm_spectral_diff2d_get_max_halvings (test->sd), ==, 7);

  {
    guint max_level, max_halvings;
    gdouble reltol;

    g_object_get (test->sd, "reltol", &reltol, "max-level", &max_level, "max-halvings", &max_halvings, NULL);

    g_assert_cmpfloat (reltol, ==, 1.0e-5);
    g_assert_cmpuint (max_level, ==, 5);
    g_assert_cmpuint (max_halvings, ==, 7);
  }
}

/* A copy made through the serialization has the three properties of the object. */
void
test_ncm_spectral_diff2d_serialize (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_CLEAN_DUP);
  NcmSpectralDiff2D *sd_dup;

  ncm_spectral_diff2d_set_reltol (test->sd, 1.0e-3);
  ncm_spectral_diff2d_set_max_level (test->sd, 3);
  ncm_spectral_diff2d_set_max_halvings (test->sd, 11);

  sd_dup = NCM_SPECTRAL_DIFF2D (ncm_serialize_dup_obj (ser, G_OBJECT (test->sd)));

  g_assert_true (sd_dup != test->sd);
  g_assert_cmpfloat (ncm_spectral_diff2d_get_reltol (sd_dup), ==, 1.0e-3);
  g_assert_cmpuint (ncm_spectral_diff2d_get_max_level (sd_dup), ==, 3);
  g_assert_cmpuint (ncm_spectral_diff2d_get_max_halvings (sd_dup), ==, 11);

  ncm_spectral_diff2d_free (sd_dup);
  ncm_serialize_free (ser);
}

/*
 * A quadratic passes on the starting grid of 5 x 5 points, with estimates at the rounding
 * of its values and of its points (measured 3.4e-13).
 */
void
test_ncm_spectral_diff2d_quadratic (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  gdouble max_err;
  const guint n_eval = _eval_check (test, TEST_FUNC_QUADRATIC, 0.3, -0.2, 1.0, 2.0, 0.0, &max_err);

  g_assert_cmpuint (n_eval, ==, 25);
  g_assert_cmpfloat (max_err, <, 1.0e-12);
}

/*
 * With reltol 0 the series of a smooth function is refined to the noise estimates
 * (measured estimate 7.2e-10); with reltol 1e-4 the estimates are within 10 reltol
 * (measured 7.4e-5) and the call takes fewer values.
 */
void
test_ncm_spectral_diff2d_smooth (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  gdouble max_err, max_err_reltol;
  guint n_eval, n_eval_reltol;

  n_eval = _eval_check (test, TEST_FUNC_SMOOTH, 0.3, -0.2, 1.0, 1.0, 0.0, &max_err);

  ncm_spectral_diff2d_set_reltol (test->sd, 1.0e-4);
  n_eval_reltol = _eval_check (test, TEST_FUNC_SMOOTH, 0.3, -0.2, 1.0, 1.0, 0.0, &max_err_reltol);

  g_assert_cmpfloat (max_err, <, 1.0e-8);
  g_assert_cmpfloat (max_err_reltol, <, 1.0e-3);
  g_assert_cmpfloat (max_err, <, max_err_reltol);
  g_assert_cmpuint (n_eval_reltol, <, n_eval);
}

/*
 * Values with an error up to TEST_NOISE, stated as the absolute precision, do not raise
 * the levels: the changes between levels are below the noise estimates.
 */
void
test_ncm_spectral_diff2d_noisy (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  gdouble max_err;
  const guint n_eval = _eval_check (test, TEST_FUNC_NOISY, 0.3, -0.2, 1.0, 2.0, TEST_NOISE, &max_err);

  g_assert_cmpuint (n_eval, ==, 25);
  g_assert_cmpfloat (max_err, <, 1.0e3 * TEST_NOISE);
}

/*
 * A peak 20 times narrower than the box is not resolved at the largest level: the box is
 * halved until it is (measured estimate 3.6e-10, more values than one grid of 17 x 17).
 */
void
test_ncm_spectral_diff2d_peak (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  gdouble max_err;
  const guint n_eval = _eval_check (test, TEST_FUNC_PEAK, 0.0, 0.0, 1.0, 1.0, 0.0, &max_err);

  g_assert_cmpuint (n_eval, >, 17 * 17);
  g_assert_cmpfloat (max_err, <, 1.0e-8);
}

/* A box that reaches the points where the function is not finite is halved. */
void
test_ncm_spectral_diff2d_non_finite_box (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  gdouble max_err;

  _eval_check (test, TEST_FUNC_LOG, 0.0, 0.0, 1.0, 1.0, 0.0, &max_err);

  g_assert_cmpfloat (max_err, <, 1.0e-8);
}

/*
 * A value that is not finite at a point added by a raise of level, after the 25 values of
 * the starting grid, halves the box: the derivatives are inside their estimates.
 */
void
test_ncm_spectral_diff2d_non_finite_level (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  TestFunc f    = {TEST_FUNC_BAND, 0, 0};
  GArray *deriv = NULL;
  GArray *err   = NULL;
  GError *error = NULL;
  gdouble exact[3];
  guint c;

  ncm_spectral_diff2d_eval (test->sd, &_func, 0.0, 0.0, 1.0, 1.0, 0.0, &f, &deriv, &err, NULL, &error);

  g_assert_no_error (error);
  g_assert_cmpuint (f.first_non_finite, >, 25);

  _func_derivs (TEST_FUNC_BAND, 0.0, 0.0, exact);

  for (c = 0; c < 3; c++)
    g_assert_cmpfloat (fabs (g_array_index (deriv, gdouble, c) - exact[c]), <=, g_array_index (err, gdouble, c));

  g_array_unref (deriv);
  g_array_unref (err);
}

/*
 * A function that is not finite at the point, or on every box, ends the call with
 * NCM_SPECTRAL_DIFF2D_ERROR_NON_FINITE and leaves the arrays as they were.
 */
void
test_ncm_spectral_diff2d_non_finite_error (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  const TestFuncKind kinds[2] = {TEST_FUNC_NAN, TEST_FUNC_ORIGIN};
  /* The value at the point; then the first value of each of the three boxes. */
  const guint n_values[2] = {1, 1 + 3};
  guint i;

  ncm_spectral_diff2d_set_max_halvings (test->sd, 2);

  for (i = 0; i < 2; i++)
  {
    TestFunc f    = {kinds[i], 0, 0};
    GArray *deriv = NULL;
    GArray *err   = NULL;
    GError *error = NULL;
    guint n_eval  = 0;

    ncm_spectral_diff2d_eval (test->sd, &_func, 0.0, 0.0, 1.0, 1.0, 0.0, &f, &deriv, &err, &n_eval, &error);

    g_assert_error (error, NCM_SPECTRAL_DIFF2D_ERROR, NCM_SPECTRAL_DIFF2D_ERROR_NON_FINITE);
    g_assert_null (deriv);
    g_assert_null (err);
    g_assert_cmpuint (n_eval, ==, n_values[i]);
    g_assert_cmpuint (f.n_values, ==, n_values[i]);

    if (kinds[i] == TEST_FUNC_ORIGIN)
      g_assert_nonnull (strstr (error->message, "after 2 halvings"));

    g_clear_error (&error);
  }
}

/*
 * The second derivative of |x| does not exist at 0: the changes between levels stay
 * above the noise estimates on every box, and the call ends with
 * NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED.
 */
void
test_ncm_spectral_diff2d_unresolved (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  TestFunc f    = {TEST_FUNC_KINK, 0, 0};
  GArray *deriv = NULL;
  GArray *err   = NULL;
  GError *error = NULL;
  guint n_eval  = 0;

  ncm_spectral_diff2d_set_max_level (test->sd, 3);
  ncm_spectral_diff2d_set_max_halvings (test->sd, 2);

  ncm_spectral_diff2d_eval (test->sd, &_func, 0.0, 0.0, 1.0, 1.0, 0.0, &f, &deriv, &err, &n_eval, &error);

  g_assert_error (error, NCM_SPECTRAL_DIFF2D_ERROR, NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED);
  g_assert_nonnull (strstr (error->message, "at level 3 after 2 halvings"));
  g_assert_null (deriv);
  g_assert_null (err);
  g_assert_cmpuint (n_eval, ==, f.n_values);

  g_clear_error (&error);
}

/*
 * The derivatives of |x| + y^2 at the kink, and of values with an error of 1.0e-3 that is
 * not stated, do not pass on any box. From a box of half-widths 1 the changes between
 * levels stay above the targets for the 30 halvings. From a box of half-widths 0.01
 * around (1, 0.5) the noise estimate, which grows with the rounding of the points over
 * the half-widths, reaches the changes on a halved box, where the estimated errors are
 * larger than the derivatives. Both end with NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED.
 */
void
test_ncm_spectral_diff2d_unresolved_estimates (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  const TestFuncKind kinds[3] = {TEST_FUNC_KINK, TEST_FUNC_ROUGH, TEST_FUNC_ROUGH};
  const gdouble point[3][2]   = {
    {
      0.0, 0.0
    }, {
      1.0, 0.5
    }, {
      1.0, 0.5
    }
  };
  const gdouble R[3]      = {1.0, 1.0, 0.01};
  const gchar *message[3] = {"after 30 halvings", "after 30 halvings", "are larger than the derivatives"};
  guint i;

  for (i = 0; i < 3; i++)
  {
    TestFunc f    = {kinds[i], 0, 0};
    GArray *deriv = NULL;
    GArray *err   = NULL;
    GError *error = NULL;
    guint n_eval  = 0;

    ncm_spectral_diff2d_eval (test->sd, &_func, point[i][0], point[i][1], R[i], R[i], 0.0, &f, &deriv, &err, &n_eval, &error);

    g_assert_error (error, NCM_SPECTRAL_DIFF2D_ERROR, NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED);
    g_test_message ("case %u: %s (values %u)", i, error->message, n_eval);
    g_assert_nonnull (strstr (error->message, message[i]));
    g_assert_null (deriv);
    g_assert_null (err);
    g_assert_cmpuint (n_eval, ==, f.n_values);

    g_clear_error (&error);
  }
}

/*
 * A box with points closer than the spacing of the floating point numbers at the point
 * ends the call with NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED after the value at the point.
 */
void
test_ncm_spectral_diff2d_spacing (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  TestFunc f    = {TEST_FUNC_QUADRATIC, 0, 0};
  GArray *deriv = NULL;
  GArray *err   = NULL;
  GError *error = NULL;
  guint n_eval  = 0;

  ncm_spectral_diff2d_eval (test->sd, &_func, 1.0e7, 0.0, 1.0e-8, 1.0, 0.0, &f, &deriv, &err, &n_eval, &error);

  g_assert_error (error, NCM_SPECTRAL_DIFF2D_ERROR, NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED);
  g_assert_nonnull (strstr (error->message, "closer than the spacing of the floating point numbers"));
  g_assert_null (deriv);
  g_assert_null (err);
  g_assert_cmpuint (n_eval, ==, 1);

  g_clear_error (&error);
}

/* A second call resizes the arrays of the first and gives the result of a new object. */
void
test_ncm_spectral_diff2d_reuse (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  NcmSpectralDiff2D *sd_new = ncm_spectral_diff2d_new ();
  TestFunc f                = {TEST_FUNC_SMOOTH, 0, 0};
  GArray *deriv             = NULL;
  GArray *err               = NULL;
  GArray *deriv_new         = NULL;
  GArray *err_new           = NULL;
  GError *error             = NULL;
  GArray *deriv_first, *err_first;
  guint c;

  ncm_spectral_diff2d_set_reltol (test->sd, 1.0e-4);
  ncm_spectral_diff2d_set_reltol (sd_new, 1.0e-4);

  ncm_spectral_diff2d_eval (test->sd, &_func, 0.0, 0.0, 1.0, 1.0, 0.0, &f, &deriv, &err, NULL, &error);
  g_assert_no_error (error);

  deriv_first = deriv;
  err_first   = err;

  f.kind = TEST_FUNC_QUADRATIC;
  ncm_spectral_diff2d_eval (test->sd, &_func, 0.3, -0.2, 1.0, 2.0, 0.0, &f, &deriv, &err, NULL, &error);
  g_assert_no_error (error);

  g_assert_true (deriv == deriv_first);
  g_assert_true (err == err_first);
  g_assert_cmpuint (deriv->len, ==, 3);
  g_assert_cmpuint (err->len, ==, 3);

  ncm_spectral_diff2d_eval (sd_new, &_func, 0.3, -0.2, 1.0, 2.0, 0.0, &f, &deriv_new, &err_new, NULL, &error);
  g_assert_no_error (error);

  for (c = 0; c < 3; c++)
  {
    g_assert_cmpfloat (g_array_index (deriv, gdouble, c), ==, g_array_index (deriv_new, gdouble, c));
    g_assert_cmpfloat (g_array_index (err, gdouble, c), ==, g_array_index (err_new, gdouble, c));
  }

  g_array_unref (deriv);
  g_array_unref (err);
  g_array_unref (deriv_new);
  g_array_unref (err_new);
  ncm_spectral_diff2d_free (sd_new);
}

void
test_ncm_spectral_diff2d_traps (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  guint t;

  for (t = 0; t < G_N_ELEMENTS (traps); t++)
  {
    gchar *path = g_strdup_printf ("/ncm/spectral_diff2d/traps/%s/subprocess", traps[t].name);

    g_test_trap_subprocess (path, 0, 0);
    g_test_trap_assert_failed ();
    g_test_trap_assert_stderr (traps[t].stderr_pattern);
    g_free (path);
  }
}

/*
 * The functions below abort in a subprocess of the traps test, so the lines after the
 * aborting call never run.
 */
/* LCOV_EXCL_START */

void
test_ncm_spectral_diff2d_reltol_subprocess (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  ncm_spectral_diff2d_set_reltol (test->sd, 2.0);
}

void
test_ncm_spectral_diff2d_max_level_subprocess (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  ncm_spectral_diff2d_set_max_level (test->sd, 7);
}

void
test_ncm_spectral_diff2d_point_subprocess (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  TestFunc f    = {TEST_FUNC_QUADRATIC, 0, 0};
  GArray *deriv = NULL;
  GArray *err   = NULL;

  ncm_spectral_diff2d_eval (test->sd, &_func, GSL_NAN, 0.0, 1.0, 1.0, 0.0, &f, &deriv, &err, NULL, NULL);
}

void
test_ncm_spectral_diff2d_half_width_subprocess (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  TestFunc f    = {TEST_FUNC_QUADRATIC, 0, 0};
  GArray *deriv = NULL;
  GArray *err   = NULL;

  ncm_spectral_diff2d_eval (test->sd, &_func, 0.0, 0.0, 1.0, 0.0, 0.0, &f, &deriv, &err, NULL, NULL);
}

void
test_ncm_spectral_diff2d_abs_prec_subprocess (TestNcmSpectralDiff2D *test, gconstpointer pdata)
{
  TestFunc f    = {TEST_FUNC_QUADRATIC, 0, 0};
  GArray *deriv = NULL;
  GArray *err   = NULL;

  ncm_spectral_diff2d_eval (test->sd, &_func, 0.0, 0.0, 1.0, 1.0, -1.0, &f, &deriv, &err, NULL, NULL);
}

/* LCOV_EXCL_STOP */

