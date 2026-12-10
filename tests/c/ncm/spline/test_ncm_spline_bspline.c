/***************************************************************************
 *            test_ncm_spline_bspline.c
 *
 *  Sat September 26 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_ncm_spline_bspline.c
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
#include <float.h>
#include <glib.h>
#include <glib-object.h>
#include <string.h>
#include <gsl/gsl_sf_gamma.h>
#include <gsl/gsl_bspline.h>
#include <gsl/gsl_linalg.h>

#include "ncm/spline/ncm_bspline_private.h"

/* The Gaussian of the accuracy table in the NcmSplineBSpline docs */
#define GAUSS_MU 1200.0
#define GAUSS_SIGMA 300.0
#define GAUSS_XF 2400.0

static void test_ncm_spline_bspline_order (void);
static void test_ncm_spline_bspline_interpolates (void);
static void test_ncm_spline_bspline_accuracy (void);
static void test_ncm_spline_bspline_deriv_integ (void);
static void test_ncm_spline_bspline_integ_extrap (void);
static void test_ncm_spline_bspline_deriv_nmax (void);
static void test_ncm_spline_bspline_breakpoints (void);
static void test_ncm_spline_bspline_release_workspace (void);
static void test_ncm_spline_bspline_reprepare (void);
static void test_ncm_spline_bspline_serialize (void);
static void test_ncm_spline_bspline_copy_empty (void);
static void test_ncm_spline_bspline_pp_form (void);
static void test_ncm_spline_bspline_pp_form_property (void);
static void test_ncm_spline_bspline_tol (void);
static void test_ncm_spline_bspline_tol_unreachable (void);
static void test_ncm_spline_bspline_tol_unreachable_subprocess (void);
static void test_ncm_spline_bspline_min_size (void);
static void test_ncm_spline_bspline_min_size_subprocess (void);
static void test_ncm_spline_bspline_polynomial (void);
static void test_ncm_spline_bspline_gsl_reference (void);
static void test_ncm_spline_bspline_band_lu_lapack (void);
static void test_ncm_spline_bspline_end_knot_limit (void);
static void test_ncm_spline_bspline_extrap_factor (void);
static void test_ncm_spline_bspline_band_lu_full_band (void);
static void test_ncm_spline_bspline_band_lu_zero_pivot (void);
static void test_ncm_spline_bspline_large (void);
static void test_ncm_spline_bspline_not_increasing (void);
static void test_ncm_spline_bspline_not_increasing_subprocess (void);
static void test_ncm_spline_bspline_cond_uniform (void);
static void test_ncm_spline_bspline_cond_geometric (void);
static void test_ncm_spline_bspline_rounding_bound_weighted (void);
static void test_ncm_spline_bspline_rounding_bound_abort (void);
static void test_ncm_spline_bspline_rounding_bound_abort_subprocess (void);
static void test_ncm_spline_bspline_tol_rounding_abort (void);
static void test_ncm_spline_bspline_tol_rounding_abort_subprocess (void);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_set_nonfatal_assertions ();

  g_test_add_func ("/ncm/spline_bspline/order", &test_ncm_spline_bspline_order);
  g_test_add_func ("/ncm/spline_bspline/interpolates", &test_ncm_spline_bspline_interpolates);
  g_test_add_func ("/ncm/spline_bspline/accuracy", &test_ncm_spline_bspline_accuracy);
  g_test_add_func ("/ncm/spline_bspline/deriv_integ", &test_ncm_spline_bspline_deriv_integ);
  g_test_add_func ("/ncm/spline_bspline/integ_extrap", &test_ncm_spline_bspline_integ_extrap);
  g_test_add_func ("/ncm/spline_bspline/deriv_nmax", &test_ncm_spline_bspline_deriv_nmax);
  g_test_add_func ("/ncm/spline_bspline/breakpoints", &test_ncm_spline_bspline_breakpoints);
  g_test_add_func ("/ncm/spline_bspline/release_workspace", &test_ncm_spline_bspline_release_workspace);
  g_test_add_func ("/ncm/spline_bspline/reprepare", &test_ncm_spline_bspline_reprepare);
  g_test_add_func ("/ncm/spline_bspline/serialize", &test_ncm_spline_bspline_serialize);
  g_test_add_func ("/ncm/spline_bspline/copy_empty", &test_ncm_spline_bspline_copy_empty);
  g_test_add_func ("/ncm/spline_bspline/pp_form", &test_ncm_spline_bspline_pp_form);
  g_test_add_func ("/ncm/spline_bspline/pp_form/property", &test_ncm_spline_bspline_pp_form_property);
  g_test_add_func ("/ncm/spline_bspline/tol", &test_ncm_spline_bspline_tol);
  g_test_add_func ("/ncm/spline_bspline/tol_unreachable", &test_ncm_spline_bspline_tol_unreachable);
  g_test_add_func ("/ncm/spline_bspline/tol_unreachable/subprocess", &test_ncm_spline_bspline_tol_unreachable_subprocess);
  g_test_add_func ("/ncm/spline_bspline/min_size", &test_ncm_spline_bspline_min_size);
  g_test_add_func ("/ncm/spline_bspline/min_size/subprocess", &test_ncm_spline_bspline_min_size_subprocess);
  g_test_add_func ("/ncm/spline_bspline/polynomial", &test_ncm_spline_bspline_polynomial);
  g_test_add_func ("/ncm/spline_bspline/gsl_reference", &test_ncm_spline_bspline_gsl_reference);
#if defined (HAVE_LAPACK) && defined (HAVE_DGBTRF_) && defined (HAVE_DGBTRS_)
  g_test_add_func ("/ncm/spline_bspline/band_lu_lapack", &test_ncm_spline_bspline_band_lu_lapack);
#endif /* defined (HAVE_LAPACK) && defined (HAVE_DGBTRF_) && defined (HAVE_DGBTRS_) */
  g_test_add_func ("/ncm/spline_bspline/end_knot_limit", &test_ncm_spline_bspline_end_knot_limit);
  g_test_add_func ("/ncm/spline_bspline/extrap_factor", &test_ncm_spline_bspline_extrap_factor);
  g_test_add_func ("/ncm/spline_bspline/band_lu_full_band", &test_ncm_spline_bspline_band_lu_full_band);
  g_test_add_func ("/ncm/spline_bspline/band_lu_zero_pivot", &test_ncm_spline_bspline_band_lu_zero_pivot);
  g_test_add_func ("/ncm/spline_bspline/large", &test_ncm_spline_bspline_large);
  g_test_add_func ("/ncm/spline_bspline/not_increasing", &test_ncm_spline_bspline_not_increasing);
  g_test_add_func ("/ncm/spline_bspline/not_increasing/subprocess", &test_ncm_spline_bspline_not_increasing_subprocess);
  g_test_add_func ("/ncm/spline_bspline/cond/uniform", &test_ncm_spline_bspline_cond_uniform);
  g_test_add_func ("/ncm/spline_bspline/cond/geometric", &test_ncm_spline_bspline_cond_geometric);
  g_test_add_func ("/ncm/spline_bspline/rounding_bound/weighted", &test_ncm_spline_bspline_rounding_bound_weighted);
  g_test_add_func ("/ncm/spline_bspline/rounding_bound/abort", &test_ncm_spline_bspline_rounding_bound_abort);
  g_test_add_func ("/ncm/spline_bspline/rounding_bound/abort/subprocess", &test_ncm_spline_bspline_rounding_bound_abort_subprocess);
  g_test_add_func ("/ncm/spline_bspline/tol_rounding_abort", &test_ncm_spline_bspline_tol_rounding_abort);
  g_test_add_func ("/ncm/spline_bspline/tol_rounding_abort/subprocess", &test_ncm_spline_bspline_tol_rounding_abort_subprocess);

  g_test_run ();
}

static gdouble
_gauss (const gdouble x)
{
  return exp (-0.5 * gsl_pow_2 ((x - GAUSS_MU) / GAUSS_SIGMA));
}

static void
_fill_gauss (NcmSpline *s, const guint n, const gboolean init)
{
  NcmVector *xv = ncm_vector_new (n);
  NcmVector *yv = ncm_vector_new (n);
  guint i;

  for (i = 0; i < n; i++)
  {
    const gdouble x = GAUSS_XF * i / (n - 1.0);

    ncm_vector_set (xv, i, x);
    ncm_vector_set (yv, i, _gauss (x));
  }

  ncm_spline_set (s, xv, yv, init);

  ncm_vector_free (xv);
  ncm_vector_free (yv);
}

static NcmSpline *
_new_gauss (const guint order, const guint n)
{
  NcmSpline *s = NCM_SPLINE (ncm_spline_bspline_new (order));

  _fill_gauss (s, n, TRUE);

  return s;
}

static gdouble
_max_midpoint_error (NcmSpline *s)
{
  NcmVector *xv = ncm_spline_peek_xv (s);
  const guint n = ncm_vector_len (xv);
  gdouble err   = 0.0;
  guint i;

  for (i = 0; i + 1 < n; i++)
  {
    const gdouble xm = 0.5 * (ncm_vector_get (xv, i) + ncm_vector_get (xv, i + 1));

    err = GSL_MAX (err, fabs (ncm_spline_eval (s, xm) - _gauss (xm)));
  }

  return err;
}

/* The polynomial p(x) = sum_j (-1)^j x^j / (j + 1) of degree d, its derivative of order m
 * and its integral over [a, b] */
static gdouble
_poly (const guint d, const guint m, const gdouble x)
{
  gdouble res = 0.0;
  guint j, q;

  for (j = m; j <= d; j++)
  {
    gdouble f = ((j % 2) ? -1.0 : 1.0) / (j + 1.0);

    for (q = 0; q < m; q++)
      f *= j - q;

    res += f * gsl_pow_uint (x, j - m);
  }

  return res;
}

static gdouble
_poly_integ (const guint d, const gdouble a, const gdouble b)
{
  gdouble res = 0.0;
  guint j;

  for (j = 0; j <= d; j++)
    res += ((j % 2) ? -1.0 : 1.0) / gsl_pow_2 (j + 1.0) * (gsl_pow_uint (b, j + 1) - gsl_pow_uint (a, j + 1));

  return res;
}

/* The spline of @order through @n samples with abscissas x_i = @x0 * @ratio^i, or
 * i / (@n - 1) when @ratio is 1, and zero values: the condition number does not depend on
 * the values, and zero samples have a zero rounding bound, so no grid is refused. */
static NcmSpline *
_new_zero (const guint order, const guint n, const gdouble x0, const gdouble ratio)
{
  NcmVector *xv = ncm_vector_new (n);
  NcmVector *yv = ncm_vector_new (n);
  NcmSpline *s;
  guint i;

  for (i = 0; i < n; i++)
  {
    ncm_vector_set (xv, i, (ratio == 1.0) ? i / (n - 1.0) : x0 * pow (ratio, i));
    ncm_vector_set (yv, i, 0.0);
  }

  s = NCM_SPLINE (ncm_spline_bspline_new_full (order, xv, yv, TRUE));

  ncm_vector_free (xv);
  ncm_vector_free (yv);

  return s;
}

/* The spline of @order through log (1 + x) on 101 samples from 0: 40 intervals that grow
 * from 1e-13 by a factor 1.5 each, then 60 intervals of the next width. The spacing is
 * graded where the values are below 1e-6 of the largest one. */
static NcmSpline *
_new_graded_log1p (const guint order)
{
  const guint n = 101;
  NcmVector *xv = ncm_vector_new (n);
  NcmVector *yv = ncm_vector_new (n);
  gdouble h     = 1.0e-13;
  gdouble x     = 0.0;
  NcmSpline *s;
  guint i;

  for (i = 0; i < n; i++)
  {
    ncm_vector_set (xv, i, x);
    ncm_vector_set (yv, i, log1p (x));

    x += h;

    if (i < 40)
      h *= 1.5;
  }

  s = NCM_SPLINE (ncm_spline_bspline_new_full (order, xv, yv, TRUE));

  ncm_vector_free (xv);
  ncm_vector_free (yv);

  return s;
}

static void
test_ncm_spline_bspline_order (void)
{
  NcmSplineBSpline *sbs = ncm_spline_bspline_new (4);

  g_assert_cmpuint (ncm_spline_bspline_get_order (sbs), ==, 4);
  ncm_spline_bspline_set_order (sbs, 6);
  g_assert_cmpuint (ncm_spline_bspline_get_order (sbs), ==, 6);

  ncm_spline_free (NCM_SPLINE (sbs));
}

/* The spline reproduces the values at the knots, at every order. */
static void
test_ncm_spline_bspline_interpolates (void)
{
  const guint orders[] = {4, 6, 8};
  guint o;

  for (o = 0; o < G_N_ELEMENTS (orders); o++)
  {
    NcmSpline *s  = _new_gauss (orders[o], 200);
    NcmVector *xv = ncm_spline_peek_xv (s);
    guint i;

    for (i = 0; i < 200; i++)
    {
      const gdouble x = ncm_vector_get (xv, i);

      ncm_assert_cmpdouble_e (ncm_spline_eval (s, x), ==, _gauss (x), 0.0, 1.0e-14);
    }

    ncm_spline_free (s);
  }
}

/* Bounds just above the table in the NcmSplineBSpline docs. */
static void
test_ncm_spline_bspline_accuracy (void)
{
  const struct
  {
    guint order;
    guint n;
    gdouble err;
  } cases[] = {
    {4,  100, 1.0e-06},
    {6,  100, 1.0e-08},
    {8,  100, 1.0e-10},
    {10, 100, 1.0e-12},
    {4,  500, 1.0e-09},
    {6,  500, 1.0e-13},
    {4, 2000, 1.0e-11},
    {6, 2000, 1.0e-14},
    {8, 2000, 1.0e-14},
  };

  guint c;

  for (c = 0; c < G_N_ELEMENTS (cases); c++)
  {
    NcmSpline *s = _new_gauss (cases[c].order, cases[c].n);

    g_assert_cmpfloat (_max_midpoint_error (s), <, cases[c].err);

    ncm_spline_free (s);
  }

  /* The cubic spline stays above machine precision where order 8 reaches it */
  {
    NcmSpline *s4 = _new_gauss (4, 2000);

    g_assert_cmpfloat (_max_midpoint_error (s4), >, 1.0e-12);

    ncm_spline_free (s4);
  }
}

static void
test_ncm_spline_bspline_deriv_integ (void)
{
  NcmSpline *s     = _new_gauss (8, 1000);
  const gdouble x0 = 1350.0;
  const gdouble g  = _gauss (x0);
  const gdouble u  = (x0 - GAUSS_MU) / GAUSS_SIGMA;
  const gdouble d1 = -u / GAUSS_SIGMA * g;
  const gdouble d2 = (u * u - 1.0) / gsl_pow_2 (GAUSS_SIGMA) * g;
  const gdouble a  = GAUSS_SIGMA * M_SQRT2;
  const gdouble ex = GAUSS_SIGMA * sqrt (M_PI / 2.0) * (erf ((GAUSS_XF - GAUSS_MU) / a) - erf (-GAUSS_MU / a));

  ncm_assert_cmpdouble_e (ncm_spline_eval_deriv (s, x0), ==, d1, 1.0e-11, 0.0);
  ncm_assert_cmpdouble_e (ncm_spline_eval_deriv2 (s, x0), ==, d2, 1.0e-9, 0.0);
  ncm_assert_cmpdouble_e (ncm_spline_eval_integ (s, 0.0, GAUSS_XF), ==, ex, 1.0e-12, 0.0);

  ncm_spline_free (s);
}

/* Outside the knots the integral is that of the extrapolated edge polynomial, like the
 * value. Polynomials of degree order - 1 are reproduced, so the integrals are exact up to
 * rounding (measured 6.5e-13 at most). */
static void
test_ncm_spline_bspline_integ_extrap (void)
{
  const gdouble lims[][2] = {
    {
      -0.5, 1.5
    }, {
      1.2, 1.7
    }, {
      -1.0, -0.5
    }, {
      0.3, 0.7
    }, {
      1.5, -0.5
    }
  };
  guint order;

  for (order = 2; order <= 4; order++)
  {
    NcmVector *xv = ncm_vector_new (50);
    NcmVector *yv = ncm_vector_new (50);
    NcmSpline *s;
    guint i;

    for (i = 0; i < 50; i++)
    {
      const gdouble x = i / 49.0;

      ncm_vector_set (xv, i, x);
      ncm_vector_set (yv, i, gsl_pow_uint (x, order - 1) - 2.0 * x);
    }

    s = NCM_SPLINE (ncm_spline_bspline_new_full (order, xv, yv, TRUE));

    for (i = 0; i < G_N_ELEMENTS (lims); i++)
    {
      const gdouble a  = lims[i][0];
      const gdouble b  = lims[i][1];
      const gdouble ex = (gsl_pow_uint (b, order) - gsl_pow_uint (a, order)) / order - (b * b - a * a);

      ncm_assert_cmpdouble_e (ncm_spline_eval_integ (s, a, b), ==, ex, 0.0, 1.0e-11);
    }

    ncm_spline_free (s);
    ncm_vector_free (xv);
    ncm_vector_free (yv);
  }
}

/* The top derivative is the degree's: (order - 1)! for x^(order - 1), and at orders 2
 * and 3 the first and second derivatives. The tolerance grows with the order: measured
 * 3e-10 at order 4 and 4e-6 at order 6 on 200 samples. */
static void
test_ncm_spline_bspline_deriv_nmax (void)
{
  const struct
  {
    guint order;
    gdouble reltol;
  } cases[] = {
    {4, 1.0e-8},
    {6, 1.0e-4},
  };

  const gdouble xs[] = {0.3, 0.9, 1.5};
  guint c, j;

  for (c = 0; c < G_N_ELEMENTS (cases); c++)
  {
    const guint deg = cases[c].order - 1;
    NcmVector *xv   = ncm_vector_new (200);
    NcmVector *yv   = ncm_vector_new (200);
    NcmSpline *s;
    guint i;

    for (i = 0; i < 200; i++)
    {
      const gdouble x = 2.0 * i / 199.0;

      ncm_vector_set (xv, i, x);
      ncm_vector_set (yv, i, gsl_pow_uint (x, deg));
    }

    s = NCM_SPLINE (ncm_spline_bspline_new_full (cases[c].order, xv, yv, TRUE));

    for (j = 0; j < G_N_ELEMENTS (xs); j++)
      ncm_assert_cmpdouble_e (ncm_spline_eval_deriv_nmax (s, xs[j]), ==, gsl_sf_fact (deg), cases[c].reltol, 0.0);

    ncm_spline_free (s);
    ncm_vector_free (xv);
    ncm_vector_free (yv);
  }

  {
    NcmSpline *s2 = _new_gauss (2, 200);
    NcmSpline *s3 = _new_gauss (3, 200);

    for (j = 0; j < G_N_ELEMENTS (xs); j++)
    {
      const gdouble x = 1000.0 * xs[j];

      g_assert_cmpfloat (ncm_spline_eval_deriv_nmax (s2, x), ==, ncm_spline_eval_deriv (s2, x));
      g_assert_cmpfloat (ncm_spline_eval_deriv_nmax (s3, x), ==, ncm_spline_eval_deriv2 (s3, x));
    }

    ncm_spline_free (s2);
    ncm_spline_free (s3);
  }
}

/* The breakpoints run from the first to the last sample, strictly increasing, one per
 * control point beyond the order (n - order + 2). On uniform samples the averaged knots of
 * an even order fall on samples. */
static void
test_ncm_spline_bspline_breakpoints (void)
{
  const guint orders[] = {4, 6, 8};
  guint o;

  for (o = 0; o < G_N_ELEMENTS (orders); o++)
  {
    NcmSpline *s  = _new_gauss (orders[o], 50);
    NcmVector *xv = ncm_spline_peek_xv (s);
    NcmVector *bv = ncm_spline_bspline_get_breakpoints (NCM_SPLINE_BSPLINE (s));
    const guint n = ncm_vector_len (bv);
    guint i;

    g_assert_cmpuint (n, ==, 50 - orders[o] + 2);
    g_assert_cmpfloat (ncm_vector_get (bv, 0), ==, ncm_vector_get (xv, 0));
    g_assert_cmpfloat (ncm_vector_get (bv, n - 1), ==, ncm_vector_get (xv, 49));

    for (i = 0; i + 1 < n; i++)
      g_assert_cmpfloat (ncm_vector_get (bv, i), <, ncm_vector_get (bv, i + 1));

    for (i = 1; i + 1 < n; i++)
    {
      const gdouble b = ncm_vector_get (bv, i);
      const guint k   = (guint) lround (b / (GAUSS_XF / 49.0));

      ncm_assert_cmpdouble_e (b, ==, ncm_vector_get (xv, k), 1.0e-14, 0.0);
    }

    ncm_vector_free (bv);
    ncm_spline_free (s);
  }
}

/* Releasing the workspace leaves the values, derivatives, integrals and breakpoints
 * unchanged, and a later preparation allocates it again. */
static void
test_ncm_spline_bspline_release_workspace (void)
{
  NcmSpline *s    = _new_gauss (6, 100);
  NcmSpline *ref  = _new_gauss (6, 100);
  const gdouble x = 0.37 * GAUSS_XF;

  ncm_spline_bspline_release_workspace (NCM_SPLINE_BSPLINE (s));
  ncm_spline_bspline_release_workspace (NCM_SPLINE_BSPLINE (s));

  g_assert_cmpfloat (ncm_spline_eval (s, x), ==, ncm_spline_eval (ref, x));
  g_assert_cmpfloat (ncm_spline_eval_deriv (s, x), ==, ncm_spline_eval_deriv (ref, x));
  g_assert_cmpfloat (ncm_spline_eval_integ (s, 0.0, x), ==, ncm_spline_eval_integ (ref, 0.0, x));
  g_assert_cmpfloat (ncm_spline_eval_deriv2 (s, x), ==, ncm_spline_eval_deriv2 (ref, x));
  g_assert_cmpfloat (ncm_spline_eval_deriv_nmax (s, x), ==, ncm_spline_eval_deriv_nmax (ref, x));
  g_assert_cmpfloat (ncm_spline_eval (s, -0.1), ==, ncm_spline_eval (ref, -0.1));
  g_assert_cmpfloat (ncm_spline_eval_integ (s, -0.1, GAUSS_XF + 0.1), ==, ncm_spline_eval_integ (ref, -0.1, GAUSS_XF + 0.1));

  {
    NcmVector *b_s   = ncm_spline_bspline_get_breakpoints (NCM_SPLINE_BSPLINE (s));
    NcmVector *b_ref = ncm_spline_bspline_get_breakpoints (NCM_SPLINE_BSPLINE (ref));

    g_assert_cmpuint (ncm_vector_len (b_s), ==, ncm_vector_len (b_ref));
    g_assert_cmpfloat (ncm_vector_get (b_s, 1), ==, ncm_vector_get (b_ref, 1));
    ncm_vector_free (b_s);
    ncm_vector_free (b_ref);
  }

  /* Release again after the derivatives and the integral */
  ncm_spline_bspline_release_workspace (NCM_SPLINE_BSPLINE (s));
  g_assert_cmpfloat (ncm_spline_eval (s, x), ==, ncm_spline_eval (ref, x));

  _fill_gauss (s, 120, TRUE);
  _fill_gauss (ref, 120, TRUE);
  g_assert_cmpfloat (ncm_spline_eval (s, x), ==, ncm_spline_eval (ref, x));

  ncm_spline_bspline_release_workspace (NCM_SPLINE_BSPLINE (s));
  _fill_gauss (s, 120, TRUE);
  g_assert_cmpfloat (ncm_spline_eval (s, x), ==, ncm_spline_eval (ref, x));

  ncm_spline_free (s);
  ncm_spline_free (ref);
}

/* A change of order rebuilds the workspace before the next preparation. */
static void
test_ncm_spline_bspline_reprepare (void)
{
  NcmSpline *s = _new_gauss (4, 500);
  gdouble err4, err8;

  err4 = _max_midpoint_error (s);
  ncm_spline_bspline_set_order (NCM_SPLINE_BSPLINE (s), 8);
  ncm_spline_prepare (s);
  err8 = _max_midpoint_error (s);

  g_assert_cmpfloat (err8, <, err4 / 100.0);

  ncm_spline_free (s);
}

static void
test_ncm_spline_bspline_serialize (void)
{
  NcmSpline *s      = _new_gauss (6, 200);
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmSpline *dup    = NCM_SPLINE (ncm_serialize_dup_obj (ser, G_OBJECT (s)));

  ncm_spline_prepare (dup);

  g_assert_true (NCM_IS_SPLINE_BSPLINE (dup));
  g_assert_cmpuint (ncm_spline_bspline_get_order (NCM_SPLINE_BSPLINE (dup)), ==, 6);
  ncm_assert_cmpdouble_e (ncm_spline_eval (dup, 1234.5), ==, ncm_spline_eval (s, 1234.5), 1.0e-14, 0.0);

  ncm_spline_free (dup);
  ncm_serialize_free (ser);
  ncm_spline_free (s);
}

/*
 * Largest differences of the pp-form reads from those of de Boor's recursion, over the
 * largest value of each quantity, printed by the test with TEST_PP_FORM_MEASURE set: 1.0e-15
 * in the value, 1.4e-15 in the first derivative, 3.1e-14 in the second. The derivative of
 * the highest order is constant on each interval; the pp-form returns one number there,
 * while the recursion carries a rounding that depends on the point, and the two differ by up
 * to 8.2e-4 (orders 8 to 10 on the geometric samples).
 */
#define TEST_PP_FORM_RELTOL (1.0e-12)
#define TEST_PP_FORM_NMAX_RELTOL (1.0e-1)

/* The samples of test_ncm_spline_bspline_pp_form(): x in [0, 4] in three layouts, y = sin (2 x) + 0.3 x */
static void
_pp_form_samples (NcmVector *xv, NcmVector *yv, const guint layout)
{
  const guint n = ncm_vector_len (xv);
  guint i;

  for (i = 0; i < n; i++)
  {
    const gdouble u = i / (n - 1.0);
    gdouble x;

    switch (layout)
    {
      case 0:
        x = 4.0 * u;
        break;
      case 1:
        x = 4.0 * (u + 0.8 * sin (2.0 * M_PI * u) / (2.0 * M_PI));
        break;
      default:
        x = 4.0 * expm1 (3.0 * u) / expm1 (3.0);
        break;
    }

    ncm_vector_set (xv, i, x);
    ncm_vector_set (yv, i, sin (2.0 * x) + 0.3 * x);
  }
}

/*
 * With pp-form the value and the first, second and highest derivatives are those of de
 * Boor's recursion up to rounding, for every order and three layouts of the samples:
 * uniform, spacing proportional to 1 + 0.8 cos (2 pi u), and geometric with the first
 * spacing 20 times smaller than the last, which puts several intervals in one cell of the
 * lookup table. The points cover the range, both sides outside it and every sample.
 * Outside the range the derivatives come from the same code and are equal. The derivative
 * of the highest order is compared within TEST_PP_FORM_NMAX_RELTOL.
 */
static void
test_ncm_spline_bspline_pp_form (void)
{
  const guint n      = 120;
  const guint n_eval = 4000;
  guint layout, order;

  for (layout = 0; layout < 3; layout++)
  {
    for (order = 2; order <= NCM_SPLINE_BSPLINE_MAX_ORDER; order++)
    {
      NcmVector *xv   = ncm_vector_new (n);
      NcmVector *yv   = ncm_vector_new (n);
      NcmSpline *s_db = NCM_SPLINE (ncm_spline_bspline_new (order));
      NcmSpline *s_pp = NCM_SPLINE (ncm_spline_bspline_new (order));
      gdouble diff[4] = {0.0, 0.0, 0.0, 0.0};
      gdouble peak[4] = {0.0, 0.0, 0.0, 0.0};
      guint j, q;

      _pp_form_samples (xv, yv, layout);
      ncm_spline_bspline_set_pp_form (NCM_SPLINE_BSPLINE (s_pp), TRUE);
      ncm_spline_set (s_db, xv, yv, TRUE);
      ncm_spline_set (s_pp, xv, yv, TRUE);

      for (j = 0; j <= n_eval + n; j++)
      {
        const gdouble x   = (j <= n_eval) ? -0.2 + 4.4 * j / n_eval : ncm_vector_get (xv, j - n_eval - 1);
        const gdouble r[] = {ncm_spline_eval (s_db, x), ncm_spline_eval_deriv (s_db, x), ncm_spline_eval_deriv2 (s_db, x), ncm_spline_eval_deriv_nmax (s_db, x)};
        const gdouble v[] = {ncm_spline_eval (s_pp, x), ncm_spline_eval_deriv (s_pp, x), ncm_spline_eval_deriv2 (s_pp, x), ncm_spline_eval_deriv_nmax (s_pp, x)};

        for (q = 0; q < 4; q++)
        {
          diff[q] = MAX (diff[q], fabs (v[q] - r[q]));
          peak[q] = MAX (peak[q], fabs (r[q]));

          if ((q > 0) && ((x < 0.0) || (x > 4.0)))
            g_assert_cmpfloat (v[q], ==, r[q]);
        }
      }

      if (g_getenv ("TEST_PP_FORM_MEASURE") != NULL)
        printf ("# layout %u order %2u: value %.1e, deriv %.1e, deriv2 %.1e, deriv_nmax %.1e\n",
                layout, order, diff[0] / peak[0], (peak[1] > 0.0) ? diff[1] / peak[1] : 0.0, (peak[2] > 0.0) ? diff[2] / peak[2] : 0.0,
                (peak[3] > 0.0) ? diff[3] / peak[3] : 0.0);

      for (q = 0; q < 4; q++)
        g_assert_cmpfloat (diff[q], <=, ((q < 3) ? TEST_PP_FORM_RELTOL : TEST_PP_FORM_NMAX_RELTOL) * peak[q]);

      /* The value at each end knot is the limit from outside */
      g_assert_cmpfloat (fabs (ncm_spline_eval (s_pp, nextafter (0.0, -1.0)) - ncm_spline_eval (s_pp, 0.0)), <=, TEST_PP_FORM_RELTOL * peak[0]);
      g_assert_cmpfloat (fabs (ncm_spline_eval (s_pp, nextafter (4.0, 5.0)) - ncm_spline_eval (s_pp, 4.0)), <=, TEST_PP_FORM_RELTOL * peak[0]);

      ncm_spline_free (s_db);
      ncm_spline_free (s_pp);
      ncm_vector_free (xv);
      ncm_vector_free (yv);
    }
  }
}

/*
 * pp-form is off by default, is kept by a serialized copy and by an empty copy, and takes
 * effect at a preparation: set on a prepared spline it leaves the reads unchanged until the
 * next preparation, and set off again it restores them at the following one.
 */
static void
test_ncm_spline_bspline_pp_form_property (void)
{
  NcmSpline *s        = _new_gauss (6, 200);
  NcmSpline *ref      = _new_gauss (6, 200);
  NcmSplineBSpline *b = NCM_SPLINE_BSPLINE (s);
  NcmSerialize *ser   = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmSpline *dup, *empty;
  gboolean pp_form = TRUE;
  guint j;

  g_assert_false (ncm_spline_bspline_get_pp_form (b));
  g_object_get (s, "pp-form", &pp_form, NULL);
  g_assert_false (pp_form);

  ncm_spline_bspline_set_pp_form (b, TRUE);
  g_assert_true (ncm_spline_bspline_get_pp_form (b));

  for (j = 0; j <= 500; j++)
    g_assert_cmpfloat (ncm_spline_eval (s, 2400.0 * j / 500.0), ==, ncm_spline_eval (ref, 2400.0 * j / 500.0));

  ncm_spline_prepare (s);

  for (j = 0; j <= 500; j++)
    ncm_assert_cmpdouble_e (ncm_spline_eval (s, 2400.0 * j / 500.0), ==, ncm_spline_eval (ref, 2400.0 * j / 500.0), 0.0, TEST_PP_FORM_RELTOL);

  dup   = NCM_SPLINE (ncm_serialize_dup_obj (ser, G_OBJECT (s)));
  empty = ncm_spline_copy_empty (s);

  g_assert_true (ncm_spline_bspline_get_pp_form (NCM_SPLINE_BSPLINE (dup)));
  g_assert_true (ncm_spline_bspline_get_pp_form (NCM_SPLINE_BSPLINE (empty)));

  ncm_spline_bspline_set_pp_form (b, FALSE);
  ncm_spline_prepare (s);

  for (j = 0; j <= 500; j++)
    g_assert_cmpfloat (ncm_spline_eval (s, 2400.0 * j / 500.0), ==, ncm_spline_eval (ref, 2400.0 * j / 500.0));

  ncm_spline_free (dup);
  ncm_spline_free (empty);
  ncm_serialize_free (ser);
  ncm_spline_free (ref);
  ncm_spline_free (s);
}

static void
test_ncm_spline_bspline_copy_empty (void)
{
  NcmSpline *s     = _new_gauss (6, 200);
  NcmSpline *empty = ncm_spline_copy_empty (s);

  g_assert_true (NCM_IS_SPLINE_BSPLINE (empty));
  g_assert_cmpuint (ncm_spline_bspline_get_order (NCM_SPLINE_BSPLINE (empty)), ==, 6);
  g_assert_cmpuint (ncm_spline_get_len (empty), ==, 0);

  /* Filling the copy leaves the original unchanged */
  _fill_gauss (empty, 50, TRUE);
  ncm_assert_cmpdouble_e (ncm_spline_eval (s, 700.0), ==, _gauss (700.0), 1.0e-9, 0.0);

  ncm_spline_free (empty);
  ncm_spline_free (s);

  /* The tolerances are copied, so the copy selects its own order */
  {
    NcmSpline *s_tol = NCM_SPLINE (ncm_spline_bspline_new_tol (1.0e-8, 1.0e-12));
    NcmSpline *e_tol = ncm_spline_copy_empty (s_tol);
    gdouble reltol, abstol;

    g_object_get (e_tol, "reltol", &reltol, "abstol", &abstol, NULL);
    g_assert_cmpfloat (reltol, ==, 1.0e-8);
    g_assert_cmpfloat (abstol, ==, 1.0e-12);

    _fill_gauss (e_tol, 100, TRUE);
    g_assert_cmpuint (ncm_spline_bspline_get_order (NCM_SPLINE_BSPLINE (e_tol)), ==, 6);

    ncm_spline_free (e_tol);
    ncm_spline_free (s_tol);
  }
}

/* The chosen order is the lowest even one meeting the tolerance, and the estimated error
 * agrees with the true one within a factor of two. */
static void
test_ncm_spline_bspline_tol (void)
{
  const struct
  {
    guint n;
    gdouble reltol;
    guint order;
  } cases[] = {
    { 100, 1.0e-06, 4},
    { 100, 1.0e-08, 6},
    { 100, 1.0e-10, 8},
    { 500, 1.0e-06, 4},
    { 500, 1.0e-10, 6},
    {2000, 1.0e-06, 4},
    {2000, 1.0e-14, 6},
  };

  guint c;

  for (c = 0; c < G_N_ELEMENTS (cases); c++)
  {
    NcmSplineBSpline *sbs = ncm_spline_bspline_new_tol (cases[c].reltol, 0.0);
    NcmSpline *s          = NCM_SPLINE (sbs);
    gdouble err;

    _fill_gauss (s, cases[c].n, TRUE);
    err = _max_midpoint_error (s);

    g_assert_cmpuint (ncm_spline_bspline_get_order (sbs), ==, cases[c].order);
    g_assert_cmpfloat (err, <=, cases[c].reltol);
    ncm_assert_cmpdouble_e (ncm_spline_bspline_get_achieved_error (sbs), ==, err, 0.5, 0.0);

    /*
     * The selection keeps the fit of the selected order: the spline of that order on the
     * same samples, up to the rounding of two compiled copies of the fit, also when
     * prepared again. Differences relative to the largest value, derivative or integral
     * over the points. Measured: equal bits without fused multiply-add; with
     * -march=x86-64-v3, where the copy for the first candidate order is compiled for that
     * constant, 2.1e-15, 6.6e-14 and 1.5e-16. The fit of order + 2 differs by the achieved
     * error, 2.7e-11 or more in four of the cases.
     */
    {
      NcmSpline *fixed     = _new_gauss (cases[c].order, cases[c].n);
      gdouble scale[3]     = {0.0, 0.0, 0.0};
      const gdouble tol[3] = {1.0e-13, 1.0e-12, 1.0e-14};
      guint pass, i;

      for (i = 0; i <= 44; i++)
      {
        const gdouble x = GAUSS_XF * (i - 2.0) / 40.0;

        scale[0] = GSL_MAX (scale[0], fabs (ncm_spline_eval (fixed, x)));
        scale[1] = GSL_MAX (scale[1], fabs (ncm_spline_eval_deriv (fixed, x)));
        scale[2] = GSL_MAX (scale[2], fabs (ncm_spline_eval_integ (fixed, 0.0, x)));
      }

      for (pass = 0; pass < 2; pass++)
      {
        for (i = 0; i <= 44; i++)
        {
          const gdouble x = GAUSS_XF * (i - 2.0) / 40.0;

          ncm_assert_cmpdouble_e (ncm_spline_eval (s, x), ==, ncm_spline_eval (fixed, x), 0.0, tol[0] * scale[0]);
          ncm_assert_cmpdouble_e (ncm_spline_eval_deriv (s, x), ==, ncm_spline_eval_deriv (fixed, x), 0.0, tol[1] * scale[1]);
          ncm_assert_cmpdouble_e (ncm_spline_eval_integ (s, 0.0, x), ==, ncm_spline_eval_integ (fixed, 0.0, x), 0.0, tol[2] * scale[2]);
        }

        ncm_spline_prepare (s);
        g_assert_cmpuint (ncm_spline_bspline_get_order (sbs), ==, cases[c].order);
      }

      /* The stability numbers are those of the selected order, not of its reference */
      ncm_assert_cmpdouble_e (ncm_spline_bspline_get_cond (sbs), ==,
                              ncm_spline_bspline_get_cond (NCM_SPLINE_BSPLINE (fixed)), 1.0e-12, 0.0);
      ncm_assert_cmpdouble_e (ncm_spline_bspline_get_rounding_bound (sbs), ==,
                              ncm_spline_bspline_get_rounding_bound (NCM_SPLINE_BSPLINE (fixed)), 1.0e-12, 0.0);

      ncm_spline_free (fixed);
    }

    ncm_spline_free (s);
  }

  /* reltol = 0 keeps the order set and reports no estimate */
  {
    NcmSpline *s = _new_gauss (10, 2000);

    g_assert_cmpuint (ncm_spline_bspline_get_order (NCM_SPLINE_BSPLINE (s)), ==, 10);
    g_assert_cmpfloat (ncm_spline_bspline_get_achieved_error (NCM_SPLINE_BSPLINE (s)), ==, 0.0);

    ncm_spline_free (s);
  }
}

/* 100 samples reach about 3e-11 at the highest order, so 1e-13 aborts. */
static void
test_ncm_spline_bspline_tol_unreachable (void)
{
  g_test_trap_subprocess ("/ncm/spline_bspline/tol_unreachable/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*cannot support a requested interpolation error*");
}

static void
test_ncm_spline_bspline_tol_unreachable_subprocess (void)
{
  NcmSpline *s = NCM_SPLINE (ncm_spline_bspline_new_tol (1.0e-13, 0.0));

  _fill_gauss (s, 100, TRUE);
}

/* The min-size error names the spline by its order. */
static void
test_ncm_spline_bspline_min_size (void)
{
  g_test_trap_subprocess ("/ncm/spline_bspline/min_size/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*min size for [NcmSplineBSpline[order 8]] is 8*");
}

static void
test_ncm_spline_bspline_min_size_subprocess (void)
{
  NcmSpline *s = NCM_SPLINE (ncm_spline_bspline_new (8));

  _fill_gauss (s, 5, TRUE);
}

/*
 * A spline of order k reproduces every polynomial of degree k - 1, so its value, its
 * derivatives of orders 1 to k - 1 and its integrals are the polynomial's up to rounding,
 * inside and outside the knots, and its derivative of order k is zero. Samples uniform on
 * [0.3, 2], n from k (one span) to k + 7, every order. The error grows with the order, the
 * derivative order and the number of samples: measured at most 1.3e-8 relative for the
 * derivatives (order 10, n = 17, ninth derivative) and 8.4e-10 for the integrals. With
 * k + 50 samples, inside the knots only: measured 1.7e-15 for the value and 2.0e-15 for
 * the integral.
 */
static void
test_ncm_spline_bspline_polynomial (void)
{
  const gdouble xs[]      = {-0.2, 0.3, 0.55, 1.0, 1.333, 2.0, 2.4};
  const gdouble lims[][2] = {
    {
      0.3, 2.0
    }, {
      0.5, 0.51
    }, {
      -0.5, 2.5
    }, {
      1.1, 1.9
    }, {
      2.1, 3.0
    }, {
      -1.0, 0.0
    }
  };
  const guint extra[] = {0, 1, 7, 50};
  guint k, e;

  for (k = 2; k <= NCM_SPLINE_BSPLINE_MAX_ORDER; k++)
  {
    for (e = 0; e < G_N_ELEMENTS (extra); e++)
    {
      const guint n         = k + extra[e];
      const gboolean inside = (extra[e] > 7);
      NcmVector *xv         = ncm_vector_new (n);
      NcmVector *yv         = ncm_vector_new (n);
      NcmSplineBSpline *sbs;
      NcmSpline *s;
      NcmBSpline *bs;
      const gdouble *t, *c;
      guint i, m;

      for (i = 0; i < n; i++)
      {
        const gdouble x = 0.3 + 1.7 * i / (n - 1.0);

        ncm_vector_set (xv, i, x);
        ncm_vector_set (yv, i, _poly (k - 1, 0, x));
      }

      sbs = ncm_spline_bspline_new_full (k, xv, yv, TRUE);
      s   = NCM_SPLINE (sbs);
      bs  = ncm_spline_bspline_dup_bspline (sbs);
      t   = ncm_vector_const_data (ncm_bspline_peek_knots (bs));
      c   = ncm_vector_const_data (ncm_bspline_peek_control_points (bs));

      for (i = 0; i < G_N_ELEMENTS (xs); i++)
      {
        const gdouble x = xs[i];

        if (inside && ((x < 0.3) || (x > 2.0)))
          continue;

        if (inside)
        {
          ncm_assert_cmpdouble_e (ncm_spline_eval (s, x), ==, _poly (k - 1, 0, x), 1.0e-13, 0.0);
          continue;
        }

        ncm_assert_cmpdouble_e (ncm_spline_eval (s, x), ==, _poly (k - 1, 0, x), 1.0e-7, 1.0e-7);

        for (m = 1; m < k; m++)
          ncm_assert_cmpdouble_e (_ncm_bspline_eval_deriv (k, n, t, c, m, x), ==, _poly (k - 1, m, x), 1.0e-7, 1.0e-7);

        g_assert_cmpfloat (_ncm_bspline_eval_deriv (k, n, t, c, k, x), ==, 0.0);
        ncm_assert_cmpdouble_e (ncm_spline_eval_deriv (s, x), ==, _poly (k - 1, 1, x), 1.0e-7, 1.0e-7);
        ncm_assert_cmpdouble_e (ncm_spline_eval_deriv2 (s, x), ==, _poly (k - 1, 2, x), 1.0e-7, 1.0e-7);
        ncm_assert_cmpdouble_e (ncm_spline_eval_deriv_nmax (s, x), ==, _poly (k - 1, k - 1, x), 1.0e-7, 1.0e-7);
      }

      for (i = 0; i < G_N_ELEMENTS (lims); i++)
      {
        const gdouble a = lims[i][0];
        const gdouble b = lims[i][1];

        if (inside && ((a < 0.3) || (b > 2.0)))
          continue;

        ncm_assert_cmpdouble_e (ncm_spline_eval_integ (s, a, b), ==, _poly_integ (k - 1, a, b),
                                inside ? 1.0e-13 : 1.0e-8, inside ? 0.0 : 1.0e-8);
      }

      ncm_bspline_free (bs);
      ncm_spline_free (s);
      ncm_vector_free (xv);
      ncm_vector_free (yv);
    }
  }
}

/*
 * Agreement with GSL's B-spline interpolation (gsl_bspline_init_interp(),
 * gsl_bspline_col_interp(), the pivoted banded LU, gsl_bspline_calc_deriv(),
 * gsl_bspline_calc_integ()), an independent implementation of the same method. A Gaussian
 * on 200 uniform samples, every order. The fit: knots within 4.3e-16, control points within
 * 5.7e-15 of the largest. The evaluation, on GSL's knots and control points: every
 * derivative order inside the knots equal without fused multiply-add and within 3.6e-15
 * with -march=x86-64-v3, up to 5% of the range outside within 1.0e-13, the value from the
 * basis functions within 7.8e-16. The spline itself inside the knots: value 8.9e-16, first
 * derivative 1.1e-13, second 2.1e-11, integral 7.8e-16. Outside the knots the spline
 * itself is not compared: at 5% of the range its value differs from GSL's by up to 1.7e-13
 * from the control point differences alone, since the evaluation agrees on equal control
 * points.
 */
static void
test_ncm_spline_bspline_gsl_reference (void)
{
  const guint n = 200;
  guint k;

  for (k = 2; k <= NCM_SPLINE_BSPLINE_MAX_ORDER; k++)
  {
    NcmVector *xv = ncm_vector_new (n);
    NcmVector *yv = ncm_vector_new (n);
    gsl_bspline_workspace *w;
    gsl_matrix *XB;
    gsl_vector_uint *piv;
    gsl_vector *gc;
    NcmSplineBSpline *sbs;
    NcmSpline *s;
    NcmBSpline *bs;
    const gdouble *t, *c;
    gdouble c_max = 0.0;
    guint i, m;

    for (i = 0; i < n; i++)
    {
      const gdouble x = 0.3 + 1.7 * i / (n - 1.0);

      ncm_vector_set (xv, i, x);
      ncm_vector_set (yv, i, exp (-0.5 * gsl_pow_2 ((x - 1.1) / 0.3)));
    }

    sbs = ncm_spline_bspline_new_full (k, xv, yv, TRUE);
    s   = NCM_SPLINE (sbs);
    bs  = ncm_spline_bspline_dup_bspline (sbs);
    t   = ncm_vector_const_data (ncm_bspline_peek_knots (bs));
    c   = ncm_vector_const_data (ncm_bspline_peek_control_points (bs));

    {
      gsl_vector_view gx = gsl_vector_view_array (ncm_vector_data (xv), n);
      gsl_vector_view gy = gsl_vector_view_array (ncm_vector_data (yv), n);

      w   = gsl_bspline_alloc_ncontrol (k, n);
      XB  = gsl_matrix_alloc (n, 3 * (k - 1) + 1);
      piv = gsl_vector_uint_alloc (n);
      gc  = gsl_vector_alloc (n);

      g_assert_cmpint (gsl_bspline_init_interp (&gx.vector, w), ==, GSL_SUCCESS);
      g_assert_cmpint (gsl_bspline_col_interp (&gx.vector, XB, w), ==, GSL_SUCCESS);
      g_assert_cmpint (gsl_linalg_LU_band_decomp (n, k - 1, k - 1, XB, piv), ==, GSL_SUCCESS);
      g_assert_cmpint (gsl_linalg_LU_band_solve (k - 1, k - 1, XB, piv, &gy.vector, gc), ==, GSL_SUCCESS);
    }

    for (i = 0; i < n + k; i++)
      ncm_assert_cmpdouble_e (t[i], ==, gsl_vector_get (w->knots, i), 1.0e-15, 0.0);

    for (i = 0; i < n; i++)
      c_max = GSL_MAX (c_max, fabs (gsl_vector_get (gc, i)));

    for (i = 0; i < n; i++)
      ncm_assert_cmpdouble_e (c[i], ==, gsl_vector_get (gc, i), 0.0, 1.0e-13 * c_max);

    for (i = 0; i <= 1100; i++)
    {
      const gdouble x       = 0.3 + 1.7 * (i - 50.0) / 1000.0;
      const gboolean inside = (x >= 0.3) && (x <= 2.0);
      const gdouble *gt     = w->knots->data;
      gdouble ref[NCM_SPLINE_BSPLINE_MAX_ORDER + 1];

      /* Up to the derivative of order k, zero in both, so ref[2] is set at order 2 */
      for (m = 0; m <= k; m++)
      {
        gsl_bspline_calc_deriv (x, gc, m, &ref[m], w);
        ncm_assert_cmpdouble_e (_ncm_bspline_eval_deriv (k, n, gt, gc->data, m, x), ==, ref[m],
                                inside ? 1.0e-13 : 1.0e-12, inside ? 1.0e-13 : 1.0e-12);
      }

      ncm_assert_cmpdouble_e (_ncm_bspline_eval (k, n, gt, gc->data, x), ==, ref[0], 4.0e-15, 4.0e-15);

      if (inside)
      {
        ncm_assert_cmpdouble_e (ncm_spline_eval (s, x), ==, ref[0], 1.0e-13, 1.0e-13);
        ncm_assert_cmpdouble_e (ncm_spline_eval_deriv (s, x), ==, ref[1], 1.0e-12, 1.0e-12);
        ncm_assert_cmpdouble_e (ncm_spline_eval_deriv2 (s, x), ==, ref[2], 1.0e-10, 1.0e-10);
      }
    }

    for (i = 0; i < 20; i++)
    {
      const gdouble a = 0.3 + 1.7 * i / 23.0;
      const gdouble b = 0.3 + 1.7 * (i + 3.3) / 23.0;
      gdouble ref;

      gsl_bspline_calc_integ (a, b, gc, &ref, w);
      ncm_assert_cmpdouble_e (ncm_spline_eval_integ (s, a, b), ==, ref, 1.0e-14, 0.0);
    }

    gsl_bspline_free (w);
    gsl_matrix_free (XB);
    gsl_vector_uint_free (piv);
    gsl_vector_free (gc);
    ncm_bspline_free (bs);
    ncm_spline_free (s);
    ncm_vector_free (xv);
    ncm_vector_free (yv);
  }
}

/*
 * The LU factorization without pivoting of the collocation matrix solves the system as
 * accurately as LAPACK's pivoted banded LU (DGBTRF/DGBTRS) on the same matrix: 2000 samples,
 * uniform on [0.3, 2] or geometric on [1e-3, 1e3], every order. LAPACK swaps rows from
 * order 6 on. Measured: residuals at most 2.6 epsilon max |y| for both, solutions differ by
 * at most 4.8e-14 of the largest.
 */
static void
test_ncm_spline_bspline_band_lu_lapack (void)
{
  const gsize n = 2000;
  guint grid, k;

  for (grid = 0; grid < 2; grid++)
  {
    for (k = 2; k <= NCM_SPLINE_BSPLINE_MAX_ORDER; k++)
    {
      const gsize p    = k - 1;
      const gsize ldab = _NCM_BSPLINE_BAND_LDAB (k);
      gdouble *x       = g_new (gdouble, n);
      gdouble *y       = g_new (gdouble, n);
      gdouble *t       = g_new (gdouble, n + k);
      gdouble *A       = g_new (gdouble, n * ldab);
      gdouble *ab_own  = g_new (gdouble, n * ldab);
      gdouble *ab_lp   = g_new (gdouble, n * ldab);
      gdouble *c_own   = g_new (gdouble, n);
      gdouble *c_lp    = g_new (gdouble, n);
      gint *ipiv       = g_new (gint, n);
      gdouble y_max    = 0.0;
      gdouble c_max    = 0.0;
      gsize i, j;

      for (i = 0; i < n; i++)
      {
        x[i]  = (grid == 0) ? 0.3 + 1.7 * i / (n - 1.0) : 1.0e-3 * pow (1.0e6, i / (n - 1.0));
        y[i]  = sin (3.0 * log (x[i])) + 0.1 * x[i];
        y_max = GSL_MAX (y_max, fabs (y[i]));
      }

      _ncm_bspline_interp_knots (k, n, x, 1, t);
      _ncm_bspline_collocation (k, n, t, x, 1, A);

      memcpy (ab_own, A, sizeof (gdouble) * n * ldab);
      memcpy (ab_lp, A, sizeof (gdouble) * n * ldab);
      memcpy (c_own, y, sizeof (gdouble) * n);
      memcpy (c_lp, y, sizeof (gdouble) * n);

      g_assert_cmpuint (_ncm_bspline_band_lu (n, p, ab_own), ==, 0);
      _ncm_bspline_band_solve (n, p, ab_own, c_own);

      g_assert_cmpint (ncm_lapack_dgbtrf (n, n, p, p, ab_lp, ldab, ipiv), ==, 0);
      g_assert_cmpint (ncm_lapack_dgbtrs ('N', n, p, p, 1, ab_lp, ldab, ipiv, c_lp, n), ==, 0);

      for (i = 0; i < n; i++)
        c_max = GSL_MAX (c_max, fabs (c_lp[i]));

      for (i = 0; i < n; i++)
      {
        const gsize j0 = (i > p) ? i - p : 0;
        const gsize j1 = GSL_MIN (n - 1, i + p);
        gdouble r_own  = -y[i];
        gdouble r_lp   = -y[i];

        for (j = j0; j <= j1; j++)
        {
          const gdouble a_ij = A[j * ldab + 2 * p + i - j];

          r_own += a_ij * c_own[j];
          r_lp  += a_ij * c_lp[j];
        }

        g_assert_cmpfloat (fabs (r_own), <=, 16.0 * GSL_DBL_EPSILON * y_max);
        g_assert_cmpfloat (fabs (r_lp), <=, 16.0 * GSL_DBL_EPSILON * y_max);
        ncm_assert_cmpdouble_e (c_own[i], ==, c_lp[i], 0.0, 1.0e-12 * c_max);
      }

      g_free (x);
      g_free (y);
      g_free (t);
      g_free (A);
      g_free (ab_own);
      g_free (ab_lp);
      g_free (c_own);
      g_free (c_lp);
      g_free (ipiv);
    }
  }
}

/*
 * The value at an end knot is the limit of the extrapolated value to the last bit. Samples
 * on [0, 1] and on [-1, 0], so that an end knot is 0: at the smallest subnormal distance
 * from it every term of the Taylor expansion but the constant one underflows, and the
 * extrapolated value is that constant.
 */
static void
test_ncm_spline_bspline_end_knot_limit (void)
{
  const guint n = 50;
  guint k, side;

  for (k = 2; k <= NCM_SPLINE_BSPLINE_MAX_ORDER; k++)
  {
    for (side = 0; side < 2; side++)
    {
      const gdouble x_out = (side == 0) ? -GSL_DBL_MIN * GSL_DBL_EPSILON : GSL_DBL_MIN * GSL_DBL_EPSILON;
      NcmVector *xv       = ncm_vector_new (n);
      NcmVector *yv       = ncm_vector_new (n);
      NcmSpline *s;
      guint i;

      for (i = 0; i < n; i++)
      {
        const gdouble x = i / (n - 1.0) - side;

        ncm_vector_set (xv, i, x);
        ncm_vector_set (yv, i, exp (-0.5 * gsl_pow_2 ((x - 0.1) / 0.3)) + 0.1 * x);
      }

      s = NCM_SPLINE (ncm_spline_bspline_new_full (k, xv, yv, TRUE));

      g_assert_cmpfloat (x_out, !=, 0.0);
      g_assert_cmpfloat (ncm_spline_eval (s, x_out), ==, ncm_spline_eval (s, 0.0));

      ncm_spline_free (s);
      ncm_vector_free (xv);
      ncm_vector_free (yv);
    }
  }
}

/*
 * The factor by which the extrapolation multiplies alternating changes of the samples, the
 * one of the NcmSplineBSpline docs: by linearity it is the value outside the knots of the
 * spline through y_i = (-1)^i. Uniform samples, 10 spacings beyond each end knot. Order 2
 * extrapolates the last segment, 1 + 2 * 10 = 21. Measured: 1.87e5 at order 6 and 1.63e8
 * at order 10, the same for 50, 200 and 2000 samples.
 */
static void
test_ncm_spline_bspline_extrap_factor (void)
{
  const struct
  {
    guint order;
    gdouble lo;
    gdouble hi;
  } cases[] = {
    {2,  21.0 * (1.0 - 1.0e-13), 21.0 * (1.0 + 1.0e-13)},
    {6,  1.0e5, 1.0e6},
    {10, 1.0e8, 1.0e9},
  };

  const guint n = 50;
  guint c, i;

  for (c = 0; c < G_N_ELEMENTS (cases); c++)
  {
    NcmVector *xv = ncm_vector_new (n);
    NcmVector *yv = ncm_vector_new (n);
    NcmSpline *s;

    for (i = 0; i < n; i++)
    {
      ncm_vector_set (xv, i, i);
      ncm_vector_set (yv, i, (i % 2) ? -1.0 : 1.0);
    }

    s = NCM_SPLINE (ncm_spline_bspline_new_full (cases[c].order, xv, yv, TRUE));

    g_assert_cmpfloat (fabs (ncm_spline_eval (s, -10.0)), >, cases[c].lo);
    g_assert_cmpfloat (fabs (ncm_spline_eval (s, -10.0)), <, cases[c].hi);
    g_assert_cmpfloat (fabs (ncm_spline_eval (s, n - 1.0 + 10.0)), >, cases[c].lo);
    g_assert_cmpfloat (fabs (ncm_spline_eval (s, n - 1.0 + 10.0)), <, cases[c].hi);

    ncm_spline_free (s);
    ncm_vector_free (xv);
    ncm_vector_free (yv);
  }
}

/*
 * The factorization and the solve on a matrix with every entry of the band nonzero. The
 * collocation matrix of the averaged knots has its outermost sub- and superdiagonal equal
 * to zero, so it does not reach the last row of each elimination step. A(i, j) = sin (i +
 * 2 j + 1) off the diagonal and 2 p + 2 + cos (i) on it, diagonally dominant, 40 x 40, p
 * from 1 to 9; the right-hand side is A times a known solution. Measured: at most 8.9e-16.
 * _ncm_bspline_band_solve2() solves that right-hand side and three times it in one pass:
 * the known solution and three times it, to the same tolerance.
 */
static void
test_ncm_spline_bspline_band_lu_full_band (void)
{
  const gsize n = 40;
  gsize p;

  for (p = 1; p < NCM_SPLINE_BSPLINE_MAX_ORDER; p++)
  {
    const gsize ldab = _NCM_BSPLINE_BAND_LDAB (p + 1);
    gdouble ab[40 * 28];
    gdouble b[40];
    gdouble b2[80];
    gsize i, j;

    memset (ab, 0, sizeof (ab));

    for (i = 0; i < n; i++)
    {
      const gsize j0 = (i > p) ? i - p : 0;
      const gsize j1 = GSL_MIN (n - 1, i + p);

      b[i] = 0.0;

      for (j = j0; j <= j1; j++)
      {
        const gdouble a_ij = (i == j) ? 2.0 * p + 2.0 + cos (i) : sin (i + 2.0 * j + 1.0);

        ab[j * ldab + 2 * p + i - j] = a_ij;
        b[i]                        += a_ij * (1.0 + 0.5 * sin (0.7 * j));
      }
    }

    for (i = 0; i < n; i++)
    {
      b2[2 * i]     = b[i];
      b2[2 * i + 1] = 3.0 * b[i];
    }

    g_assert_cmpuint (_ncm_bspline_band_lu (n, p, ab), ==, 0);
    _ncm_bspline_band_solve (n, p, ab, b);
    _ncm_bspline_band_solve2 (n, p, ab, b2);

    for (i = 0; i < n; i++)
    {
      ncm_assert_cmpdouble_e (b[i], ==, 1.0 + 0.5 * sin (0.7 * i), 1.0e-14, 0.0);
      ncm_assert_cmpdouble_e (b2[2 * i], ==, 1.0 + 0.5 * sin (0.7 * i), 1.0e-14, 0.0);
      ncm_assert_cmpdouble_e (b2[2 * i + 1], ==, 3.0 * (1.0 + 0.5 * sin (0.7 * i)), 1.0e-14, 0.0);
    }
  }
}

/*
 * The factorization returns j + 1 for a zero or non-finite pivot in column j. Tridiagonal
 * 4 x 4 matrices in the band storage of _NCM_BSPLINE_BAND_LDAB(2): A(i, j) is
 * ab[4 j + 2 + i - j].
 */
static void
test_ncm_spline_bspline_band_lu_zero_pivot (void)
{
  gdouble ab[16];
  gsize j;

  /* The identity plus A(0,1) = A(1,0) = 1: the pivot of column 1 is 1 - 1 */
  memset (ab, 0, sizeof (ab));

  for (j = 0; j < 4; j++)
    ab[4 * j + 2] = 1.0;

  ab[4 * 1 + 1] = 1.0;
  ab[4 * 0 + 3] = 1.0;
  g_assert_cmpuint (_ncm_bspline_band_lu (4, 1, ab), ==, 2);

  /* The identity with A(3,3) = NaN */
  memset (ab, 0, sizeof (ab));

  for (j = 0; j < 4; j++)
    ab[4 * j + 2] = 1.0;

  ab[4 * 3 + 2] = NAN;
  g_assert_cmpuint (_ncm_bspline_band_lu (4, 1, ab), ==, 4);
}

/*
 * Memory grows linearly with the number of samples: 200000 samples of order 6 need about
 * 30 MB, of which 26 MB are the band matrix. A workspace with an n x n matrix, as the one
 * of gsl_bspline_alloc_ncontrol(), would need 320 GB.
 */
static void
test_ncm_spline_bspline_large (void)
{
  const guint n = 200000;
  NcmSpline *s  = _new_gauss (6, n);
  NcmVector *xv = ncm_spline_peek_xv (s);
  guint i;

  for (i = 0; i < n; i += 997)
  {
    const gdouble x = ncm_vector_get (xv, i);

    ncm_assert_cmpdouble_e (ncm_spline_eval (s, x), ==, _gauss (x), 0.0, 1.0e-14);
  }

  g_assert_cmpfloat (_max_midpoint_error (s), <, 1.0e-14);

  ncm_spline_free (s);
}

/* Samples that are not strictly increasing abort the preparation; here two are equal. */
static void
test_ncm_spline_bspline_not_increasing (void)
{
  g_test_trap_subprocess ("/ncm/spline_bspline/not_increasing/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*samples are not strictly increasing*");
}

static void
test_ncm_spline_bspline_not_increasing_subprocess (void)
{
  NcmVector *xv = ncm_vector_new (20);
  NcmVector *yv = ncm_vector_new (20);
  guint i;

  for (i = 0; i < 20; i++)
  {
    ncm_vector_set (xv, i, (i < 10) ? i : i - 1.0);
    ncm_vector_set (yv, i, 1.0);
  }

  ncm_spline_bspline_new_full (4, xv, yv, TRUE);
}

/*
 * The condition number of the collocation matrix on uniform samples, the values of the
 * NcmSplineBSpline docs: measured 4.745868, 20.910593, 91.299280 and 445.068517 at orders
 * 4 to 10 on 200 samples. At order 2 the matrix is the identity: the condition number is 1
 * and the rounding bound is the double precision epsilon. Both are zero before the first
 * preparation, and the bound is zero for zero samples.
 */
static void
test_ncm_spline_bspline_cond_uniform (void)
{
  const struct
  {
    guint order;
    gdouble cond;
  } cases[] = {
    {4,    4.745868},
    {6,   20.910593},
    {8,   91.299280},
    {10, 445.068517},
  };

  guint c;

  {
    NcmSplineBSpline *sbs = ncm_spline_bspline_new (6);

    g_assert_cmpfloat (ncm_spline_bspline_get_cond (sbs), ==, 0.0);
    g_assert_cmpfloat (ncm_spline_bspline_get_rounding_bound (sbs), ==, 0.0);

    ncm_spline_free (NCM_SPLINE (sbs));
  }

  for (c = 0; c < G_N_ELEMENTS (cases); c++)
  {
    NcmSpline *s = _new_zero (cases[c].order, 200, 0.0, 1.0);

    ncm_assert_cmpdouble_e (ncm_spline_bspline_get_cond (NCM_SPLINE_BSPLINE (s)), ==, cases[c].cond, 1.0e-6, 0.0);
    g_assert_cmpfloat (ncm_spline_bspline_get_rounding_bound (NCM_SPLINE_BSPLINE (s)), ==, 0.0);

    ncm_spline_free (s);
  }

  {
    NcmVector *xv = ncm_vector_new (50);
    NcmVector *yv = ncm_vector_new (50);
    NcmSplineBSpline *sbs;
    guint i;

    for (i = 0; i < 50; i++)
    {
      ncm_vector_set (xv, i, i / 49.0);
      ncm_vector_set (yv, i, 3.0 + i / 49.0);
    }

    sbs = ncm_spline_bspline_new_full (2, xv, yv, TRUE);

    g_assert_cmpfloat (ncm_spline_bspline_get_cond (sbs), ==, 1.0);
    g_assert_cmpfloat (ncm_spline_bspline_get_rounding_bound (sbs), ==, DBL_EPSILON);

    ncm_spline_free (NCM_SPLINE (sbs));
    ncm_vector_free (xv);
    ncm_vector_free (yv);
  }
}

/*
 * The condition number on 200 samples in geometric progression, x_i = q^i, the limits of
 * the NcmSplineBSpline docs. Measured: 64.7 at order 4 and q = 1.66; 292 at order 6 and
 * q = 1.2, 1.4e23 at q = 1.3; 517 at order 8 and q = 1.08, 7.0e7 at q = 1.12.
 */
static void
test_ncm_spline_bspline_cond_geometric (void)
{
  const struct
  {
    guint order;
    gdouble ratio;
    gdouble lo;
    gdouble hi;
  } cases[] = {
    {4, 1.66, 1.0,    1.0e2},
    {6, 1.20, 1.0,    1.0e3},
    {6, 1.30, 1.0e20, 1.0e26},
    {8, 1.08, 1.0,    1.0e3},
    {8, 1.12, 1.0e6,  1.0e9},
  };

  guint c;

  for (c = 0; c < G_N_ELEMENTS (cases); c++)
  {
    NcmSpline *s       = _new_zero (cases[c].order, 200, 1.0, cases[c].ratio);
    const gdouble cond = ncm_spline_bspline_get_cond (NCM_SPLINE_BSPLINE (s));

    g_assert_cmpfloat (cond, >, cases[c].lo);
    g_assert_cmpfloat (cond, <, cases[c].hi);

    ncm_spline_free (s);
  }
}

/*
 * The rounding bound weighs the inverse of the collocation matrix by the absolute values
 * of the samples. On the graded samples of _new_graded_log1p() at order 6 the condition
 * number is 1.6e14, so the double precision epsilon times it is 3.6e-2, while the large
 * entries of the inverse multiply values below 1e-6 of the largest: the bound is 2.9e-10,
 * the spline is accepted, and its error at the interval midpoints, 6.7e-12 of the largest
 * value (7.4e-13 with -march=x86-64-v3), is below the bound.
 */
static void
test_ncm_spline_bspline_rounding_bound_weighted (void)
{
  NcmSpline *s          = _new_graded_log1p (6);
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE (s);
  NcmVector *xv         = ncm_spline_peek_xv (s);
  const guint n         = ncm_vector_len (xv);
  const gdouble cond    = ncm_spline_bspline_get_cond (sbs);
  const gdouble bound   = ncm_spline_bspline_get_rounding_bound (sbs);
  const gdouble y_max   = log1p (ncm_vector_get (xv, n - 1));
  gdouble err           = 0.0;
  guint i;

  for (i = 0; i + 1 < n; i++)
  {
    const gdouble xm = 0.5 * (ncm_vector_get (xv, i) + ncm_vector_get (xv, i + 1));

    err = GSL_MAX (err, fabs (ncm_spline_eval (s, xm) - log1p (xm)));
  }

  g_assert_cmpfloat (cond, >, 1.0e13);
  g_assert_cmpfloat (DBL_EPSILON * cond, >, 1.0e-3);
  g_assert_cmpfloat (bound, <, 1.0e-9);
  g_assert_cmpfloat (bound, <=, DBL_EPSILON * cond);
  g_assert_cmpfloat (bound, <, NCM_SPLINE_BSPLINE_ROUNDING_BOUND_MAX);
  g_assert_cmpfloat (err, <=, bound * y_max);

  ncm_spline_free (s);
}

/* The same samples at order 8 have a rounding bound of 1.1e5: the preparation aborts. */
static void
test_ncm_spline_bspline_rounding_bound_abort (void)
{
  g_test_trap_subprocess ("/ncm/spline_bspline/rounding_bound/abort/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*order 8 interpolation of 101 samples multiplies their rounding beyond use*");
}

static void
test_ncm_spline_bspline_rounding_bound_abort_subprocess (void)
{
  _new_graded_log1p (8);
}

/*
 * A tolerance below the rounding bound of the selected order aborts. The Gaussian on 500
 * uniform samples at reltol 1.7e-15: orders 4 and 6 have estimates of 5.2e-10 and 6.6e-14,
 * order 8 has 6.7e-16 and is selected, and its rounding bound is 4.1e-15; the last two are
 * the same with and without -march=x86-64-v3.
 */
static void
test_ncm_spline_bspline_tol_rounding_abort (void)
{
  g_test_trap_subprocess ("/ncm/spline_bspline/tol_rounding_abort/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*is below the bound*rounding of the 500 samples gives at the selected order 8*");
}

static void
test_ncm_spline_bspline_tol_rounding_abort_subprocess (void)
{
  NcmSpline *s = NCM_SPLINE (ncm_spline_bspline_new_tol (1.7e-15, 0.0));

  _fill_gauss (s, 500, TRUE);
}

