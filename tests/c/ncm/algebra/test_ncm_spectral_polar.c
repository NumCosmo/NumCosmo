/***************************************************************************
 *            test_ncm_spectral_polar.c
 *
 *  Wed Nov 11 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_ncm_spectral_polar.c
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
 * Minor contributions:
 * Caio Lima de Oliveira <caiolimadeoliveira@pm.me> (2026)
 * - /ncm/spectral_polar/radial and /ncm/spectral_polar/first_doubling.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>
#include "ncm/algebra/ncm_spectral_polar_private.h"

#include <math.h>
#include <glib.h>
#include <glib-object.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_gamma.h>

typedef struct _TestNcmSpectralPolar
{
  NcmSpectralPolar *sp;
  GArray *r_edges;
  GArray *theta_edges;
} TestNcmSpectralPolar;

/*
 * A Gaussian of width s centered at (cx, cy), normalized to 1 on the plane, and the number
 * of values the integrator asked for.
 */
typedef struct _TestGauss
{
  gdouble cx;
  gdouble cy;
  gdouble s;
  guint64 n_values;
} TestGauss;

/* 1 + r cos (3 theta) / 2 plus a Gaussian of amplitude A and width s at (cx, cy) */
typedef struct _TestSpike
{
  gdouble cx;
  gdouble cy;
  gdouble s;
  gdouble A;
} TestSpike;

/* exp (-r^2 / 2 sigma^2) (1 + cos (theta) / 2) */
typedef struct _TestRadial
{
  gdouble sigma;
  gdouble a;
  gdouble b;
} TestRadial;

/* (r^p + 2 (R - r)^p) (1 + cos (theta))^2, which is not symmetric under r -> R - r */
typedef struct _TestMonomial
{
  gdouble p;
  gdouble R;
} TestMonomial;

typedef struct _TestThread
{
  NcmSpectralPolar *sp;
  gdouble s;
  gdouble result;
} TestThread;

/* A NcmSpectralPolarF G with its user data, and the cosines and sines of the angles */
typedef struct _TestPolarAsTensor
{
  NcmSpectralPolarF G;
  gpointer G_data;
  GArray *cos_theta;
  GArray *sin_theta;
} TestPolarAsTensor;

void test_ncm_spectral_polar_new (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_free (TestNcmSpectralPolar *test, gconstpointer pdata);

void test_ncm_spectral_polar_defaults (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_serialize (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_weight (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_weight_monomials (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_weight_large_exponents (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_peak (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_peak_origin (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_peak_wrong_seed (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_peak_edges (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_power_laws (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_radial (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_radial_series (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_weight_grid (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_weight_grid_integral (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_first_doubling (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_retest (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_panels (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_bisect (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_level_cap (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_threads (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_max_depth (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_max_depth_no_error (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_max_depth_no_error_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_levels (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_levels_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_exponents (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_exponents_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_exponents_overflow (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_exponents_overflow_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_edges_order (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_edges_order_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_edge_ratio (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_edge_ratio_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_peak_edges_min_radial_panels (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_min_radial_panels (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_min_radial_panels_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_peak_edges_args (TestNcmSpectralPolar *test, gconstpointer pdata);
void test_ncm_spectral_polar_peak_edges_args_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata);

#define TEST_NCM_SPECTRAL_POLAR_ADD(name, func)                              \
        g_test_add ("/ncm/spectral_polar/" name, TestNcmSpectralPolar, NULL, \
                    &test_ncm_spectral_polar_new, &func, &test_ncm_spectral_polar_free)

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  TEST_NCM_SPECTRAL_POLAR_ADD ("defaults", test_ncm_spectral_polar_defaults);
  TEST_NCM_SPECTRAL_POLAR_ADD ("serialize", test_ncm_spectral_polar_serialize);
  TEST_NCM_SPECTRAL_POLAR_ADD ("weight", test_ncm_spectral_polar_weight);
  TEST_NCM_SPECTRAL_POLAR_ADD ("weight/monomials", test_ncm_spectral_polar_weight_monomials);
  TEST_NCM_SPECTRAL_POLAR_ADD ("weight/large_exponents", test_ncm_spectral_polar_weight_large_exponents);
  TEST_NCM_SPECTRAL_POLAR_ADD ("peak", test_ncm_spectral_polar_peak);
  TEST_NCM_SPECTRAL_POLAR_ADD ("peak/origin", test_ncm_spectral_polar_peak_origin);
  TEST_NCM_SPECTRAL_POLAR_ADD ("peak/wrong_seed", test_ncm_spectral_polar_peak_wrong_seed);
  TEST_NCM_SPECTRAL_POLAR_ADD ("peak_edges", test_ncm_spectral_polar_peak_edges);
  TEST_NCM_SPECTRAL_POLAR_ADD ("peak_edges/min_radial_panels", test_ncm_spectral_polar_peak_edges_min_radial_panels);
  TEST_NCM_SPECTRAL_POLAR_ADD ("power_laws", test_ncm_spectral_polar_power_laws);
  TEST_NCM_SPECTRAL_POLAR_ADD ("radial", test_ncm_spectral_polar_radial);
  TEST_NCM_SPECTRAL_POLAR_ADD ("radial/series", test_ncm_spectral_polar_radial_series);
  TEST_NCM_SPECTRAL_POLAR_ADD ("weight_grid", test_ncm_spectral_polar_weight_grid);
  TEST_NCM_SPECTRAL_POLAR_ADD ("weight_grid/integral", test_ncm_spectral_polar_weight_grid_integral);
  TEST_NCM_SPECTRAL_POLAR_ADD ("first_doubling", test_ncm_spectral_polar_first_doubling);
  TEST_NCM_SPECTRAL_POLAR_ADD ("retest", test_ncm_spectral_polar_retest);
  TEST_NCM_SPECTRAL_POLAR_ADD ("panels", test_ncm_spectral_polar_panels);
  TEST_NCM_SPECTRAL_POLAR_ADD ("bisect", test_ncm_spectral_polar_bisect);
  TEST_NCM_SPECTRAL_POLAR_ADD ("level_cap", test_ncm_spectral_polar_level_cap);
  TEST_NCM_SPECTRAL_POLAR_ADD ("threads", test_ncm_spectral_polar_threads);
  TEST_NCM_SPECTRAL_POLAR_ADD ("max_depth", test_ncm_spectral_polar_max_depth);
  TEST_NCM_SPECTRAL_POLAR_ADD ("max_depth/no_error", test_ncm_spectral_polar_max_depth_no_error);
  TEST_NCM_SPECTRAL_POLAR_ADD ("max_depth/no_error/subprocess", test_ncm_spectral_polar_max_depth_no_error_subprocess);
  TEST_NCM_SPECTRAL_POLAR_ADD ("levels", test_ncm_spectral_polar_levels);
  TEST_NCM_SPECTRAL_POLAR_ADD ("levels/subprocess", test_ncm_spectral_polar_levels_subprocess);
  TEST_NCM_SPECTRAL_POLAR_ADD ("exponents", test_ncm_spectral_polar_exponents);
  TEST_NCM_SPECTRAL_POLAR_ADD ("exponents/subprocess", test_ncm_spectral_polar_exponents_subprocess);
  TEST_NCM_SPECTRAL_POLAR_ADD ("exponents/overflow", test_ncm_spectral_polar_exponents_overflow);
  TEST_NCM_SPECTRAL_POLAR_ADD ("exponents/overflow/subprocess", test_ncm_spectral_polar_exponents_overflow_subprocess);
  TEST_NCM_SPECTRAL_POLAR_ADD ("edges_order", test_ncm_spectral_polar_edges_order);
  TEST_NCM_SPECTRAL_POLAR_ADD ("edges_order/subprocess", test_ncm_spectral_polar_edges_order_subprocess);
  TEST_NCM_SPECTRAL_POLAR_ADD ("edge_ratio", test_ncm_spectral_polar_edge_ratio);
  TEST_NCM_SPECTRAL_POLAR_ADD ("edge_ratio/subprocess", test_ncm_spectral_polar_edge_ratio_subprocess);
  TEST_NCM_SPECTRAL_POLAR_ADD ("min_radial_panels", test_ncm_spectral_polar_min_radial_panels);
  TEST_NCM_SPECTRAL_POLAR_ADD ("min_radial_panels/subprocess", test_ncm_spectral_polar_min_radial_panels_subprocess);
  TEST_NCM_SPECTRAL_POLAR_ADD ("peak_edges_args", test_ncm_spectral_polar_peak_edges_args);
  TEST_NCM_SPECTRAL_POLAR_ADD ("peak_edges_args/subprocess", test_ncm_spectral_polar_peak_edges_args_subprocess);

  g_test_run ();

  return 0;
}

/* Replaces the entries of edges by the n values of v */
static void
_set_edges (GArray *edges, const gdouble *v, guint n)
{
  g_array_set_size (edges, 0);
  g_array_append_vals (edges, v, n);
}

/* G = 1 */
static void
_one (gpointer user_data, gdouble r, guint n, const gdouble *theta, const gdouble *cos_theta, const gdouble *sin_theta, gdouble *fval)
{
  guint j;

  for (j = 0; j < n; j++)
    fval[j] = 1.0;
}

/*
 * The NcmSpectralTensorF of a TestPolarAsTensor: G at the tensor product of the radii x[0]
 * and the angles x[1], the angle running fastest, with the cosines and sines from libm.
 */
static void
_polar_as_tensor (guint n_vars, const guint *n, const gdouble * const *x, gdouble *fval, gpointer user_data)
{
  TestPolarAsTensor *pt = user_data;
  guint i, j;

  g_array_set_size (pt->cos_theta, n[1]);
  g_array_set_size (pt->sin_theta, n[1]);

  for (j = 0; j < n[1]; j++)
  {
    g_array_index (pt->cos_theta, gdouble, j) = cos (x[1][j]);
    g_array_index (pt->sin_theta, gdouble, j) = sin (x[1][j]);
  }

  for (i = 0; i < n[0]; i++)
    pt->G (pt->G_data, x[0][i], n[1], x[1], &g_array_index (pt->cos_theta, gdouble, 0),
           &g_array_index (pt->sin_theta, gdouble, 0), &fval[i * n[1]]);
}

/* The Gaussian of a TestGauss; checks the cosines and sines it is given */
static void
_gauss (gpointer user_data, gdouble r, guint n, const gdouble *theta, const gdouble *cos_theta, const gdouble *sin_theta, gdouble *fval)
{
  TestGauss *g = user_data;
  guint j;

  g->n_values += n;

  for (j = 0; j < n; j++)
  {
    const gdouble dx = r * cos_theta[j] - g->cx;
    const gdouble dy = r * sin_theta[j] - g->cy;

    /* cos and sin of theta up to libm rounding: the pair may be computed by one sincos call */
    g_assert_cmpfloat_with_epsilon (cos_theta[j], cos (theta[j]), 2.0 * GSL_DBL_EPSILON);
    g_assert_cmpfloat_with_epsilon (sin_theta[j], sin (theta[j]), 2.0 * GSL_DBL_EPSILON);

    fval[j] = exp (-0.5 * (dx * dx + dy * dy) / (g->s * g->s)) / (2.0 * M_PI * g->s * g->s);
  }
}

static void
_spike (gpointer user_data, gdouble r, guint n, const gdouble *theta, const gdouble *cos_theta, const gdouble *sin_theta, gdouble *fval)
{
  TestSpike *sk = user_data;
  guint j;

  for (j = 0; j < n; j++)
  {
    const gdouble dx = r * cos_theta[j] - sk->cx;
    const gdouble dy = r * sin_theta[j] - sk->cy;

    fval[j] = 1.0 + 0.5 * r * cos (3.0 * theta[j]) + sk->A * exp (-0.5 * (dx * dx + dy * dy) / (sk->s * sk->s));
  }
}

static void
_radial (gpointer user_data, gdouble r, guint n, const gdouble *theta, const gdouble *cos_theta, const gdouble *sin_theta, gdouble *fval)
{
  TestRadial *rd  = user_data;
  const gdouble g = exp (-0.5 * r * r / (rd->sigma * rd->sigma));
  guint j;

  for (j = 0; j < n; j++)
    fval[j] = g * (1.0 + 0.5 * cos_theta[j]);
}

/* G = (r^p + 2 (R - r)^p) (1 + cos (theta))^2, with p and R in the TestMonomial user_data */
static void
_monomial (gpointer user_data, gdouble r, guint n, const gdouble *theta, const gdouble *cos_theta, const gdouble *sin_theta, gdouble *fval)
{
  TestMonomial *mn  = user_data;
  const gdouble g_r = pow (r, mn->p) + 2.0 * pow (mn->R - r, mn->p);
  guint j;

  for (j = 0; j < n; j++)
    fval[j] = g_r * (1.0 + cos_theta[j]) * (1.0 + cos_theta[j]);
}

/*
 * The relative error of the integral of r^a (R - r)^b G over the disk with G of _monomial,
 * 3 pi R^(a + b + p + 1) (B (a + p + 1, b + 1) + 2 B (a + 1, b + p + 1)), with one radial panel
 * or, when split is TRUE, the two radial panels separated at R / 2.
 */
static gdouble
_monomial_error (TestNcmSpectralPolar *test, const gdouble a, const gdouble b, const gdouble p, const gdouble R, const gboolean split, const gdouble reltol)
{
  const gdouble r_edges[] = {0.0, 0.5 * R, R};
  const gdouble r_one[]   = {0.0, R};
  const gdouble t_edges[] = {0.0, 0.5 * M_PI, M_PI, 1.5 * M_PI, 2.0 * M_PI};
  const gdouble ln_scale  = log (3.0 * M_PI) + (a + b + p + 1.0) * log (R);
  const gdouble exact     = exp (ln_scale + gsl_sf_lnbeta (a + p + 1.0, b + 1.0)) + 2.0 * exp (ln_scale + gsl_sf_lnbeta (a + 1.0, b + p + 1.0));
  TestMonomial mn         = { p, R };
  GError *error           = NULL;
  gdouble res;

  if (split)
    _set_edges (test->r_edges, r_edges, G_N_ELEMENTS (r_edges));
  else
    _set_edges (test->r_edges, r_one, G_N_ELEMENTS (r_one));

  _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

  res = ncm_spectral_polar_integrate (test->sp, &_monomial, &mn, R, a, b, test->r_edges, test->theta_edges,
                                      reltol, 0.0, NULL, NULL, &error);
  g_assert_no_error (error);
  g_assert_true (gsl_finite (res));

  return fabs (res / exact - 1.0);
}

/* The radial factor of _radial, for the one-dimensional reference */
static gdouble
_radial_1d (gdouble r, gpointer user_data)
{
  TestRadial *rd = user_data;

  return exp (-0.5 * r * r / (rd->sigma * rd->sigma));
}

/* 1 below theta = 1 and 2 above: a jump at an angle that no bisection of [0, 2 pi] has as an edge */
static void
_step (gpointer user_data, gdouble r, guint n, const gdouble *theta, const gdouble *cos_theta, const gdouble *sin_theta, gdouble *fval)
{
  guint j;

  for (j = 0; j < n; j++)
    fval[j] = (theta[j] < 1.0) ? 1.0 : 2.0;
}

/*
 * The integral of the Gaussian on the unit disk, with weight r, from the edges of
 * ncm_spectral_polar_peak_edges() for a peak at (r_peak, theta_peak) of half widths L_r
 * and L_theta.
 */
static gdouble
_gauss_integral (TestNcmSpectralPolar *test, TestGauss *g, gdouble r_peak, gdouble theta_peak, gdouble L_r, gdouble L_theta, gdouble reltol, guint64 *n_eval)
{
  GError *error = NULL;
  gdouble res;

  ncm_spectral_polar_peak_edges (test->sp, 1.0, r_peak, theta_peak, L_r, L_theta, test->r_edges, test->theta_edges);
  res = ncm_spectral_polar_integrate (test->sp, &_gauss, g, 1.0, 1.0, 0.0, test->r_edges, test->theta_edges,
                                      reltol, 0.0, n_eval, NULL, &error);
  g_assert_no_error (error);

  return res;
}

static gpointer
_thread_integrate (gpointer data)
{
  TestThread *tt            = data;
  TestGauss g               = { 0.4 * cos (0.7), 0.4 * sin (0.7), tt->s, 0 };
  TestNcmSpectralPolar test = { tt->sp, g_array_new (FALSE, FALSE, sizeof (gdouble)), g_array_new (FALSE, FALSE, sizeof (gdouble)) };

  tt->result = _gauss_integral (&test, &g, 0.4, 0.7, tt->s, tt->s / 0.4, 1.0e-6, NULL);

  g_array_unref (test.r_edges);
  g_array_unref (test.theta_edges);

  return NULL;
}

void
test_ncm_spectral_polar_new (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  test->sp          = ncm_spectral_polar_new ();
  test->r_edges     = g_array_new (FALSE, FALSE, sizeof (gdouble));
  test->theta_edges = g_array_new (FALSE, FALSE, sizeof (gdouble));
}

void
test_ncm_spectral_polar_free (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  g_array_unref (test->r_edges);
  g_array_unref (test->theta_edges);
  NCM_TEST_FREE (ncm_spectral_polar_free, test->sp);
}

void
test_ncm_spectral_polar_defaults (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  NcmSpectralPolar *sp = test->sp;

  g_assert_cmpuint (ncm_spectral_polar_get_level_min (sp), ==, 3);
  g_assert_cmpuint (ncm_spectral_polar_get_level_cap (sp), ==, 7);
  g_assert_cmpuint (ncm_spectral_polar_get_max_depth (sp), ==, 30);
  g_assert_cmpfloat (ncm_spectral_polar_get_edge_ratio (sp), ==, 4.0);
  g_assert_cmpuint (ncm_spectral_polar_get_min_radial_panels (sp), ==, 2);

  ncm_spectral_polar_set_level_min (sp, 2);
  ncm_spectral_polar_set_level_cap (sp, 6);
  ncm_spectral_polar_set_max_depth (sp, 12);
  ncm_spectral_polar_set_edge_ratio (sp, 2.5);
  ncm_spectral_polar_set_min_radial_panels (sp, 3);
  g_assert_cmpuint (ncm_spectral_polar_get_level_min (sp), ==, 2);
  g_assert_cmpuint (ncm_spectral_polar_get_level_cap (sp), ==, 6);
  g_assert_cmpuint (ncm_spectral_polar_get_max_depth (sp), ==, 12);
  g_assert_cmpfloat (ncm_spectral_polar_get_edge_ratio (sp), ==, 2.5);
  g_assert_cmpuint (ncm_spectral_polar_get_min_radial_panels (sp), ==, 3);
}

/*
 * A copy made through NcmSerialize has the five properties of the original and gives the
 * same integral and the same number of evaluations.
 */
void
test_ncm_spectral_polar_serialize (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  NcmSerialize *ser         = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  TestGauss g               = { 0.4 * cos (0.7), 0.4 * sin (0.7), 0.02, 0 };
  TestNcmSpectralPolar copy = { NULL, test->r_edges, test->theta_edges };
  guint64 n_eval, n_eval_dup;
  gdouble res, res_dup;

  ncm_spectral_polar_set_level_min (test->sp, 2);
  ncm_spectral_polar_set_level_cap (test->sp, 6);
  ncm_spectral_polar_set_max_depth (test->sp, 12);
  ncm_spectral_polar_set_edge_ratio (test->sp, 2.5);
  ncm_spectral_polar_set_min_radial_panels (test->sp, 3);

  copy.sp = NCM_SPECTRAL_POLAR (ncm_serialize_dup_obj (ser, G_OBJECT (test->sp)));

  g_assert_cmpuint (ncm_spectral_polar_get_level_min (copy.sp), ==, 2);
  g_assert_cmpuint (ncm_spectral_polar_get_level_cap (copy.sp), ==, 6);
  g_assert_cmpuint (ncm_spectral_polar_get_max_depth (copy.sp), ==, 12);
  g_assert_cmpfloat (ncm_spectral_polar_get_edge_ratio (copy.sp), ==, 2.5);
  g_assert_cmpuint (ncm_spectral_polar_get_min_radial_panels (copy.sp), ==, 3);

  res     = _gauss_integral (test, &g, 0.4, 0.7, 0.02, 0.05, 1.0e-6, &n_eval);
  res_dup = _gauss_integral (&copy, &g, 0.4, 0.7, 0.02, 0.05, 1.0e-6, &n_eval_dup);

  g_assert_cmpfloat (res_dup, ==, res);
  g_assert_cmpuint (n_eval_dup, ==, n_eval);

  ncm_spectral_polar_free (copy.sp);
  ncm_serialize_free (ser);
}

/* G = 1: 2 pi R^(a + b + 1) B (a + 1, b + 1), with both power laws, each alone and none */
void
test_ncm_spectral_polar_weight (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble exponents[][2] = {
    {
      0.0, 0.0
    }, {
      1.0, 0.0
    }, {
      -0.43, 0.65
    }, {
      0.5, -0.5
    }, {
      3.0, 0.98
    }, {
      0.0, -0.9
    }, {
      -0.9, 0.0
    }
  };
  const gdouble radii[] = {1.0, 2.5};
  const gdouble reltol  = 1.0e-10;
  guint i, j;

  for (i = 0; i < G_N_ELEMENTS (exponents); i++)
  {
    for (j = 0; j < G_N_ELEMENTS (radii); j++)
    {
      const gdouble a         = exponents[i][0];
      const gdouble b         = exponents[i][1];
      const gdouble R         = radii[j];
      const gdouble r_edges[] = {0.0, 0.5 * R, R};
      const gdouble t_edges[] = {0.0, 0.5 * M_PI, M_PI, 1.5 * M_PI, 2.0 * M_PI};
      const gdouble exact     = 2.0 * M_PI * pow (R, a + b + 1.0) * gsl_sf_beta (a + 1.0, b + 1.0);
      GError *error           = NULL;
      gdouble res;

      _set_edges (test->r_edges, r_edges, G_N_ELEMENTS (r_edges));
      _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

      res = ncm_spectral_polar_integrate (test->sp, &_one, NULL, R, a, b, test->r_edges, test->theta_edges,
                                          reltol, 0.0, NULL, NULL, &error);
      g_assert_no_error (error);
      g_assert_cmpfloat (fabs (res / exact - 1.0), <=, reltol);
    }
  }
}

/*
 * G of _monomial with p = 0, 2, 3, which uses the moments of the Gauss-Jacobi rule up to
 * degree 3, for the exponents alpha - 1 and beta - 1 of a Beta population with alpha and
 * beta in [1, 4], R = 1, 2.5, and one radial panel or two. The largest relative error
 * measured in the 300 values is 3.6e-15.
 */
void
test_ncm_spectral_polar_weight_monomials (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble exponents[] = {0.0, 0.5, 1.0, 1.7, 3.0};
  const gdouble powers[]    = {0.0, 2.0, 3.0};
  const gdouble radii[]     = {1.0, 2.5};
  const gdouble reltol      = 1.0e-10;
  gdouble max_err           = 0.0;
  guint i, j, k, l, m;

  for (i = 0; i < G_N_ELEMENTS (exponents); i++)
  {
    for (j = 0; j < G_N_ELEMENTS (exponents); j++)
    {
      for (k = 0; k < G_N_ELEMENTS (powers); k++)
      {
        for (l = 0; l < G_N_ELEMENTS (radii); l++)
        {
          for (m = 0; m < 2; m++)
          {
            const gdouble err = _monomial_error (test, exponents[i], exponents[j], powers[k], radii[l], m == 1, reltol);

            max_err = GSL_MAX (max_err, err);
          }
        }
      }
    }
  }

  g_test_message ("largest relative error: %.1e", max_err);
  g_assert_cmpfloat (max_err, <=, 4.0e-13);
}

/*
 * The same integrals for exponents from 50 to 1000, which include those where the weights
 * of gsl_integration_fixed_jacobi are not finite (160 or more), with one radial panel. With
 * the two radial panels each one evaluates one of the power laws as a factor of the
 * integrand, a product that loses accuracy when both exponents are large. The largest
 * relative error measured is 3.1e-13, at a = b = 300.
 */
void
test_ncm_spectral_polar_weight_large_exponents (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble exponents[][2] = {
    {
      50.0, 0.0
    }, {
      0.0, 50.0
    }, {
      160.0, 0.0
    }, {
      0.0, 160.0
    }, {
      200.0, 3.0
    }, {
      3.0, 200.0
    }, {
      100.0, 100.0
    }, {
      300.0, 300.0
    }, {
      1000.0, 0.0
    }, {
      0.0, 1000.0
    }
  };
  const gdouble powers[] = {0.0, 2.0, 3.0};
  const gdouble radii[]  = {1.0, 2.5};
  const gdouble reltol   = 1.0e-10;
  guint i, k, l;

  for (i = 0; i < G_N_ELEMENTS (exponents); i++)
  {
    const gdouble a = exponents[i][0];
    const gdouble b = exponents[i][1];
    gdouble max_err = 0.0;

    for (k = 0; k < G_N_ELEMENTS (powers); k++)
    {
      for (l = 0; l < G_N_ELEMENTS (radii); l++)
      {
        /* R^(a + b + p + 1) is above the largest double for R = 2.5 and a + b = 1000 */
        if ((a + b > 700.0) && (radii[l] > 1.0))
          continue;

        max_err = GSL_MAX (max_err, _monomial_error (test, a, b, powers[k], radii[l], FALSE, reltol));
      }
    }

    g_test_message ("a = %g, b = %g: largest relative error %.1e", a, b, max_err);
    g_assert_cmpfloat (max_err, <=, 3.0e-11);
  }
}

/* A Gaussian inside the disk, of widths from 0.005 to 0.05, with the edges of its own peak */
void
test_ncm_spectral_polar_peak (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble widths[] = {0.005, 0.02, 0.05};
  const gdouble reltol   = 1.0e-6;
  guint i;

  for (i = 0; i < G_N_ELEMENTS (widths); i++)
  {
    TestGauss g = { 0.4 * cos (0.7), 0.4 * sin (0.7), widths[i], 0 };
    guint64 n_eval;
    const gdouble res = _gauss_integral (test, &g, 0.4, 0.7, widths[i], widths[i] / 0.4, reltol, &n_eval);

    g_assert_cmpfloat (fabs (res - 1.0), <=, reltol);
    g_assert_cmpuint (n_eval, ==, g.n_values);
  }
}

/* A Gaussian at the origin: angular half width above pi / 4, four equal angular panels */
void
test_ncm_spectral_polar_peak_origin (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble reltol = 1.0e-6;
  TestGauss g          = { 0.0, 0.0, 0.05, 0 };
  const gdouble res    = _gauss_integral (test, &g, 0.0, 0.0, 0.05, G_MAXDOUBLE, reltol, NULL);

  g_assert_cmpuint (test->theta_edges->len, ==, 5);
  g_assert_cmpfloat (fabs (res - 1.0), <=, reltol);
}

/* Edges made for a peak 15 widths away and 10 times wider: same accuracy, more evaluations */
void
test_ncm_spectral_polar_peak_wrong_seed (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble reltol = 1.0e-6;
  const gdouble s      = 0.01;
  TestGauss g          = { 0.4 * cos (0.7), 0.4 * sin (0.7), s, 0 };
  guint64 n_right, n_wrong;
  const gdouble right = _gauss_integral (test, &g, 0.4, 0.7, s, s / 0.4, reltol, &n_right);
  const gdouble wrong = _gauss_integral (test, &g, 0.55, 0.2, 10.0 * s, 10.0 * s / 0.4, reltol, &n_wrong);

  g_assert_cmpfloat (fabs (right - 1.0), <=, reltol);
  g_assert_cmpfloat (fabs (wrong - 1.0), <=, reltol);
  g_assert_cmpuint (n_wrong, >, n_right);
}

/*
 * The edges cover [0, R] and [theta_peak - pi, theta_peak + pi], ascending, with the peak
 * at the center of a panel in each direction.
 */
void
test_ncm_spectral_polar_peak_edges (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble R = 2.0, r_peak = 0.7, theta_peak = -1.3, L_r = 0.01, L_theta = 0.02;
  gboolean found = FALSE;
  guint i;

  ncm_spectral_polar_peak_edges (test->sp, R, r_peak, theta_peak, L_r, L_theta, test->r_edges, test->theta_edges);

  g_assert_cmpfloat (g_array_index (test->r_edges, gdouble, 0), ==, 0.0);
  g_assert_cmpfloat (g_array_index (test->r_edges, gdouble, test->r_edges->len - 1), ==, R);
  g_assert_cmpfloat (g_array_index (test->theta_edges, gdouble, 0), ==, theta_peak - M_PI);
  g_assert_cmpfloat (g_array_index (test->theta_edges, gdouble, test->theta_edges->len - 1), ==, theta_peak + M_PI);

  for (i = 0; i + 1 < test->r_edges->len; i++)
  {
    const gdouble e0 = g_array_index (test->r_edges, gdouble, i);
    const gdouble e1 = g_array_index (test->r_edges, gdouble, i + 1);

    g_assert_cmpfloat (e0, <, e1);

    if ((e0 == r_peak - L_r) && (e1 == r_peak + L_r))
      found = TRUE;
  }

  g_assert_true (found);
  found = FALSE;

  for (i = 0; i + 1 < test->theta_edges->len; i++)
  {
    const gdouble e0 = g_array_index (test->theta_edges, gdouble, i);
    const gdouble e1 = g_array_index (test->theta_edges, gdouble, i + 1);

    g_assert_cmpfloat (e0, <, e1);

    if ((e0 == theta_peak - L_theta) && (e1 == theta_peak + L_theta))
      found = TRUE;
  }

  g_assert_true (found);
}

/*
 * With min-radial-panels 4 the radial edges are those of min-radial-panels 1 plus R / 4,
 * R / 2 and 3 R / 4, none of which is within L_r / 4 of a peak edge here.
 */
void
test_ncm_spectral_polar_peak_edges_min_radial_panels (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble R = 2.0, r_peak = 0.7, theta_peak = -1.3, L_r = 0.01, L_theta = 0.02;
  const gdouble extra[] = {0.25 * R, 0.5 * R, 0.75 * R};
  GArray *r_one         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  guint i, j, n_extra = 0;

  ncm_spectral_polar_set_min_radial_panels (test->sp, 1);
  ncm_spectral_polar_peak_edges (test->sp, R, r_peak, theta_peak, L_r, L_theta, r_one, test->theta_edges);
  ncm_spectral_polar_set_min_radial_panels (test->sp, 4);
  ncm_spectral_polar_peak_edges (test->sp, R, r_peak, theta_peak, L_r, L_theta, test->r_edges, test->theta_edges);

  g_assert_cmpuint (test->r_edges->len, ==, r_one->len + G_N_ELEMENTS (extra));

  for (i = 0; i + 1 < test->r_edges->len; i++)
    g_assert_cmpfloat (g_array_index (test->r_edges, gdouble, i), <, g_array_index (test->r_edges, gdouble, i + 1));

  for (i = 0; i < test->r_edges->len; i++)
  {
    const gdouble x = g_array_index (test->r_edges, gdouble, i);
    gboolean in_one = FALSE;

    for (j = 0; j < r_one->len; j++)
      if (g_array_index (r_one, gdouble, j) == x)
        in_one = TRUE;

    if (!in_one)
    {
      g_assert_cmpfloat (x, ==, extra[n_extra]);
      n_extra++;
    }
  }

  g_assert_cmpuint (n_extra, ==, G_N_ELEMENTS (extra));
  g_array_unref (r_one);
}

/*
 * Both power laws with a function of r and theta, against the QAWS rule of GSL for
 * 2 pi int_0^1 r^a (1 - r)^b exp (-r^2 / 2 sigma^2) dr, with radial edges that put the two
 * power laws on different panels and with one radial panel that carries both.
 */
void
test_ncm_spectral_polar_power_laws (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble exponents[][2] = {
    {
      -0.43, 0.65
    }, {
      0.92, 0.98
    }, {
      3.0, 0.0
    }, {
      -0.5, -0.5
    }
  };
  const gdouble r_edges[]       = {0.0, 0.25, 0.5, 1.0};
  const gdouble r_edges_one[]   = {0.0, 1.0};
  const gdouble t_edges[]       = {-M_PI, -0.5 * M_PI, 0.0, 0.5 * M_PI, M_PI};
  const gdouble reltol          = 1.0e-9;
  gsl_integration_workspace *ws = gsl_integration_workspace_alloc (1000);
  guint i;

  _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

  for (i = 0; i < 2 * G_N_ELEMENTS (exponents); i++)
  {
    const guint ie                  = i % G_N_ELEMENTS (exponents);
    TestRadial rd                   = { 0.3, exponents[ie][0], exponents[ie][1] };
    gsl_integration_qaws_table *tab = gsl_integration_qaws_table_alloc (rd.a, rd.b, 0, 0);
    gsl_function F                  = { &_radial_1d, &rd };
    GError *error                   = NULL;
    gdouble ref, ref_err, res;

    if (i < G_N_ELEMENTS (exponents))
      _set_edges (test->r_edges, r_edges, G_N_ELEMENTS (r_edges));
    else
      _set_edges (test->r_edges, r_edges_one, G_N_ELEMENTS (r_edges_one));

    gsl_integration_qaws (&F, 0.0, 1.0, tab, 0.0, 1.0e-13, 1000, ws, &ref, &ref_err);
    ref *= 2.0 * M_PI;

    res = ncm_spectral_polar_integrate (test->sp, &_radial, &rd, 1.0, rd.a, rd.b, test->r_edges, test->theta_edges,
                                        reltol, 0.0, NULL, NULL, &error);
    g_assert_no_error (error);
    g_assert_cmpfloat (fabs (res / ref - 1.0), <=, reltol);

    gsl_integration_qaws_table_free (tab);
  }

  gsl_integration_workspace_free (ws);
}

/* rho (r) = (1 + 2 r^2) exp (-r), the radial factor of test_ncm_spectral_polar_radial() */
static gdouble
_rho (gdouble r)
{
  return (1.0 + 2.0 * r * r) * exp (-r);
}

static void
_radial_rho (gpointer user_data, guint n, const gdouble *r, gdouble *rho)
{
  guint i;

  for (i = 0; i < n; i++)
    rho[i] = _rho (r[i]);
}

/* The Gaussian of a TestGauss times rho (r): what _ncm_spectral_polar_integrate_radial() integrates */
static void
_gauss_rho (gpointer user_data, gdouble r, guint n, const gdouble *theta, const gdouble *cos_theta, const gdouble *sin_theta, gdouble *fval)
{
  guint j;

  _gauss (user_data, r, n, theta, cos_theta, sin_theta, fval);

  for (j = 0; j < n; j++)
    fval[j] *= _rho (r);
}

/*
 * _ncm_spectral_polar_integrate_radial() with a radial factor is ncm_spectral_polar_integrate()
 * of G times that factor, up to rounding, with power laws at both ends, for passes of every
 * size (level-min 0 makes passes of 1 to 5 radii, below the vectorized weights) and for the
 * peak edges and a single radial panel
 */
void
test_ncm_spectral_polar_radial (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble exponents[][2] = {
    {
      0.0, 0.0
    }, {
      -0.43, 0.65
    }, {
      1.0, 0.0
    }, {
      2.5, 1.5
    }
  };
  const gdouble r_edges_one[] = {0.0, 1.0};
  const gdouble t_edges[]     = {-M_PI, 0.0, M_PI};
  const gdouble reltol        = 1.0e-9;
  guint i;

  ncm_spectral_polar_set_level_min (test->sp, 0);

  for (i = 0; i < 2 * G_N_ELEMENTS (exponents); i++)
  {
    const guint ie  = i % G_N_ELEMENTS (exponents);
    const gdouble a = exponents[ie][0];
    const gdouble b = exponents[ie][1];
    TestGauss g     = { 0.4 * cos (0.7), 0.4 * sin (0.7), 0.2, 0 };
    GError *error   = NULL;
    gdouble res_full, res;

    if (i < G_N_ELEMENTS (exponents))
    {
      ncm_spectral_polar_peak_edges (test->sp, 1.0, 0.4, 0.7, 0.2, 0.5, test->r_edges, test->theta_edges);
    }
    else
    {
      _set_edges (test->r_edges, r_edges_one, G_N_ELEMENTS (r_edges_one));
      _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));
    }

    res_full = _ncm_spectral_polar_integrate_radial (test->sp, &_gauss, &_radial_rho, &g, 1.0, a, b, test->r_edges, test->theta_edges,
                                                     reltol, 0.0, NULL, NULL, &error);
    g_assert_no_error (error);
    res = ncm_spectral_polar_integrate (test->sp, &_gauss_rho, &g, 1.0, a, b, test->r_edges, test->theta_edges,
                                        reltol, 0.0, NULL, NULL, &error);
    g_assert_no_error (error);

    g_assert_cmpfloat (res, >, 0.0);
    /* The largest relative difference measured in the eight cases is 1.1e-16 */
    ncm_assert_cmpdouble_e (res_full, ==, res, 1.0e-14, 0.0);
  }
}

/* A second radial factor, for the series of _ncm_spectral_polar_integrate_radial_series() */
static gdouble
_rho_2 (gdouble r)
{
  return 1.0 / (1.0 + r);
}

static void
_radial_rho_2 (gpointer user_data, guint n, const gdouble *r, gdouble *rho)
{
  guint i;

  for (i = 0; i < n; i++)
    rho[i] = _rho_2 (r[i]);
}

/* The series sum_k c[k] T_k (x), k < N, by the recurrence of Clenshaw */
static gdouble
_series_eval (const gdouble *c, guint N, gdouble x)
{
  gdouble b1 = 0.0;
  gdouble b2 = 0.0;
  guint k;

  for (k = N - 1; k >= 1; k--)
  {
    const gdouble b0 = c[k] + 2.0 * x * b1 - b2;

    b2 = b1;
    b1 = b0;
  }

  return c[0] + x * b1 - b2;
}

/*
 * The integral of r^a (R - r)^b rho (r) times the radial series of every panel: on each panel
 * a Gauss-Jacobi rule of 24 nodes more than the series has coefficients, with the power law
 * of an end in its weight on the panels that touch that end.
 */
static gdouble
_series_integral (GArray *series, GArray *coeffs, gdouble R, gdouble a, gdouble b, gdouble (*rho) (gdouble))
{
  gdouble sum = 0.0;
  guint p, q;

  for (p = 0; p < series->len; p++)
  {
    const NcmSpectralPolarRadialSeries *sp = &g_array_index (series, NcmSpectralPolarRadialSeries, p);
    const gdouble *c                       = &g_array_index (coeffs, gdouble, sp->offset);
    const gdouble mid                      = 0.5 * (sp->ra + sp->rb);
    const gdouble half                     = 0.5 * (sp->rb - sp->ra);
    const gdouble ca                       = (sp->ra == 0.0) ? a : 0.0;
    const gdouble cb                       = (sp->rb == R) ? b : 0.0;
    const guint nq                         = sp->n_coeffs + 24;
    gsl_integration_fixed_workspace *ws    = gsl_integration_fixed_alloc (gsl_integration_fixed_jacobi, nq, -1.0, 1.0, cb, ca);
    const gdouble *xn                      = gsl_integration_fixed_nodes (ws);
    const gdouble *wn                      = gsl_integration_fixed_weights (ws);
    gdouble acc                            = 0.0;

    for (q = 0; q < nq; q++)
    {
      const gdouble r = mid + half * xn[q];
      gdouble f       = _series_eval (c, sp->n_coeffs, xn[q]) * rho (r);

      if (sp->ra != 0.0)
        f *= pow (r, a);

      if (sp->rb != R)
        f *= pow (R - r, b);

      acc += wn[q] * f;
    }

    sum += pow (half, 1.0 + ca + cb) * acc;
    gsl_integration_fixed_free (ws);
  }

  return sum;
}

/* The polynomial 1 + 2 r - r^2 + r^3 / 2 of /ncm/spectral_polar/weight_grid, in powers of r */
static const gdouble test_wg_poly[] = {1.0, 2.0, -1.0, 0.5};

/* The factor u_j (r) = 1 + j r of /ncm/spectral_polar/weight_grid */
static void
_wg_fa (guint j, guint n, const gdouble *r, gdouble *f, gpointer user_data)
{
  guint i;

  for (i = 0; i < n; i++)
    f[i] = 1.0 + j * r[i];
}

/* The factor v_l (r) = 1 + l r^2 of /ncm/spectral_polar/weight_grid */
static void
_wg_fb (guint l, guint n, const gdouble *r, gdouble *f, gpointer user_data)
{
  guint i;

  for (i = 0; i < n; i++)
    f[i] = 1.0 + l * r[i] * r[i];
}

/* The factors of /ncm/spectral_polar/weight_grid/integral: u_0 = 1 and u_1 = rho of _rho() */
static void
_wg_fa_rho (guint j, guint n, const gdouble *r, gdouble *f, gpointer user_data)
{
  guint i;

  for (i = 0; i < n; i++)
    f[i] = (j == 0) ? 1.0 : _rho (r[i]);
}

/*
 * Appends to series and coeffs the panel [ra, rb] with the Chebyshev coefficients of the
 * polynomial test_wg_poly, N = 2^l + 1 of them, from its values at the Lobatto points.
 */
static void
_wg_append_poly (GArray *series, GArray *coeffs, gdouble ra, gdouble rb, guint l)
{
  const guint n                        = 1u << l;
  const NcmSpectralPolarRadialSeries s = {ra, rb, 0.0, 1.0, n + 1, coeffs->len};
  guint j, k;

  g_array_append_val (series, s);

  for (k = 0; k <= n; k++)
  {
    gdouble c = 0.0;

    for (j = 0; j <= n; j++)
    {
      const gdouble r = 0.5 * (ra + rb) + 0.5 * (rb - ra) * cos (M_PI * j / n);
      const gdouble P = test_wg_poly[0] + r * (test_wg_poly[1] + r * (test_wg_poly[2] + r * test_wg_poly[3]));

      c += (((j == 0) || (j == n)) ? 0.5 : 1.0) * P * cos (M_PI * j * k / n);
    }

    c *= (((k == 0) || (k == n)) ? 1.0 : 2.0) / n;
    g_array_append_val (coeffs, c);
  }
}

/*
 * The integral over [0, 1] of r^a (1 - r)^b (1 + j r) (1 + l r^2) times the polynomial
 * test_wg_poly: the sum of its coefficients in powers of r times B (a + k + 1, b + 1).
 */
static gdouble
_wg_exact (gdouble a, gdouble b, guint j, guint l)
{
  gdouble q[7] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  gdouble sum  = 0.0;
  guint k;

  for (k = 0; k < 4; k++)
  {
    q[k]     += test_wg_poly[k];
    q[k + 1] += j * test_wg_poly[k];
    q[k + 2] += l * test_wg_poly[k];
    q[k + 3] += j * l * test_wg_poly[k];
  }

  for (k = 0; k < 7; k++)
    sum += q[k] * gsl_sf_beta (a + k + 1.0, b + 1.0);

  return sum;
}

/* A ring exp (-(r - 0.45)^2 / (2 0.02^2)), which needs refinement in r only */
static void
_ring (gpointer user_data, gdouble r, guint n, const gdouble *theta, const gdouble *cos_theta, const gdouble *sin_theta, gdouble *fval)
{
  guint j;

  for (j = 0; j < n; j++)
    fval[j] = exp (-0.5 * gsl_pow_2 ((r - 0.45) / 0.02));
}

/* A wedge exp (-(theta - 0.2)^2 / (2 0.05^2)), which needs refinement in theta only */
static void
_wedge (gpointer user_data, gdouble r, guint n, const gdouble *theta, const gdouble *cos_theta, const gdouble *sin_theta, gdouble *fval)
{
  guint j;

  for (j = 0; j < n; j++)
    fval[j] = exp (-0.5 * gsl_pow_2 ((theta[j] - 0.2) / 0.05));
}

/*
 * _ncm_spectral_polar_integrate_radial_series(), for the cases of /ncm/spectral_polar/radial:
 * the integral and the number of values of G are those of
 * _ncm_spectral_polar_integrate_radial(), bit for bit; the integral of the weight times the
 * series of the accepted panels agrees with it (largest relative difference measured:
 * 8.9e-16); and the same series integrated with another weight, r^0.3 (1 - r)^1.2 / (1 + r),
 * agree with the integral computed for that weight (4.4e-16). For the ring, a function of r
 * alone, the series of the panels that contain a radius add up to 2 pi times the function
 * there (largest difference measured: 1.8e-15).
 */
void
test_ncm_spectral_polar_radial_series (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble exponents[][2] = {
    {
      0.0, 0.0
    }, {
      -0.43, 0.65
    }, {
      1.0, 0.0
    }, {
      2.5, 1.5
    }
  };
  const gdouble radii[]       = {0.1234, 0.4411, 0.4533, 0.4712, 0.83};
  const gdouble r_edges_one[] = {0.0, 1.0};
  const gdouble t_edges[]     = {-M_PI, 0.0, M_PI};
  const gdouble reltol        = 1.0e-9;
  const gdouble a_2           = 0.3;
  const gdouble b_2           = 1.2;
  GArray *series              = g_array_new (FALSE, FALSE, sizeof (NcmSpectralPolarRadialSeries));
  GArray *coeffs              = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GError *error               = NULL;
  guint i, p;

  ncm_spectral_polar_set_level_min (test->sp, 0);

  for (i = 0; i < 2 * G_N_ELEMENTS (exponents); i++)
  {
    const guint ie  = i % G_N_ELEMENTS (exponents);
    const gdouble a = exponents[ie][0];
    const gdouble b = exponents[ie][1];
    TestGauss g     = { 0.4 * cos (0.7), 0.4 * sin (0.7), 0.2, 0 };
    guint64 n_eval, n_eval_s;
    gdouble res, res_s, res_2;

    if (i < G_N_ELEMENTS (exponents))
    {
      ncm_spectral_polar_peak_edges (test->sp, 1.0, 0.4, 0.7, 0.2, 0.5, test->r_edges, test->theta_edges);
    }
    else
    {
      _set_edges (test->r_edges, r_edges_one, G_N_ELEMENTS (r_edges_one));
      _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));
    }

    res = _ncm_spectral_polar_integrate_radial (test->sp, &_gauss, &_radial_rho, &g, 1.0, a, b, test->r_edges, test->theta_edges,
                                                reltol, 0.0, &n_eval, NULL, &error);
    g_assert_no_error (error);
    res_s = _ncm_spectral_polar_integrate_radial_series (test->sp, &_gauss, &_radial_rho, &g, 1.0, a, b, test->r_edges, test->theta_edges,
                                                         reltol, 0.0, &n_eval_s, series, coeffs, &error);
    g_assert_no_error (error);
    res_2 = _ncm_spectral_polar_integrate_radial (test->sp, &_gauss, &_radial_rho_2, &g, 1.0, a_2, b_2, test->r_edges, test->theta_edges,
                                                  reltol, 0.0, NULL, NULL, &error);
    g_assert_no_error (error);

    g_assert_cmpfloat (res_s, ==, res);
    g_assert_cmpuint (n_eval_s, ==, n_eval);
    g_assert_cmpuint (series->len, >, 0);

    ncm_assert_cmpdouble_e (_series_integral (series, coeffs, 1.0, a, b, &_rho), ==, res, 1.0e-13, 0.0);
    ncm_assert_cmpdouble_e (_series_integral (series, coeffs, 1.0, a_2, b_2, &_rho_2), ==, res_2, 1.0e-13, 0.0);
  }

  /* The ring on the whole circle, with a radial factor and power laws in the reference */
  _set_edges (test->r_edges, r_edges_one, G_N_ELEMENTS (r_edges_one));
  _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

  _ncm_spectral_polar_integrate_radial_series (test->sp, &_ring, &_radial_rho, NULL, 1.0, 0.5, 0.5, test->r_edges, test->theta_edges,
                                               reltol, 0.0, NULL, series, coeffs, &error);
  g_assert_no_error (error);

  for (i = 0; i < G_N_ELEMENTS (radii); i++)
  {
    const gdouble r = radii[i];
    gdouble sum     = 0.0;

    for (p = 0; p < series->len; p++)
    {
      const NcmSpectralPolarRadialSeries *sp = &g_array_index (series, NcmSpectralPolarRadialSeries, p);

      if ((r > sp->ra) && (r < sp->rb))
        sum += _series_eval (&g_array_index (coeffs, gdouble, sp->offset), sp->n_coeffs, (2.0 * r - sp->ra - sp->rb) / (sp->rb - sp->ra));
    }

    g_assert_cmpfloat_with_epsilon (sum, 2.0 * M_PI * exp (-0.5 * gsl_pow_2 ((r - 0.45) / 0.02)), 1.0e-12);
  }

  g_array_unref (series);
  g_array_unref (coeffs);
}

/*
 * The weight grid against closed forms: for a series that is the polynomial test_wg_poly
 * on three panels, [0, 0.3], [0.3, 0.7] and [0.7, 1], and on the single panel [0, 1], the
 * integrals of r^a_j (1 - r)^b_l (1 + j r) (1 + l r^2) times the series are sums of Beta
 * functions. The exponents include 0 at each end, and one case has no factors (NULL
 * callbacks), so that the weights are the power laws alone. The largest relative difference
 * measured in the 36 values is 4.0e-15.
 */
void
test_ncm_spectral_polar_weight_grid (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble a[]              = {0.0, 0.57, 1.5, 3.0};
  const gdouble b[]              = {0.0, 0.65, 2.3};
  const guint Ka                 = G_N_ELEMENTS (a);
  const guint Kb                 = G_N_ELEMENTS (b);
  GArray *series                 = g_array_new (FALSE, FALSE, sizeof (NcmSpectralPolarRadialSeries));
  GArray *coeffs                 = g_array_new (FALSE, FALSE, sizeof (gdouble));
  NcmSpectralPolarWeightGrid *wg = _ncm_spectral_polar_weight_grid_new (test->sp, 1.0, Ka, a, Kb, b);
  gdouble res[G_N_ELEMENTS (a) * G_N_ELEMENTS (b)];
  guint c, j, l;

  for (c = 0; c < 3; c++)
  {
    g_array_set_size (series, 0);
    g_array_set_size (coeffs, 0);

    if (c < 2)
    {
      _wg_append_poly (series, coeffs, 0.0, 0.3, 4);
      _wg_append_poly (series, coeffs, 0.3, 0.7, 4);
      _wg_append_poly (series, coeffs, 0.7, 1.0, 4);
    }
    else
    {
      _wg_append_poly (series, coeffs, 0.0, 1.0, 5);
    }

    if (c == 1)
      _ncm_spectral_polar_weight_grid_integrate (wg, series, coeffs, NULL, NULL, NULL, res);
    else
      _ncm_spectral_polar_weight_grid_integrate (wg, series, coeffs, &_wg_fa, &_wg_fb, NULL, res);

    for (j = 0; j < Ka; j++)
    {
      for (l = 0; l < Kb; l++)
      {
        const gdouble exact = (c == 1) ? _wg_exact (a[j], b[l], 0, 0) : _wg_exact (a[j], b[l], j, l);

        ncm_assert_cmpdouble_e (res[j * Kb + l], ==, exact, 1.0e-13, 0.0);
      }
    }
  }

  _ncm_spectral_polar_weight_grid_free (wg);
  g_array_unref (series);
  g_array_unref (coeffs);
}

/*
 * The weight grid on the series of an integral: for the Gaussian with the peak edges and
 * the reference weight r (1 - r)^0.5 rho (r), the integrals of
 * r^a_j (1 - r)^b_l u_j (r), u_0 = 1 and u_1 = rho, against the series agree with the
 * integrals computed for each of those weights, at reltol 1e-9 (largest relative difference
 * measured in the six values: 8.9e-16).
 */
void
test_ncm_spectral_polar_weight_grid_integral (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble a[]              = {1.0, 0.57};
  const gdouble b[]              = {0.0, 1.2, 2.5};
  const guint Ka                 = G_N_ELEMENTS (a);
  const guint Kb                 = G_N_ELEMENTS (b);
  const gdouble reltol           = 1.0e-9;
  GArray *series                 = g_array_new (FALSE, FALSE, sizeof (NcmSpectralPolarRadialSeries));
  GArray *coeffs                 = g_array_new (FALSE, FALSE, sizeof (gdouble));
  NcmSpectralPolarWeightGrid *wg = _ncm_spectral_polar_weight_grid_new (test->sp, 1.0, Ka, a, Kb, b);
  TestGauss g                    = { 0.4 * cos (0.7), 0.4 * sin (0.7), 0.2, 0 };
  GError *error                  = NULL;
  gdouble res[G_N_ELEMENTS (a) * G_N_ELEMENTS (b)];
  guint j, l;

  ncm_spectral_polar_peak_edges (test->sp, 1.0, 0.4, 0.7, 0.2, 0.5, test->r_edges, test->theta_edges);
  _ncm_spectral_polar_integrate_radial_series (test->sp, &_gauss, &_radial_rho, &g, 1.0, 1.0, 0.5, test->r_edges, test->theta_edges,
                                               reltol, 0.0, NULL, series, coeffs, &error);
  g_assert_no_error (error);

  _ncm_spectral_polar_weight_grid_integrate (wg, series, coeffs, &_wg_fa_rho, NULL, NULL, res);

  for (j = 0; j < Ka; j++)
  {
    for (l = 0; l < Kb; l++)
    {
      const gdouble ref = _ncm_spectral_polar_integrate_radial (test->sp, &_gauss, (j == 0) ? NULL : &_radial_rho, &g, 1.0, a[j], b[l],
                                                                test->r_edges, test->theta_edges, reltol, 0.0, NULL, NULL, &error);

      g_assert_no_error (error);
      ncm_assert_cmpdouble_e (res[j * Kb + l], ==, ref, 1.0e-12, 0.0);
    }
  }

  _ncm_spectral_polar_weight_grid_free (wg);
  g_array_unref (series);
  g_array_unref (coeffs);
}

/*
 * The panels of an integral are those of ncm_spectral_tensor_builder_build() for the same
 * function and test, after as many values. The builder expands every initial panel from its
 * starting grid, while the integral doubles an initial panel that failed in its first pass
 * directly from the grid of that pass, without testing it again. With a = b = 0 the weight is 1 and F = G,
 * reltol is below every scale, so both test D <= eps_F, and the second pass of the integral
 * keeps eps_F. abstol = eps_F W, W the weight of the panels as the integral computes it, and
 * eps_F a power of 2, give the same eps_F to the bit. Level-min below level-cap - 1 takes the
 * shortcut; level-min level-cap - 1 does not. A function refined in r only (the ring) and one
 * in theta only (the wedge) detect a shortcut that doubles the other direction, which a
 * function refined in both, the Gaussian, may not.
 */
void
test_ncm_spectral_polar_first_doubling (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const guint caps[]                = {6, 6, 7, 5, 4};
  const guint mins[]                = {2, 3, 2, 4, 3};
  const gdouble r_edges[]           = {0.0, 0.3, 0.6, 1.0};
  const gdouble t_edges[]           = {-M_PI, -1.0, 0.5, M_PI};
  const gdouble reltol              = 1.0e-300;
  const gdouble eps_F               = ldexp (1.0, -24);
  NcmSpectralPolarF fs[]            = {&_gauss, &_ring, &_wedge};
  const gboolean in_r[]             = {TRUE, TRUE, FALSE}; /* refined in r */
  const gboolean in_t[]             = {TRUE, FALSE, TRUE}; /* refined in theta */
  const gdouble lower[2]            = {r_edges[0], t_edges[0]};
  const gdouble upper[2]            = {r_edges[G_N_ELEMENTS (r_edges) - 1], t_edges[G_N_ELEMENTS (t_edges) - 1]};
  NcmSpectralTensorBuilder *builder = ncm_spectral_tensor_builder_new ();
  TestPolarAsTensor pt              = {NULL, NULL, g_array_new (FALSE, FALSE, sizeof (gdouble)), g_array_new (FALSE, FALSE, sizeof (gdouble))};
  gdouble W                         = 0.0;
  guint i, f, p, q;

  _set_edges (test->r_edges, r_edges, G_N_ELEMENTS (r_edges));
  _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

  for (p = 0; p + 1 < G_N_ELEMENTS (r_edges); p++)
    for (q = 0; q + 1 < G_N_ELEMENTS (t_edges); q++)
      W += pow (r_edges[p + 1] - r_edges[p], 1.0) * exp (gsl_sf_lnbeta (1.0, 1.0)) * (t_edges[q + 1] - t_edges[q]);

  for (i = 0; i < G_N_ELEMENTS (caps); i++)
  {
    const guint l_min[2] = {mins[i], mins[i]};
    const guint l_cap[2] = {caps[i], caps[i]};

    ncm_spectral_polar_set_level_cap (test->sp, caps[i]);
    ncm_spectral_polar_set_level_min (test->sp, mins[i]);

    for (f = 0; f < G_N_ELEMENTS (fs); f++)
    {
      NcmSpectralTensor *st = ncm_spectral_tensor_new (2);
      TestGauss g_int       = { 0.45 * cos (0.7), 0.45 * sin (0.7), 0.06, 0 };
      TestGauss g_build     = g_int;
      NcmMatrix *panels     = NULL;
      GError *error         = NULL;
      gboolean r_above_min  = FALSE;
      gboolean t_above_min  = FALSE;
      guint64 n_int, n_build;

      ncm_spectral_polar_integrate (test->sp, fs[f], &g_int, 1.0, 0.0, 0.0, test->r_edges, test->theta_edges,
                                    reltol, eps_F * W, &n_int, &panels, &error);
      g_assert_no_error (error);
      pt.G      = fs[f];
      pt.G_data = &g_build;
      ncm_spectral_tensor_set_domain (st, 2, lower, 2, upper);
      ncm_spectral_tensor_split_empty (st, 0, G_N_ELEMENTS (r_edges), r_edges);
      ncm_spectral_tensor_split_empty (st, 1, G_N_ELEMENTS (t_edges), t_edges);
      ncm_spectral_tensor_builder_build (builder, &_polar_as_tensor, st, l_min, l_cap, reltol, eps_F, &pt, &n_build, &error);
      g_assert_no_error (error);

      g_assert_cmpuint (n_int, ==, n_build);
      g_assert_cmpuint (ncm_matrix_nrows (panels), ==, ncm_spectral_tensor_get_n_panels (st));

      for (p = 0; p < ncm_matrix_nrows (panels); p++)
      {
        const guint l_r     = (guint) ncm_matrix_get (panels, p, 4);
        const guint l_theta = (guint) ncm_matrix_get (panels, p, 5);
        const gdouble *lo, *up;
        const guint *K;

        ncm_spectral_tensor_peek_panel (st, p, &lo, &up, &K);
        g_assert_cmpfloat (ncm_matrix_get (panels, p, 0), ==, lo[0]);
        g_assert_cmpfloat (ncm_matrix_get (panels, p, 1), ==, up[0]);
        g_assert_cmpfloat (ncm_matrix_get (panels, p, 2), ==, lo[1]);
        g_assert_cmpfloat (ncm_matrix_get (panels, p, 3), ==, up[1]);
        g_assert_cmpuint (K[0], ==, (1u << l_r) + 1);
        g_assert_cmpuint (K[1], ==, (1u << l_theta) + 1);

        r_above_min = r_above_min || (l_r > mins[i]);
        t_above_min = t_above_min || (l_theta > mins[i]);
      }

      /* Refined in the directions of the function, and only in them */
      g_assert_true (r_above_min == in_r[f]);
      g_assert_true (t_above_min == in_t[f]);

      ncm_matrix_free (panels);
      ncm_spectral_tensor_free (st);
    }
  }

  g_array_unref (pt.cos_theta);
  g_array_unref (pt.sin_theta);
  ncm_spectral_tensor_builder_free (builder);
}

/*
 * A background of integral pi plus a Gaussian of amplitude 1e5 and width 0.001, of integral
 * 0.2 pi, at a corner shared by four panels. The starting grids sample the Gaussian at its
 * maximum, so their sum is many times the integral, and panels of the background accepted
 * with that sum are expanded again with the final one.
 */
void
test_ncm_spectral_polar_retest (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble r_edges[] = {0.0, 0.4, 0.7, 1.0};
  const gdouble t_edges[] = {-M_PI, -0.5 * M_PI, 0.0, 0.5 * M_PI, M_PI};
  const gdouble reltol    = 1.0e-6;
  TestSpike sk            = { 0.4, 0.0, 1.0e-3, 1.0e5 };
  const gdouble exact     = M_PI + sk.A * 2.0 * M_PI * sk.s * sk.s;
  GError *error           = NULL;
  gdouble res;

  _set_edges (test->r_edges, r_edges, G_N_ELEMENTS (r_edges));
  _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

  res = ncm_spectral_polar_integrate (test->sp, &_spike, &sk, 1.0, 1.0, 0.0, test->r_edges, test->theta_edges,
                                      reltol, 0.0, NULL, NULL, &error);
  g_assert_no_error (error);
  g_assert_cmpfloat (fabs (res / exact - 1.0), <=, reltol);
}

/*
 * The accepted panels of the integral of the retest case: their values add up to the
 * integral, their areas to the area of the domain, their levels are between level-min and
 * level-cap, and the same call without the output gives the same integral.
 */
void
test_ncm_spectral_polar_panels (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble r_edges[] = {0.0, 0.4, 0.7, 1.0};
  const gdouble t_edges[] = {-M_PI, -0.5 * M_PI, 0.0, 0.5 * M_PI, M_PI};
  const gdouble reltol    = 1.0e-6;
  TestSpike sk            = { 0.4, 0.0, 1.0e-3, 1.0e5 };
  NcmMatrix *panels       = NULL;
  GError *error           = NULL;
  gdouble sum             = 0.0;
  gdouble area            = 0.0;
  gdouble res, res_no_panels;
  guint i;

  _set_edges (test->r_edges, r_edges, G_N_ELEMENTS (r_edges));
  _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

  res = ncm_spectral_polar_integrate (test->sp, &_spike, &sk, 1.0, 1.0, 0.0, test->r_edges, test->theta_edges,
                                      reltol, 0.0, NULL, &panels, &error);
  g_assert_no_error (error);
  g_assert_nonnull (panels);
  g_assert_cmpuint (ncm_matrix_ncols (panels), ==, 8);
  g_assert_cmpuint (ncm_matrix_nrows (panels), >, 12);

  for (i = 0; i < ncm_matrix_nrows (panels); i++)
  {
    const gdouble ra = ncm_matrix_get (panels, i, 0);
    const gdouble rb = ncm_matrix_get (panels, i, 1);
    const gdouble ta = ncm_matrix_get (panels, i, 2);
    const gdouble tb = ncm_matrix_get (panels, i, 3);

    g_assert_cmpfloat (ra, <, rb);
    g_assert_cmpfloat (ta, <, tb);
    g_assert_cmpfloat (ncm_matrix_get (panels, i, 4), >=, ncm_spectral_polar_get_level_min (test->sp));
    g_assert_cmpfloat (ncm_matrix_get (panels, i, 4), <=, ncm_spectral_polar_get_level_cap (test->sp));
    g_assert_cmpfloat (ncm_matrix_get (panels, i, 5), >=, ncm_spectral_polar_get_level_min (test->sp));
    g_assert_cmpfloat (ncm_matrix_get (panels, i, 5), <=, ncm_spectral_polar_get_level_cap (test->sp));
    g_assert_cmpfloat (ncm_matrix_get (panels, i, 7), >=, 0.0);

    sum  += ncm_matrix_get (panels, i, 6);
    area += (rb - ra) * (tb - ta);
  }

  ncm_assert_cmpdouble_e (sum, ==, res, 1.0e-13, 0.0);
  ncm_assert_cmpdouble_e (area, ==, 2.0 * M_PI, 1.0e-13, 0.0);

  res_no_panels = ncm_spectral_polar_integrate (test->sp, &_spike, &sk, 1.0, 1.0, 0.0, test->r_edges, test->theta_edges,
                                                reltol, 0.0, NULL, NULL, &error);
  g_assert_no_error (error);
  g_assert_cmpfloat (res_no_panels, ==, res);

  ncm_matrix_free (panels);
}

/* Two panels for a Gaussian of width 0.01 and level-cap 4: bisections in r and in theta */
void
test_ncm_spectral_polar_bisect (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble r_edges[] = {0.0, 1.0};
  const gdouble t_edges[] = {-M_PI, 0.0, M_PI};
  const gdouble reltol    = 1.0e-6;
  TestGauss g             = { 0.4 * cos (0.7), 0.4 * sin (0.7), 0.01, 0 };
  GError *error           = NULL;
  gdouble res;

  ncm_spectral_polar_set_level_cap (test->sp, 4);

  _set_edges (test->r_edges, r_edges, G_N_ELEMENTS (r_edges));
  _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

  res = ncm_spectral_polar_integrate (test->sp, &_gauss, &g, 1.0, 1.0, 0.0, test->r_edges, test->theta_edges,
                                      reltol, 0.0, NULL, NULL, &error);
  g_assert_no_error (error);
  g_assert_cmpfloat (fabs (res - 1.0), <=, reltol);
}

/* The same integral with level-cap 7, 5 and 9 and level-min 3 and 2 on one object */
void
test_ncm_spectral_polar_level_cap (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const guint caps[]   = {7, 5, 9, 4};
  const guint mins[]   = {3, 3, 2, 2};
  const gdouble reltol = 1.0e-6;
  guint i;

  for (i = 0; i < G_N_ELEMENTS (caps); i++)
  {
    TestGauss g = { 0.4 * cos (0.7), 0.4 * sin (0.7), 0.02, 0 };
    gdouble res;

    ncm_spectral_polar_set_level_cap (test->sp, caps[i]);
    ncm_spectral_polar_set_level_min (test->sp, mins[i]);

    res = _gauss_integral (test, &g, 0.4, 0.7, 0.02, 0.05, reltol, NULL);
    g_assert_cmpfloat (fabs (res - 1.0), <=, reltol);
  }
}

/* Four concurrent calls on one object give the values of the serial calls */
void
test_ncm_spectral_polar_threads (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble widths[4] = {0.005, 0.01, 0.02, 0.05};
  TestThread tt[4];
  GThread *threads[4];
  gdouble serial[4];
  guint t;

  for (t = 0; t < 4; t++)
  {
    tt[t].sp     = test->sp;
    tt[t].s      = widths[t];
    tt[t].result = 0.0;

    _thread_integrate (&tt[t]);
    serial[t] = tt[t].result;
  }

  for (t = 0; t < 4; t++)
    threads[t] = g_thread_new ("integrate", _thread_integrate, &tt[t]);

  for (t = 0; t < 4; t++)
  {
    g_thread_join (threads[t]);
    g_assert_cmpfloat (tt[t].result, ==, serial[t]);
  }
}

/* A jump in theta with max-depth 3: the error, NaN, and no panels */
void
test_ncm_spectral_polar_max_depth (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble r_edges[] = {0.0, 1.0};
  const gdouble t_edges[] = {0.0, M_PI, 2.0 * M_PI};
  NcmMatrix *panels       = (NcmMatrix *) test; /* any non-NULL value: the call must reset it */
  GError *error           = NULL;
  gdouble res;

  ncm_spectral_polar_set_max_depth (test->sp, 3);

  _set_edges (test->r_edges, r_edges, G_N_ELEMENTS (r_edges));
  _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

  res = ncm_spectral_polar_integrate (test->sp, &_step, NULL, 1.0, 1.0, 0.0, test->r_edges, test->theta_edges,
                                      1.0e-8, 0.0, NULL, &panels, &error);
  g_assert_error (error, NCM_SPECTRAL_POLAR_ERROR, NCM_SPECTRAL_POLAR_ERROR_MAX_DEPTH);
  g_assert_null (panels);
  g_assert_cmpstr (g_quark_to_string (NCM_SPECTRAL_POLAR_ERROR), ==, "ncm-spectral-polar-error");
  g_assert_true (gsl_isnan (res));
  g_clear_error (&error);
}

void
test_ncm_spectral_polar_max_depth_no_error (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/spectral_polar/max_depth/no_error/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*does not pass the test after 3 bisections*");
}

void
test_ncm_spectral_polar_max_depth_no_error_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble r_edges[] = {0.0, 1.0};
  const gdouble t_edges[] = {0.0, M_PI, 2.0 * M_PI};

  ncm_spectral_polar_set_max_depth (test->sp, 3);

  _set_edges (test->r_edges, r_edges, G_N_ELEMENTS (r_edges));
  _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

  ncm_spectral_polar_integrate (test->sp, &_step, NULL, 1.0, 1.0, 0.0, test->r_edges, test->theta_edges,
                                1.0e-8, 0.0, NULL, NULL, NULL);
}

void
test_ncm_spectral_polar_levels (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/spectral_polar/levels/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*not below level-cap*");
}

void
test_ncm_spectral_polar_levels_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble edges[] = {0.0, 1.0};

  ncm_spectral_polar_set_level_min (test->sp, 5);
  ncm_spectral_polar_set_level_cap (test->sp, 5);

  _set_edges (test->r_edges, edges, G_N_ELEMENTS (edges));
  _set_edges (test->theta_edges, edges, G_N_ELEMENTS (edges));

  ncm_spectral_polar_integrate (test->sp, &_one, NULL, 1.0, 0.0, 0.0, test->r_edges, test->theta_edges,
                                1.0e-8, 0.0, NULL, NULL, NULL);
}

void
test_ncm_spectral_polar_exponents (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/spectral_polar/exponents/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*must be above -1*");
}

void
test_ncm_spectral_polar_exponents_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble edges[] = {0.0, 1.0};

  _set_edges (test->r_edges, edges, G_N_ELEMENTS (edges));
  _set_edges (test->theta_edges, edges, G_N_ELEMENTS (edges));

  ncm_spectral_polar_integrate (test->sp, &_one, NULL, 1.0, -1.0, 0.0, test->r_edges, test->theta_edges,
                                1.0e-8, 0.0, NULL, NULL, NULL);
}

/* The zeroth moment 2^(a + b + 1) B (a + 1, b + 1) of the weight is above the largest double */
void
test_ncm_spectral_polar_exponents_overflow (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/spectral_polar/exponents/overflow/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*exceeds the largest double*");
}

void
test_ncm_spectral_polar_exponents_overflow_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble edges[] = {0.0, 1.0};

  _set_edges (test->r_edges, edges, G_N_ELEMENTS (edges));
  _set_edges (test->theta_edges, edges, G_N_ELEMENTS (edges));

  ncm_spectral_polar_integrate (test->sp, &_one, NULL, 1.0, 1040.0, 0.0, test->r_edges, test->theta_edges,
                                1.0e-8, 0.0, NULL, NULL, NULL);
}

void
test_ncm_spectral_polar_edges_order (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/spectral_polar/edges_order/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*radial edges are not ascending*");
}

void
test_ncm_spectral_polar_edges_order_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  const gdouble r_edges[] = {0.0, 0.6, 0.5, 1.0};
  const gdouble t_edges[] = {0.0, 1.0};

  _set_edges (test->r_edges, r_edges, G_N_ELEMENTS (r_edges));
  _set_edges (test->theta_edges, t_edges, G_N_ELEMENTS (t_edges));

  ncm_spectral_polar_integrate (test->sp, &_one, NULL, 1.0, 0.0, 0.0, test->r_edges, test->theta_edges,
                                1.0e-8, 0.0, NULL, NULL, NULL);
}

void
test_ncm_spectral_polar_edge_ratio (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/spectral_polar/edge_ratio/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*is not above 1*");
}

void
test_ncm_spectral_polar_edge_ratio_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  ncm_spectral_polar_set_edge_ratio (test->sp, 1.0);
}

/* min-radial-panels 0 aborts */
void
test_ncm_spectral_polar_min_radial_panels (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/spectral_polar/min_radial_panels/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*must be at least 1*");
}

void
test_ncm_spectral_polar_min_radial_panels_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  ncm_spectral_polar_set_min_radial_panels (test->sp, 0);
}

void
test_ncm_spectral_polar_peak_edges_args (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/ncm/spectral_polar/peak_edges_args/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*is not inside*");
}

void
test_ncm_spectral_polar_peak_edges_args_subprocess (TestNcmSpectralPolar *test, gconstpointer pdata)
{
  ncm_spectral_polar_peak_edges (test->sp, 1.0, 1.5, 0.0, 0.1, 0.1, test->r_edges, test->theta_edges);
}

