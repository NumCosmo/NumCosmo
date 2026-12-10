/***************************************************************************
 *            test_ncm_integral_fixed.c
 *
 *  Fri May 23 19:08:43 2026
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Caio Lima de Oliveira 2026 <caiolimadeoliveira@pm.me>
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
#include <gsl/gsl_math.h>
#include <gsl/gsl_integration.h>

typedef struct _TestNcmIntegralFixedConfig
{
  gulong n_nodes;
  gulong rule_n;
  gdouble xl;
  gdouble xu;
} TestNcmIntegralFixedConfig;

/* Exponents (a, b) of the Gauss-Jacobi weight (1 - s)^a (1 + s)^b used by the tests. */
typedef struct _TestNcmIntegralGaussJacobiExp
{
  gdouble a;
  gdouble b;
} TestNcmIntegralGaussJacobiExp;

/* Entry i of an ascending rule: node and weight divided by the zeroth moment. */
typedef struct _TestNcmIntegralGaussJacobiPoint
{
  guint i;
  gdouble x;
  gdouble w;
} TestNcmIntegralGaussJacobiPoint;

static const TestNcmIntegralGaussJacobiExp test_gj_exps[] = {
  {0.0, 0.0}, {-0.5, -0.5}, {0.0, 15.67}, {0.0, 174.0}, {0.0, 1000.0}, {2.5, 300.0}, {-0.9, 50.0}, {300.0, 2.5}, {40.0, 40.0},
};

static const guint test_gj_sizes[] = {1, 2, 3, 5, 8, 16, 32, 64, 128, 257};

/*
 * Reference nodes and weights, divided by the zeroth moment, from a Golub-Welsch
 * computation with mpmath at 60 digits. The second table has the four smallest weights
 * of its rule. Printed by tests/tools/make_gauss_jacobi_cases.py tables.
 */
/* BEGIN make_gauss_jacobi_cases.py tables */
static const TestNcmIntegralGaussJacobiPoint test_gj_n8_a0_b174[] = {
  {0, 7.6439689910086775e-1, 2.5467823974075691e-9},
  {1, 8.3467637208555508e-1, 1.5470458290694469e-6},
  {2, 8.8548104974175891e-1, 1.351721631279474e-4},
  {3, 9.2424511152178321e-1, 3.5771055900986148e-3},
  {4, 9.5377990469181583e-1, 3.8093982229616706e-2},
  {5, 9.7548094300878005e-1, 1.8490802423012639e-1},
  {6, 9.9012072161332345e-1, 4.1677969045093483e-1},
  {7, 9.9813478770979994e-1, 3.5650447574348405e-1},
};

static const TestNcmIntegralGaussJacobiPoint test_gj_n32_a0_b174[] = {
  {0, 1.5961294049991966e-1, 4.9674432239699255e-41},
  {1, 2.3554707884541527e-1, 2.3797852330512619e-36},
  {2, 2.9821219368032293e-1, 1.1280620153880537e-32},
  {3, 3.5368843830683736e-1, 1.4772083550990429e-29},
  {15, 7.9211519955616098e-1, 1.1174074189256559e-8},
  {31, 9.9956915587508999e-1, 9.3188627829862354e-2},
};

static const TestNcmIntegralGaussJacobiPoint test_gj_n6_a2p5_b300[] = {
  {0, 8.7380408853780729e-1, 1.2101446581608908e-5},
  {1, 9.155634870554362e-1, 2.1703545470722566e-3},
  {2, 9.4482501507098694e-1, 5.168364482729155e-2},
  {3, 9.6640538300242525e-1, 3.025418337365089e-1},
  {4, 9.8213766757166492e-1, 4.855012162134808e-1},
  {5, 9.9294003443735507e-1, 1.5809084922906488e-1},
};
/* END make_gauss_jacobi_cases.py tables */

/*
 * Tolerances of the Gauss-Jacobi tests, about 100 times the largest errors over
 * test_gj_exps and test_gj_sizes: moments 8.9e-14, nodes 8.6e-16, weights 2.4e-13
 * relative, sum of the weights 9.5e-16. Printed by
 * tests/tools/make_gauss_jacobi_cases.py measure.
 */
#define TEST_GJ_MOMENT_RELTOL (1.0e-11)
#define TEST_GJ_NODE_ABSTOL (1.0e-13)
#define TEST_GJ_WEIGHT_RELTOL (5.0e-11)
#define TEST_GJ_SUM_ABSTOL (1.0e-13)

static void test_ncm_integral_fixed_get_nodes (gconstpointer pdata);
static void test_ncm_integral_fixed_integ_vec_mult (gconstpointer pdata);
static void test_ncm_integral_fixed_vec_mult_constant (gconstpointer pdata);
static void test_ncm_integral_fixed_gauss_legendre_rule (void);
static void test_ncm_integral_fixed_gauss_legendre_rule_threads (void);
static void test_ncm_integral_fixed_gauss_legendre_rule_zero (void);
static void test_ncm_integral_fixed_gauss_legendre_rule_zero_subprocess (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_moments (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_truth (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_chebyshev (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_legendre (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_gsl (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_ln_mu0 (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_reuse (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_invalid (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_invalid_n_subprocess (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_invalid_a_subprocess (void);
static void test_ncm_integral_fixed_gauss_jacobi_rule_invalid_b_subprocess (void);

gint
main (gint argc, gchar *argv[])
{
  static const TestNcmIntegralFixedConfig configs[] = {
    { 5, 3,  0.0, 1.0}, /* odd rule_n, simple interval */
    { 5, 4,  0.0, 1.0}, /* even rule_n */
    {10, 5,  1.0, 3.0}, /* odd rule_n, shifted interval */
    {10, 4,  1.0, 3.0}, /* even rule_n, shifted interval */
    { 3, 7, -1.0, 2.0}, /* odd rule_n >= 4 for exact x^5 */
    { 3, 8, -1.0, 2.0}, /* even rule_n >= 4 */
  };
  const gint n_configs = (gint) (sizeof (configs) / sizeof (configs[0]));
  gint i;

  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  for (i = 0; i < n_configs; i++)
  {
    gchar *path;

    path = g_strdup_printf ("/ncm/integral_fixed/n%lu_r%lu/get_nodes", configs[i].n_nodes, configs[i].rule_n);
    g_test_add_data_func (path, &configs[i], test_ncm_integral_fixed_get_nodes);
    g_free (path);

    path = g_strdup_printf ("/ncm/integral_fixed/n%lu_r%lu/integ_vec_mult", configs[i].n_nodes, configs[i].rule_n);
    g_test_add_data_func (path, &configs[i], test_ncm_integral_fixed_integ_vec_mult);
    g_free (path);

    path = g_strdup_printf ("/ncm/integral_fixed/n%lu_r%lu/vec_mult_constant", configs[i].n_nodes, configs[i].rule_n);
    g_test_add_data_func (path, &configs[i], test_ncm_integral_fixed_vec_mult_constant);
    g_free (path);
  }

  g_test_add_func ("/ncm/integral_fixed/gauss_legendre_rule", test_ncm_integral_fixed_gauss_legendre_rule);
  g_test_add_func ("/ncm/integral_fixed/gauss_legendre_rule/threads", test_ncm_integral_fixed_gauss_legendre_rule_threads);
  g_test_add_func ("/ncm/integral_fixed/gauss_legendre_rule/zero", test_ncm_integral_fixed_gauss_legendre_rule_zero);
  g_test_add_func ("/ncm/integral_fixed/gauss_legendre_rule/zero/subprocess", test_ncm_integral_fixed_gauss_legendre_rule_zero_subprocess);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/moments", test_ncm_integral_fixed_gauss_jacobi_rule_moments);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/truth", test_ncm_integral_fixed_gauss_jacobi_rule_truth);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/chebyshev", test_ncm_integral_fixed_gauss_jacobi_rule_chebyshev);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/legendre", test_ncm_integral_fixed_gauss_jacobi_rule_legendre);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/gsl", test_ncm_integral_fixed_gauss_jacobi_rule_gsl);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/ln_mu0", test_ncm_integral_fixed_gauss_jacobi_rule_ln_mu0);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/reuse", test_ncm_integral_fixed_gauss_jacobi_rule_reuse);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/invalid", test_ncm_integral_fixed_gauss_jacobi_rule_invalid);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/invalid/n/subprocess", test_ncm_integral_fixed_gauss_jacobi_rule_invalid_n_subprocess);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/invalid/a/subprocess", test_ncm_integral_fixed_gauss_jacobi_rule_invalid_a_subprocess);
  g_test_add_func ("/ncm/integral_fixed/gauss_jacobi_rule/invalid/b/subprocess", test_ncm_integral_fixed_gauss_jacobi_rule_invalid_b_subprocess);

  g_test_run ();

  return 0;
}

/* Compares the listed entries of the (n, a, b) rule with their reference values. */
static void
_test_gj_truth (const guint n, const gdouble a, const gdouble b, const TestNcmIntegralGaussJacobiPoint *points, const guint len)
{
  GArray *x = NULL;
  GArray *w = NULL;
  guint j;

  ncm_integral_gauss_jacobi_rule (n, a, b, &x, &w, NULL);

  for (j = 0; j < len; j++)
  {
    ncm_assert_cmpdouble_e (g_array_index (x, gdouble, points[j].i), ==, points[j].x, 0.0, TEST_GJ_NODE_ABSTOL);
    ncm_assert_cmpdouble_e (g_array_index (w, gdouble, points[j].i), ==, points[j].w, TEST_GJ_WEIGHT_RELTOL, 0.0);
  }

  g_array_unref (x);
  g_array_unref (w);
}

static gdouble
_f_one (gdouble x, gpointer userdata)
{
  NCM_UNUSED (userdata);
  NCM_UNUSED (x);

  return 1.0;
}

static gdouble
_f_x (gdouble x, gpointer userdata)
{
  NCM_UNUSED (userdata);

  return x;
}

static gdouble
_f_x2 (gdouble x, gpointer userdata)
{
  NCM_UNUSED (userdata);

  return x * x;
}

static gdouble
_f_x3 (gdouble x, gpointer userdata)
{
  NCM_UNUSED (userdata);

  return x * x * x;
}

static void
test_ncm_integral_fixed_get_nodes (gconstpointer pdata)
{
  const TestNcmIntegralFixedConfig *cfg = (const TestNcmIntegralFixedConfig *) pdata;
  const gulong n_nodes                  = cfg->n_nodes;
  const gulong rule_n                   = cfg->rule_n;
  const gdouble xl                      = cfg->xl;
  const gdouble xu                      = cfg->xu;
  const gulong total_n                  = (n_nodes - 1) * rule_n;
  NcmIntegralFixed *intf_w              = ncm_integral_fixed_new (n_nodes, rule_n, xl, xu);
  NcmIntegralFixed *intf_wx             = ncm_integral_fixed_new (n_nodes, rule_n, xl, xu);
  NcmVector *nodes                      = ncm_vector_new (total_n);
  gsl_function F_one                    = {_f_one, NULL};
  gsl_function F_x                      = {_f_x, NULL};
  gulong k;

  ncm_integral_fixed_calc_nodes (intf_w, &F_one);
  ncm_integral_fixed_calc_nodes (intf_wx, &F_x);
  ncm_integral_fixed_get_nodes (intf_wx, nodes);

  for (k = 0; k < total_n; k++)
  {
    const gdouble w_k    = intf_w->int_nodes[k];
    const gdouble wx_k   = intf_wx->int_nodes[k];
    const gdouble x_k    = ncm_vector_get (nodes, k);
    const gdouble x_from = (fabs (w_k) > 0.0) ? wx_k / w_k : 0.0;

    if (fabs (w_k) > 0.0)
      ncm_assert_cmpdouble_e (x_from, ==, x_k, 1.0e-14, 0.0);

    /* All nodes must lie within [xl, xu] */
    g_assert_cmpfloat (x_k, >=, xl);
    g_assert_cmpfloat (x_k, <=, xu);
  }

  /* Analytic check: sum of weights * delta_x/2 == xu - xl */
  {
    const gdouble delta_x = (xu - xl) / (gdouble) (n_nodes - 1);
    gdouble sum_w         = 0.0;
    gulong i;

    for (i = 0; i < total_n; i++)
      sum_w += intf_w->int_nodes[i];

    ncm_assert_cmpdouble_e (sum_w * delta_x * 0.5, ==, xu - xl, 1.0e-13, 0.0);
  }

  ncm_integral_fixed_free (intf_w);
  ncm_integral_fixed_free (intf_wx);
  ncm_vector_free (nodes);
}

/* Checks that integ_vec_mult agrees with integ_mult and with the analytic value.
 * Uses F(x) = x^2 (stored in intf) and G(x) = x^3 (evaluated at nodes).
 * The integral ∫_xl^xu x^2 * x^3 dx = ∫ x^5 dx = (xu^6 - xl^6) / 6.
 * The GL rule is exact for polynomials of degree < 2*rule_n - 1, so for
 * rule_n >= 4 (degree 5 fits) this must agree to ~1e-13.                   */
static void
test_ncm_integral_fixed_integ_vec_mult (gconstpointer pdata)
{
  const TestNcmIntegralFixedConfig *cfg = (const TestNcmIntegralFixedConfig *) pdata;
  const gulong n_nodes                  = cfg->n_nodes;
  const gulong rule_n                   = cfg->rule_n;
  const gdouble xl                      = cfg->xl;
  const gdouble xu                      = cfg->xu;
  const gulong total_n                  = (n_nodes - 1) * rule_n;
  NcmIntegralFixed *intf                = ncm_integral_fixed_new (n_nodes, rule_n, xl, xu);
  NcmVector *nodes                      = ncm_vector_new (total_n);
  NcmVector *g_at_nodes                 = ncm_vector_new (total_n);
  gsl_function F_x2                     = {_f_x2, NULL};
  gsl_function G_x3                     = {_f_x3, NULL};
  gdouble res_mult, res_vec_mult;
  gulong k;

  ncm_integral_fixed_calc_nodes (intf, &F_x2);
  ncm_integral_fixed_get_nodes (intf, nodes);

  for (k = 0; k < total_n; k++)
  {
    const gdouble x_k = ncm_vector_get (nodes, k);

    ncm_vector_set (g_at_nodes, k, x_k * x_k * x_k);
  }

  res_mult     = ncm_integral_fixed_integ_mult (intf, &G_x3);
  res_vec_mult = ncm_integral_fixed_integ_vec_mult (intf, g_at_nodes);

  /* The two APIs must agree to floating-point precision */
  ncm_assert_cmpdouble (res_vec_mult, ==, res_mult);

  /* For rule_n >= 4 the GL rule integrates x^5 exactly */
  if (rule_n >= 4)
  {
    const gdouble analytic = (gsl_pow_6 (xu) - gsl_pow_6 (xl)) / 6.0;

    ncm_assert_cmpdouble_e (res_vec_mult, ==, analytic, 1.0e-12, 0.0);
  }

  ncm_integral_fixed_free (intf);
  ncm_vector_free (nodes);
  ncm_vector_free (g_at_nodes);
}

/* Trivial sanity: F(x)=1, G(x)=c => integral = c*(xu-xl) */
static void
test_ncm_integral_fixed_vec_mult_constant (gconstpointer pdata)
{
  const TestNcmIntegralFixedConfig *cfg = (const TestNcmIntegralFixedConfig *) pdata;
  const gulong n_nodes                  = cfg->n_nodes;
  const gulong rule_n                   = cfg->rule_n;
  const gdouble xl                      = cfg->xl;
  const gdouble xu                      = cfg->xu;
  const gulong total_n                  = (n_nodes - 1) * rule_n;
  const gdouble c                       = 3.7;
  NcmIntegralFixed *intf                = ncm_integral_fixed_new (n_nodes, rule_n, xl, xu);
  NcmVector *g_at_nodes                 = ncm_vector_new (total_n);
  gsl_function F_one                    = {_f_one, NULL};
  gulong k;

  ncm_integral_fixed_calc_nodes (intf, &F_one);

  for (k = 0; k < total_n; k++)
    ncm_vector_set (g_at_nodes, k, c);

  ncm_assert_cmpdouble_e (ncm_integral_fixed_integ_vec_mult (intf, g_at_nodes), ==, c * (xu - xl), 1.0e-14, 0.0);

  ncm_integral_fixed_free (intf);
  ncm_vector_free (g_at_nodes);
}

/*
 * Every rule from 1 to 129 points: ascending nodes, and the integrals of x^k on [-1, 1]
 * for k <= 2 n - 1, summed in long double, exact to rounding. Measured at most 1.1e-16
 * for the sizes GSL tabulates and 6.1e-15 for the others (n up to 257); 1e-14 is asserted.
 * A second call returns the same arrays.
 */
static void
test_ncm_integral_fixed_gauss_legendre_rule (void)
{
  guint n;

  for (n = 1; n <= 129; n++)
  {
    const gdouble *x, *w, *x2, *w2;
    guint i, k;

    ncm_integral_gauss_legendre_rule (n, &x, &w);

    for (i = 1; i < n; i++)
      g_assert_cmpfloat (x[i], >, x[i - 1]);

    for (k = 0; k <= 2 * n - 1; k++)
    {
      long double integ   = 0.0L;
      const gdouble exact = (k % 2 == 1) ? 0.0 : 2.0 / (k + 1.0);

      for (i = 0; i < n; i++)
        integ += (long double) w[i] * powl ((long double) x[i], k);

      ncm_assert_cmpdouble_e ((gdouble) integ, ==, exact, 0.0, 1.0e-14);
    }

    ncm_integral_gauss_legendre_rule (n, &x2, &w2);
    g_assert_true (x2 == x);
    g_assert_true (w2 == w);
  }
}

/* Asks for the rule of 300 + (index mod 4) points and keeps its node array */
static gpointer
_test_gl_rule_thread (gpointer data)
{
  const guint n = 300 + GPOINTER_TO_UINT (data) % 4;
  const gdouble *x, *w;

  ncm_integral_gauss_legendre_rule (n, &x, &w);

  return (gpointer) x;
}

/* Eight threads ask at once for four rules not computed before: equal sizes get the same arrays */
static void
test_ncm_integral_fixed_gauss_legendre_rule_threads (void)
{
  GThread *threads[8];
  gpointer xs[8];
  guint t;

  for (t = 0; t < 8; t++)
    threads[t] = g_thread_new ("gl_rule", &_test_gl_rule_thread, GUINT_TO_POINTER (t));

  for (t = 0; t < 8; t++)
    xs[t] = g_thread_join (threads[t]);

  for (t = 0; t < 4; t++)
  {
    const gdouble *x, *w;

    ncm_integral_gauss_legendre_rule (300 + t, &x, &w);
    g_assert_true (xs[t] == (gpointer) x);
    g_assert_true (xs[t + 4] == (gpointer) x);
  }
}

static void
test_ncm_integral_fixed_gauss_legendre_rule_zero (void)
{
  g_test_trap_subprocess ("/ncm/integral_fixed/gauss_legendre_rule/zero/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*a rule needs at least one point*");
}

static void
test_ncm_integral_fixed_gauss_legendre_rule_zero_subprocess (void)
{
  const gdouble *x, *w;

  ncm_integral_gauss_legendre_rule (0, &x, &w);
}

/*
 * Every rule of test_gj_exps and test_gj_sizes: ascending nodes inside (-1, 1), weights
 * non-negative with sum 1, and the moments of ((1 + s) / 2)^k for k <= 2n - 1, whose exact
 * values are prod_{j < k} (b + 1 + j) / (a + b + 2 + j).
 */
static void
test_ncm_integral_fixed_gauss_jacobi_rule_moments (void)
{
  GArray *x = NULL;
  GArray *w = NULL;
  guint ie, in;

  for (ie = 0; ie < G_N_ELEMENTS (test_gj_exps); ie++)
  {
    const gdouble a = test_gj_exps[ie].a;
    const gdouble b = test_gj_exps[ie].b;

    for (in = 0; in < G_N_ELEMENTS (test_gj_sizes); in++)
    {
      const guint n     = test_gj_sizes[in];
      long double exact = 1.0L;
      long double sum   = 0.0L;
      GArray *t_k       = g_array_new (FALSE, FALSE, sizeof (long double));
      guint i, k;

      ncm_integral_gauss_jacobi_rule (n, a, b, &x, &w, NULL);

      g_assert_cmpuint (x->len, ==, n);
      g_assert_cmpuint (w->len, ==, n);
      g_array_set_size (t_k, n);

      for (i = 0; i < n; i++)
      {
        const gdouble x_i = g_array_index (x, gdouble, i);
        const gdouble w_i = g_array_index (w, gdouble, i);

        g_assert_true (gsl_finite (x_i));
        g_assert_true (gsl_finite (w_i));
        g_assert_cmpfloat (x_i, >, -1.0);
        g_assert_cmpfloat (x_i, <, 1.0);
        g_assert_cmpfloat (w_i, >=, 0.0);

        if (i > 0)
          g_assert_cmpfloat (x_i, >, g_array_index (x, gdouble, i - 1));

        sum                                += w_i;
        g_array_index (t_k, long double, i) = 1.0L;
      }

      ncm_assert_cmpdouble_e ((gdouble) sum, ==, 1.0, 0.0, TEST_GJ_SUM_ABSTOL);

      for (k = 0; k <= 2 * n - 1; k++)
      {
        long double integ = 0.0L;

        for (i = 0; i < n; i++)
        {
          integ                               += (long double) g_array_index (w, gdouble, i) * g_array_index (t_k, long double, i);
          g_array_index (t_k, long double, i) *= 0.5L * (1.0L + (long double) g_array_index (x, gdouble, i));
        }

        ncm_assert_cmpdouble_e ((gdouble) (integ / exact), ==, 1.0, TEST_GJ_MOMENT_RELTOL, 0.0);

        exact *= ((long double) b + 1.0L + k) / ((long double) a + (long double) b + 2.0L + k);
      }

      g_array_unref (t_k);
    }
  }

  g_array_unref (x);
  g_array_unref (w);
}

static void
test_ncm_integral_fixed_gauss_jacobi_rule_truth (void)
{
  _test_gj_truth (8, 0.0, 174.0, test_gj_n8_a0_b174, G_N_ELEMENTS (test_gj_n8_a0_b174));
  _test_gj_truth (32, 0.0, 174.0, test_gj_n32_a0_b174, G_N_ELEMENTS (test_gj_n32_a0_b174));
  _test_gj_truth (6, 2.5, 300.0, test_gj_n6_a2p5_b300, G_N_ELEMENTS (test_gj_n6_a2p5_b300));
}

/* a = b = -1/2: the nodes are -cos ((2i + 1) pi / (2n)) and every weight is 1 / n. */
static void
test_ncm_integral_fixed_gauss_jacobi_rule_chebyshev (void)
{
  GArray *x = NULL;
  GArray *w = NULL;
  guint in;

  for (in = 0; in < G_N_ELEMENTS (test_gj_sizes); in++)
  {
    const guint n = test_gj_sizes[in];
    guint i;

    ncm_integral_gauss_jacobi_rule (n, -0.5, -0.5, &x, &w, NULL);

    for (i = 0; i < n; i++)
    {
      ncm_assert_cmpdouble_e (g_array_index (x, gdouble, i), ==, -cos ((2.0 * i + 1.0) * M_PI / (2.0 * n)), 0.0, TEST_GJ_NODE_ABSTOL);
      ncm_assert_cmpdouble_e (g_array_index (w, gdouble, i), ==, 1.0 / n, TEST_GJ_WEIGHT_RELTOL, 0.0);
    }
  }

  g_array_unref (x);
  g_array_unref (w);
}

/* a = b = 0: the Gauss-Legendre rule, whose weights sum to mu0 = 2. */
static void
test_ncm_integral_fixed_gauss_jacobi_rule_legendre (void)
{
  GArray *x = NULL;
  GArray *w = NULL;
  guint in;

  for (in = 0; in < G_N_ELEMENTS (test_gj_sizes); in++)
  {
    const guint n = test_gj_sizes[in];
    const gdouble *x_gl, *w_gl;
    gdouble ln_mu0;
    guint i;

    ncm_integral_gauss_jacobi_rule (n, 0.0, 0.0, &x, &w, &ln_mu0);
    ncm_integral_gauss_legendre_rule (n, &x_gl, &w_gl);

    ncm_assert_cmpdouble_e (ln_mu0, ==, M_LN2, 1.0e-15, 0.0);

    for (i = 0; i < n; i++)
    {
      ncm_assert_cmpdouble_e (g_array_index (x, gdouble, i), ==, x_gl[i], 0.0, TEST_GJ_NODE_ABSTOL);
      ncm_assert_cmpdouble_e (2.0 * g_array_index (w, gdouble, i), ==, w_gl[i], TEST_GJ_WEIGHT_RELTOL, 0.0);
    }
  }

  g_array_unref (x);
  g_array_unref (w);
}

/*
 * Against gsl_integration_fixed_jacobi where its weights are finite (exponents up to
 * 100). The weights are compared in units of their sum: the small weights of GSL do not
 * have relative accuracy.
 */
static void
test_ncm_integral_fixed_gauss_jacobi_rule_gsl (void)
{
  static const TestNcmIntegralGaussJacobiExp exps[] = {
    {
      0.0, 0.0
    }, {
      -0.5, 0.5
    }, {
      1.5, 3.0
    }, {
      0.0, 15.67
    }, {
      20.0, 100.0
    }
  };
  const guint n = 16;
  GArray *x     = NULL;
  GArray *w     = NULL;
  guint ie;

  for (ie = 0; ie < G_N_ELEMENTS (exps); ie++)
  {
    const gdouble a = exps[ie].a;
    const gdouble b = exps[ie].b;

    /* GSL's weight is (b - x)^alpha (x - a)^beta on [a, b] */
    gsl_integration_fixed_workspace *ws = gsl_integration_fixed_alloc (gsl_integration_fixed_jacobi, n, -1.0, 1.0, a, b);
    const gdouble *x_gsl                = gsl_integration_fixed_nodes (ws);
    const gdouble *w_gsl                = gsl_integration_fixed_weights (ws);
    gdouble ln_mu0;
    guint i;

    ncm_integral_gauss_jacobi_rule (n, a, b, &x, &w, &ln_mu0);

    for (i = 0; i < n; i++)
    {
      ncm_assert_cmpdouble_e (g_array_index (x, gdouble, i), ==, x_gsl[i], 0.0, TEST_GJ_NODE_ABSTOL);
      ncm_assert_cmpdouble_e (g_array_index (w, gdouble, i), ==, w_gsl[i] * exp (-ln_mu0), 0.0, TEST_GJ_SUM_ABSTOL);
    }

    gsl_integration_fixed_free (ws);
  }

  g_array_unref (x);
  g_array_unref (w);
}

/* ln mu0 where mu0 has an elementary value. */
static void
test_ncm_integral_fixed_gauss_jacobi_rule_ln_mu0 (void)
{
  GArray *x = NULL;
  GArray *w = NULL;
  gdouble ln_mu0;

  ncm_integral_gauss_jacobi_rule (4, -0.5, -0.5, &x, &w, &ln_mu0); /* mu0 = pi */
  ncm_assert_cmpdouble_e (ln_mu0, ==, log (M_PI), 1.0e-14, 0.0);

  ncm_integral_gauss_jacobi_rule (4, 1.0, 2.0, &x, &w, &ln_mu0); /* mu0 = 16 B(2, 3) = 4 / 3 */
  ncm_assert_cmpdouble_e (ln_mu0, ==, log (4.0 / 3.0), 1.0e-14, 0.0);

  ncm_integral_gauss_jacobi_rule (4, 0.0, 174.0, &x, &w, &ln_mu0); /* mu0 = 2^175 / 175 */
  ncm_assert_cmpdouble_e (ln_mu0, ==, 175.0 * M_LN2 - log (175.0), 1.0e-14, 0.0);

  ncm_integral_gauss_jacobi_rule (4, 0.0, 1000.0, &x, &w, &ln_mu0); /* mu0 = 2^1001 / 1001, above the largest double */
  ncm_assert_cmpdouble_e (ln_mu0, ==, 1001.0 * M_LN2 - log (1001.0), 1.0e-14, 0.0);

  g_array_unref (x);
  g_array_unref (w);
}

/* The arrays a caller passes are reused and resized. */
static void
test_ncm_integral_fixed_gauss_jacobi_rule_reuse (void)
{
  GArray *x  = NULL;
  GArray *w  = NULL;
  GArray *x0 = NULL;
  GArray *w0 = NULL;

  ncm_integral_gauss_jacobi_rule (32, 0.5, 1.5, &x, &w, NULL);
  g_assert_nonnull (x);
  g_assert_nonnull (w);
  g_assert_cmpuint (x->len, ==, 32);

  x0 = x;
  w0 = w;

  ncm_integral_gauss_jacobi_rule (5, 0.5, 1.5, &x, &w, NULL);
  g_assert_true (x == x0);
  g_assert_true (w == w0);
  g_assert_cmpuint (x->len, ==, 5);
  g_assert_cmpuint (w->len, ==, 5);

  g_array_unref (x);
  g_array_unref (w);
}

static void
test_ncm_integral_fixed_gauss_jacobi_rule_invalid (void)
{
  g_test_trap_subprocess ("/ncm/integral_fixed/gauss_jacobi_rule/invalid/n/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*a rule needs at least one point*");

  g_test_trap_subprocess ("/ncm/integral_fixed/gauss_jacobi_rule/invalid/a/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the exponents must be above -1*");

  g_test_trap_subprocess ("/ncm/integral_fixed/gauss_jacobi_rule/invalid/b/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the exponents must be above -1*");
}

static void
test_ncm_integral_fixed_gauss_jacobi_rule_invalid_n_subprocess (void)
{
  GArray *x = NULL;
  GArray *w = NULL;

  ncm_integral_gauss_jacobi_rule (0, 0.0, 0.0, &x, &w, NULL);
}

static void
test_ncm_integral_fixed_gauss_jacobi_rule_invalid_a_subprocess (void)
{
  GArray *x = NULL;
  GArray *w = NULL;

  ncm_integral_gauss_jacobi_rule (4, -1.0, 0.0, &x, &w, NULL);
}

static void
test_ncm_integral_fixed_gauss_jacobi_rule_invalid_b_subprocess (void)
{
  GArray *x = NULL;
  GArray *w = NULL;

  ncm_integral_gauss_jacobi_rule (4, 0.0, GSL_NAN, &x, &w, NULL);
}

