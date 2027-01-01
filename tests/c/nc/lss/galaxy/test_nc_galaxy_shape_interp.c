/***************************************************************************
 *            test_nc_galaxy_shape_interp.c
 *
 *  Thu December 31 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_nc_galaxy_shape_interp.c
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
 * Tests of NcGalaxyShapeInterp on tables of a known function of (rho, psi) and of one
 * population variable: the range, the coordinates of a shear, the evaluation at one shear
 * and at an array of shears, and the serialization.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

/* The tables: rho in [0, TEST_INTERP_RHO_MAX], psi in [0, pi], the population variable in [TEST_INTERP_POP_LB, TEST_INTERP_POP_UB] */
#define TEST_INTERP_RHO_MAX (0.5)
#define TEST_INTERP_POP_LB (0.2)
#define TEST_INTERP_POP_UB (0.4)
#define TEST_INTERP_ABSTOL (1.0e-10)
#define TEST_INTERP_N_SHEARS (64)

typedef struct _TestNcGalaxyShapeInterp
{
  NcGalaxyShapeInterp *gsi;
  guint n_pop;
  gdouble center;
  gdouble frame_cos;
  gdouble frame_sin;
  GArray *pop;
  GArray *g;
} TestNcGalaxyShapeInterp;

static gdouble _test_nc_galaxy_shape_interp_f (const guint n_vars, const gdouble *x);
static void _test_nc_galaxy_shape_interp_kernel (guint n_vars, const guint *n, const gdouble * const *x, gdouble *fval, gpointer user_data);
static void _test_nc_galaxy_shape_interp_point (TestNcGalaxyShapeInterp *test, const gdouble g_1, const gdouble g_2, gdouble *x);

static void test_nc_galaxy_shape_interp_new (TestNcGalaxyShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_free (TestNcGalaxyShapeInterp *test, gconstpointer pdata);

static void test_nc_galaxy_shape_interp_range (TestNcGalaxyShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_eval (TestNcGalaxyShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_eval_array (TestNcGalaxyShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_serialize (TestNcGalaxyShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_traps (void);
static void test_nc_galaxy_shape_interp_no_tensor_subprocess (void);
static void test_nc_galaxy_shape_interp_one_var_subprocess (void);
static void test_nc_galaxy_shape_interp_no_domain_subprocess (void);
static void test_nc_galaxy_shape_interp_eval_pop_len_subprocess (TestNcGalaxyShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_eval_array_pop_len_subprocess (TestNcGalaxyShapeInterp *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  const gchar *names[2] = {"shear", "pop"};
  guint n_pop;

  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  for (n_pop = 0; n_pop < 2; n_pop++)
  {
    gchar *path;

    path = g_strdup_printf ("/nc/galaxy_shape_interp/%s/range", names[n_pop]);
    g_test_add (path, TestNcGalaxyShapeInterp, GUINT_TO_POINTER (n_pop),
                &test_nc_galaxy_shape_interp_new,
                &test_nc_galaxy_shape_interp_range,
                &test_nc_galaxy_shape_interp_free);
    g_free (path);

    path = g_strdup_printf ("/nc/galaxy_shape_interp/%s/eval", names[n_pop]);
    g_test_add (path, TestNcGalaxyShapeInterp, GUINT_TO_POINTER (n_pop),
                &test_nc_galaxy_shape_interp_new,
                &test_nc_galaxy_shape_interp_eval,
                &test_nc_galaxy_shape_interp_free);
    g_free (path);

    path = g_strdup_printf ("/nc/galaxy_shape_interp/%s/eval_array", names[n_pop]);
    g_test_add (path, TestNcGalaxyShapeInterp, GUINT_TO_POINTER (n_pop),
                &test_nc_galaxy_shape_interp_new,
                &test_nc_galaxy_shape_interp_eval_array,
                &test_nc_galaxy_shape_interp_free);
    g_free (path);

    path = g_strdup_printf ("/nc/galaxy_shape_interp/%s/serialize", names[n_pop]);
    g_test_add (path, TestNcGalaxyShapeInterp, GUINT_TO_POINTER (n_pop),
                &test_nc_galaxy_shape_interp_new,
                &test_nc_galaxy_shape_interp_serialize,
                &test_nc_galaxy_shape_interp_free);
    g_free (path);
  }

  g_test_add_func ("/nc/galaxy_shape_interp/traps", &test_nc_galaxy_shape_interp_traps);
  g_test_add_func ("/nc/galaxy_shape_interp/no_tensor/subprocess", &test_nc_galaxy_shape_interp_no_tensor_subprocess);
  g_test_add_func ("/nc/galaxy_shape_interp/one_var/subprocess", &test_nc_galaxy_shape_interp_one_var_subprocess);
  g_test_add_func ("/nc/galaxy_shape_interp/no_domain/subprocess", &test_nc_galaxy_shape_interp_no_domain_subprocess);
  g_test_add ("/nc/galaxy_shape_interp/eval/pop_len/subprocess", TestNcGalaxyShapeInterp, GUINT_TO_POINTER (1),
              &test_nc_galaxy_shape_interp_new,
              &test_nc_galaxy_shape_interp_eval_pop_len_subprocess,
              &test_nc_galaxy_shape_interp_free);
  g_test_add ("/nc/galaxy_shape_interp/eval_array/pop_len/subprocess", TestNcGalaxyShapeInterp, GUINT_TO_POINTER (1),
              &test_nc_galaxy_shape_interp_new,
              &test_nc_galaxy_shape_interp_eval_array_pop_len_subprocess,
              &test_nc_galaxy_shape_interp_free);

  g_test_run ();

  return 0;
}

/* The function of the tables at the point x = (rho, psi) or (rho, psi, s) */
static gdouble
_test_nc_galaxy_shape_interp_f (const guint n_vars, const gdouble *x)
{
  const gdouble s = (n_vars > 2) ? x[2] : 0.3;

  return -0.5 * gsl_pow_2 (x[0] / s) + 0.25 * x[0] * cos (x[1]) - log (s);
}

/* The NcmSpectralTensorF of the function: its values on the tensor product, the last variable fastest */
static void
_test_nc_galaxy_shape_interp_kernel (guint n_vars, const guint *n, const gdouble * const *x, gdouble *fval, gpointer user_data)
{
  const guint n_s = (n_vars > 2) ? n[2] : 1;
  gsize q         = 0;
  guint i, j, k;

  for (i = 0; i < n[0]; i++)
  {
    for (j = 0; j < n[1]; j++)
    {
      for (k = 0; k < n_s; k++)
      {
        const gdouble p[3] = {x[0][i], x[1][j], (n_vars > 2) ? x[2][k] : 0.0};

        fval[q++] = _test_nc_galaxy_shape_interp_f (n_vars, p);
      }
    }
  }
}

/* The point (rho, psi) of the shear (g_1, g_2) in the coordinates of the interpolant of test */
static void
_test_nc_galaxy_shape_interp_point (TestNcGalaxyShapeInterp *test, const gdouble g_1, const gdouble g_2, gdouble *x)
{
  const gdouble gf_1 = g_1 * test->frame_cos + g_2 * test->frame_sin - test->center;
  const gdouble gf_2 = g_2 * test->frame_cos - g_1 * test->frame_sin;

  x[0] = hypot (gf_1, gf_2);
  x[1] = atan2 (fabs (gf_2), gf_1);
}

/*
 * An interpolant of the function with center 0.2 and the frame of the phase 0.7, with one
 * population variable when pdata is 1, and TEST_INTERP_N_SHEARS shears with |g| below its
 * range.
 */
static void
test_nc_galaxy_shape_interp_new (TestNcGalaxyShapeInterp *test, gconstpointer pdata)
{
  const guint n_pop                 = GPOINTER_TO_UINT (pdata);
  const guint n_vars                = 2 + n_pop;
  const gdouble lower[3]            = {0.0, 0.0, TEST_INTERP_POP_LB};
  const gdouble upper[3]            = {TEST_INTERP_RHO_MAX, M_PI, TEST_INTERP_POP_UB};
  NcmSpectralTensorBuilder *builder = ncm_spectral_tensor_builder_new ();
  NcmSpectralTensor *tensor         = ncm_spectral_tensor_new (n_vars);
  NcmRNG *rng                       = ncm_rng_seeded_new (NULL, 20261231);
  const gdouble pop_value           = 0.33;
  GError *error                     = NULL;
  guint j;

  ncm_spectral_tensor_set_domain (tensor, n_vars, lower, n_vars, upper);
  ncm_spectral_tensor_builder_build (builder, &_test_nc_galaxy_shape_interp_kernel, tensor, NULL, NULL, 0.0, TEST_INTERP_ABSTOL, NULL, NULL, &error);
  g_assert_no_error (error);

  test->n_pop     = n_pop;
  test->center    = 0.2;
  test->frame_cos = cos (0.7);
  test->frame_sin = sin (0.7);
  test->gsi       = nc_galaxy_shape_interp_new (tensor, test->center, test->frame_cos, test->frame_sin);
  test->pop       = g_array_new (FALSE, FALSE, sizeof (gdouble));
  test->g         = g_array_new (FALSE, FALSE, sizeof (gdouble));

  if (n_pop > 0)
    g_array_append_val (test->pop, pop_value);

  for (j = 0; j < TEST_INTERP_N_SHEARS; j++)
  {
    const gdouble r   = (TEST_INTERP_RHO_MAX - test->center) * sqrt (ncm_rng_uniform01_gen (rng));
    const gdouble phi = ncm_rng_uniform_gen (rng, 0.0, 2.0 * M_PI);
    const gdouble g_1 = r * cos (phi);
    const gdouble g_2 = r * sin (phi);

    g_array_append_val (test->g, g_1);
    g_array_append_val (test->g, g_2);
  }

  ncm_rng_free (rng);
  ncm_spectral_tensor_free (tensor);
  ncm_spectral_tensor_builder_free (builder);
}

static void
test_nc_galaxy_shape_interp_free (TestNcGalaxyShapeInterp *test, gconstpointer pdata)
{
  g_array_unref (test->pop);
  g_array_unref (test->g);
  NCM_TEST_FREE (nc_galaxy_shape_interp_free, test->gsi);
}

/* The range in |g| is the upper end of rho minus the center, and the population range that of the table */
static void
test_nc_galaxy_shape_interp_range (TestNcGalaxyShapeInterp *test, gconstpointer pdata)
{
  const gdouble g_max = nc_galaxy_shape_interp_get_g_max (test->gsi);
  gdouble center, frame_cos, frame_sin;

  g_assert_cmpfloat (g_max, ==, TEST_INTERP_RHO_MAX - test->center);
  g_assert_true (nc_galaxy_shape_interp_in_range (test->gsi, 0.0, 0.0));
  g_assert_true (nc_galaxy_shape_interp_in_range (test->gsi, g_max, 0.0));
  g_assert_true (nc_galaxy_shape_interp_in_range (test->gsi, 0.0, -g_max));
  g_assert_true (nc_galaxy_shape_interp_in_range (test->gsi, 0.6 * g_max, 0.8 * g_max * (1.0 - 1.0e-15)));
  g_assert_false (nc_galaxy_shape_interp_in_range (test->gsi, g_max * (1.0 + 1.0e-15), 0.0));
  g_assert_false (nc_galaxy_shape_interp_in_range (test->gsi, -0.8 * g_max, 0.6 * g_max * (1.0 + 1.0e-12)));
  g_assert_cmpuint (nc_galaxy_shape_interp_get_n_pop (test->gsi), ==, test->n_pop);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_shape_interp_peek_tensor (test->gsi)), ==, 2 + test->n_pop);

  g_object_get (test->gsi, "center", &center, "frame-cos", &frame_cos, "frame-sin", &frame_sin, NULL);
  g_assert_cmpfloat (center, ==, test->center);
  g_assert_cmpfloat (frame_cos, ==, test->frame_cos);
  g_assert_cmpfloat (frame_sin, ==, test->frame_sin);

  if (test->n_pop > 0)
  {
    gdouble lb, ub;

    nc_galaxy_shape_interp_get_pop_range (test->gsi, 0, &lb, &ub);
    g_assert_cmpfloat (lb, ==, TEST_INTERP_POP_LB);
    g_assert_cmpfloat (ub, ==, TEST_INTERP_POP_UB);
  }
}

/*
 * The value at a shear is the value of the table at the point of the shear, bit for bit,
 * and agrees with the function within the tolerance of the table; a shear and its
 * reflection about the direction of the frame give the same value.
 */
static void
test_nc_galaxy_shape_interp_eval (TestNcGalaxyShapeInterp *test, gconstpointer pdata)
{
  NcmSpectralTensor *tensor = nc_galaxy_shape_interp_peek_tensor (test->gsi);
  guint j;

  for (j = 0; j < TEST_INTERP_N_SHEARS; j++)
  {
    const gdouble g_1  = g_array_index (test->g, gdouble, 2 * j);
    const gdouble g_2  = g_array_index (test->g, gdouble, 2 * j + 1);
    const gdouble gp   = g_1 * test->frame_cos + g_2 * test->frame_sin;
    const gdouble gn   = g_2 * test->frame_cos - g_1 * test->frame_sin;
    const gdouble gr_1 = gp * test->frame_cos + gn * test->frame_sin;
    const gdouble gr_2 = gp * test->frame_sin - gn * test->frame_cos;
    const gdouble ln_P = nc_galaxy_shape_interp_eval (test->gsi, g_1, g_2, (test->n_pop > 0) ? test->pop : NULL);
    gdouble x[3]       = {0.0, 0.0, (test->n_pop > 0) ? g_array_index (test->pop, gdouble, 0) : 0.0};

    _test_nc_galaxy_shape_interp_point (test, g_1, g_2, x);

    g_assert_cmpfloat (ln_P, ==, ncm_spectral_tensor_eval (tensor, 2 + test->n_pop, x));
    g_assert_cmpfloat (fabs (ln_P - _test_nc_galaxy_shape_interp_f (2 + test->n_pop, x)), <=, 10.0 * TEST_INTERP_ABSTOL);
    g_assert_cmpfloat_with_epsilon (nc_galaxy_shape_interp_eval (test->gsi, gr_1, gr_2, (test->n_pop > 0) ? test->pop : NULL), ln_P, 1.0e-12);
  }
}

/* The values at an array of shears agree with those at one shear to rounding */
static void
test_nc_galaxy_shape_interp_eval_array (TestNcGalaxyShapeInterp *test, gconstpointer pdata)
{
  GArray *work = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *ln_P = NULL;
  guint j;

  nc_galaxy_shape_interp_eval_array (test->gsi, test->g, test->pop, work, &ln_P);
  g_assert_cmpuint (ln_P->len, ==, TEST_INTERP_N_SHEARS);

  for (j = 0; j < TEST_INTERP_N_SHEARS; j++)
  {
    const gdouble g_1 = g_array_index (test->g, gdouble, 2 * j);
    const gdouble g_2 = g_array_index (test->g, gdouble, 2 * j + 1);

    g_assert_cmpfloat_with_epsilon (g_array_index (ln_P, gdouble, j), nc_galaxy_shape_interp_eval (test->gsi, g_1, g_2, test->pop), 1.0e-12);
  }

  /* The same output array is reused */
  {
    GArray *first = ln_P;

    g_array_set_size (test->g, 2);
    nc_galaxy_shape_interp_eval_array (test->gsi, test->g, test->pop, work, &ln_P);
    g_assert_true (ln_P == first);
    g_assert_cmpuint (ln_P->len, ==, 1);
  }

  g_array_unref (ln_P);
  g_array_unref (work);
}

/* A copy made through serialization has the same range and gives the same values, bit for bit */
static void
test_nc_galaxy_shape_interp_serialize (TestNcGalaxyShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser        = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyShapeInterp *dup = NC_GALAXY_SHAPE_INTERP (ncm_serialize_dup_obj (ser, G_OBJECT (test->gsi)));
  guint j;

  g_assert_cmpfloat (nc_galaxy_shape_interp_get_g_max (dup), ==, nc_galaxy_shape_interp_get_g_max (test->gsi));
  g_assert_cmpuint (nc_galaxy_shape_interp_get_n_pop (dup), ==, test->n_pop);

  for (j = 0; j < TEST_INTERP_N_SHEARS; j++)
  {
    const gdouble g_1 = g_array_index (test->g, gdouble, 2 * j);
    const gdouble g_2 = g_array_index (test->g, gdouble, 2 * j + 1);

    g_assert_cmpfloat (nc_galaxy_shape_interp_eval (dup, g_1, g_2, test->pop), ==, nc_galaxy_shape_interp_eval (test->gsi, g_1, g_2, test->pop));
  }

  NCM_TEST_FREE (nc_galaxy_shape_interp_free, dup);
  ncm_serialize_free (ser);
}

/*
 * An object without a tensor, with a tensor of one variable or with a tensor without a domain
 * aborts, and so does an evaluation with population values of another length than the number
 * of population variables.
 */
static void
test_nc_galaxy_shape_interp_traps (void)
{
  g_test_trap_subprocess ("/nc/galaxy_shape_interp/no_tensor/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*nc_galaxy_shape_interp: the object has no tensor*");

  g_test_trap_subprocess ("/nc/galaxy_shape_interp/one_var/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*nc_galaxy_shape_interp: the tensor has 1 variable*");

  g_test_trap_subprocess ("/nc/galaxy_shape_interp/no_domain/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*nc_galaxy_shape_interp: the tensor has no domain*");

  g_test_trap_subprocess ("/nc/galaxy_shape_interp/eval/pop_len/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*assertion failed (pop->len == n_pop): (0 == 1)*");

  g_test_trap_subprocess ("/nc/galaxy_shape_interp/eval_array/pop_len/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*assertion failed (pop->len == gsi->n_pop): (0 == 1)*");
}

static void
test_nc_galaxy_shape_interp_no_tensor_subprocess (void)
{
  g_object_new (NC_TYPE_GALAXY_SHAPE_INTERP, NULL);
}

static void
test_nc_galaxy_shape_interp_one_var_subprocess (void)
{
  nc_galaxy_shape_interp_new (ncm_spectral_tensor_new (1), 0.0, 1.0, 0.0);
}

static void
test_nc_galaxy_shape_interp_no_domain_subprocess (void)
{
  nc_galaxy_shape_interp_new (ncm_spectral_tensor_new (2), 0.0, 1.0, 0.0);
}

static void
test_nc_galaxy_shape_interp_eval_pop_len_subprocess (TestNcGalaxyShapeInterp *test, gconstpointer pdata)
{
  GArray *pop = g_array_new (FALSE, FALSE, sizeof (gdouble));

  nc_galaxy_shape_interp_eval (test->gsi, 0.0, 0.0, pop);
}

static void
test_nc_galaxy_shape_interp_eval_array_pop_len_subprocess (TestNcGalaxyShapeInterp *test, gconstpointer pdata)
{
  GArray *pop  = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *work = g_array_new (FALSE, FALSE, sizeof (gdouble));
  GArray *ln_P = NULL;

  nc_galaxy_shape_interp_eval_array (test->gsi, test->g, pop, work, &ln_P);
}

