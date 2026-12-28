/***************************************************************************
 *            test_nc_halo_density_profile.c
 *
 *  Mon Feb 12 23:04:16 2017
 *  Copyright  2017  Mariana Penna Lima
 *  <pennalima@gmail.com>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Mariana Penna Lima 2017 <pennalima@gmail.com>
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
 * Sandro Dias Pinto Vitenti <vitenti@uel.br> (2026)
 * - Fourier transform tests and their reference values.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

typedef struct _TestNcHaloDensityProfile TestNcHaloDensityProfile;

struct _TestNcHaloDensityProfile
{
  NcHaloDensityProfile *dp;
  NcHaloMassSummary *hms;
  NcHICosmo *cosmo;
  gdouble z;
  gdouble R1, R2, R3;
  gint ntests;
  gboolean (*rng_params) (TestNcHaloDensityProfile *test);
};

/*
 * Reference values of the normalized Fourier transform u(q, c) truncated at x = c, from
 * mpmath at 40 digits: the NFW and Hernquist closed forms, Einasto by quadrature. The
 * Einasto tables with alpha in their names cover q c from 1e-5 to 1e3 and c up to 500.
 * Printed by tests/tools/make_halo_profile_fourier_cases.py tables.
 */
typedef struct _TestNcHaloDensityProfileFourierPoint
{
  gdouble q;
  gdouble c;
  gdouble u;
} TestNcHaloDensityProfileFourierPoint;

typedef struct _TestNcHaloDensityProfileFourierTable
{
  const TestNcHaloDensityProfileFourierPoint *points;
  guint len;
  const gchar *pname; /* profile parameter set before the comparison, or NULL */
  gdouble pvalue;
  gdouble dl_reltol;     /* tolerance of nc_halo_density_profile_eval_dl_fourier() */
  gboolean check_numint; /* also compare nc_halo_density_profile_eval_numint_dl_fourier() */
} TestNcHaloDensityProfileFourierTable;

/*
 * Tolerances, about 100 times the largest errors printed by
 * tests/tools/make_halo_profile_fourier_cases.py measure: closed forms 9.7e-13 against
 * the references; the Levin integral at the default reltol 1e-7, 9.7e-12 against the
 * references and 2.1e-11 against the closed forms (3000 random q and c); the Einasto
 * transform at the default reltol, 5.6e-11 against the references over q c from 1e-5 to
 * 1e3; the bound 0 <= 1 - u <= (q c)^2 / 6, violated by 6.0e-15 at most.
 */
#define TEST_FOURIER_CLOSED_RELTOL (1.0e-10)
#define TEST_FOURIER_NUMINT_RELTOL (1.0e-9)
#define TEST_FOURIER_CMP_RELTOL (2.0e-9)
#define TEST_FOURIER_EINASTO_RELTOL (5.0e-9)
#define TEST_FOURIER_BOUND_ABSTOL (1.0e-12)

/* BEGIN make_halo_profile_fourier_cases.py tables */
static const TestNcHaloDensityProfileFourierPoint test_fourier_nfw_points[] = {
  {0.001, 4.0, 9.9999917055365491e-1},
  {1.0, 4.0, 4.6267611384322052e-1},
  {10.0, 4.0, 1.2036517701363342e-2},
  {49.0, 30.0, 1.6828933495820814e-4},
  {100.0, 4.0, 1.2608115695887915e-4},
  {1000.0, 30.0, 4.0572391596631267e-7},
};

static const TestNcHaloDensityProfileFourierPoint test_fourier_hernquist_points[] = {
  {0.001, 4.0, 9.9999943141363294e-1},
  {1.0, 4.0, 6.1081270468539793e-1},
  {10.0, 4.0, 2.8419932807465676e-2},
  {49.0, 30.0, 8.8502434329760516e-4},
  {100.0, 4.0, 3.1345205934403599e-4},
  {1000.0, 30.0, 2.135572690030646e-6},
};

static const TestNcHaloDensityProfileFourierPoint test_fourier_einasto_points[] = {
  {0.01, 5.0, 9.9987574609469273e-1},
  {1.0, 5.0, 3.5272535666421148e-1},
  {10.0, 5.0, 1.2585061037298983e-2},
  {100.0, 5.0, 1.3037617326061814e-4},
  {3.0, 1.0, 5.470418354407545e-1},
};

static const TestNcHaloDensityProfileFourierPoint test_fourier_einasto_a012_points[] = {
  {2e-08, 500.0, 9.999999999992842e-1},
  {4.5454545454545455e-06, 220.0, 9.999999862455233e-1},
  {0.02, 5.0, 9.9948066738297709e-1},
  {2.0, 0.5, 9.3467033072801962e-1},
  {0.013636363636363636, 220.0, 8.9748162037656001e-1},
  {6.0, 5.0, 3.475115946035602e-2},
  {2.0, 500.0, 2.6372337843596182e-2},
};

static const TestNcHaloDensityProfileFourierPoint test_fourier_einasto_a018_points[] = {
  {4.545454545454546e-08, 220.0, 9.9999999999966466e-1},
  {2e-06, 500.0, 9.999999991100067e-1},
  {0.004545454545454545, 220.0, 9.9669148901376345e-1},
  {0.02, 500.0, 9.4449069935752896e-1},
  {600.0, 0.5, 2.3176346873582589e-5},
};

static const TestNcHaloDensityProfileFourierPoint test_fourier_einasto_a035_points[] = {
  {2.0000000000000003e-06, 5.0, 9.9999999999573269e-1},
  {0.0002, 500.0, 9.9999974583401889e-1},
  {0.2, 5.0, 9.5841779231527753e-1},
  {6.0, 0.5, 4.6910236436945744e-1},
  {0.45454545454545453, 220.0, 5.8422710533440397e-1},
  {200.0, 5.0, 2.0643823010739923e-6},
};
/* END make_halo_profile_fourier_cases.py tables */

static const TestNcHaloDensityProfileFourierTable test_fourier_nfw_table = {
  test_fourier_nfw_points, G_N_ELEMENTS (test_fourier_nfw_points), NULL, 0.0, TEST_FOURIER_CLOSED_RELTOL, TRUE
};

static const TestNcHaloDensityProfileFourierTable test_fourier_hernquist_table = {
  test_fourier_hernquist_points, G_N_ELEMENTS (test_fourier_hernquist_points), NULL, 0.0, TEST_FOURIER_CLOSED_RELTOL, TRUE
};

static const TestNcHaloDensityProfileFourierTable test_fourier_einasto_table = {
  test_fourier_einasto_points, G_N_ELEMENTS (test_fourier_einasto_points), "alpha", 0.18, TEST_FOURIER_NUMINT_RELTOL, TRUE
};

/* The Levin integral from x = 0 loses accuracy at small q c, so it is not compared here. */
static const TestNcHaloDensityProfileFourierTable test_fourier_einasto_a012_table = {
  test_fourier_einasto_a012_points, G_N_ELEMENTS (test_fourier_einasto_a012_points), "alpha", 0.12, TEST_FOURIER_EINASTO_RELTOL, FALSE
};

static const TestNcHaloDensityProfileFourierTable test_fourier_einasto_a018_table = {
  test_fourier_einasto_a018_points, G_N_ELEMENTS (test_fourier_einasto_a018_points), "alpha", 0.18, TEST_FOURIER_EINASTO_RELTOL, FALSE
};

static const TestNcHaloDensityProfileFourierTable test_fourier_einasto_a035_table = {
  test_fourier_einasto_a035_points, G_N_ELEMENTS (test_fourier_einasto_a035_points), "alpha", 0.35, TEST_FOURIER_EINASTO_RELTOL, FALSE
};

/*
 * 1000 times the tolerance 1e-13 of the root search of the conversion; largest relative
 * differences measured in the conversion tests over 25 seeds: 6.3e-13 in the equation and
 * in the inverse conversion, 2.4e-13 against the NFW equation solved in the test.
 */
#define TEST_CONVERT_RELTOL (1.0e-10)

void test_nc_halo_density_profile_nfw_new (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_nfw_eval_density (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_nfw_scale_radius (TestNcHaloDensityProfile *test, gconstpointer pdata);

void test_nc_halo_density_profile_hernquist_new (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_einasto_new (TestNcHaloDensityProfile *test, gconstpointer pdata);

void test_nc_halo_density_profile_eval_dl_spher_mass (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_eval_dl_2d_density (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_eval_dl_cyl_mass (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_eval_dl_fourier (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_eval_dl_fourier_truth (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_eval_fourier (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_einasto_eval_dl_fourier_bound (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_eval_dl_fourier_table (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_eval_dl_fourier_table_settings (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_einasto_eval_dl_fourier_table_alpha (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_eval_dl_fourier_table_range (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_eval_dl_fourier_table_range_subprocess (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_convert_concentration (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_nfw_convert_concentration (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_convert_concentration_invalid (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_convert_concentration_invalid_subprocess (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_convert_concentration_no_root (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_convert_concentration_no_root_subprocess (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_convert_concentration_not_finite (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_convert_concentration_not_finite_subprocess (TestNcHaloDensityProfile *test, gconstpointer pdata);
void test_nc_halo_density_profile_free (TestNcHaloDensityProfile *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add ("/nc/density_profile_nfw/eval_density", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_nfw_eval_density,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile_nfw/scale_radius", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_nfw_scale_radius,
              &test_nc_halo_density_profile_free);

  g_test_add ("/nc/density_profile/nfw/eval_dl_spher_mass", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_eval_dl_spher_mass,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/eval_dl_2d_density", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_eval_dl_2d_density,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/eval_dl_cyl_mass", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_eval_dl_cyl_mass,
              &test_nc_halo_density_profile_free);

  g_test_add ("/nc/density_profile/nfw/eval_dl_fourier", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_eval_dl_fourier,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/eval_dl_fourier/truth", TestNcHaloDensityProfile, &test_fourier_nfw_table,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_eval_dl_fourier_truth,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/eval_fourier", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_eval_fourier,
              &test_nc_halo_density_profile_free);

  g_test_add ("/nc/density_profile/hernquist/eval_dl_spher_mass", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_hernquist_new,
              &test_nc_halo_density_profile_eval_dl_spher_mass,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/hernquist/eval_dl_2d_density", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_hernquist_new,
              &test_nc_halo_density_profile_eval_dl_2d_density,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/hernquist/eval_dl_cyl_mass", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_hernquist_new,
              &test_nc_halo_density_profile_eval_dl_cyl_mass,
              &test_nc_halo_density_profile_free);

  g_test_add ("/nc/density_profile/hernquist/eval_dl_fourier", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_hernquist_new,
              &test_nc_halo_density_profile_eval_dl_fourier,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/hernquist/eval_dl_fourier/truth", TestNcHaloDensityProfile, &test_fourier_hernquist_table,
              &test_nc_halo_density_profile_hernquist_new,
              &test_nc_halo_density_profile_eval_dl_fourier_truth,
              &test_nc_halo_density_profile_free);

  g_test_add ("/nc/density_profile/einasto/eval_dl_spher_mass", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_eval_dl_spher_mass,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/einasto/eval_dl_2d_density", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_eval_dl_2d_density,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/einasto/eval_dl_cyl_mass", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_eval_dl_cyl_mass,
              &test_nc_halo_density_profile_free);

  g_test_add ("/nc/density_profile/einasto/eval_dl_fourier/truth", TestNcHaloDensityProfile, &test_fourier_einasto_table,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_eval_dl_fourier_truth,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/einasto/eval_dl_fourier/truth/alpha0.12", TestNcHaloDensityProfile, &test_fourier_einasto_a012_table,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_eval_dl_fourier_truth,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/einasto/eval_dl_fourier/truth/alpha0.18", TestNcHaloDensityProfile, &test_fourier_einasto_a018_table,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_eval_dl_fourier_truth,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/einasto/eval_dl_fourier/truth/alpha0.35", TestNcHaloDensityProfile, &test_fourier_einasto_a035_table,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_eval_dl_fourier_truth,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/einasto/eval_dl_fourier/bound", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_einasto_eval_dl_fourier_bound,
              &test_nc_halo_density_profile_free);

  g_test_add ("/nc/density_profile/nfw/eval_dl_fourier_table", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_eval_dl_fourier_table,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/hernquist/eval_dl_fourier_table", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_hernquist_new,
              &test_nc_halo_density_profile_eval_dl_fourier_table,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/einasto/eval_dl_fourier_table", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_eval_dl_fourier_table,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/eval_dl_fourier_table/settings", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_eval_dl_fourier_table_settings,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/einasto/eval_dl_fourier_table/alpha", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_einasto_eval_dl_fourier_table_alpha,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/eval_dl_fourier_table/range", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_eval_dl_fourier_table_range,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/eval_dl_fourier_table/range/subprocess", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_eval_dl_fourier_table_range_subprocess,
              &test_nc_halo_density_profile_free);

  g_test_add ("/nc/density_profile/nfw/convert_concentration", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_convert_concentration,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/hernquist/convert_concentration", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_hernquist_new,
              &test_nc_halo_density_profile_convert_concentration,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/einasto/convert_concentration", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_einasto_new,
              &test_nc_halo_density_profile_convert_concentration,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/convert_concentration/closed_form", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_nfw_convert_concentration,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/convert_concentration/invalid", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_convert_concentration_invalid,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/convert_concentration/invalid/subprocess", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_convert_concentration_invalid_subprocess,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/convert_concentration/no_root", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_convert_concentration_no_root,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/convert_concentration/no_root/subprocess", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_convert_concentration_no_root_subprocess,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/convert_concentration/not_finite", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_convert_concentration_not_finite,
              &test_nc_halo_density_profile_free);
  g_test_add ("/nc/density_profile/nfw/convert_concentration/not_finite/subprocess", TestNcHaloDensityProfile, NULL,
              &test_nc_halo_density_profile_nfw_new,
              &test_nc_halo_density_profile_convert_concentration_not_finite_subprocess,
              &test_nc_halo_density_profile_free);

  g_test_run ();
}

static gboolean
_test_nc_halo_density_profile_einasto_rng (TestNcHaloDensityProfile *test)
{
  NcmModel *model           = NCM_MODEL (test->dp);
  NcmModel *model2          = NCM_MODEL (test->hms);
  const gdouble log10MDelta = g_test_rand_double_range (ncm_model_param_get_lower_bound (model2, NC_HALO_CM_PARAM_LOG10M_DELTA),  ncm_model_param_get_upper_bound (model2, NC_HALO_CM_PARAM_LOG10M_DELTA));
  const gdouble cDelta      = g_test_rand_double_range (ncm_model_param_get_lower_bound (model2, NC_HALO_CM_PARAM_C_DELTA),       ncm_model_param_get_upper_bound (model2, NC_HALO_CM_PARAM_C_DELTA));
  const gdouble alpha       = g_test_rand_double_range (ncm_model_param_get_lower_bound (model, NC_HALO_DENSITY_PROFILE_EINASTO_ALPHA), ncm_model_param_get_upper_bound (model, NC_HALO_DENSITY_PROFILE_EINASTO_ALPHA));

  ncm_model_param_set_by_name (model2, "log10MDelta", log10MDelta, NULL);
  ncm_model_param_set_by_name (model2, "cDelta", cDelta, NULL);
  ncm_model_param_set_by_name (model, "alpha", alpha, NULL);

  return TRUE;
}

void
test_nc_halo_density_profile_free (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NCM_TEST_FREE (nc_halo_density_profile_free, NC_HALO_DENSITY_PROFILE (test->dp));
  NCM_TEST_FREE (nc_halo_mass_summary_free, test->hms);
  NCM_TEST_FREE (nc_hicosmo_free, test->cosmo);
}

void
test_nc_halo_density_profile_nfw_new (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHICosmo *cosmo         = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());
  NcDistance *dist         = nc_distance_new (3.0);
  NcHaloMassSummary *hms   = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0));
  NcHaloDensityProfile *dp = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_nfw_new (hms));

  g_assert_true (dp != NULL);

  g_assert_true (NC_IS_HALO_CM_PARAM (hms));
  g_assert_true (NC_IS_HALO_DENSITY_PROFILE_NFW (dp));

  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_H0,       70.0);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_C,   0.255);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_X,   0.7);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_T_GAMMA0,  2.7245);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_B,   0.045);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_XCDM_W,   -1.0);

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "Omegak", 0.0, NULL);

  ncm_model_param_set_by_name (NCM_MODEL (hms), "log10MDelta", 15.0, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (hms), "cDelta", 4.0, NULL);

  test->cosmo      = cosmo;
  test->hms        = hms;
  test->dp         = dp;
  test->z          = 1.0;
  test->R1         = 0.3; /* Mpc */
  test->R2         = nc_halo_density_profile_r_s (dp, cosmo, test->z);
  test->R3         = 10.0;
  test->ntests     = 1000;
  test->rng_params = NULL;

  nc_distance_free (dist);
}

void
test_nc_halo_density_profile_hernquist_new (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHICosmo *cosmo         = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());
  NcDistance *dist         = nc_distance_new (3.0);
  NcHaloMassSummary *hms   = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0));
  NcHaloDensityProfile *dp = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_hernquist_new (hms));

  g_assert_true (dp != NULL);

  g_assert_true (NC_IS_HALO_CM_PARAM (hms));
  g_assert_true (NC_IS_HALO_DENSITY_PROFILE_HERNQUIST (dp));

  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_H0,       70.0);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_C,   0.255);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_X,   0.7);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_T_GAMMA0,  2.7245);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_B,   0.045);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_XCDM_W,   -1.0);

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "Omegak", 0.0, NULL);

  ncm_model_param_set_by_name (NCM_MODEL (hms), "log10MDelta", 15.0, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (hms), "cDelta", 4.0, NULL);

  test->cosmo      = cosmo;
  test->hms        = hms;
  test->dp         = dp;
  test->z          = 1.0;
  test->R1         = 0.3; /* Mpc */
  test->R2         = nc_halo_density_profile_r_s (dp, cosmo, test->z);
  test->R3         = 10.0;
  test->ntests     = 1000;
  test->rng_params = NULL;

  nc_distance_free (dist);
}

void
test_nc_halo_density_profile_einasto_new (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHICosmo *cosmo         = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());
  NcDistance *dist         = nc_distance_new (3.0);
  NcHaloMassSummary *hms   = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0));
  NcHaloDensityProfile *dp = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_einasto_new (hms));

  g_assert_true (dp != NULL);

  g_assert_true (NC_IS_HALO_CM_PARAM (hms));
  g_assert_true (NC_IS_HALO_DENSITY_PROFILE_EINASTO (dp));

  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_H0,       70.0);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_C,   0.255);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_X,   0.7);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_T_GAMMA0,  2.7245);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_OMEGA_B,   0.045);
  ncm_model_orig_param_set (NCM_MODEL (cosmo), NC_HICOSMO_DE_XCDM_W,   -1.0);

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "Omegak", 0.0, NULL);

  ncm_model_param_set_by_name (NCM_MODEL (hms), "log10MDelta", 15.0, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (hms), "cDelta", 4.0, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (dp), "alpha", 0.25, NULL);

  test->cosmo      = cosmo;
  test->hms        = hms;
  test->dp         = dp;
  test->z          = 1.0;
  test->R1         = 0.3; /* Mpc */
  test->R2         = nc_halo_density_profile_r_s (dp, cosmo, test->z);
  test->R3         = 10.0;
  test->ntests     = 1000;
  test->rng_params = &_test_nc_halo_density_profile_einasto_rng;

  nc_distance_free (dist);
}

void
test_nc_halo_density_profile_nfw_eval_density (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHICosmo *cosmo         = test->cosmo;
  NcHaloDensityProfile *dp = test->dp;

  gdouble rho1 = nc_halo_density_profile_eval_density (dp, cosmo, test->R1, test->z);
  gdouble rho2 = nc_halo_density_profile_eval_density (dp, cosmo, test->R2, test->z);
  gdouble rho3 = nc_halo_density_profile_eval_density (dp, cosmo, test->R3, test->z);

  ncm_assert_cmpdouble_e (rho1, ==, 7.670479e+14, 1.0e-5, 0.0);
  ncm_assert_cmpdouble_e (rho2, ==, 5.557793e+14, 1.0e-5, 0.0);
  ncm_assert_cmpdouble_e (rho3, ==, 9.171099e+10, 1.0e-5, 0.0);
}

void
test_nc_halo_density_profile_nfw_scale_radius (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHICosmo *cosmo         = test->cosmo;
  NcHaloDensityProfile *dp = test->dp;

  gdouble rs = nc_halo_density_profile_r_s (dp, cosmo, test->z);

  ncm_assert_cmpdouble_e (rs, ==, 0.353629, 1.0e-5, 0.0);
}

void
test_nc_halo_density_profile_eval_dl_spher_mass (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  gint np                  = 10;
  gint i;

  do {
    for (i = 0; i < test->ntests; i++)
    {
      const gdouble X       = pow (10.0, g_test_rand_double_range (-3.0, 3.0));
      const gdouble NISigma = nc_halo_density_profile_eval_numint_dl_spher_mass (dp, X);
      const gdouble ISigma  = nc_halo_density_profile_eval_dl_spher_mass (dp, X);

      ncm_assert_cmpdouble_e (ISigma, ==, NISigma, nc_halo_density_profile_get_reltol (dp) * 1.0e1, 0.0);
    }
  } while ((test->rng_params != NULL) && test->rng_params (test) && np--);
}

void
test_nc_halo_density_profile_eval_dl_2d_density (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  gint np                  = 10;
  gint i;

  do {
    for (i = 0; i < test->ntests; i++)
    {
      const gdouble X       = pow (10.0, g_test_rand_double_range (-3.0, 3.0));
      const gdouble ISigma  = nc_halo_density_profile_eval_dl_2d_density (dp, X);
      const gdouble NISigma = nc_halo_density_profile_eval_numint_dl_2d_density (dp, X);

      ncm_assert_cmpdouble_e (ISigma, ==, NISigma, nc_halo_density_profile_get_reltol (dp) * 1.0e1, 0.0);
    }
  } while ((test->rng_params != NULL) && test->rng_params (test) && np--);
}

void
test_nc_halo_density_profile_eval_dl_cyl_mass (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  gint np                  = 10;
  gint i;

  do {
    for (i = 0; i < test->ntests; i++)
    {
      const gdouble X       = pow (10.0, g_test_rand_double_range (-3.0, 3.0));
      const gdouble ISigma  = nc_halo_density_profile_eval_dl_cyl_mass (dp, X);
      const gdouble NISigma = nc_halo_density_profile_eval_numint_dl_cyl_mass (dp, X);

      ncm_assert_cmpdouble_e (ISigma, ==, NISigma, nc_halo_density_profile_get_reltol (dp) * 1.0e1, 0.0);
    }
  } while ((test->rng_params != NULL) && test->rng_params (test) && np--);
}

void
test_nc_halo_density_profile_eval_dl_fourier (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  gint i;

  for (i = 0; i < test->ntests; i++)
  {
    const gdouble q    = pow (10.0, g_test_rand_double_range (-4.0, 4.0));
    const gdouble c    = g_test_rand_double_range (0.1, 30.0);
    const gdouble u    = nc_halo_density_profile_eval_dl_fourier (dp, q, c);
    const gdouble u_ni = nc_halo_density_profile_eval_numint_dl_fourier (dp, q, c);

    ncm_assert_cmpdouble_e (u, ==, u_ni, TEST_FOURIER_CMP_RELTOL, 0.0);
    g_assert_cmpfloat (nc_halo_density_profile_eval_dl_fourier (dp, 0.0, c), ==, 1.0);
  }
}

void
test_nc_halo_density_profile_eval_dl_fourier_truth (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  const TestNcHaloDensityProfileFourierTable *table = pdata;
  NcHaloDensityProfile *dp                          = test->dp;
  guint i;

  if (table->pname != NULL)
    ncm_model_param_set_by_name (NCM_MODEL (dp), table->pname, table->pvalue, NULL);

  for (i = 0; i < table->len; i++)
  {
    const TestNcHaloDensityProfileFourierPoint *p = &table->points[i];

    ncm_assert_cmpdouble_e (nc_halo_density_profile_eval_dl_fourier (dp, p->q, p->c), ==, p->u, table->dl_reltol, 0.0);

    if (table->check_numint)
      ncm_assert_cmpdouble_e (nc_halo_density_profile_eval_numint_dl_fourier (dp, p->q, p->c), ==, p->u, TEST_FOURIER_NUMINT_RELTOL, 0.0);
  }
}

void
test_nc_halo_density_profile_eval_fourier (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  NcHICosmo *cosmo         = test->cosmo;
  const gdouble r_s        = nc_halo_density_profile_r_s (dp, cosmo, test->z);
  const gdouble c_Delta    = nc_halo_mass_summary_concentration (test->hms, cosmo, test->z);
  gint i;

  g_assert_cmpfloat (nc_halo_density_profile_eval_fourier (dp, cosmo, 0.0, test->z), ==, 1.0);

  for (i = 0; i < test->ntests; i++)
  {
    const gdouble k = pow (10.0, g_test_rand_double_range (-3.0, 3.0));

    ncm_assert_cmpdouble_e (nc_halo_density_profile_eval_fourier (dp, cosmo, k, test->z), ==,
                            nc_halo_density_profile_eval_dl_fourier (dp, k * r_s, c_Delta), 1.0e-15, 0.0);
  }
}

/* The exact transform satisfies 0 <= 1 - u <= (q c)^2 / 6 for every alpha and c. */
void
test_nc_halo_density_profile_einasto_eval_dl_fourier_bound (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  NcmModel *model          = NCM_MODEL (dp);
  gint i;

  for (i = 0; i < test->ntests; i++)
  {
    const gdouble alpha = g_test_rand_double_range (ncm_model_param_get_lower_bound (model, NC_HALO_DENSITY_PROFILE_EINASTO_ALPHA),
                                                    ncm_model_param_get_upper_bound (model, NC_HALO_DENSITY_PROFILE_EINASTO_ALPHA));
    const gdouble c = exp (g_test_rand_double_range (log (0.5), log (500.0)));
    const gdouble y = pow (10.0, g_test_rand_double_range (-6.0, -2.0));
    gdouble one_m_u;

    ncm_model_param_set_by_name (model, "alpha", alpha, NULL);

    one_m_u = 1.0 - nc_halo_density_profile_eval_dl_fourier (dp, y / c, c);

    g_assert_cmpfloat (one_m_u, >=, -TEST_FOURIER_BOUND_ABSTOL);
    g_assert_cmpfloat (one_m_u, <=, y * y / 6.0 + TEST_FOURIER_BOUND_ABSTOL);
  }
}

/* Ranges of the table of the transform in the tests: y from 0.01 to 100, c from 2 to 20 */
#define TEST_FOURIER_TABLE_LNYI (log (1.0e-2))
#define TEST_FOURIER_TABLE_LNYF (log (1.0e2))
#define TEST_FOURIER_TABLE_LNCI (log (2.0))
#define TEST_FOURIER_TABLE_LNCF (log (20.0))

/* The largest |table - transform| on n points of the test ranges, drawn at random */
static gdouble
_test_fourier_table_max_diff (NcHaloDensityProfile *dp, const guint n)
{
  gdouble max_diff = 0.0;
  guint i;

  for (i = 0; i < n; i++)
  {
    const gdouble lny = g_test_rand_double_range (TEST_FOURIER_TABLE_LNYI, TEST_FOURIER_TABLE_LNYF);
    const gdouble lnc = g_test_rand_double_range (TEST_FOURIER_TABLE_LNCI, TEST_FOURIER_TABLE_LNCF);
    const gdouble u   = nc_halo_density_profile_eval_dl_fourier (dp, exp (lny - lnc), exp (lnc));

    max_diff = GSL_MAX (max_diff, fabs (nc_halo_density_profile_eval_dl_fourier_table (dp, lny, lnc) - u));
  }

  return max_diff;
}

/*
 * The table of the transform against the transform. Inside the ranges of the table the
 * two differ by at most the tolerance of the table (measured 0.27 to 0.43 of it for
 * the three profiles, over 40 seeds); outside them, on each of the four sides, the read is
 * the transform itself.
 */
void
test_nc_halo_density_profile_eval_dl_fourier_table (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  const gdouble reltol     = 1.0e-6;
  const gdouble lny_mid    = 0.5 * (TEST_FOURIER_TABLE_LNYI + TEST_FOURIER_TABLE_LNYF);
  const gdouble lnc_mid    = 0.5 * (TEST_FOURIER_TABLE_LNCI + TEST_FOURIER_TABLE_LNCF);
  const gdouble out[4][2]  = {
    {TEST_FOURIER_TABLE_LNYI - 1.0, lnc_mid}, {TEST_FOURIER_TABLE_LNYF + 1.0, lnc_mid},
    {lny_mid, TEST_FOURIER_TABLE_LNCI - 0.5}, {lny_mid, TEST_FOURIER_TABLE_LNCF + 0.5}
  };
  gdouble max_diff;
  guint i;

  nc_halo_density_profile_set_fourier_reltol (dp, reltol);
  nc_halo_density_profile_set_fourier_range (dp, TEST_FOURIER_TABLE_LNYI, TEST_FOURIER_TABLE_LNYF, TEST_FOURIER_TABLE_LNCI, TEST_FOURIER_TABLE_LNCF);

  max_diff = _test_fourier_table_max_diff (dp, 1000);
  g_test_message ("largest |table - transform|: %.1e", max_diff);
  g_assert_cmpfloat (max_diff, <=, reltol);

  for (i = 0; i < 4; i++)
  {
    const gdouble lny = out[i][0];
    const gdouble lnc = out[i][1];

    g_assert_cmpfloat (nc_halo_density_profile_eval_dl_fourier_table (dp, lny, lnc), ==,
                       nc_halo_density_profile_eval_dl_fourier (dp, exp (lny - lnc), exp (lnc)));
  }
}

/*
 * The properties of the table have their defaults and read back; require_fourier_reltol
 * only lowers the tolerance, and a lowered tolerance gives a table built again to it.
 */
void
test_nc_halo_density_profile_eval_dl_fourier_table_settings (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  gdouble reltol, lnYi, lnYf, lnCi, lnCf, max_diff;

  g_object_get (dp, "fourier-reltol", &reltol, "fourier-lnYi", &lnYi, "fourier-lnYf", &lnYf, "fourier-lnCi", &lnCi, "fourier-lnCf", &lnCf, NULL);
  g_assert_cmpfloat (reltol, ==, 1.0e-8);
  g_assert_cmpfloat (lnYi, ==, log (1.0e-5));
  g_assert_cmpfloat (lnYf, ==, log (1.0e3));
  g_assert_cmpfloat (lnCi, ==, log (0.5));
  g_assert_cmpfloat (lnCf, ==, log (500.0));

  nc_halo_density_profile_set_fourier_range (dp, TEST_FOURIER_TABLE_LNYI, TEST_FOURIER_TABLE_LNYF, TEST_FOURIER_TABLE_LNCI, TEST_FOURIER_TABLE_LNCF);
  nc_halo_density_profile_get_fourier_range (dp, &lnYi, &lnYf, &lnCi, &lnCf);
  g_assert_cmpfloat (lnYi, ==, TEST_FOURIER_TABLE_LNYI);
  g_assert_cmpfloat (lnYf, ==, TEST_FOURIER_TABLE_LNYF);
  g_assert_cmpfloat (lnCi, ==, TEST_FOURIER_TABLE_LNCI);
  g_assert_cmpfloat (lnCf, ==, TEST_FOURIER_TABLE_LNCF);

  g_object_set (dp, "fourier-reltol", 1.0e-4, NULL);
  g_assert_cmpfloat (nc_halo_density_profile_get_fourier_reltol (dp), ==, 1.0e-4);
  nc_halo_density_profile_require_fourier_reltol (dp, 1.0e-2);
  g_assert_cmpfloat (nc_halo_density_profile_get_fourier_reltol (dp), ==, 1.0e-4);

  max_diff = _test_fourier_table_max_diff (dp, 1000);
  g_test_message ("largest |table - transform| at 1e-4: %.1e", max_diff);
  g_assert_cmpfloat (max_diff, <=, 1.0e-4);
  g_assert_cmpfloat (max_diff, >, 1.0e-9);

  nc_halo_density_profile_require_fourier_reltol (dp, 1.0e-9);
  g_assert_cmpfloat (nc_halo_density_profile_get_fourier_reltol (dp), ==, 1.0e-9);

  max_diff = _test_fourier_table_max_diff (dp, 1000);
  g_test_message ("largest |table - transform| at 1e-9: %.1e", max_diff);
  g_assert_cmpfloat (max_diff, <=, 1.0e-9);
}

/*
 * A change of the shape parameter of the Einasto profile gives a table of the new profile.
 * The tolerance of the table equals the default reltol of the profile, so the build runs
 * the Levin integrator at a tenth of it.
 */
void
test_nc_halo_density_profile_einasto_eval_dl_fourier_table_alpha (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  const gdouble reltol     = 1.0e-7;
  const gdouble lny        = log (3.0);
  const gdouble lnc        = log (5.0);
  gdouble u_a, u_b;

  g_assert_cmpfloat (nc_halo_density_profile_get_reltol (dp), >, 0.1 * reltol);

  nc_halo_density_profile_set_fourier_reltol (dp, reltol);
  nc_halo_density_profile_set_fourier_range (dp, TEST_FOURIER_TABLE_LNYI, TEST_FOURIER_TABLE_LNYF, TEST_FOURIER_TABLE_LNCI, TEST_FOURIER_TABLE_LNCF);

  ncm_model_param_set_by_name (NCM_MODEL (dp), "alpha", 0.15, NULL);
  u_a = nc_halo_density_profile_eval_dl_fourier_table (dp, lny, lnc);
  g_assert_cmpfloat (fabs (u_a - nc_halo_density_profile_eval_dl_fourier (dp, exp (lny - lnc), exp (lnc))), <=, reltol);

  ncm_model_param_set_by_name (NCM_MODEL (dp), "alpha", 0.30, NULL);
  u_b = nc_halo_density_profile_eval_dl_fourier_table (dp, lny, lnc);
  g_assert_cmpfloat (fabs (u_b - nc_halo_density_profile_eval_dl_fourier (dp, exp (lny - lnc), exp (lnc))), <=, reltol);
  g_assert_cmpfloat (fabs (u_b - u_a), >, 100.0 * reltol);
}

/*
 * With a lower limit above the upper one no point is inside the ranges and a read is the
 * transform itself; a range of zero width is an error at the read of its point.
 */
void
test_nc_halo_density_profile_eval_dl_fourier_table_range (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  const gdouble lny        = log (3.0);
  const gdouble lnc        = log (5.0);

  g_object_set (dp, "fourier-lnYi", log (10.0), "fourier-lnYf", log (1.0), NULL);
  g_assert_cmpfloat (nc_halo_density_profile_eval_dl_fourier_table (dp, lny, lnc), ==,
                     nc_halo_density_profile_eval_dl_fourier (dp, exp (lny - lnc), exp (lnc)));

  g_test_trap_subprocess ("/nc/density_profile/nfw/eval_dl_fourier_table/range/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the ranges of the table must satisfy fourier-lnYi < fourier-lnYf*");
}

void
test_nc_halo_density_profile_eval_dl_fourier_table_range_subprocess (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  g_object_set (test->dp, "fourier-lnYi", log (3.0), "fourier-lnYf", log (3.0), NULL);

  nc_halo_density_profile_eval_dl_fourier_table (test->dp, log (3.0), log (5.0));
}

/*
 * The converted concentration c' satisfies m (c') / c'^3 = ratio m (c) / c^3 with the mass
 * function m of the profile, a lower density threshold gives a larger concentration, the
 * conversion by 1 / ratio returns c, and a ratio of 1 returns c unchanged.
 */
void
test_nc_halo_density_profile_convert_concentration (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  gint np                  = 10;
  gint i;

  do {
    for (i = 0; i < test->ntests; i++)
    {
      const gdouble c       = exp (g_test_rand_double_range (log (0.5), log (50.0)));
      const gdouble ratio   = exp (g_test_rand_double_range (log (0.05), log (20.0)));
      const gdouble c_new   = nc_halo_density_profile_convert_concentration (dp, c, ratio);
      const gdouble c_back  = nc_halo_density_profile_convert_concentration (dp, c_new, 1.0 / ratio);
      const gdouble rho     = nc_halo_density_profile_eval_dl_spher_mass (dp, c) / gsl_pow_3 (c);
      const gdouble rho_new = nc_halo_density_profile_eval_dl_spher_mass (dp, c_new) / gsl_pow_3 (c_new);

      ncm_assert_cmpdouble_e (rho_new, ==, ratio * rho, TEST_CONVERT_RELTOL, 0.0);
      ncm_assert_cmpdouble_e (c_back, ==, c, TEST_CONVERT_RELTOL, 0.0);
      g_assert_true ((ratio < 1.0) == (c_new > c));
      g_assert_cmpfloat (nc_halo_density_profile_convert_concentration (dp, c, 1.0), ==, c);
    }
  } while ((test->rng_params != NULL) && test->rng_params (test) && np--);
}

/* The mean density of the NFW profile inside x, [ln (1 + x) - x / (1 + x)] / x^3 */
static gdouble
_test_nc_halo_density_profile_nfw_mean_density (const gdouble x)
{
  return (log1p (x) - x / (1.0 + x)) / gsl_pow_3 (x);
}

/* The NFW conversion against its equation solved here by bisection in ln c' */
void
test_nc_halo_density_profile_nfw_convert_concentration (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  NcHaloDensityProfile *dp = test->dp;
  gint i;

  for (i = 0; i < test->ntests; i++)
  {
    const gdouble c      = exp (g_test_rand_double_range (log (0.5), log (50.0)));
    const gdouble ratio  = exp (g_test_rand_double_range (log (0.05), log (20.0)));
    const gdouble target = ratio * _test_nc_halo_density_profile_nfw_mean_density (c);
    gdouble lnx_lo       = log (c) - 10.0;
    gdouble lnx_hi       = log (c) + 10.0;
    gint j;

    for (j = 0; j < 100; j++)
    {
      const gdouble lnx = 0.5 * (lnx_lo + lnx_hi);

      if (_test_nc_halo_density_profile_nfw_mean_density (exp (lnx)) > target)
        lnx_lo = lnx;
      else
        lnx_hi = lnx;
    }

    ncm_assert_cmpdouble_e (nc_halo_density_profile_convert_concentration (dp, c, ratio), ==, exp (0.5 * (lnx_lo + lnx_hi)), TEST_CONVERT_RELTOL, 0.0);
  }
}

void
test_nc_halo_density_profile_convert_concentration_invalid (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/density_profile/nfw/convert_concentration/invalid/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*must be positive*");
}

void
test_nc_halo_density_profile_convert_concentration_invalid_subprocess (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  nc_halo_density_profile_convert_concentration (test->dp, 4.0, 0.0);
}

void
test_nc_halo_density_profile_convert_concentration_no_root (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/density_profile/nfw/convert_concentration/no_root/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*no concentration within a factor*");
}

/* The NFW mean density grows as 1 / (2 x) toward the center: the ratio 1e30 needs c' near 1e-30 c */
void
test_nc_halo_density_profile_convert_concentration_no_root_subprocess (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  nc_halo_density_profile_convert_concentration (test->dp, 4.0, 1.0e30);
}

void
test_nc_halo_density_profile_convert_concentration_not_finite (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/density_profile/nfw/convert_concentration/not_finite/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*is not finite and positive*");
}

/* c^3 overflows for c = 1e200, so the mean density inside c evaluates to zero */
void
test_nc_halo_density_profile_convert_concentration_not_finite_subprocess (TestNcHaloDensityProfile *test, gconstpointer pdata)
{
  nc_halo_density_profile_convert_concentration (test->dp, 1.0e200, 0.5);
}

