/***************************************************************************
 *            test_nc_galaxy_shear_scatter.c
 *
 *  Fri Nov 27 2026
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * test_nc_galaxy_shear_scatter.c
 * Copyright (C) 2026 Caio Lima de Oliveira <caiolimadeoliveira@pm.me>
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
 * with this program. If not, see <http://www.gnu.org/licenses/>.
 */

/*
 * NcGalaxyShearScatter: the Gaussian at Gamma = 0 and the Voigt profile against values
 * computed here and against the Voigt of NcReducedShearClusterMass, the normalization,
 * the draws, and include-noise.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

typedef struct _TestShearScatterNorm
{
  NcGalaxyShearScatter *gss;
  gdouble var;
} TestShearScatterNorm;

void test_nc_galaxy_shear_scatter_include_noise (void);
void test_nc_galaxy_shear_scatter_gauss (void);
void test_nc_galaxy_shear_scatter_voigt (void);
void test_nc_galaxy_shear_scatter_legacy (void);
void test_nc_galaxy_shear_scatter_norm (void);
void test_nc_galaxy_shear_scatter_gen (void);
void test_nc_galaxy_shear_scatter_serialize (void);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add_func ("/nc/galaxy_shear_scatter/include_noise", &test_nc_galaxy_shear_scatter_include_noise);
  g_test_add_func ("/nc/galaxy_shear_scatter/gauss", &test_nc_galaxy_shear_scatter_gauss);
  g_test_add_func ("/nc/galaxy_shear_scatter/voigt", &test_nc_galaxy_shear_scatter_voigt);
  g_test_add_func ("/nc/galaxy_shear_scatter/legacy", &test_nc_galaxy_shear_scatter_legacy);
  g_test_add_func ("/nc/galaxy_shear_scatter/norm", &test_nc_galaxy_shear_scatter_norm);
  g_test_add_func ("/nc/galaxy_shear_scatter/gen", &test_nc_galaxy_shear_scatter_gen);
  g_test_add_func ("/nc/galaxy_shear_scatter/serialize", &test_nc_galaxy_shear_scatter_serialize);

  g_test_run ();

  return 0;
}

static gint
_compare_double (gconstpointer a, gconstpointer b)
{
  const gdouble x = *(const gdouble *) a;
  const gdouble y = *(const gdouble *) b;

  return (x > y) - (x < y);
}

/* The density at delta = tan (theta) times d delta / d theta: finite on [0, pi / 2] also with
 * the Lorentzian wing, where it tends to Gamma / pi */
static gdouble
_test_norm_integrand (gpointer userdata, const gdouble theta, const gdouble w)
{
  TestShearScatterNorm *arg = (TestShearScatterNorm *) userdata;
  const gdouble c           = cos (theta);

  return nc_galaxy_shear_scatter_eval_p (arg->gss, tan (theta), arg->var) / (c * c);
}

/* The property is set and read back; a change moves the state of the model. */
void
test_nc_galaxy_shear_scatter_include_noise (void)
{
  NcGalaxyShearScatter *gss = nc_galaxy_shear_scatter_new ();
  guint64 pkey;

  g_assert_true (nc_galaxy_shear_scatter_get_include_noise (gss));

  pkey = ncm_model_state_get_pkey (NCM_MODEL (gss));
  nc_galaxy_shear_scatter_set_include_noise (gss, FALSE);
  g_assert_false (nc_galaxy_shear_scatter_get_include_noise (gss));
  g_assert_cmpuint (ncm_model_state_get_pkey (NCM_MODEL (gss)), !=, pkey);

  g_object_set (gss, "include-noise", TRUE, NULL);
  g_assert_true (nc_galaxy_shear_scatter_get_include_noise (gss));

  nc_galaxy_shear_scatter_clear (&gss);
}

/* At Gamma = 0 the kernel is the Gaussian of the variance given. */
void
test_nc_galaxy_shear_scatter_gauss (void)
{
  NcGalaxyShearScatter *gss = nc_galaxy_shear_scatter_new ();
  const gdouble var         = 0.21 * 0.21 + 0.03 * 0.03;
  const gdouble delta       = 0.07;

  g_assert_cmpfloat (nc_galaxy_shear_scatter_get_gamma (gss), ==, 0.0);

  ncm_assert_cmpdouble_e (nc_galaxy_shear_scatter_eval_ln_p (gss, delta, var), ==, -0.5 * delta * delta / var - 0.5 * log (2.0 * M_PI * var), 1.0e-14, 0.0);
  ncm_assert_cmpdouble_e (nc_galaxy_shear_scatter_eval_p (gss, delta, var), ==, exp (-0.5 * delta * delta / var) / sqrt (2.0 * M_PI * var), 1.0e-14, 0.0);

  nc_galaxy_shear_scatter_clear (&gss);
}

/* V (0) = exp (x^2) erfc (x) / (sigma_t sqrt (2 pi)), x = Gamma / (sigma_t sqrt (2)); the
 * profile is even and its wings are heavier than those of the Gaussian of the same core. */
void
test_nc_galaxy_shear_scatter_voigt (void)
{
  NcGalaxyShearScatter *gss = nc_galaxy_shear_scatter_new ();
  const gdouble gamma       = 0.03;
  const gdouble var         = 0.22 * 0.22 + 0.05 * 0.05;
  const gdouble sigma_t     = sqrt (var);
  const gdouble x           = gamma / (M_SQRT2 * sigma_t);

  ncm_model_param_set_by_name (NCM_MODEL (gss), "gamma", gamma, NULL);

  ncm_assert_cmpdouble_e (nc_galaxy_shear_scatter_eval_p (gss, 0.0, var), ==, exp (x * x) * erfc (x) / (sigma_t * sqrt (2.0 * M_PI)), 1.0e-12, 0.0);
  ncm_assert_cmpdouble_e (nc_galaxy_shear_scatter_eval_p (gss, 0.4, var), ==, nc_galaxy_shear_scatter_eval_p (gss, -0.4, var), 1.0e-14, 0.0);
  g_assert_cmpfloat (nc_galaxy_shear_scatter_eval_p (gss, 1.5, var), >, exp (-0.5 * 1.5 * 1.5 / var) / (sigma_t * sqrt (2.0 * M_PI)));

  nc_galaxy_shear_scatter_clear (&gss);
}

/* The Voigt of NcReducedShearClusterMass, at the same sigma and Gamma; that one evaluates
 * the Faddeeva function to a relative tolerance of 1e-6. */
void
test_nc_galaxy_shear_scatter_legacy (void)
{
  NcGalaxyShearScatter *gss         = nc_galaxy_shear_scatter_new ();
  NcReducedShearClusterMass *legacy = nc_reduced_shear_cluster_mass_new ();
  NcHICosmo *cosmo                  = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());
  const gdouble sigma               = ncm_model_param_get_by_name (NCM_MODEL (legacy), "sigma", NULL);
  const gdouble gamma               = ncm_model_param_get_by_name (NCM_MODEL (legacy), "Gamma", NULL);
  guint i;

  ncm_model_param_set_by_name (NCM_MODEL (gss), "gamma", gamma, NULL);

  for (i = 0; i < 9; i++)
  {
    const gdouble g_obs = -0.4 + 0.1 * i;

    ncm_assert_cmpdouble_e (nc_galaxy_shear_scatter_eval_p (gss, g_obs - 0.05, sigma * sigma), ==,
                            nc_reduced_shear_cluster_mass_P_z_gth_gobs (legacy, cosmo, 0.5, 0.05, g_obs), 1.0e-6, 0.0);
  }

  nc_hicosmo_free (cosmo);
  nc_reduced_shear_cluster_mass_free (legacy);
  nc_galaxy_shear_scatter_clear (&gss);
}

/* The density integrates to one over the line, with and without wings. */
void
test_nc_galaxy_shear_scatter_norm (void)
{
  const gdouble gammas[] = {0.0, 0.01, 0.1};
  guint k;

  for (k = 0; k < G_N_ELEMENTS (gammas); k++)
  {
    TestShearScatterNorm arg = {nc_galaxy_shear_scatter_new (), 0.25 * 0.25};
    NcmIntegral1dPtr *int1d  = ncm_integral1d_ptr_new (&_test_norm_integrand, NULL);
    gdouble err;
    gdouble norm;

    ncm_model_param_set_by_name (NCM_MODEL (arg.gss), "gamma", gammas[k], NULL);
    ncm_integral1d_ptr_set_userdata (int1d, &arg);
    ncm_integral1d_set_reltol (NCM_INTEGRAL1D (int1d), 1.0e-10);
    ncm_integral1d_set_abstol (NCM_INTEGRAL1D (int1d), 0.0);

    norm = 2.0 * ncm_integral1d_eval (NCM_INTEGRAL1D (int1d), 0.0, M_PI_2, &err);
    ncm_assert_cmpdouble_e (norm, ==, 1.0, 1.0e-8, 0.0);

    ncm_integral1d_ptr_free (int1d);
    nc_galaxy_shear_scatter_clear (&arg.gss);
  }
}

/* The Gaussian draws have the variance given; the Voigt draws are symmetric about zero. */
void
test_nc_galaxy_shear_scatter_gen (void)
{
  NcmRNG *rng               = ncm_rng_seeded_new (NULL, 20261127);
  NcGalaxyShearScatter *gss = nc_galaxy_shear_scatter_new ();
  const gdouble var         = 0.25 * 0.25 + 0.04 * 0.04;
  const guint n             = 20000;
  GArray *draws             = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), n);
  gdouble sum2              = 0.0;
  guint i;

  for (i = 0; i < n; i++)
  {
    const gdouble d = nc_galaxy_shear_scatter_gen (gss, rng, var);

    sum2 += d * d;
  }

  /* variance of n Gaussian draws: relative error about sqrt (2 / n) = 1% */
  g_assert_cmpfloat (fabs (sum2 / n / var - 1.0), <, 0.05);

  ncm_model_param_set_by_name (NCM_MODEL (gss), "gamma", 0.02, NULL);

  for (i = 0; i < n; i++)
  {
    const gdouble d = nc_galaxy_shear_scatter_gen (gss, rng, var);

    g_array_append_val (draws, d);
  }

  g_array_sort (draws, &_compare_double);

  {
    const gdouble *s = (const gdouble *) draws->data;
    const gdouble q1 = s[n / 4];
    const gdouble q3 = s[3 * n / 4];

    /* median 0, and the first and third quartiles mirror each other */
    g_assert_cmpfloat (fabs (s[n / 2]), <, 0.01);
    g_assert_cmpfloat (fabs (q1 + q3), <, 0.01);
    g_assert_cmpfloat (q3, >, 0.0);
  }

  g_array_unref (draws);
  nc_galaxy_shear_scatter_clear (&gss);
  ncm_rng_free (rng);
}

/* A serialization round trip keeps the parameters and include-noise. */
void
test_nc_galaxy_shear_scatter_serialize (void)
{
  NcmSerialize *ser         = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyShearScatter *gss = nc_galaxy_shear_scatter_new ();
  NcGalaxyShearScatter *dup;

  ncm_model_param_set_by_name (NCM_MODEL (gss), "sigma", 0.3, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (gss), "gamma", 0.02, NULL);
  nc_galaxy_shear_scatter_set_include_noise (gss, FALSE);

  dup = NC_GALAXY_SHEAR_SCATTER (ncm_serialize_dup_obj (ser, G_OBJECT (gss)));

  g_assert_cmpfloat (nc_galaxy_shear_scatter_get_sigma (dup), ==, 0.3);
  g_assert_cmpfloat (nc_galaxy_shear_scatter_get_gamma (dup), ==, 0.02);
  g_assert_false (nc_galaxy_shear_scatter_get_include_noise (dup));

  nc_galaxy_shear_scatter_free (dup);
  nc_galaxy_shear_scatter_free (gss);
  ncm_serialize_free (ser);
}

