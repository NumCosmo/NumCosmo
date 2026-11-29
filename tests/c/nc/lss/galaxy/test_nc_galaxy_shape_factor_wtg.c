/***************************************************************************
 *            test_nc_galaxy_shape_factor_wtg.c
 *
 *  Fri Nov 27 2026
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * test_nc_galaxy_shape_factor_wtg.c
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
 * NcGalaxyShapeFactorWtG: the value of its closure against the composition of the estimate,
 * the model shear and the core variance; the catalog columns; the draws; the refusals of
 * prepare; the rotation through NcDataClusterWLFactor; the mass of a generated catalog; and
 * a serialization round trip. The kernel itself is tested in test_nc_galaxy_shear_scatter.c.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

#define TEST_Z_CL (0.2)
#define TEST_N_GALAXIES (3)
#define TEST_N_KINDS (3)

/* Every column of these catalogs is DOUBLE (NCM_CATALOG_COL_TYPE_DOUBLE is zero) */
static const NcmCatalogColType test_double_cols[64] = {NCM_CATALOG_COL_TYPE_DOUBLE};

/* ra, dec, z, epsilon_obs_1, epsilon_obs_2, std_noise, c1, c2, m, responsivity, e_rms */
static const gdouble test_galaxies[TEST_N_GALAXIES][11] = {
  {0.03, 0.02, 0.90, 0.05, -0.02, 0.03, 0.005, -0.003, 0.05, 0.84, 0.36},
  {-0.10, 0.15, 0.45, -0.04, 0.01, 0.05, -0.002, 0.004, -0.10, 0.80, 0.40},
  {0.05, -0.08, 0.15, 0.02, 0.03, 0.04, 0.0, 0.0, 0.0, 0.90, 0.30}, /* z below z_cl */
};

/* The three settings: a Gaussian of width sigma, the per-galaxy Gaussian of the catalog,
 * and a Voigt */
typedef enum _TestKind
{
  TEST_KIND_GAUSS = 0,
  TEST_KIND_GAUSS_CATALOG,
  TEST_KIND_VOIGT,
} TestKind;

/* A galaxy with its factor, its data, and the geometry NcDataClusterWLFactor would hand it */
typedef struct _TestGalaxy
{
  NcGalaxyShapeFactorWtG *gsfwtg;
  NcGalaxyShapeFactorData *data;
  NcWLClusterLens *lens;
  NcHICosmo *cosmo;
  gdouble sigma;
  gdouble mean_sigma;
  gdouble u_1;
  gdouble u_2;
} TestGalaxy;

void test_nc_galaxy_shape_factor_wtg_formula (void);
void test_nc_galaxy_shape_factor_wtg_columns (void);
void test_nc_galaxy_shape_factor_wtg_gen (void);
void test_nc_galaxy_shape_factor_wtg_free_center (void);
void test_nc_galaxy_shape_factor_wtg_free_center_subprocess (void);
void test_nc_galaxy_shape_factor_wtg_free_sigma (void);
void test_nc_galaxy_shape_factor_wtg_free_sigma_subprocess (void);
void test_nc_galaxy_shape_factor_wtg_rotation (void);
void test_nc_galaxy_shape_factor_wtg_mass (void);
void test_nc_galaxy_shape_factor_wtg_serialize (void);
void test_nc_galaxy_shape_factor_wtg_is_compatible (void);
void test_nc_galaxy_shape_factor_wtg_is_compatible_subprocess (void);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add_func ("/nc/galaxy_shape_factor_wtg/formula", &test_nc_galaxy_shape_factor_wtg_formula);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/columns", &test_nc_galaxy_shape_factor_wtg_columns);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/gen", &test_nc_galaxy_shape_factor_wtg_gen);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/free_center", &test_nc_galaxy_shape_factor_wtg_free_center);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/free_center/subprocess", &test_nc_galaxy_shape_factor_wtg_free_center_subprocess);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/free_sigma", &test_nc_galaxy_shape_factor_wtg_free_sigma);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/free_sigma/subprocess", &test_nc_galaxy_shape_factor_wtg_free_sigma_subprocess);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/rotation", &test_nc_galaxy_shape_factor_wtg_rotation);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/mass", &test_nc_galaxy_shape_factor_wtg_mass);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/serialize", &test_nc_galaxy_shape_factor_wtg_serialize);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/is_compatible", &test_nc_galaxy_shape_factor_wtg_is_compatible);
  g_test_add_func ("/nc/galaxy_shape_factor_wtg/is_compatible/subprocess", &test_nc_galaxy_shape_factor_wtg_is_compatible_subprocess);

  g_test_run ();

  return 0;
}

/* The kernel of @kind with its parameters */
static NcGalaxyShearScatter *
_test_kernel_new (TestKind kind)
{
  NcGalaxyShearScatter *gss = nc_galaxy_shear_scatter_new ();

  switch (kind)
  {
    case TEST_KIND_GAUSS:
      ncm_model_param_set_by_name (NCM_MODEL (gss), "sigma", 0.27, NULL);
      break;
    case TEST_KIND_GAUSS_CATALOG:
      break;
    case TEST_KIND_VOIGT:
      ncm_model_param_set_by_name (NCM_MODEL (gss), "sigma", 0.22, NULL);
      ncm_model_param_set_by_name (NCM_MODEL (gss), "gamma", 0.03, NULL);
      break;
    default:                   /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */
  }

  return gss;
}

/* The model set of a halo at TEST_Z_CL, log10MDelta 14.5, with the kernel @gss */
static NcmMSet *
_test_mset_new (NcGalaxyShearScatter *gss)
{
  NcHICosmo *cosmo                  = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());
  NcDistance *dist                  = nc_distance_new (100.0);
  NcHaloMassSummary *hms            = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0));
  NcHaloDensityProfile *dp          = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_nfw_new (hms));
  NcHaloPosition *hp                = nc_halo_position_new (dist);
  NcWLSurfaceMassDensity *smd       = nc_wl_surface_mass_density_new (dist);
  NcGalaxyRedshiftPopLSSTSRD *pop_z = nc_galaxy_redshift_pop_lsst_srd_new_y1_source ();
  NcGalaxyRedshiftObsGauss *obs_z   = nc_galaxy_redshift_obs_gauss_new ();
  NcmMSet *mset                     = ncm_mset_empty_new ();

  ncm_model_param_set_by_name (NCM_MODEL (hms), "log10MDelta", 14.5, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (hp), "z", TEST_Z_CL, NULL);
  nc_halo_position_prepare (hp, cosmo);

  ncm_mset_set (mset, NCM_MODEL (cosmo), NULL);
  ncm_mset_set (mset, NCM_MODEL (dp), NULL);
  ncm_mset_set (mset, NCM_MODEL (hp), NULL);
  ncm_mset_set (mset, NCM_MODEL (smd), NULL);
  ncm_mset_set (mset, NCM_MODEL (gss), NULL);
  ncm_mset_set (mset, NCM_MODEL (pop_z), NULL);
  ncm_mset_set (mset, NCM_MODEL (obs_z), NULL);

  nc_hicosmo_free (cosmo);
  nc_distance_free (dist);
  nc_halo_mass_summary_free (hms);
  nc_halo_density_profile_free (dp);
  nc_halo_position_free (hp);
  nc_wl_surface_mass_density_free (smd);
  nc_galaxy_redshift_pop_lsst_srd_free (pop_z);
  nc_galaxy_redshift_obs_gauss_free (obs_z);

  return mset;
}

/* Galaxy @gal of test_galaxies in @frame: its factor and data, and the surface densities
 * and the rotation that NcGalaxyHaloWL computes for it */
static void
_test_galaxy_init (TestGalaxy *tg, NcmMSet *mset, NcGalaxyWLObsEllipConv ellip_conv, gboolean sigma_from_catalog, guint gal, NcWLEllipticityFrame frame)
{
  const gdouble *v                     = test_galaxies[gal];
  NcWLSurfaceMassDensity *smd          = NC_WL_SURFACE_MASS_DENSITY (ncm_mset_peek (mset, nc_wl_surface_mass_density_id ()));
  NcGalaxyPositionFactor *posf         = NC_GALAXY_POSITION_FACTOR (nc_galaxy_position_factor_flat_new (-0.2, 0.2, -0.2, 0.2));
  NcGalaxyPositionFactorData *pos_data = nc_galaxy_position_factor_data_new (posf, mset);
  NcGalaxyHaloWLData *h_data           = nc_galaxy_halo_wl_data_new ();
  NcGalaxyHaloWL *hwl                  = NULL;
  GPtrArray *data_array                = g_ptr_array_new ();
  NcmComplex rot;

  tg->lens   = nc_wl_cluster_lens_new (smd->dist);
  hwl        = nc_galaxy_halo_wl_new (tg->lens);
  tg->cosmo  = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));
  tg->gsfwtg = nc_galaxy_shape_factor_wtg_new (ellip_conv, sigma_from_catalog);
  tg->data   = nc_galaxy_shape_factor_data_new (NC_GALAXY_SHAPE_FACTOR (tg->gsfwtg), mset);

  pos_data->ra  = v[0];
  pos_data->dec = v[1];
  nc_galaxy_shape_factor_data_set (NC_GALAXY_SHAPE_FACTOR (tg->gsfwtg), tg->data, v[3], v[4], v[5], v[6], v[7], v[8], frame);
  nc_galaxy_shape_factor_wtg_data_set_responsivity (tg->gsfwtg, tg->data, v[9]);
  nc_galaxy_shape_factor_wtg_data_set_e_rms (tg->gsfwtg, tg->data, v[10]);
  g_ptr_array_add (data_array, tg->data);
  g_assert_true (nc_galaxy_shape_factor_prepare_data_array (NC_GALAXY_SHAPE_FACTOR (tg->gsfwtg), mset, data_array));

  nc_galaxy_halo_wl_prepare (hwl, mset);
  nc_galaxy_halo_wl_update_data_radius (hwl, h_data, pos_data);
  nc_galaxy_halo_wl_update_data_profile (hwl, NC_HALO_DENSITY_PROFILE (ncm_mset_peek (mset, nc_halo_density_profile_id ())), h_data);
  nc_galaxy_halo_wl_data_get_sigma (h_data, &tg->sigma, &tg->mean_sigma);
  nc_galaxy_halo_wl_data_get_rotation (h_data, &tg->u_1, &tg->u_2);

  rot     = nc_wl_ellipticity_celestial_to_frame (frame, tg->u_1 + I * tg->u_2);
  tg->u_1 = creal (rot);
  tg->u_2 = cimag (rot);

  g_ptr_array_unref (data_array);
  nc_galaxy_halo_wl_free (hwl);
  nc_galaxy_halo_wl_data_unref (h_data);
  nc_galaxy_position_factor_data_unref (pos_data);
  nc_galaxy_position_factor_free (posf);
}

static void
_test_galaxy_clear (TestGalaxy *tg)
{
  nc_galaxy_shape_factor_data_unref (tg->data);
  nc_galaxy_shape_factor_wtg_free (tg->gsfwtg);
  nc_wl_cluster_lens_free (tg->lens);
}

/* The tangential reduced shear of the galaxy at source redshift @z, as NcDataClusterWLFactor
 * forms it: in front of the lens, that just behind it times exp ((z - z_cl) / 0.001) */
static gdouble
_test_galaxy_g_t (TestGalaxy *tg, const gdouble z)
{
  if (z > TEST_Z_CL)
    return nc_wl_cluster_lens_reduced_shear_at (tg->lens, tg->cosmo, tg->sigma, tg->mean_sigma, z);
  else
    return exp ((z - TEST_Z_CL) / 0.001) * nc_wl_cluster_lens_reduced_shear_at (tg->lens, tg->cosmo, tg->sigma, tg->mean_sigma, TEST_Z_CL * (1.0 + GSL_DBL_EPSILON));
}

/*
 * The closure gives ln K (hat g_t - mu_t) with hat g_t = Re (eps u*) / (s R),
 * mu_t = (1 + m) g_t + Re (c u*) and the core variance of the kernel setting, in front of and
 * behind the lens; the kernel value comes from nc_galaxy_shear_scatter_eval_ln_p(), tested
 * against scipy, so this checks how the factor composes it.
 */
void
test_nc_galaxy_shape_factor_wtg_formula (void)
{
  const NcGalaxyWLObsEllipConv convs[2] = {NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET};
  const gdouble s[2]                    = {2.0, 1.0};
  const gdouble zs[6]                   = {0.05, TEST_Z_CL - 0.01, TEST_Z_CL + 0.05, 0.5, 1.0, 2.0};
  guint kind, c, gal, k;

  for (kind = 0; kind < TEST_N_KINDS; kind++)
  {
    NcGalaxyShearScatter *gss = _test_kernel_new (kind);
    NcmMSet *mset             = _test_mset_new (gss);

    for (c = 0; c < 2; c++)
    {
      for (gal = 0; gal < TEST_N_GALAXIES; gal++)
      {
        const gdouble *v = test_galaxies[gal];
        TestGalaxy tg;
        NcGalaxyShapeFactorIntegrand *integ;
        gdouble eps_to_g, hat_g_t, sigma_g, var;

        _test_galaxy_init (&tg, mset, convs[c], kind == TEST_KIND_GAUSS_CATALOG, gal, NC_WL_ELLIPTICITY_FRAME_CELESTIAL);
        integ = nc_galaxy_shape_factor_integ (NC_GALAXY_SHAPE_FACTOR (tg.gsfwtg), mset);

        eps_to_g = 1.0 / (s[c] * v[9]);
        hat_g_t  = (v[3] * tg.u_1 + v[4] * tg.u_2) * eps_to_g;
        sigma_g  = (kind == TEST_KIND_GAUSS_CATALOG) ? v[10] * eps_to_g : nc_galaxy_shear_scatter_get_sigma (gss);
        var      = sigma_g * sigma_g + gsl_pow_2 (v[5] * eps_to_g);

        ncm_assert_cmpdouble_e (nc_galaxy_shape_factor_wtg_data_get_shear_estimate (tg.gsfwtg, tg.data, tg.u_1, tg.u_2), ==, hat_g_t, 1.0e-14, 0.0);

        for (k = 0; k < G_N_ELEMENTS (zs); k++)
        {
          const gdouble g_t      = _test_galaxy_g_t (&tg, zs[k]);
          const gdouble g_1      = (1.0 + v[8]) * g_t * tg.u_1 + v[6];
          const gdouble g_2      = (1.0 + v[8]) * g_t * tg.u_2 + v[7];
          const gdouble mu_t     = (1.0 + v[8]) * g_t + (v[6] * tg.u_1 + v[7] * tg.u_2);
          const gdouble expected = nc_galaxy_shear_scatter_eval_ln_p (gss, hat_g_t - mu_t, var);

          ncm_assert_cmpdouble_e (nc_galaxy_shape_factor_integrand_eval (integ, tg.data, g_1, g_2, tg.u_1, tg.u_2, TRUE), ==, expected, 1.0e-12, 0.0);
          ncm_assert_cmpdouble_e (nc_galaxy_shape_factor_integrand_eval (integ, tg.data, g_1, g_2, tg.u_1, tg.u_2, FALSE), ==, exp (expected), 1.0e-12, 0.0);
        }

        nc_galaxy_shape_factor_integrand_free (integ);
        _test_galaxy_clear (&tg);
      }
    }

    ncm_mset_free (mset);
    nc_galaxy_shear_scatter_free (gss);
  }
}

/* The responsivity, and e_rms with sigma-from-catalog, are required columns, written and
 * read back. */
void
test_nc_galaxy_shape_factor_wtg_columns (void)
{
  guint j;

  for (j = 0; j < 2; j++)
  {
    const gboolean sigma_from_catalog = (j == 1);
    NcGalaxyShearScatter *gss         = _test_kernel_new (TEST_KIND_GAUSS);
    NcmMSet *mset                     = _test_mset_new (gss);
    TestGalaxy tg;
    GList *columns;
    GStrvBuilder *builder = g_strv_builder_new ();
    GStrv columns_strv;
    NcGalaxyWLObs *obs;
    GList *l;

    _test_galaxy_init (&tg, mset, NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, sigma_from_catalog, 0, NC_WL_ELLIPTICITY_FRAME_CELESTIAL);
    columns = nc_galaxy_shape_factor_data_required_columns (tg.data);

    g_assert_nonnull (g_list_find_custom (columns, NC_GALAXY_SHAPE_FACTOR_WTG_COL_RESPONSIVITY, (GCompareFunc) g_strcmp0));
    g_assert_true ((g_list_find_custom (columns, NC_GALAXY_SHAPE_FACTOR_WTG_COL_E_RMS, (GCompareFunc) g_strcmp0) != NULL) == sigma_from_catalog);

    for (l = columns; l != NULL; l = l->next)
      g_strv_builder_add (builder, l->data);

    columns_strv = g_strv_builder_end (builder);
    obs          = nc_galaxy_wl_obs_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, NC_WL_ELLIPTICITY_FRAME_CELESTIAL, 1, columns_strv, test_double_cols, g_strv_length (columns_strv));

    nc_galaxy_shape_factor_wtg_data_set_responsivity (tg.gsfwtg, tg.data, 0.77);
    nc_galaxy_shape_factor_wtg_data_set_e_rms (tg.gsfwtg, tg.data, 0.33);
    nc_galaxy_shape_factor_data_write_row (tg.data, obs, 0);
    g_assert_cmpfloat (ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_WTG_COL_RESPONSIVITY, 0, NULL), ==, 0.77);

    nc_galaxy_shape_factor_wtg_data_set_responsivity (tg.gsfwtg, tg.data, 0.5);
    nc_galaxy_shape_factor_wtg_data_set_e_rms (tg.gsfwtg, tg.data, 0.1);
    nc_galaxy_shape_factor_data_read_row (tg.data, obs, 0);
    g_assert_cmpfloat (nc_galaxy_shape_factor_wtg_data_get_responsivity (tg.gsfwtg, tg.data), ==, 0.77);
    g_assert_cmpfloat (nc_galaxy_shape_factor_wtg_data_get_e_rms (tg.gsfwtg, tg.data), ==, sigma_from_catalog ? 0.33 : 0.1);
    g_assert_true (nc_galaxy_shape_factor_wtg_get_sigma_from_catalog (tg.gsfwtg) == sigma_from_catalog);

    nc_galaxy_wl_obs_free (obs);
    g_strfreev (columns_strv);
    g_strv_builder_unref (builder);
    g_list_free_full (columns, g_free);
    _test_galaxy_clear (&tg);
    ncm_mset_free (mset);
    nc_galaxy_shear_scatter_free (gss);
  }
}

/* The draws give hat g_t about mu_t with the kernel's standard deviation, in either
 * ellipticity frame, and about Re (c u*) in front of the lens. With n = 20000 draws the
 * mean is within 4 standard errors and the standard deviation within 3%. */
void
test_nc_galaxy_shape_factor_wtg_gen (void)
{
  const NcGalaxyWLObsEllipConv convs[2] = {NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET};
  const NcWLEllipticityFrame frames[2]  = {NC_WL_ELLIPTICITY_FRAME_CELESTIAL, NC_WL_ELLIPTICITY_FRAME_CARTESIAN};
  const gdouble s[2]                    = {2.0, 1.0};
  const gdouble *v                      = test_galaxies[0];
  const guint n                         = 20000;
  guint c, f, i;

  for (c = 0; c < 2; c++)
  {
    for (f = 0; f < 2; f++)
    {
      NcGalaxyShearScatter *gss = _test_kernel_new (TEST_KIND_GAUSS);
      NcmMSet *mset             = _test_mset_new (gss);
      NcmRNG *rng               = ncm_rng_seeded_new (NULL, 1234);
      TestGalaxy tg;
      gdouble g_t, g_1, g_2, mu_t, sd, sum, sum2;

      _test_galaxy_init (&tg, mset, convs[c], FALSE, 0, frames[f]);

      g_t  = _test_galaxy_g_t (&tg, v[2]);
      g_1  = (1.0 + v[8]) * g_t * tg.u_1 + v[6];
      g_2  = (1.0 + v[8]) * g_t * tg.u_2 + v[7];
      mu_t = (1.0 + v[8]) * g_t + (v[6] * tg.u_1 + v[7] * tg.u_2);
      sd   = sqrt (0.27 * 0.27 + gsl_pow_2 (v[5] / (s[c] * v[9])));

      sum = sum2 = 0.0;

      for (i = 0; i < n; i++)
      {
        gdouble e;

        nc_galaxy_shape_factor_gen_shear (NC_GALAXY_SHAPE_FACTOR (tg.gsfwtg), mset, tg.data, TRUE, g_1, g_2, tg.u_1, tg.u_2, rng);
        e     = nc_galaxy_shape_factor_wtg_data_get_shear_estimate (tg.gsfwtg, tg.data, tg.u_1, tg.u_2);
        sum  += e;
        sum2 += e * e;
      }

      g_assert_cmpfloat (fabs (sum / n - mu_t), <, 4.0 * sd / sqrt (n));
      g_assert_cmpfloat (fabs (sqrt (sum2 / n - gsl_pow_2 (sum / n)) / sd - 1.0), <, 0.03);

      sum = 0.0;

      for (i = 0; i < n; i++)
      {
        nc_galaxy_shape_factor_gen_shear (NC_GALAXY_SHAPE_FACTOR (tg.gsfwtg), mset, tg.data, FALSE, v[6], v[7], tg.u_1, tg.u_2, rng);
        sum += nc_galaxy_shape_factor_wtg_data_get_shear_estimate (tg.gsfwtg, tg.data, tg.u_1, tg.u_2);
      }

      g_assert_cmpfloat (fabs (sum / n - (v[6] * tg.u_1 + v[7] * tg.u_2)), <, 4.0 * sd / sqrt (n));

      _test_galaxy_clear (&tg);
      ncm_rng_free (rng);
      ncm_mset_free (mset);
      nc_galaxy_shear_scatter_free (gss);
    }
  }
}

/* prepare aborts when the halo center is free */
void
test_nc_galaxy_shape_factor_wtg_free_center (void)
{
  g_test_trap_subprocess ("/nc/galaxy_shape_factor_wtg/free_center/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the halo center is free*");
}

void
test_nc_galaxy_shape_factor_wtg_free_center_subprocess (void)
{
  NcGalaxyShearScatter *gss      = _test_kernel_new (TEST_KIND_GAUSS);
  NcmMSet *mset                  = _test_mset_new (gss);
  NcGalaxyShapeFactorWtG *gsfwtg = nc_galaxy_shape_factor_wtg_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, FALSE);

  ncm_mset_param_set_ftype (mset, nc_halo_position_id (), NC_HALO_POSITION_RA, NCM_PARAM_TYPE_FREE);
  nc_galaxy_shape_factor_prepare (NC_GALAXY_SHAPE_FACTOR (gsfwtg), mset);
}

/* prepare aborts when sigma is free while the width comes from the catalog */
void
test_nc_galaxy_shape_factor_wtg_free_sigma (void)
{
  g_test_trap_subprocess ("/nc/galaxy_shape_factor_wtg/free_sigma/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*sigma is unused and must not be free*");
}

void
test_nc_galaxy_shape_factor_wtg_free_sigma_subprocess (void)
{
  NcGalaxyShearScatter *gss      = _test_kernel_new (TEST_KIND_GAUSS_CATALOG);
  NcmMSet *mset                  = _test_mset_new (gss);
  NcGalaxyShapeFactorWtG *gsfwtg = nc_galaxy_shape_factor_wtg_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, TRUE);

  ncm_mset_param_set_ftype (mset, nc_galaxy_shear_scatter_id (), NC_GALAXY_SHEAR_SCATTER_SIGMA, NCM_PARAM_TYPE_FREE);
  nc_galaxy_shape_factor_prepare (NC_GALAXY_SHAPE_FACTOR (gsfwtg), mset);
}

/* A one-galaxy dataset of @kind around a halo at (0, 0), log10MDelta 14.8, with the galaxy at
 * (@ra, @dec) and ellipticity (@e_1, @e_2); returns its -2lnL */
static gdouble
_test_one_galaxy_m2lnL (TestKind kind, const gdouble ra, const gdouble dec, const gdouble e_1, const gdouble e_2)
{
  NcGalaxyShearScatter *gss    = _test_kernel_new (kind);
  NcmMSet *mset                = _test_mset_new (gss);
  NcGalaxyPositionFactor *posf = NC_GALAXY_POSITION_FACTOR (nc_galaxy_position_factor_flat_new (-0.2, 0.2, -0.2, 0.2));
  NcGalaxyRedshiftFactor *zf   = NC_GALAXY_REDSHIFT_FACTOR (nc_galaxy_redshift_factor_composed_new (0.0, 5.0));
  NcGalaxyShapeFactor *gsf     = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_wtg_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, kind == TEST_KIND_GAUSS_CATALOG));
  NcDataClusterWLFactor *dcwlf = nc_data_cluster_wl_factor_new (posf, zf, gsf);
  GList *columns               = nc_data_cluster_wl_factor_required_columns (dcwlf, mset);
  GStrvBuilder *builder        = g_strv_builder_new ();
  NcHaloPosition *hp           = NC_HALO_POSITION (ncm_mset_peek (mset, nc_halo_position_id ()));
  NcmModel *dp                 = ncm_mset_peek (mset, nc_halo_density_profile_id ());
  NcGalaxyWLObs *obs;
  GStrv columns_strv;
  gdouble m2lnL;
  GList *l;

  ncm_model_param_set_by_name (NCM_MODEL (nc_halo_density_profile_peek_mass_summary (NC_HALO_DENSITY_PROFILE (dp))), "log10MDelta", 14.8, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (hp), "ra", 0.0, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (hp), "dec", 0.0, NULL);

  for (l = columns; l != NULL; l = l->next)
    g_strv_builder_add (builder, l->data);

  columns_strv = g_strv_builder_end (builder);
  obs          = nc_galaxy_wl_obs_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, NC_WL_ELLIPTICITY_FRAME_CELESTIAL, 1, columns_strv, test_double_cols, g_strv_length (columns_strv));

  for (l = columns; l != NULL; l = l->next)
    ncm_catalog_set (NCM_CATALOG (obs), l->data, 0, 0.0, NULL);

  ncm_catalog_set (NCM_CATALOG (obs), "ra", 0, ra, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), "dec", 0, dec, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), "zp", 0, 0.9, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), "sigma0", 0, 0.03, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_OBS_1, 0, e_1, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_OBS_2, 0, e_2, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_STD_NOISE, 0, 0.05, NULL);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_WTG_COL_RESPONSIVITY, 0, 0.85, NULL);

  if (kind == TEST_KIND_GAUSS_CATALOG)
    ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_WTG_COL_E_RMS, 0, 0.36, NULL);

  nc_data_cluster_wl_factor_set_obs (dcwlf, obs);
  nc_data_cluster_wl_factor_set_cut (dcwlf, 0.1, 5.0);
  ncm_data_m2lnL_val (NCM_DATA (dcwlf), mset, &m2lnL);

  nc_galaxy_wl_obs_free (obs);
  g_strfreev (columns_strv);
  g_strv_builder_unref (builder);
  g_list_free_full (columns, g_free);
  nc_data_cluster_wl_factor_free (dcwlf);
  nc_galaxy_shape_factor_free (gsf);
  nc_galaxy_redshift_factor_free (zf);
  nc_galaxy_position_factor_free (posf);
  ncm_mset_free (mset);
  nc_galaxy_shear_scatter_free (gss);

  return m2lnL;
}

/* The radius and the rotation of a galaxy at (@ra, @dec) around a halo at (0, 0) */
static void
_test_halo_geometry (const gdouble ra, const gdouble dec, gdouble *radius, gdouble *u_1, gdouble *u_2)
{
  NcGalaxyShearScatter *gss            = _test_kernel_new (TEST_KIND_GAUSS);
  NcmMSet *mset                        = _test_mset_new (gss);
  NcWLSurfaceMassDensity *smd          = NC_WL_SURFACE_MASS_DENSITY (ncm_mset_peek (mset, nc_wl_surface_mass_density_id ()));
  NcHaloPosition *hp                   = NC_HALO_POSITION (ncm_mset_peek (mset, nc_halo_position_id ()));
  NcWLClusterLens *lens                = nc_wl_cluster_lens_new (smd->dist);
  NcGalaxyHaloWL *hwl                  = nc_galaxy_halo_wl_new (lens);
  NcGalaxyPositionFactor *posf         = NC_GALAXY_POSITION_FACTOR (nc_galaxy_position_factor_flat_new (-0.2, 0.2, -0.2, 0.2));
  NcGalaxyPositionFactorData *pos_data = nc_galaxy_position_factor_data_new (posf, mset);
  NcGalaxyHaloWLData *h_data           = nc_galaxy_halo_wl_data_new ();

  ncm_model_param_set_by_name (NCM_MODEL (hp), "ra", 0.0, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (hp), "dec", 0.0, NULL);
  pos_data->ra  = ra;
  pos_data->dec = dec;

  nc_galaxy_halo_wl_prepare (hwl, mset);
  nc_galaxy_halo_wl_update_data_radius (hwl, h_data, pos_data);
  nc_galaxy_halo_wl_data_get_rotation (h_data, u_1, u_2);
  radius[0] = nc_galaxy_halo_wl_data_get_radius (h_data);

  nc_galaxy_halo_wl_data_unref (h_data);
  nc_galaxy_position_factor_data_unref (pos_data);
  nc_galaxy_position_factor_free (posf);
  nc_galaxy_halo_wl_free (hwl);
  nc_wl_cluster_lens_free (lens);
  ncm_mset_free (mset);
  nc_galaxy_shear_scatter_free (gss);
}

/*
 * NcDataClusterWLFactor hands the factor the rotation of each galaxy. The likelihood is
 * tangential, so moving a galaxy around the halo at a fixed radius, with its ellipticity
 * rotated with it as a spin-2 quantity, leaves -2lnL unchanged. A pair a quarter turn apart
 * cannot show a wrong rotation (the factors differ by -1, which only flips the sign of the
 * residual of a symmetric kernel); this pair is about 45 degrees apart. The same ellipticity
 * left unrotated gives a different value, so the comparison is not between equal states.
 */
void
test_nc_galaxy_shape_factor_wtg_rotation (void)
{
  const gdouble d = 0.05;
  const gdouble a = acos (sqrt (cos (d * M_PI / 180.0))) * 180.0 / M_PI;
  gdouble radius_a, radius_b, ua_1, ua_2, ub_1, ub_2;
  guint kind;

  _test_halo_geometry (d, 0.0, &radius_a, &ua_1, &ua_2);
  _test_halo_geometry (a, a, &radius_b, &ub_1, &ub_2);
  ncm_assert_cmpdouble_e (radius_b, ==, radius_a, 1.0e-9, 0.0);

  {
    const complex double ratio = (ub_1 + I * ub_2) / (ua_1 + I * ua_2);
    const complex double eps_a = 0.07 - 0.03 * I;
    const complex double eps_b = eps_a * ratio;

    g_assert_cmpfloat (fabs (cimag (ratio)), >, 0.9);

    for (kind = 0; kind < TEST_N_KINDS; kind++)
    {
      const gdouble m2lnL_a   = _test_one_galaxy_m2lnL (kind, d, 0.0, creal (eps_a), cimag (eps_a));
      const gdouble m2lnL_b   = _test_one_galaxy_m2lnL (kind, a, a, creal (eps_b), cimag (eps_b));
      const gdouble unrotated = _test_one_galaxy_m2lnL (kind, a, a, creal (eps_a), cimag (eps_a));

      g_assert_cmpfloat (fabs (m2lnL_b - m2lnL_a), <, 1.0e-5);
      g_assert_cmpfloat (fabs (unrotated - m2lnL_a), >, 1.0e-3);
    }
  }
}

/*
 * On a catalog of 3000 galaxies drawn with the WtG model at log10MDelta 14.8, -2lnL is finite
 * over a grid of masses and its minimum lies within 3 standard deviations of the input mass,
 * the standard deviation from the curvature at the input mass.
 */
void
test_nc_galaxy_shape_factor_wtg_mass (void)
{
  const gdouble log10m = 14.8;
  const guint n_gal    = 3000;
  guint kind;

  for (kind = 0; kind < TEST_N_KINDS; kind++)
  {
    NcGalaxyShearScatter *gss    = _test_kernel_new (kind);
    NcmMSet *mset                = _test_mset_new (gss);
    NcGalaxyPositionFactor *posf = NC_GALAXY_POSITION_FACTOR (nc_galaxy_position_factor_flat_new (-0.15, 0.15, -0.15, 0.15));
    NcGalaxyRedshiftFactor *zf   = NC_GALAXY_REDSHIFT_FACTOR (nc_galaxy_redshift_factor_composed_new (0.0, 5.0));
    NcGalaxyShapeFactor *gsf     = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_wtg_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, kind == TEST_KIND_GAUSS_CATALOG));
    NcDataClusterWLFactor *dcwlf = nc_data_cluster_wl_factor_new (posf, zf, gsf);
    GList *columns               = nc_data_cluster_wl_factor_required_columns (dcwlf, mset);
    GStrvBuilder *builder        = g_strv_builder_new ();
    NcmModel *hms                = NCM_MODEL (nc_halo_density_profile_peek_mass_summary (NC_HALO_DENSITY_PROFILE (ncm_mset_peek (mset, nc_halo_density_profile_id ()))));
    NcmRNG *rng                  = ncm_rng_seeded_new (NULL, 42);
    gdouble best_m2lnL           = GSL_POSINF;
    gdouble best_lm              = 0.0;
    gdouble f[3], curvature;
    NcGalaxyWLObs *obs;
    GStrv columns_strv;
    GList *l;
    guint i;

    ncm_model_param_set_by_name (hms, "log10MDelta", log10m, NULL);

    for (l = columns; l != NULL; l = l->next)
      g_strv_builder_add (builder, l->data);

    columns_strv = g_strv_builder_end (builder);
    obs          = nc_galaxy_wl_obs_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, NC_WL_ELLIPTICITY_FRAME_CELESTIAL, n_gal, columns_strv, test_double_cols, g_strv_length (columns_strv));

    for (i = 0; i < n_gal; i++)
    {
      for (l = columns; l != NULL; l = l->next)
        ncm_catalog_set (NCM_CATALOG (obs), l->data, i, 0.0, NULL);

      ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_COL_STD_NOISE, i, 0.05, NULL);
      ncm_catalog_set (NCM_CATALOG (obs), "sigma0", i, 0.03, NULL);
      ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_WTG_COL_RESPONSIVITY, i, 0.85, NULL);

      if (kind == TEST_KIND_GAUSS_CATALOG)
        ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_WTG_COL_E_RMS, i, 0.36, NULL);
    }

    nc_data_cluster_wl_factor_set_obs (dcwlf, obs);
    nc_data_cluster_wl_factor_set_cut (dcwlf, 0.3, 3.0);
    ncm_data_resample (NCM_DATA (dcwlf), mset, rng);

    for (i = 0; i < 25; i++)
    {
      const gdouble lm = 14.2 + 0.05 * i;
      gdouble m2lnL;

      ncm_model_param_set_by_name (hms, "log10MDelta", lm, NULL);
      ncm_data_m2lnL_val (NCM_DATA (dcwlf), mset, &m2lnL);
      g_assert_true (gsl_finite (m2lnL));

      if (m2lnL < best_m2lnL)
      {
        best_m2lnL = m2lnL;
        best_lm    = lm;
      }
    }

    for (i = 0; i < 3; i++)
    {
      ncm_model_param_set_by_name (hms, "log10MDelta", log10m + 0.02 * (i - 1.0), NULL);
      ncm_data_m2lnL_val (NCM_DATA (dcwlf), mset, &f[i]);
    }

    curvature = 0.5 * (f[0] - 2.0 * f[1] + f[2]) / (0.02 * 0.02);
    g_assert_cmpfloat (curvature, >, 0.0);
    g_assert_cmpfloat (fabs (best_lm - log10m), <, 3.0 / sqrt (curvature));

    nc_galaxy_wl_obs_free (obs);
    g_strfreev (columns_strv);
    g_strv_builder_unref (builder);
    g_list_free_full (columns, g_free);
    ncm_rng_free (rng);
    nc_data_cluster_wl_factor_free (dcwlf);
    nc_galaxy_shape_factor_free (gsf);
    nc_galaxy_redshift_factor_free (zf);
    nc_galaxy_position_factor_free (posf);
    ncm_mset_free (mset);
    nc_galaxy_shear_scatter_free (gss);
  }
}

/* A serialization round trip keeps the ellipticity convention and sigma-from-catalog */
void
test_nc_galaxy_shape_factor_wtg_serialize (void)
{
  NcmSerialize *ser              = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyShapeFactorWtG *gsfwtg = nc_galaxy_shape_factor_wtg_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, TRUE);
  NcGalaxyShapeFactorWtG *dup    = NC_GALAXY_SHAPE_FACTOR_WTG (ncm_serialize_dup_obj (ser, G_OBJECT (gsfwtg)));

  g_assert_true (nc_galaxy_shape_factor_wtg_get_sigma_from_catalog (dup));
  g_assert_cmpint (nc_galaxy_shape_factor_get_ellip_conv (NC_GALAXY_SHAPE_FACTOR (dup)), ==, NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE);

  nc_galaxy_shape_factor_wtg_free (dup);
  nc_galaxy_shape_factor_wtg_free (gsfwtg);
  ncm_serialize_free (ser);
}

/*
 * WtG evaluates with an NcGalaxyShearScatter and not with a population; Spectral the
 * reverse; VarAdd with a population that has a Gaussian width (Gauss) and not with Beta,
 * on which prepare aborts.
 */
void
test_nc_galaxy_shape_factor_wtg_is_compatible (void)
{
  NcGalaxyShapeFactor *wtg      = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_wtg_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, FALSE));
  NcGalaxyShapeFactor *spectral = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_spectral_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE));
  NcGalaxyShapeFactor *var_add  = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_var_add_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE));
  NcmModel *gss                 = NCM_MODEL (nc_galaxy_shear_scatter_new ());
  NcmModel *gauss               = NCM_MODEL (nc_galaxy_shape_pop_gauss_new ());
  NcmModel *beta                = NCM_MODEL (nc_galaxy_shape_pop_beta_new ());

  g_assert_true (nc_galaxy_shape_factor_is_compatible (wtg, gss));
  g_assert_false (nc_galaxy_shape_factor_is_compatible (wtg, gauss));
  g_assert_false (nc_galaxy_shape_factor_is_compatible (spectral, gss));
  g_assert_true (nc_galaxy_shape_factor_is_compatible (spectral, gauss));
  g_assert_true (nc_galaxy_shape_factor_is_compatible (spectral, beta));
  g_assert_true (nc_galaxy_shape_factor_is_compatible (var_add, gauss));
  g_assert_false (nc_galaxy_shape_factor_is_compatible (var_add, beta));

  g_test_trap_subprocess ("/nc/galaxy_shape_factor_wtg/is_compatible/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*NcGalaxyShapeFactorVarAdd cannot evaluate with the model NcGalaxyShapePopBeta*");

  ncm_model_free (beta);
  ncm_model_free (gauss);
  ncm_model_free (gss);
  nc_galaxy_shape_factor_free (var_add);
  nc_galaxy_shape_factor_free (spectral);
  nc_galaxy_shape_factor_free (wtg);
}

void
test_nc_galaxy_shape_factor_wtg_is_compatible_subprocess (void)
{
  NcGalaxyShapeFactor *var_add = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_var_add_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE));
  NcmMSet *mset                = ncm_mset_empty_new ();
  NcmModel *beta               = NCM_MODEL (nc_galaxy_shape_pop_beta_new ());

  ncm_mset_set (mset, beta, NULL);
  nc_galaxy_shape_factor_prepare (var_add, mset);
}

