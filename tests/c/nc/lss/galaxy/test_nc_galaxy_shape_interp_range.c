/***************************************************************************
 *            test_nc_galaxy_shape_interp_range.c
 *
 *  Thu December 31 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_nc_galaxy_shape_interp_range.c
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
 * Tests of NcGalaxyShapeInterpRangeConst and NcGalaxyShapeInterpRangeHalo: the value of the
 * halo range at the limits of the free parameters, its four cases without a bound, and that
 * no shear of a galaxy over those limits is above it.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

/* Every column of these catalogs is DOUBLE (NCM_CATALOG_COL_TYPE_DOUBLE is zero) */
static const NcmCatalogColType test_double_cols[64] = {NCM_CATALOG_COL_TYPE_DOUBLE};

#define TEST_RANGE_N_GAL (48)
#define TEST_RANGE_RA (30.0)
#define TEST_RANGE_DEC (-5.0)
#define TEST_RANGE_Z_CL (0.3)
#define TEST_RANGE_SEED (20261231)

/* The limits of the free parameters of the upper-bound test and its number of parameter points */
#define TEST_RANGE_LOG10M_LB (13.5)
#define TEST_RANGE_LOG10M_UB (15.0)
#define TEST_RANGE_C_LB (2.0)
#define TEST_RANGE_C_UB (8.0)
#define TEST_RANGE_CENTER_HW (0.01)
#define TEST_RANGE_N_POINTS (400)
#define TEST_RANGE_N_CENTER (41)

typedef struct _TestNcGalaxyShapeInterpRange
{
  NcmMSet *mset;
  NcHICosmo *cosmo;
  NcHaloPosition *hp;
  NcHaloMassSummary *hms;
  NcHaloDensityProfile *dp;
  NcWLSurfaceMassDensity *smd;
  NcGalaxyPositionFactor *posf;
  NcGalaxyRedshiftFactor *zf;
  NcGalaxyShapeFactor *gsf;
  NcGalaxyHaloWL *hwl;
  NcmRNG *rng;
  GPtrArray *pos_data;
  GPtrArray *z_data;
  GPtrArray *s_data;
  GPtrArray *h_data;
} TestNcGalaxyShapeInterpRange;

static void _test_nc_galaxy_shape_interp_range_update (TestNcGalaxyShapeInterpRange *test);
static gdouble _test_nc_galaxy_shape_interp_range_eval (TestNcGalaxyShapeInterpRange *test, NcGalaxyShapeInterpRange *range, const guint i);
static void _test_nc_galaxy_shape_interp_range_free_box (TestNcGalaxyShapeInterpRange *test);

static void test_nc_galaxy_shape_interp_range_new (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_range_free (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata);

static void test_nc_galaxy_shape_interp_range_const (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_range_halo_fixed (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_range_halo_limits (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_range_halo_no_bound (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_range_halo_upper_bound (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata);
static void test_nc_galaxy_shape_interp_range_halo_serialize (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add ("/nc/galaxy_shape_interp_range/const", TestNcGalaxyShapeInterpRange, NULL,
              &test_nc_galaxy_shape_interp_range_new,
              &test_nc_galaxy_shape_interp_range_const,
              &test_nc_galaxy_shape_interp_range_free);
  g_test_add ("/nc/galaxy_shape_interp_range/halo/fixed", TestNcGalaxyShapeInterpRange, NULL,
              &test_nc_galaxy_shape_interp_range_new,
              &test_nc_galaxy_shape_interp_range_halo_fixed,
              &test_nc_galaxy_shape_interp_range_free);
  g_test_add ("/nc/galaxy_shape_interp_range/halo/limits", TestNcGalaxyShapeInterpRange, NULL,
              &test_nc_galaxy_shape_interp_range_new,
              &test_nc_galaxy_shape_interp_range_halo_limits,
              &test_nc_galaxy_shape_interp_range_free);
  g_test_add ("/nc/galaxy_shape_interp_range/halo/no_bound", TestNcGalaxyShapeInterpRange, NULL,
              &test_nc_galaxy_shape_interp_range_new,
              &test_nc_galaxy_shape_interp_range_halo_no_bound,
              &test_nc_galaxy_shape_interp_range_free);
  g_test_add ("/nc/galaxy_shape_interp_range/halo/upper_bound", TestNcGalaxyShapeInterpRange, NULL,
              &test_nc_galaxy_shape_interp_range_new,
              &test_nc_galaxy_shape_interp_range_halo_upper_bound,
              &test_nc_galaxy_shape_interp_range_free);
  g_test_add ("/nc/galaxy_shape_interp_range/halo/serialize", TestNcGalaxyShapeInterpRange, NULL,
              &test_nc_galaxy_shape_interp_range_new,
              &test_nc_galaxy_shape_interp_range_halo_serialize,
              &test_nc_galaxy_shape_interp_range_free);

  g_test_run ();

  return 0;
}

/* Prepares the halo WL object with the models of test and updates the radius of every galaxy */
static void
_test_nc_galaxy_shape_interp_range_update (TestNcGalaxyShapeInterpRange *test)
{
  guint i;

  nc_galaxy_halo_wl_prepare (test->hwl, test->mset);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
    nc_galaxy_halo_wl_update_data_radius (test->hwl, g_ptr_array_index (test->h_data, i), g_ptr_array_index (test->pos_data, i));
}

/* The value of range for galaxy i */
static gdouble
_test_nc_galaxy_shape_interp_range_eval (TestNcGalaxyShapeInterpRange *test, NcGalaxyShapeInterpRange *range, const guint i)
{
  return nc_galaxy_shape_interp_range_eval (range, test->mset, test->hwl, test->zf,
                                            g_ptr_array_index (test->pos_data, i), g_ptr_array_index (test->z_data, i),
                                            g_ptr_array_index (test->h_data, i), g_ptr_array_index (test->s_data, i));
}

/* Frees the mass, cDelta and the halo center over the limits of the upper-bound test */
static void
_test_nc_galaxy_shape_interp_range_free_box (TestNcGalaxyShapeInterpRange *test)
{
  NcmModel *hms = NCM_MODEL (test->hms);
  NcmModel *hp  = NCM_MODEL (test->hp);

  ncm_model_param_set_lower_bound (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, TEST_RANGE_LOG10M_LB);
  ncm_model_param_set_upper_bound (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, TEST_RANGE_LOG10M_UB);
  ncm_model_param_set_ftype (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, NCM_PARAM_TYPE_FREE);

  ncm_model_param_set_lower_bound (hms, NC_HALO_CM_PARAM_C_DELTA, TEST_RANGE_C_LB);
  ncm_model_param_set_upper_bound (hms, NC_HALO_CM_PARAM_C_DELTA, TEST_RANGE_C_UB);
  ncm_model_param_set_ftype (hms, NC_HALO_CM_PARAM_C_DELTA, NCM_PARAM_TYPE_FREE);

  ncm_model_param_set_lower_bound (hp, NC_HALO_POSITION_RA, TEST_RANGE_RA - TEST_RANGE_CENTER_HW);
  ncm_model_param_set_upper_bound (hp, NC_HALO_POSITION_RA, TEST_RANGE_RA + TEST_RANGE_CENTER_HW);
  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_RA, NCM_PARAM_TYPE_FREE);

  ncm_model_param_set_lower_bound (hp, NC_HALO_POSITION_DEC, TEST_RANGE_DEC - TEST_RANGE_CENTER_HW);
  ncm_model_param_set_upper_bound (hp, NC_HALO_POSITION_DEC, TEST_RANGE_DEC + TEST_RANGE_CENTER_HW);
  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_DEC, NCM_PARAM_TYPE_FREE);
}

/*
 * A NFW halo at (TEST_RANGE_RA, TEST_RANGE_DEC, TEST_RANGE_Z_CL) with every parameter
 * fixed, and TEST_RANGE_N_GAL galaxies between 0.03 and 0.25 degrees from it, with a
 * generated redshift and a shear calibration.
 */
static void
test_nc_galaxy_shape_interp_range_new (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata)
{
  NcDistance *dist                  = nc_distance_new (6.0);
  NcGalaxyShapePop *pop             = NC_GALAXY_SHAPE_POP (nc_galaxy_shape_pop_gauss_new ());
  NcGalaxyRedshiftPopLSSTSRD *pop_z = nc_galaxy_redshift_pop_lsst_srd_new_y1_source ();
  NcGalaxyRedshiftObsGauss *obs_z   = nc_galaxy_redshift_obs_gauss_new ();
  NcWLClusterLens *lens             = nc_wl_cluster_lens_new (dist);
  NcGalaxyRedshiftFactorData *z_data;
  NcGalaxyWLObs *obs;
  GStrv col_names;
  GList *columns, *l;
  guint i;

  test->rng   = ncm_rng_seeded_new (NULL, TEST_RANGE_SEED);
  test->cosmo = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());
  test->hms   = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0));
  test->dp    = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_nfw_new (test->hms));
  test->hp    = nc_halo_position_new (dist);
  test->smd   = nc_wl_surface_mass_density_new (dist);
  test->mset  = ncm_mset_empty_new ();

  ncm_model_param_set_by_name (NCM_MODEL (test->hms), "log10MDelta", 14.5, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (test->hms), "cDelta", 4.0, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (test->hp), "ra", TEST_RANGE_RA, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (test->hp), "dec", TEST_RANGE_DEC, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (test->hp), "z", TEST_RANGE_Z_CL, NULL);

  ncm_mset_set (test->mset, NCM_MODEL (test->cosmo), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (test->dp), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (test->hp), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (test->smd), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (pop), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (pop_z), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (obs_z), NULL);

  test->posf = NC_GALAXY_POSITION_FACTOR (nc_galaxy_position_factor_flat_new (TEST_RANGE_RA - 1.0, TEST_RANGE_RA + 1.0, TEST_RANGE_DEC - 1.0, TEST_RANGE_DEC + 1.0));
  test->zf   = NC_GALAXY_REDSHIFT_FACTOR (nc_galaxy_redshift_factor_composed_new (0.0, 5.0));
  test->gsf  = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_spectral_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE));
  test->hwl  = nc_galaxy_halo_wl_new (lens);

  test->pos_data = g_ptr_array_new_with_free_func ((GDestroyNotify) nc_galaxy_position_factor_data_unref);
  test->z_data   = g_ptr_array_new_with_free_func ((GDestroyNotify) nc_galaxy_redshift_factor_data_unref);
  test->s_data   = g_ptr_array_new_with_free_func ((GDestroyNotify) nc_galaxy_shape_factor_data_unref);
  test->h_data   = g_ptr_array_new_with_free_func ((GDestroyNotify) nc_galaxy_halo_wl_data_unref);

  /* The redshift data are read from a catalog with the columns of the redshift factor */
  z_data    = nc_galaxy_redshift_factor_data_new (test->zf, test->mset);
  columns   = nc_galaxy_redshift_factor_data_required_columns (z_data);
  col_names = g_new0 (gchar *, g_list_length (columns) + 1);

  for (l = columns, i = 0; l != NULL; l = l->next)
    col_names[i++] = g_strdup (l->data);

  obs = nc_galaxy_wl_obs_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE, NC_WL_ELLIPTICITY_FRAME_CELESTIAL, TEST_RANGE_N_GAL, col_names, test_double_cols, g_strv_length (col_names));
  nc_galaxy_redshift_factor_data_unref (z_data);

  nc_galaxy_redshift_factor_prepare (test->zf, test->mset);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
  {
    const gdouble alpha                = ncm_rng_uniform_gen (test->rng, 0.0, 2.0 * M_PI);
    const gdouble sep                  = ncm_rng_uniform_gen (test->rng, 0.03, 0.25);
    NcGalaxyPositionFactorData *p_data = nc_galaxy_position_factor_data_new (test->posf, test->mset);
    NcGalaxyShapeFactorData *s_data    = nc_galaxy_shape_factor_data_new (test->gsf, test->mset);

    p_data->ra  = TEST_RANGE_RA + sep * cos (alpha) / cos (TEST_RANGE_DEC * M_PI / 180.0);
    p_data->dec = TEST_RANGE_DEC + sep * sin (alpha);

    z_data = nc_galaxy_redshift_factor_data_new (test->zf, test->mset);
    ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_REDSHIFT_OBS_GAUSS_COL_SIGMA0, i, ncm_rng_uniform_gen (test->rng, 0.02, 0.06), NULL);
    nc_galaxy_redshift_factor_data_read_row (z_data, obs, i);
    nc_galaxy_redshift_factor_gen (test->zf, test->mset, z_data, test->rng);

    nc_galaxy_shape_factor_data_set (test->gsf, s_data, 0.1, -0.05, 0.05,
                                     ncm_rng_uniform_gen (test->rng, -0.01, 0.01), ncm_rng_uniform_gen (test->rng, -0.01, 0.01),
                                     ncm_rng_uniform_gen (test->rng, -0.1, 0.1), NC_WL_ELLIPTICITY_FRAME_CELESTIAL);

    g_ptr_array_add (test->pos_data, p_data);
    g_ptr_array_add (test->z_data, z_data);
    g_ptr_array_add (test->s_data, s_data);
    g_ptr_array_add (test->h_data, nc_galaxy_halo_wl_data_new ());
  }

  _test_nc_galaxy_shape_interp_range_update (test);

  nc_galaxy_wl_obs_free (obs);
  g_strfreev (col_names);
  g_list_free_full (columns, g_free);
  nc_wl_cluster_lens_free (lens);
  nc_galaxy_redshift_obs_gauss_free (obs_z);
  nc_galaxy_redshift_pop_lsst_srd_free (pop_z);
  nc_galaxy_shape_pop_free (pop);
  nc_distance_free (dist);
}

static void
test_nc_galaxy_shape_interp_range_free (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata)
{
  g_ptr_array_unref (test->h_data);
  g_ptr_array_unref (test->s_data);
  g_ptr_array_unref (test->z_data);
  g_ptr_array_unref (test->pos_data);

  NCM_TEST_FREE (nc_galaxy_halo_wl_free, test->hwl);
  nc_galaxy_shape_factor_clear (&test->gsf);
  nc_galaxy_redshift_factor_clear (&test->zf);
  nc_galaxy_position_factor_clear (&test->posf);
  ncm_mset_clear (&test->mset);
  nc_wl_surface_mass_density_clear (&test->smd);
  nc_halo_position_clear (&test->hp);
  nc_halo_density_profile_clear (&test->dp);
  nc_halo_mass_summary_clear (&test->hms);
  nc_hicosmo_clear (&test->cosmo);
  ncm_rng_clear (&test->rng);
}

/* The constant range gives its g-max to every galaxy, also after a change of it and a serialization */
static void
test_nc_galaxy_shape_interp_range_const (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata)
{
  NcmSerialize *ser                     = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyShapeInterpRangeConst *rconst = nc_galaxy_shape_interp_range_const_new (0.07);
  NcGalaxyShapeInterpRange *range       = NC_GALAXY_SHAPE_INTERP_RANGE (rconst);
  NcGalaxyShapeInterpRangeConst *dup, *ref;
  guint i;

  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);
  g_assert_cmpfloat (nc_galaxy_shape_interp_range_const_get_g_max (rconst), ==, 0.07);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
    g_assert_cmpfloat (_test_nc_galaxy_shape_interp_range_eval (test, range, i), ==, 0.07);

  nc_galaxy_shape_interp_range_const_set_g_max (rconst, 0.2);
  g_assert_cmpfloat (_test_nc_galaxy_shape_interp_range_eval (test, range, 0), ==, 0.2);

  dup = NC_GALAXY_SHAPE_INTERP_RANGE_CONST (ncm_serialize_dup_obj (ser, G_OBJECT (rconst)));
  g_assert_cmpfloat (nc_galaxy_shape_interp_range_const_get_g_max (dup), ==, 0.2);

  ref = nc_galaxy_shape_interp_range_const_ref (dup);
  nc_galaxy_shape_interp_range_const_clear (&ref);
  g_assert_null (ref);

  NCM_TEST_FREE (nc_galaxy_shape_interp_range_const_free, dup);
  NCM_TEST_FREE (nc_galaxy_shape_interp_range_const_free, rconst);
  ncm_serialize_free (ser);
}

/*
 * With every halo parameter fixed the value of each galaxy is |1 + m| |g_t| + |c| at its
 * radius and at the upper end of its redshift support, bit for bit, for the NFW profile of
 * the model set and, put in its place, for a Hernquist profile.
 */
static void
test_nc_galaxy_shape_interp_range_halo_fixed (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata)
{
  NcGalaxyShapeInterpRangeHalo *rhalo = nc_galaxy_shape_interp_range_halo_new ();
  NcGalaxyShapeInterpRange *range     = NC_GALAXY_SHAPE_INTERP_RANGE (rhalo);
  NcHaloMassSummary *hms_h            = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0));
  NcHaloDensityProfile *dp_h          = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_hernquist_new (hms_h));
  NcHaloDensityProfile *dps[2]        = {test->dp, dp_h};
  guint p, i;

  ncm_model_param_set_by_name (NCM_MODEL (hms_h), "log10MDelta", 14.2, NULL);
  ncm_model_param_set_by_name (NCM_MODEL (hms_h), "cDelta", 6.0, NULL);

  for (p = 0; p < G_N_ELEMENTS (dps); p++)
  {
    ncm_mset_set (test->mset, NCM_MODEL (dps[p]), NULL);
    _test_nc_galaxy_shape_interp_range_update (test);
    nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

    for (i = 0; i < TEST_RANGE_N_GAL; i++)
    {
      NcGalaxyShapeFactorData *s_data = g_ptr_array_index (test->s_data, i);
      const gdouble R                 = nc_galaxy_halo_wl_data_get_radius (g_ptr_array_index (test->h_data, i));
      gdouble z_lo, z_hi, g_t;

      nc_galaxy_redshift_factor_get_integ_lim (test->zf, test->mset, g_ptr_array_index (test->z_data, i), &z_lo, &z_hi);
      g_assert_cmpfloat (z_hi, >, TEST_RANGE_Z_CL);

      g_t = fabs (nc_wl_surface_mass_density_reduced_shear (test->smd, dps[p], test->cosmo, R, z_hi, TEST_RANGE_Z_CL, TEST_RANGE_Z_CL));
      g_assert_cmpfloat (_test_nc_galaxy_shape_interp_range_eval (test, range, i), ==,
                         fabs (1.0 + s_data->m) * g_t + hypot (s_data->c1, s_data->c2));
    }
  }

  nc_halo_density_profile_free (dp_h);
  nc_halo_mass_summary_free (hms_h);
  NCM_TEST_FREE (nc_galaxy_shape_interp_range_halo_free, rhalo);
}

/*
 * With the mass free the value is the one of the mass at its upper limit; with the halo
 * center free it is not below it, the smallest radius being at most the radius; with cDelta
 * free it is not below the values of cDelta fixed at each of its limits.
 */
static void
test_nc_galaxy_shape_interp_range_halo_limits (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata)
{
  NcGalaxyShapeInterpRangeHalo *rhalo = nc_galaxy_shape_interp_range_halo_new ();
  NcGalaxyShapeInterpRange *range     = NC_GALAXY_SHAPE_INTERP_RANGE (rhalo);
  NcmModel *hms                       = NCM_MODEL (test->hms);
  NcmModel *hp                        = NCM_MODEL (test->hp);
  gdouble g_fixed[TEST_RANGE_N_GAL], g_mass[TEST_RANGE_N_GAL], g_center[TEST_RANGE_N_GAL];
  guint n_above = 0;
  guint n_lower = 0;
  guint n_inner = 0;
  guint i;

  g_assert_cmpuint (nc_galaxy_shape_interp_range_halo_get_n_cdelta (rhalo), ==, 17);

  /* The mass fixed at the upper limit it has when free */
  ncm_model_param_set_upper_bound (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, TEST_RANGE_LOG10M_UB);
  ncm_model_param_set (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, TEST_RANGE_LOG10M_UB);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
    g_fixed[i] = _test_nc_galaxy_shape_interp_range_eval (test, range, i);

  ncm_model_param_set (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, 14.0);
  ncm_model_param_set_ftype (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, NCM_PARAM_TYPE_FREE);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
  {
    g_mass[i] = _test_nc_galaxy_shape_interp_range_eval (test, range, i);
    g_assert_cmpfloat (g_mass[i], ==, g_fixed[i]);
  }

  ncm_model_param_set_lower_bound (hp, NC_HALO_POSITION_RA, TEST_RANGE_RA - TEST_RANGE_CENTER_HW);
  ncm_model_param_set_upper_bound (hp, NC_HALO_POSITION_RA, TEST_RANGE_RA + TEST_RANGE_CENTER_HW);
  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_RA, NCM_PARAM_TYPE_FREE);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
  {
    g_center[i] = _test_nc_galaxy_shape_interp_range_eval (test, range, i);
    g_assert_cmpfloat (g_center[i], >=, g_mass[i]);
    n_above += (g_center[i] > g_mass[i]) ? 1 : 0;
  }

  g_assert_cmpuint (n_above, >, TEST_RANGE_N_GAL / 2);

  /* cDelta free on [4, 8], after the value 4 above, and fixed at 8 */
  ncm_model_param_set_lower_bound (hms, NC_HALO_CM_PARAM_C_DELTA, 4.0);
  ncm_model_param_set_upper_bound (hms, NC_HALO_CM_PARAM_C_DELTA, 8.0);
  ncm_model_param_set_ftype (hms, NC_HALO_CM_PARAM_C_DELTA, NCM_PARAM_TYPE_FREE);
  nc_galaxy_shape_interp_range_halo_set_n_cdelta (rhalo, 5);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
    g_fixed[i] = _test_nc_galaxy_shape_interp_range_eval (test, range, i);

  ncm_model_param_set_ftype (hms, NC_HALO_CM_PARAM_C_DELTA, NCM_PARAM_TYPE_FIXED);
  ncm_model_param_set (hms, NC_HALO_CM_PARAM_C_DELTA, 8.0);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
  {
    const gdouble g_c8 = _test_nc_galaxy_shape_interp_range_eval (test, range, i);

    g_assert_cmpfloat (g_fixed[i], >=, g_center[i]);
    g_assert_cmpfloat (g_fixed[i], >=, g_c8);
    n_lower += (g_c8 < g_center[i]) ? 1 : 0;
    n_inner += (g_fixed[i] > GSL_MAX (g_c8, g_center[i])) ? 1 : 0;
  }

  /* The shear grows with cDelta for the galaxies near the halo and decreases for the others */
  g_test_message ("largest shear at cDelta = 4 for %u of %u galaxies, between 4 and 8 for %u", n_lower, TEST_RANGE_N_GAL, n_inner);
  g_assert_cmpuint (n_lower, >, 0);
  g_assert_cmpuint (n_lower, <, TEST_RANGE_N_GAL);

  NCM_TEST_FREE (nc_galaxy_shape_interp_range_halo_free, rhalo);
}

/*
 * A free parameter of the population, which does not change the shear, keeps the values.
 * The four cases without a bound: a free parameter that is not supported; a convergence
 * that is not below 1 at the smallest radius; a galaxy inside the limits of the center; and
 * a redshift support that ends in front of the lens.
 */
static void
test_nc_galaxy_shape_interp_range_halo_no_bound (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata)
{
  NcGalaxyShapeInterpRangeHalo *rhalo = nc_galaxy_shape_interp_range_halo_new ();
  NcGalaxyShapeInterpRange *range     = NC_GALAXY_SHAPE_INTERP_RANGE (rhalo);
  NcGalaxyPositionFactorData *p_data  = g_ptr_array_index (test->pos_data, 0);
  const gdouble ra_0                  = p_data->ra;
  const gdouble dec_0                 = p_data->dec;
  NcmModel *hp                        = NCM_MODEL (test->hp);
  NcmModel *pop                       = ncm_mset_peek (test->mset, nc_galaxy_shape_pop_id ());
  gdouble g_fixed[TEST_RANGE_N_GAL];
  guint n_behind = 0;
  guint i;

  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
  {
    g_fixed[i] = _test_nc_galaxy_shape_interp_range_eval (test, range, i);
    g_assert_true (gsl_finite (g_fixed[i]));
  }

  /* The parameter of the population free */
  ncm_model_param_set_ftype (pop, NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, NCM_PARAM_TYPE_FREE);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
    g_assert_cmpfloat (_test_nc_galaxy_shape_interp_range_eval (test, range, i), ==, g_fixed[i]);

  ncm_model_param_set_ftype (pop, NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, NCM_PARAM_TYPE_FIXED);

  /* The cluster redshift free */
  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_Z, NCM_PARAM_TYPE_FREE);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);
  g_assert_cmpfloat (_test_nc_galaxy_shape_interp_range_eval (test, range, 0), ==, GSL_POSINF);
  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_Z, NCM_PARAM_TYPE_FIXED);

  /* Galaxy 0 at 1e-5 degrees of the center of a halo of 10^16 solar masses */
  ncm_model_param_set_by_name (NCM_MODEL (test->hms), "log10MDelta", 16.0, NULL);
  p_data->ra  = TEST_RANGE_RA;
  p_data->dec = TEST_RANGE_DEC + 1.0e-5;
  _test_nc_galaxy_shape_interp_range_update (test);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);
  g_assert_cmpfloat (_test_nc_galaxy_shape_interp_range_eval (test, range, 0), ==, GSL_POSINF);
  g_assert_true (gsl_finite (_test_nc_galaxy_shape_interp_range_eval (test, range, 1)));
  ncm_model_param_set_by_name (NCM_MODEL (test->hms), "log10MDelta", 14.5, NULL);
  p_data->ra  = ra_0;
  p_data->dec = dec_0;
  _test_nc_galaxy_shape_interp_range_update (test);

  /* The center free over limits that contain galaxy 0 */
  ncm_model_param_set_lower_bound (hp, NC_HALO_POSITION_RA, TEST_RANGE_RA - 0.5);
  ncm_model_param_set_upper_bound (hp, NC_HALO_POSITION_RA, TEST_RANGE_RA + 0.5);
  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_RA, NCM_PARAM_TYPE_FREE);
  ncm_model_param_set_lower_bound (hp, NC_HALO_POSITION_DEC, TEST_RANGE_DEC - 0.5);
  ncm_model_param_set_upper_bound (hp, NC_HALO_POSITION_DEC, TEST_RANGE_DEC + 0.5);
  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_DEC, NCM_PARAM_TYPE_FREE);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
    g_assert_cmpfloat (_test_nc_galaxy_shape_interp_range_eval (test, range, i), ==, GSL_POSINF);

  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_RA, NCM_PARAM_TYPE_FIXED);
  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_DEC, NCM_PARAM_TYPE_FIXED);

  /* A lens behind the redshift support of every galaxy */
  ncm_model_param_set_by_name (hp, "z", 4.99, NULL);
  _test_nc_galaxy_shape_interp_range_update (test);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
  {
    gdouble z_lo, z_hi;

    nc_galaxy_redshift_factor_get_integ_lim (test->zf, test->mset, g_ptr_array_index (test->z_data, i), &z_lo, &z_hi);

    if (z_hi <= 4.99)
    {
      g_assert_cmpfloat (_test_nc_galaxy_shape_interp_range_eval (test, range, i), ==, GSL_POSINF);
      n_behind++;
    }
  }

  g_assert_cmpuint (n_behind, >, 0);

  NCM_TEST_FREE (nc_galaxy_shape_interp_range_halo_free, rhalo);
}

/*
 * With the mass, cDelta and the halo center free, at TEST_RANGE_N_POINTS parameter points
 * drawn inside their limits and at a source redshift drawn in the support of each galaxy
 * behind the lens, the shear of the galaxy, (1 + m) g_t e^{2 i phi} + c, computed as
 * NcDataClusterWLFactor does, has a modulus that is not above the value of the range. The
 * value of the range is |1 + m| |g_t| + |c| at the upper mass, at the upper end of the
 * redshift support, at the smallest radius of the galaxy over a grid of centers inside the
 * limits and at the largest |g_t| over the 17 values of cDelta. For some galaxies it is
 * above the value of 2 values of cDelta, and it changes little with 4097 values.
 */
static void
test_nc_galaxy_shape_interp_range_halo_upper_bound (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata)
{
  NcGalaxyShapeInterpRangeHalo *rhalo = nc_galaxy_shape_interp_range_halo_new ();
  NcGalaxyShapeInterpRange *range     = NC_GALAXY_SHAPE_INTERP_RANGE (rhalo);
  NcWLClusterLens *lens               = nc_galaxy_halo_wl_peek_lens (test->hwl);
  NcmModel *hms                       = NCM_MODEL (test->hms);
  NcmModel *hp                        = NCM_MODEL (test->hp);
  gdouble g_star[TEST_RANGE_N_GAL], R_min[TEST_RANGE_N_GAL];
  gdouble max_ratio = 0.0;
  gdouble min_exact = GSL_POSINF;
  gdouble max_exact = 0.0;
  guint n_shears    = 0;
  guint n_inner     = 0;
  guint i, k, a, b;

  _test_nc_galaxy_shape_interp_range_free_box (test);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
  {
    g_star[i] = _test_nc_galaxy_shape_interp_range_eval (test, range, i);
    g_assert_true (gsl_finite (g_star[i]));
    g_assert_cmpfloat (g_star[i], >, 0.0);
  }

  for (k = 0; k < TEST_RANGE_N_POINTS; k++)
  {
    ncm_model_param_set (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, ncm_rng_uniform_gen (test->rng, TEST_RANGE_LOG10M_LB, TEST_RANGE_LOG10M_UB));
    ncm_model_param_set (hms, NC_HALO_CM_PARAM_C_DELTA, ncm_rng_uniform_gen (test->rng, TEST_RANGE_C_LB, TEST_RANGE_C_UB));
    ncm_model_param_set (hp, NC_HALO_POSITION_RA, TEST_RANGE_RA + ncm_rng_uniform_gen (test->rng, -TEST_RANGE_CENTER_HW, TEST_RANGE_CENTER_HW));
    ncm_model_param_set (hp, NC_HALO_POSITION_DEC, TEST_RANGE_DEC + ncm_rng_uniform_gen (test->rng, -TEST_RANGE_CENTER_HW, TEST_RANGE_CENTER_HW));
    _test_nc_galaxy_shape_interp_range_update (test);

    for (i = 0; i < TEST_RANGE_N_GAL; i++)
    {
      NcGalaxyShapeFactorData *s_data = g_ptr_array_index (test->s_data, i);
      NcGalaxyHaloWLData *h_data      = g_ptr_array_index (test->h_data, i);
      gdouble z_lo, z_hi, sigma, mean_sigma, rot_re, rot_im, z_s, g_t, g_1, g_2, ratio;

      nc_galaxy_redshift_factor_get_integ_lim (test->zf, test->mset, g_ptr_array_index (test->z_data, i), &z_lo, &z_hi);
      z_s = ncm_rng_uniform_gen (test->rng, GSL_MAX (z_lo, TEST_RANGE_Z_CL), z_hi);

      nc_galaxy_halo_wl_update_data_profile (test->hwl, test->dp, h_data);
      nc_galaxy_halo_wl_data_get_sigma (h_data, &sigma, &mean_sigma);
      nc_galaxy_halo_wl_data_get_rotation (h_data, &rot_re, &rot_im);

      g_t   = nc_wl_cluster_lens_reduced_shear_at (lens, test->cosmo, sigma, mean_sigma, z_s);
      g_1   = (1.0 + s_data->m) * g_t * rot_re + s_data->c1;
      g_2   = (1.0 + s_data->m) * g_t * rot_im + s_data->c2;
      ratio = hypot (g_1, g_2) / g_star[i];

      g_assert_cmpfloat (ratio, <=, 1.0);
      max_ratio = GSL_MAX (max_ratio, ratio);
      n_shears++;
    }
  }

  g_test_message ("%u shears of %u galaxies at %u parameter points: largest |g| / g_star = %.6f", n_shears, TEST_RANGE_N_GAL, TEST_RANGE_N_POINTS, max_ratio);
  g_assert_cmpfloat (max_ratio, >, 0.5);

  /*
   * The smallest radius of each galaxy over TEST_RANGE_N_CENTER^2 centers inside the limits,
   * their edges and corners included. It is not below the smallest radius over the limits,
   * so the value computed with it is not above the value of the range, to rounding. The
   * measured difference is a relative 3.8e-6 at most, and the bound is 1e-4.
   */
  for (i = 0; i < TEST_RANGE_N_GAL; i++)
    R_min[i] = GSL_POSINF;

  for (a = 0; a < TEST_RANGE_N_CENTER; a++)
  {
    for (b = 0; b < TEST_RANGE_N_CENTER; b++)
    {
      ncm_model_param_set (hp, NC_HALO_POSITION_RA, TEST_RANGE_RA + TEST_RANGE_CENTER_HW * (2.0 * a / (TEST_RANGE_N_CENTER - 1.0) - 1.0));
      ncm_model_param_set (hp, NC_HALO_POSITION_DEC, TEST_RANGE_DEC + TEST_RANGE_CENTER_HW * (2.0 * b / (TEST_RANGE_N_CENTER - 1.0) - 1.0));
      _test_nc_galaxy_shape_interp_range_update (test);

      for (i = 0; i < TEST_RANGE_N_GAL; i++)
        R_min[i] = GSL_MIN (R_min[i], nc_galaxy_halo_wl_data_get_radius (g_ptr_array_index (test->h_data, i)));
    }
  }

  ncm_model_param_set (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, TEST_RANGE_LOG10M_UB);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
  {
    NcGalaxyShapeFactorData *s_data = g_ptr_array_index (test->s_data, i);
    gdouble g_t                     = 0.0;
    gdouble z_lo, z_hi, exact;

    nc_galaxy_redshift_factor_get_integ_lim (test->zf, test->mset, g_ptr_array_index (test->z_data, i), &z_lo, &z_hi);

    for (k = 0; k < 17; k++)
    {
      const gdouble c = (k == 0) ? TEST_RANGE_C_LB : ((k == 16) ? TEST_RANGE_C_UB : exp (log (TEST_RANGE_C_LB) + (log (TEST_RANGE_C_UB) - log (TEST_RANGE_C_LB)) * k / 16.0));

      ncm_model_param_set (hms, NC_HALO_CM_PARAM_C_DELTA, c);
      g_t = GSL_MAX (g_t, fabs (nc_wl_surface_mass_density_reduced_shear (test->smd, test->dp, test->cosmo, R_min[i], z_hi, TEST_RANGE_Z_CL, TEST_RANGE_Z_CL)));
    }

    exact     = (fabs (1.0 + s_data->m) * g_t + hypot (s_data->c1, s_data->c2)) / g_star[i];
    min_exact = GSL_MIN (min_exact, exact);
    max_exact = GSL_MAX (max_exact, exact);
  }

  g_test_message ("value at the smallest radius over %u centers / g_star: from %.3e below 1 to %.3e above 1", TEST_RANGE_N_CENTER * TEST_RANGE_N_CENTER, 1.0 - min_exact, max_exact - 1.0);
  g_assert_cmpfloat (max_exact, <=, 1.0 + 1.0e-12);
  g_assert_cmpfloat (min_exact, >=, 1.0 - 1.0e-4);

  /* With 2 values of cDelta, its limits, the value of some galaxies is smaller */
  nc_galaxy_shape_interp_range_halo_set_n_cdelta (rhalo, 2);
  nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
  {
    const gdouble g_limits = _test_nc_galaxy_shape_interp_range_eval (test, range, i);

    g_assert_cmpfloat (g_limits, <=, g_star[i]);
    n_inner += (g_limits < g_star[i]) ? 1 : 0;
  }

  g_test_message ("largest |g_t| between the limits of cDelta for %u of %u galaxies", n_inner, TEST_RANGE_N_GAL);
  g_assert_cmpuint (n_inner, >, 0);

  /*
   * The value is the largest over 17 values of cDelta. With 4097 values it is larger by a
   * relative 5.7e-6 at most (measured): the largest shear of some galaxies is between two of
   * the 17 values. The bound is about 100 times the measured value.
   */
  {
    gdouble max_excess = 0.0;

    nc_galaxy_shape_interp_range_halo_set_n_cdelta (rhalo, 4097);
    nc_galaxy_shape_interp_range_prepare (range, test->mset, test->hwl);

    for (i = 0; i < TEST_RANGE_N_GAL; i++)
    {
      const gdouble g_dense = _test_nc_galaxy_shape_interp_range_eval (test, range, i);

      g_assert_cmpfloat (g_dense, >=, g_star[i]);
      max_excess = GSL_MAX (max_excess, g_dense / g_star[i] - 1.0);
    }

    g_test_message ("largest g_star (4097 values of cDelta) / g_star (17 values) - 1 = %.3e", max_excess);
    g_assert_cmpfloat (max_excess, >, 0.0);
    g_assert_cmpfloat (max_excess, <=, 5.0e-4);
  }

  NCM_TEST_FREE (nc_galaxy_shape_interp_range_halo_free, rhalo);
}

/* A copy made through serialization has the same n-cdelta and gives the same values */
static void
test_nc_galaxy_shape_interp_range_halo_serialize (TestNcGalaxyShapeInterpRange *test, gconstpointer pdata)
{
  NcmSerialize *ser                   = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyShapeInterpRangeHalo *rhalo = nc_galaxy_shape_interp_range_halo_new ();
  NcGalaxyShapeInterpRangeHalo *dup, *ref;
  guint i;

  nc_galaxy_shape_interp_range_halo_set_n_cdelta (rhalo, 9);
  _test_nc_galaxy_shape_interp_range_free_box (test);
  nc_galaxy_shape_interp_range_prepare (NC_GALAXY_SHAPE_INTERP_RANGE (rhalo), test->mset, test->hwl);

  dup = NC_GALAXY_SHAPE_INTERP_RANGE_HALO (ncm_serialize_dup_obj (ser, G_OBJECT (rhalo)));
  g_assert_cmpuint (nc_galaxy_shape_interp_range_halo_get_n_cdelta (dup), ==, 9);
  nc_galaxy_shape_interp_range_prepare (NC_GALAXY_SHAPE_INTERP_RANGE (dup), test->mset, test->hwl);

  for (i = 0; i < TEST_RANGE_N_GAL; i++)
    g_assert_cmpfloat (_test_nc_galaxy_shape_interp_range_eval (test, NC_GALAXY_SHAPE_INTERP_RANGE (dup), i), ==,
                       _test_nc_galaxy_shape_interp_range_eval (test, NC_GALAXY_SHAPE_INTERP_RANGE (rhalo), i));

  ref = nc_galaxy_shape_interp_range_halo_ref (dup);
  nc_galaxy_shape_interp_range_halo_clear (&ref);
  g_assert_null (ref);

  NCM_TEST_FREE (nc_galaxy_shape_interp_range_halo_free, dup);
  NCM_TEST_FREE (nc_galaxy_shape_interp_range_halo_free, rhalo);
  ncm_serialize_free (ser);
}

