/***************************************************************************
 *            test_nc_data_cluster_wl_factor_shape_interp.c
 *
 *  Thu Nov 12 2026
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

/*
 * Tests of nc_data_cluster_wl_factor_build_shape_interp(): the interpolants of a
 * NcGalaxyShapeFactorSpectral built in memory and to a file, with a range object, with a
 * mask and with a free population parameter; the catalog that receives them gives, after a
 * serialization round trip, the same -2 ln L; another shape factor and another number of
 * entries abort.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>
#include <glib/gstdio.h>

/* Every column of these catalogs is DOUBLE (NCM_CATALOG_COL_TYPE_DOUBLE is zero) */
static const NcmCatalogColType test_double_cols[64] = {NCM_CATALOG_COL_TYPE_DOUBLE};

#define SHAPE_INTERP_NROWS (6)
#define SHAPE_INTERP_Z_CL (0.5)
#define SHAPE_INTERP_SEED (20261112)
#define SHAPE_INTERP_SIGMA_LB (0.24)
#define SHAPE_INTERP_SIGMA_UB (0.30)
#define SHAPE_INTERP_POP_ABSTOL (1.0e-3)

typedef struct _TestNcDataClusterWLFactorShapeInterp
{
  NcmMSet *mset;
  NcDataClusterWLFactor *dcwlf;
  NcGalaxyWLObs *obs;
} TestNcDataClusterWLFactorShapeInterp;

void test_nc_data_cluster_wl_factor_shape_interp_new (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_free (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
static void _test_nc_data_cluster_wl_factor_shape_interp_free_sigma (TestNcDataClusterWLFactorShapeInterp *test);
static void _test_nc_data_cluster_wl_factor_shape_interp_build (TestNcDataClusterWLFactorShapeInterp *test, NcGalaxyShapeInterpRange *range, NcGalaxyWLObs *obs);

void test_nc_data_cluster_wl_factor_shape_interp_memory (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_range (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_model_change (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_shared_duplicate (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_mask (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_free_pop (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_new_pop (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_file (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_traps (void);
void test_nc_data_cluster_wl_factor_shape_interp_shape_factor_subprocess (void);
void test_nc_data_cluster_wl_factor_shape_interp_len_subprocess (void);
void test_nc_data_cluster_wl_factor_shape_interp_range_subprocess (void);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/memory", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_memory,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/range", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_range,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/model_change", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_model_change,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/shared_duplicate", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_shared_duplicate,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/mask", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_mask,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/free_pop", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_free_pop,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/new_pop", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_new_pop,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/file", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_file,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/traps", &test_nc_data_cluster_wl_factor_shape_interp_traps);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/traps/shape_factor/subprocess",
                   &test_nc_data_cluster_wl_factor_shape_interp_shape_factor_subprocess);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/traps/len/subprocess",
                   &test_nc_data_cluster_wl_factor_shape_interp_len_subprocess);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/traps/range/subprocess",
                   &test_nc_data_cluster_wl_factor_shape_interp_range_subprocess);

  g_test_run ();

  return 0;
}

/*
 * Makes sigma a variable of the interpolants on [SHAPE_INTERP_SIGMA_LB, SHAPE_INTERP_SIGMA_UB],
 * at interp-abstol 1e-3 and level cap 3. A table over this range builds in about a seventh of
 * the time of one over the default bounds; the accuracy over wide ranges is tested in
 * test_nc_galaxy_shape_factor_spectral.c.
 */
static void
_test_nc_data_cluster_wl_factor_shape_interp_free_sigma (TestNcDataClusterWLFactorShapeInterp *test)
{
  NcmModel *pop = ncm_mset_peek (test->mset, nc_galaxy_shape_pop_id ());
  NcGalaxyShapeFactorSpectral *gsfs;

  g_object_get (test->dcwlf, "shape-factor", &gsfs, NULL);
  nc_galaxy_shape_factor_spectral_set_interp_abstol (gsfs, SHAPE_INTERP_POP_ABSTOL);
  nc_galaxy_shape_factor_spectral_set_interp_pop_level_cap (gsfs, 3);
  nc_galaxy_shape_factor_spectral_free (gsfs);

  ncm_model_param_set_lower_bound (pop, NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, SHAPE_INTERP_SIGMA_LB);
  ncm_model_param_set_upper_bound (pop, NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, SHAPE_INTERP_SIGMA_UB);
  ncm_mset_param_set_ftype (test->mset, nc_galaxy_shape_pop_id (), NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, NCM_PARAM_TYPE_FREE);
  ncm_mset_prepare_fparam_map (test->mset);
}

/*
 * Builds the interpolants of every row of the catalog of the dataset, in memory, with range
 * (NULL for no bound), sets them into obs, a catalog with the rows of that of the dataset,
 * and makes the dataset read obs. Nothing changes the key of the catalog of the dataset.
 */
static void
_test_nc_data_cluster_wl_factor_shape_interp_build (TestNcDataClusterWLFactorShapeInterp *test, NcGalaxyShapeInterpRange *range, NcGalaxyWLObs *obs)
{
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new (SHAPE_INTERP_NROWS);
  const guint64 key            = ncm_catalog_get_key (NCM_CATALOG (test->obs));

  nc_data_cluster_wl_factor_build_shape_interp (test->dcwlf, test->mset, range, si);

  g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (si, NULL));
  g_assert_cmpuint (ncm_catalog_get_key (NCM_CATALOG (test->obs)), ==, key);

  nc_galaxy_wl_obs_set_shape_interp (obs, si);
  nc_data_cluster_wl_factor_set_obs (test->dcwlf, obs);

  nc_galaxy_wl_obs_shape_interp_free (si);
}

/*
 * A dataset of SHAPE_INTERP_NROWS generated galaxies around a halo at SHAPE_INTERP_Z_CL,
 * with a NcGalaxyShapeFactorSpectral when pdata is TRUE and a NcGalaxyShapeFactorVarAdd
 * otherwise.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_new (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmRNG *rng                             = ncm_rng_seeded_new (NULL, SHAPE_INTERP_SEED);
  NcHICosmo *cosmo                        = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());
  NcDistance *dist                        = nc_distance_new (100.0);
  NcHaloMassSummary *hms                  = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0));
  NcHaloDensityProfile *dp                = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_nfw_new (hms));
  NcHaloPosition *hp                      = nc_halo_position_new (dist);
  NcWLSurfaceMassDensity *smd             = nc_wl_surface_mass_density_new (dist);
  NcGalaxyRedshiftPopLSSTSRD *pop_z       = nc_galaxy_redshift_pop_lsst_srd_new_y1_source ();
  NcGalaxyRedshiftObsGauss *obs_z         = nc_galaxy_redshift_obs_gauss_new ();
  NcGalaxyShapePop *pop_shape             = NC_GALAXY_SHAPE_POP (nc_galaxy_shape_pop_gauss_new ());
  const NcGalaxyWLObsEllipConv ec         = NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE;
  const NcWLEllipticityFrame co           = NC_WL_ELLIPTICITY_FRAME_CELESTIAL;
  const gdouble min_radius                = 0.2;
  const gdouble max_radius                = 4.0;
  NcGalaxyPositionFactor *position_factor = NC_GALAXY_POSITION_FACTOR (nc_galaxy_position_factor_flat_new (-0.2, 0.2, -0.2, 0.2));
  NcGalaxyRedshiftFactor *redshift_factor = NC_GALAXY_REDSHIFT_FACTOR (nc_galaxy_redshift_factor_composed_new (0.0, 5.0));
  NcGalaxyShapeFactor *shape_factor;
  GStrvBuilder *builder = g_strv_builder_new ();
  NcGalaxyPositionFactorData *p_data;
  NcGalaxyRedshiftFactorData *z_data;
  NcGalaxyShapeFactorData *s_data;
  GList *columns, *l;
  GStrv columns_strv;
  guint i;

  if (GPOINTER_TO_INT (pdata))
    shape_factor = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_spectral_new (ec));
  else
    shape_factor = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_var_add_new (ec));

  ncm_model_param_set (NCM_MODEL (hms), NC_HALO_CM_PARAM_LOG10M_DELTA, 14.5);
  ncm_model_param_set (NCM_MODEL (hp), NC_HALO_POSITION_RA, 0.0);
  ncm_model_param_set (NCM_MODEL (hp), NC_HALO_POSITION_DEC, 0.0);
  ncm_model_param_set (NCM_MODEL (hp), NC_HALO_POSITION_Z, SHAPE_INTERP_Z_CL);
  nc_halo_position_prepare (hp, cosmo);
  ncm_model_param_set (NCM_MODEL (pop_shape), NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, 0.25);

  test->mset = ncm_mset_empty_new ();
  ncm_mset_set (test->mset, NCM_MODEL (cosmo), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (dp), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (hp), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (smd), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (pop_z), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (obs_z), NULL);
  ncm_mset_set (test->mset, NCM_MODEL (pop_shape), NULL);

  p_data = nc_galaxy_position_factor_data_new (position_factor, test->mset);
  z_data = nc_galaxy_redshift_factor_data_new (redshift_factor, test->mset);
  s_data = nc_galaxy_shape_factor_data_new (shape_factor, test->mset);

  test->dcwlf = nc_data_cluster_wl_factor_new (position_factor, redshift_factor, shape_factor);
  columns     = nc_data_cluster_wl_factor_required_columns (test->dcwlf, test->mset);

  for (l = columns; l != NULL; l = g_list_next (l))
    g_strv_builder_add (builder, l->data);

  columns_strv = g_strv_builder_end (builder);
  test->obs    = nc_galaxy_wl_obs_new (ec, co, SHAPE_INTERP_NROWS, columns_strv, test_double_cols, g_strv_length (columns_strv));

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    gdouble radius;

    ncm_catalog_set (NCM_CATALOG (test->obs), NC_GALAXY_REDSHIFT_OBS_GAUSS_COL_SIGMA0, i, ncm_rng_uniform_gen (rng, 0.02, 0.06), NULL);
    nc_galaxy_redshift_factor_data_read_row (z_data, test->obs, i);
    nc_galaxy_redshift_factor_gen (redshift_factor, test->mset, z_data, rng);

    do {
      nc_galaxy_position_factor_gen (position_factor, test->mset, p_data, rng);
      radius = nc_halo_position_projected_radius_from_ra_dec (hp, cosmo, p_data->ra, p_data->dec);
    } while ((radius < min_radius) || (radius > max_radius));

    nc_galaxy_shape_factor_data_set (shape_factor, s_data, 0.0, 0.0, ncm_rng_uniform_gen (rng, 0.02, 0.1), 0.0, 0.0, 0.0, co);
    nc_galaxy_position_factor_data_write_row (p_data, test->obs, i);
    nc_galaxy_redshift_factor_data_write_row (z_data, test->obs, i);
    nc_galaxy_shape_factor_data_write_row (s_data, test->obs, i);
  }

  nc_data_cluster_wl_factor_set_cut (test->dcwlf, min_radius, max_radius);
  nc_data_cluster_wl_factor_set_obs (test->dcwlf, test->obs);
  nc_data_cluster_wl_factor_set_resample_flag (test->dcwlf, NC_DATA_CLUSTER_WL_RESAMPLE_FLAG_SHAPE);
  ncm_data_resample (NCM_DATA (test->dcwlf), test->mset, rng);

  nc_hicosmo_free (cosmo);
  nc_distance_free (dist);
  nc_halo_mass_summary_free (hms);
  nc_halo_density_profile_free (dp);
  nc_halo_position_free (hp);
  nc_wl_surface_mass_density_free (smd);
  nc_galaxy_redshift_pop_lsst_srd_free (pop_z);
  nc_galaxy_redshift_obs_gauss_free (obs_z);
  nc_galaxy_shape_pop_free (pop_shape);
  nc_galaxy_position_factor_free (position_factor);
  nc_galaxy_redshift_factor_free (redshift_factor);
  nc_galaxy_shape_factor_free (shape_factor);
  nc_galaxy_position_factor_data_unref (p_data);
  nc_galaxy_redshift_factor_data_unref (z_data);
  nc_galaxy_shape_factor_data_unref (s_data);
  g_strfreev (columns_strv);
  g_strv_builder_unref (builder);
  g_list_free_full (columns, g_free);
  ncm_rng_free (rng);
}

void
test_nc_data_cluster_wl_factor_shape_interp_free (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  ncm_mset_clear (&test->mset);
  nc_galaxy_wl_obs_clear (&test->obs);
  NCM_TEST_FREE (nc_data_cluster_wl_factor_free, test->dcwlf);
}

/*
 * The build sets nothing into the catalog of the dataset and the dataset keeps no
 * interpolant: until the catalog receives the interpolants and is set again, -2 ln L is the
 * one of the integrals, bit for bit. Then the dataset reads an interpolant for every row,
 * and the catalog read back from its serialization gives the same -2 ln L.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_memory (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser            = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmData *data                = NCM_DATA (test->dcwlf);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new (SHAPE_INTERP_NROWS);
  NcGalaxyShapeFactorSpectral *gsfs;
  NcGalaxyWLObs *obs_dup;
  GVariant *obs_ser;
  gdouble m2lnL_integ, m2lnL_built, m2lnL, m2lnL_dup;
  guint i;

  g_object_get (test->dcwlf, "shape-factor", &gsfs, NULL);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_integ);

  g_assert_cmpuint (nc_data_cluster_wl_factor_build_shape_interp (test->dcwlf, test->mset, NULL, si), ==, 0);
  g_assert_null (nc_galaxy_wl_obs_peek_shape_interp (test->obs, 0));
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_built);
  g_assert_cmpfloat (m2lnL_built, ==, m2lnL_integ);

  nc_galaxy_wl_obs_set_shape_interp (test->obs, si);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_built);
  g_assert_cmpfloat (m2lnL_built, ==, m2lnL_integ);

  nc_data_cluster_wl_factor_set_obs (test->dcwlf, test->obs);
  g_assert_nonnull (nc_galaxy_wl_obs_peek_shape_interp_source (test->obs));

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    NcGalaxyShapeInterp *gsi = nc_galaxy_wl_obs_peek_shape_interp (test->obs, i);

    g_assert_true (NC_IS_GALAXY_SHAPE_INTERP (gsi));
    g_assert_cmpuint (nc_galaxy_shape_interp_get_n_pop (gsi), ==, 0);
    ncm_assert_cmpdouble_e (nc_galaxy_shape_interp_get_g_max (gsi), ==, nc_galaxy_shape_factor_spectral_get_interp_g_max (gsfs), 1.0e-14, 0.0);
  }

  ncm_data_m2lnL_val (data, test->mset, &m2lnL);
  g_assert_true (gsl_finite (m2lnL));
  g_assert_cmpfloat (m2lnL, !=, m2lnL_integ);
  g_assert_cmpfloat (fabs (m2lnL - m2lnL_integ), <=, 2.0 * SHAPE_INTERP_NROWS * nc_galaxy_shape_factor_spectral_get_interp_abstol (gsfs));

  obs_ser = ncm_serialize_to_variant (ser, G_OBJECT (test->obs));
  ncm_serialize_reset (ser, FALSE);
  obs_dup = NC_GALAXY_WL_OBS (ncm_serialize_from_variant (ser, obs_ser));

  nc_data_cluster_wl_factor_set_obs (test->dcwlf, obs_dup);
  nc_data_cluster_wl_factor_data_prepare (test->dcwlf, test->mset);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_dup);
  g_assert_cmpfloat (m2lnL_dup, ==, m2lnL);

  g_variant_unref (obs_ser);
  nc_galaxy_wl_obs_free (obs_dup);
  nc_galaxy_wl_obs_shape_interp_free (si);
  nc_galaxy_shape_factor_spectral_free (gsfs);
  ncm_serialize_free (ser);
}

/*
 * With a NcGalaxyShapeInterpRangeConst below interp-g-max every interpolant has the range of
 * the range object, and the call returns the number of galaxies. With a
 * NcGalaxyShapeInterpRangeHalo and a free mass, each interpolant has the smaller of the
 * value of the range object for its galaxy and interp-g-max: |g_t| at the radius of the row,
 * at the upper end of its redshift support and at the upper limit of the mass, the galaxies
 * having m = c = 0. -2 ln L agrees with the one of the integrals within 2 times the number
 * of galaxies times interp-abstol.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_range (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmData *data                      = NCM_DATA (test->dcwlf);
  NcGalaxyShapeInterpRangeConst *rc  = nc_galaxy_shape_interp_range_const_new (0.05);
  NcGalaxyShapeInterpRangeHalo *rh   = nc_galaxy_shape_interp_range_halo_new ();
  NcGalaxyWLObsShapeInterp *si_const = nc_galaxy_wl_obs_shape_interp_new (SHAPE_INTERP_NROWS);
  NcGalaxyWLObsShapeInterp *si_halo  = nc_galaxy_wl_obs_shape_interp_new (SHAPE_INTERP_NROWS);
  NcHICosmo *cosmo                   = NC_HICOSMO (ncm_mset_peek (test->mset, nc_hicosmo_id ()));
  NcHaloPosition *hp                 = NC_HALO_POSITION (ncm_mset_peek (test->mset, nc_halo_position_id ()));
  NcHaloDensityProfile *dp           = NC_HALO_DENSITY_PROFILE (ncm_mset_peek (test->mset, nc_halo_density_profile_id ()));
  NcWLSurfaceMassDensity *smd        = NC_WL_SURFACE_MASS_DENSITY (ncm_mset_peek (test->mset, nc_wl_surface_mass_density_id ()));
  NcHaloMassSummary *hms             = nc_halo_density_profile_peek_mass_summary (dp);
  NcGalaxyShapeFactorSpectral *gsfs;
  NcGalaxyPositionFactor *posf;
  NcGalaxyRedshiftFactor *zf;
  NcGalaxyPositionFactorData *p_data;
  NcGalaxyRedshiftFactorData *z_data;
  gdouble g_max, abstol, m2lnL_integ, m2lnL;
  guint n_below, n_found = 0;
  guint i;

  g_object_get (test->dcwlf, "shape-factor", &gsfs, "position-factor", &posf, "redshift-factor", &zf, NULL);
  p_data = nc_galaxy_position_factor_data_new (posf, test->mset);
  z_data = nc_galaxy_redshift_factor_data_new (zf, test->mset);
  g_max  = nc_galaxy_shape_factor_spectral_get_interp_g_max (gsfs);
  abstol = nc_galaxy_shape_factor_spectral_get_interp_abstol (gsfs);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_integ);

  n_below = nc_data_cluster_wl_factor_build_shape_interp (test->dcwlf, test->mset, NC_GALAXY_SHAPE_INTERP_RANGE (rc), si_const);
  g_assert_cmpuint (n_below, ==, SHAPE_INTERP_NROWS);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
    ncm_assert_cmpdouble_e (nc_galaxy_shape_interp_get_g_max (nc_galaxy_wl_obs_shape_interp_peek_interp (si_const, i, NULL)), ==, 0.05, 1.0e-13, 0.0);

  ncm_model_param_set_ftype (NCM_MODEL (hms), NC_HALO_CM_PARAM_LOG10M_DELTA, NCM_PARAM_TYPE_FREE);
  ncm_model_param_set_upper_bound (NCM_MODEL (hms), NC_HALO_CM_PARAM_LOG10M_DELTA, 15.0);
  ncm_mset_prepare_fparam_map (test->mset);

  n_below = nc_data_cluster_wl_factor_build_shape_interp (test->dcwlf, test->mset, NC_GALAXY_SHAPE_INTERP_RANGE (rh), si_halo);

  /* The profile at the upper limit of the mass, for the value of each row */
  ncm_model_param_set (NCM_MODEL (hms), NC_HALO_CM_PARAM_LOG10M_DELTA, 15.0);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    const gdouble g_max_i = nc_galaxy_shape_interp_get_g_max (nc_galaxy_wl_obs_shape_interp_peek_interp (si_halo, i, NULL));
    gdouble z_lo, z_hi, R, g_t;

    nc_galaxy_position_factor_data_read_row (p_data, test->obs, i);
    nc_galaxy_redshift_factor_data_read_row (z_data, test->obs, i);
    nc_galaxy_redshift_factor_get_integ_lim (zf, test->mset, z_data, &z_lo, &z_hi);

    R   = nc_halo_position_projected_radius_from_ra_dec (hp, cosmo, p_data->ra, p_data->dec);
    g_t = fabs (nc_wl_surface_mass_density_reduced_shear (smd, dp, cosmo, R, z_hi, SHAPE_INTERP_Z_CL, SHAPE_INTERP_Z_CL));

    g_test_message ("row %u: range %.6f, |g_t| %.6f", i, g_max_i, g_t);
    ncm_assert_cmpdouble_e (g_max_i, ==, GSL_MIN (g_t, g_max), 1.0e-9, 0.0);
    n_found += (g_max_i < g_max * (1.0 - 1.0e-13)) ? 1 : 0;
  }

  ncm_model_param_set (NCM_MODEL (hms), NC_HALO_CM_PARAM_LOG10M_DELTA, 14.5);

  g_assert_cmpuint (n_below, ==, n_found);
  g_assert_cmpuint (n_below, >, 0);

  nc_galaxy_wl_obs_set_shape_interp (test->obs, si_halo);
  nc_data_cluster_wl_factor_set_obs (test->dcwlf, test->obs);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL);
  g_test_message ("-2lnL %.15g, by the integrals %.15g, %u of %u ranges below interp-g-max", m2lnL, m2lnL_integ, n_below, SHAPE_INTERP_NROWS);
  g_assert_cmpfloat (fabs (m2lnL - m2lnL_integ), <=, 2.0 * SHAPE_INTERP_NROWS * abstol);

  nc_galaxy_wl_obs_shape_interp_free (si_const);
  nc_galaxy_wl_obs_shape_interp_free (si_halo);
  nc_galaxy_shape_interp_range_const_free (rc);
  nc_galaxy_shape_interp_range_halo_free (rh);
  nc_galaxy_position_factor_data_unref (p_data);
  nc_galaxy_redshift_factor_data_unref (z_data);
  nc_galaxy_position_factor_free (posf);
  nc_galaxy_redshift_factor_free (zf);
  nc_galaxy_shape_factor_spectral_free (gsfs);
}

/*
 * A build between two evaluations of -2 ln L hides no change of the models from the second
 * one: after a change of the mass and of the halo center and a build, which loads no row
 * again, -2 ln L is the one of the new values, bit for bit the value after the rows are
 * loaded again.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_model_change (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmData *data                = NCM_DATA (test->dcwlf);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new (SHAPE_INTERP_NROWS);
  NcmModel *hp                 = ncm_mset_peek (test->mset, nc_halo_position_id ());
  NcHaloMassSummary *hms       = nc_halo_density_profile_peek_mass_summary (NC_HALO_DENSITY_PROFILE (ncm_mset_peek (test->mset, nc_halo_density_profile_id ())));
  gdouble m2lnL_first, m2lnL_built, m2lnL_loaded;

  ncm_data_m2lnL_val (data, test->mset, &m2lnL_first);

  ncm_model_param_set (NCM_MODEL (hms), NC_HALO_CM_PARAM_LOG10M_DELTA, 14.8);
  ncm_model_param_set (hp, NC_HALO_POSITION_RA, 1.0e-3);
  nc_data_cluster_wl_factor_build_shape_interp (test->dcwlf, test->mset, NULL, si);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_built);

  nc_data_cluster_wl_factor_set_obs (test->dcwlf, test->obs);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_loaded);

  g_assert_cmpfloat (m2lnL_built, !=, m2lnL_first);
  g_assert_cmpfloat (m2lnL_built, ==, m2lnL_loaded);

  nc_galaxy_wl_obs_shape_interp_free (si);
}

/*
 * A duplicate notified as shared that resamples a catalog with interpolants writes its
 * realization to a catalog of its own, which has no interpolant, and evaluates -2 ln L of
 * the realization. The shared catalog keeps its interpolants and the dataset that reads it
 * its -2 ln L, bit for bit.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_shared_duplicate (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_KEEP_SHARED);
  NcmDataset *dset  = ncm_dataset_new ();
  NcmRNG *rng       = ncm_rng_seeded_new (NULL, SHAPE_INTERP_SEED + 1);
  NcGalaxyWLObs *private_obs;
  NcDataClusterWLFactor *dup;
  gdouble m2lnL_shared, m2lnL_after, m2lnL_dup;
  guint i;

  _test_nc_data_cluster_wl_factor_shape_interp_build (test, NULL, test->obs);
  ncm_data_m2lnL_val (NCM_DATA (test->dcwlf), test->mset, &m2lnL_shared);

  ncm_dataset_append_data (dset, NCM_DATA (test->dcwlf));
  ncm_dataset_register_shared (dset, ser);
  dup = NC_DATA_CLUSTER_WL_FACTOR (ncm_serialize_dup_obj (ser, G_OBJECT (test->dcwlf)));
  ncm_data_notify_shared_duplicate (NCM_DATA (dup));
  g_assert_true (nc_data_cluster_wl_factor_peek_obs (dup) == test->obs);

  ncm_data_resample (NCM_DATA (dup), test->mset, rng);
  private_obs = nc_data_cluster_wl_factor_peek_obs (dup);
  g_assert_true (private_obs != test->obs);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    g_assert_null (nc_galaxy_wl_obs_peek_shape_interp (private_obs, i));
    g_assert_true (NC_IS_GALAXY_SHAPE_INTERP (nc_galaxy_wl_obs_peek_shape_interp (test->obs, i)));
  }

  ncm_data_m2lnL_val (NCM_DATA (dup), test->mset, &m2lnL_dup);
  g_assert_true (gsl_finite (m2lnL_dup));
  g_assert_cmpfloat (m2lnL_dup, !=, m2lnL_shared);

  ncm_data_m2lnL_val (NCM_DATA (test->dcwlf), test->mset, &m2lnL_after);
  g_assert_cmpfloat (m2lnL_after, ==, m2lnL_shared);

  nc_data_cluster_wl_factor_free (dup);
  ncm_dataset_free (dset);
  ncm_serialize_free (ser);
  ncm_rng_free (rng);
}

/*
 * A dataset with a mask builds the interpolant of every row, each equal to the one built
 * without the mask, and its -2 ln L before the build and after it are the same, bit for bit.
 * With the interpolants in its catalog it reads those of the rows it keeps.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_mask (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmData *data                     = NCM_DATA (test->dcwlf);
  NcGalaxyWLObsShapeInterp *si_full = nc_galaxy_wl_obs_shape_interp_new (SHAPE_INTERP_NROWS);
  NcGalaxyWLObsShapeInterp *si_mask = nc_galaxy_wl_obs_shape_interp_new (SHAPE_INTERP_NROWS);
  GArray *keep                      = g_array_new (FALSE, FALSE, sizeof (gboolean));
  NcGalaxyShapeFactorSpectral *gsfs;
  gdouble m2lnL_before, m2lnL_after, m2lnL;
  guint n_keep = 0;
  guint i;

  g_object_get (test->dcwlf, "shape-factor", &gsfs, NULL);
  nc_data_cluster_wl_factor_build_shape_interp (test->dcwlf, test->mset, NULL, si_full);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    const gboolean keep_i = (i % 3 != 1);

    g_array_append_val (keep, keep_i);
    n_keep += keep_i ? 1 : 0;
  }

  nc_data_cluster_wl_factor_set_mask (test->dcwlf, keep);
  g_assert_cmpuint (ncm_data_get_length (data), ==, n_keep);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_before);

  nc_data_cluster_wl_factor_build_shape_interp (test->dcwlf, test->mset, NULL, si_mask);
  g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (si_mask, NULL));
  g_assert_cmpuint (ncm_data_get_length (data), ==, n_keep);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_after);
  g_assert_cmpfloat (m2lnL_after, ==, m2lnL_before);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    NcGalaxyShapeInterp *gsi_full = nc_galaxy_wl_obs_shape_interp_peek_interp (si_full, i, NULL);
    NcGalaxyShapeInterp *gsi_mask = nc_galaxy_wl_obs_shape_interp_peek_interp (si_mask, i, NULL);
    NcmSpectralTensor *st_full    = nc_galaxy_shape_interp_peek_tensor (gsi_full);
    NcmSpectralTensor *st_mask    = nc_galaxy_shape_interp_peek_tensor (gsi_mask);
    GVariant *tree_full, *tree_mask;
    gdouble center_full, cos_full, sin_full, center_mask, cos_mask, sin_mask;

    g_object_get (gsi_full, "center", &center_full, "frame-cos", &cos_full, "frame-sin", &sin_full, NULL);
    g_object_get (gsi_mask, "center", &center_mask, "frame-cos", &cos_mask, "frame-sin", &sin_mask, NULL);
    g_assert_cmpfloat (center_mask, ==, center_full);
    g_assert_cmpfloat (cos_mask, ==, cos_full);
    g_assert_cmpfloat (sin_mask, ==, sin_full);

    g_object_get (st_full, "tree", &tree_full, NULL);
    g_object_get (st_mask, "tree", &tree_mask, NULL);
    g_assert_true (g_variant_equal (tree_full, tree_mask));
    g_variant_unref (tree_full);
    g_variant_unref (tree_mask);
  }

  nc_galaxy_wl_obs_set_shape_interp (test->obs, si_mask);
  nc_data_cluster_wl_factor_set_obs (test->dcwlf, test->obs);
  g_assert_cmpuint (ncm_data_get_length (data), ==, n_keep);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL);
  g_assert_cmpfloat (m2lnL, !=, m2lnL_before);
  g_assert_cmpfloat (fabs (m2lnL - m2lnL_before), <=, 2.0 * n_keep * nc_galaxy_shape_factor_spectral_get_interp_abstol (gsfs));

  g_array_unref (keep);
  nc_galaxy_wl_obs_shape_interp_free (si_full);
  nc_galaxy_wl_obs_shape_interp_free (si_mask);
  nc_galaxy_shape_factor_spectral_free (gsfs);
}

/*
 * With sigma a variable (_test_nc_data_cluster_wl_factor_shape_interp_free_sigma()), the
 * interpolants have sigma as a population variable, and -2 ln L of the dataset at sigma 0.25
 * and 0.29 agrees with the one of the same catalog without interpolants (the integrals)
 * within 2 times the number of galaxies times interp-abstol, the bound of the change of each
 * galaxy's ln P.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_free_pop (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  const gdouble sigmas[] = {0.25, 0.29};
  NcmSerialize *ser      = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmData *data          = NCM_DATA (test->dcwlf);
  NcGalaxyWLObs *obs_plain;
  GVariant *obs_ser;
  guint i, k;

  _test_nc_data_cluster_wl_factor_shape_interp_free_sigma (test);

  obs_ser = ncm_serialize_to_variant (ser, G_OBJECT (test->obs));
  ncm_serialize_reset (ser, FALSE);
  obs_plain = NC_GALAXY_WL_OBS (ncm_serialize_from_variant (ser, obs_ser));

  _test_nc_data_cluster_wl_factor_shape_interp_build (test, NULL, test->obs);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
    g_assert_cmpuint (nc_galaxy_shape_interp_get_n_pop (nc_galaxy_wl_obs_peek_shape_interp (test->obs, i)), ==, 1);

  for (k = 0; k < G_N_ELEMENTS (sigmas); k++)
  {
    gdouble m2lnL, m2lnL_plain;

    ncm_mset_param_set (test->mset, nc_galaxy_shape_pop_id (), NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, sigmas[k]);

    nc_data_cluster_wl_factor_set_obs (test->dcwlf, test->obs);
    ncm_data_m2lnL_val (data, test->mset, &m2lnL);
    nc_data_cluster_wl_factor_set_obs (test->dcwlf, obs_plain);
    ncm_data_m2lnL_val (data, test->mset, &m2lnL_plain);

    g_assert_true (gsl_finite (m2lnL));
    g_test_message ("sigma %g: -2lnL %.15g, without interpolants %.15g, difference %.3e", sigmas[k], m2lnL, m2lnL_plain, m2lnL - m2lnL_plain);
    g_assert_cmpfloat (fabs (m2lnL - m2lnL_plain), <=, 2.0 * SHAPE_INTERP_NROWS * SHAPE_INTERP_POP_ABSTOL);
  }

  g_variant_unref (obs_ser);
  nc_galaxy_wl_obs_free (obs_plain);
  ncm_serialize_free (ser);
}

/*
 * With sigma a variable of the interpolants, a dataset evaluated with one population object
 * and then with another object of the same class at sigma 0.29 gives the -2 ln L of the first
 * object at sigma 0.29. The interpolants are evaluated at the sigma of the population the
 * shape closure is bound to, so a closure still bound to the first object would give the
 * value at its sigma, 0.25.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_new_pop (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmData *data     = NCM_DATA (test->dcwlf);
  NcmModel *pop     = ncm_mset_peek (test->mset, nc_galaxy_shape_pop_id ());
  NcmModel *pop_new = NCM_MODEL (nc_galaxy_shape_pop_gauss_new ());
  gdouble m2lnL_ref, m2lnL_first, m2lnL_new;

  _test_nc_data_cluster_wl_factor_shape_interp_free_sigma (test);
  _test_nc_data_cluster_wl_factor_shape_interp_build (test, NULL, test->obs);

  ncm_model_param_set (pop, NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, 0.29);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_ref);
  ncm_model_param_set (pop, NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, 0.25);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_first);

  ncm_model_param_set_lower_bound (pop_new, NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, SHAPE_INTERP_SIGMA_LB);
  ncm_model_param_set_upper_bound (pop_new, NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, SHAPE_INTERP_SIGMA_UB);
  ncm_model_param_set_ftype (pop_new, NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, NCM_PARAM_TYPE_FREE);
  ncm_model_param_set (pop_new, NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, 0.29);
  ncm_mset_set (test->mset, pop_new, NULL);
  ncm_mset_prepare_fparam_map (test->mset);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_new);

  g_test_message ("-2lnL: sigma 0.29 %.15g, sigma 0.25 %.15g, new object at 0.29 %.15g", m2lnL_ref, m2lnL_first, m2lnL_new);

  /* The two sigmas give -2lnL 9.4e-3 apart (measured), so a stale binding fails below */
  g_assert_cmpfloat (fabs (m2lnL_first - m2lnL_ref), >, 1.0e-3);
  g_assert_cmpfloat (m2lnL_new, ==, m2lnL_ref);

  ncm_model_free (pop_new);
}

/*
 * The build into an object that writes a file against the build in memory, with sigma a
 * variable of the interpolants (_test_nc_data_cluster_wl_factor_shape_interp_free_sigma()):
 * the temporary records file is removed at the close and a records file left by an earlier
 * call is overwritten; the catalog that receives the object refers to the interpolants file,
 * with the record; the catalog written next to that file and read back refers to it too and
 * gives, row by row, interpolants whose tree equals the one built in memory, and the
 * -2 ln L of the catalog with the interpolants in memory.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_file (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmData *data     = NCM_DATA (test->dcwlf);
  GError *error     = NULL;
  gchar *dir        = g_dir_make_tmp ("nc_shape_interp_XXXXXX", &error);
  gchar *tables, *catalog, *rec_name;
  NcGalaxyWLObs *obs_mem, *obs_file;
  NcGalaxyWLObsShapeInterp *si;
  gdouble m2lnL, m2lnL_file;
  guint i;

  g_assert_no_error (error);
  tables   = g_build_filename (dir, "catalog.shape_interp.gvar", NULL);
  catalog  = g_build_filename (dir, "catalog.gvar", NULL);
  rec_name = g_strconcat (tables, ".records", NULL);

  _test_nc_data_cluster_wl_factor_shape_interp_free_sigma (test);
  obs_mem = NC_GALAXY_WL_OBS (ncm_serialize_dup_obj (ser, G_OBJECT (test->obs)));
  ncm_serialize_reset (ser, TRUE);

  /* A file left by an interrupted call is not read */
  g_assert_true (g_file_set_contents (rec_name, "leftover", -1, &error));
  g_assert_no_error (error);

  si = nc_galaxy_wl_obs_shape_interp_create_empty (tables, SHAPE_INTERP_NROWS, &error);
  g_assert_no_error (error);
  nc_data_cluster_wl_factor_build_shape_interp (test->dcwlf, test->mset, NULL, si);
  nc_galaxy_wl_obs_shape_interp_close (si, &error);
  g_assert_no_error (error);
  g_assert_false (g_file_test (rec_name, G_FILE_TEST_EXISTS));

  nc_galaxy_wl_obs_set_shape_interp (test->obs, si);
  g_assert_nonnull (nc_galaxy_wl_obs_peek_shape_interp_source (test->obs));
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si), ==, tables);
  nc_galaxy_wl_obs_shape_interp_free (si);

  ncm_serialize_to_binfile (ser, G_OBJECT (test->obs), catalog);
  ncm_serialize_reset (ser, TRUE);
  obs_file = NC_GALAXY_WL_OBS (ncm_serialize_from_binfile (ser, catalog));
  ncm_serialize_reset (ser, TRUE);
  g_assert_cmpuint (ncm_catalog_len (NCM_CATALOG (obs_file)), ==, SHAPE_INTERP_NROWS);
  g_assert_nonnull (nc_galaxy_wl_obs_peek_shape_interp_source (obs_file));
  g_object_get (obs_file, "shape-interp", &si, NULL);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si), ==, tables);
  nc_galaxy_wl_obs_shape_interp_free (si);

  _test_nc_data_cluster_wl_factor_shape_interp_build (test, NULL, obs_mem);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    NcGalaxyShapeInterp *gsi_file = nc_galaxy_wl_obs_peek_shape_interp (obs_file, i);
    NcGalaxyShapeInterp *gsi_mem  = nc_galaxy_wl_obs_peek_shape_interp (obs_mem, i);
    GVariant *tree_file, *tree_mem;

    g_assert_true (NC_IS_GALAXY_SHAPE_INTERP (gsi_file));
    g_assert_true (NC_IS_GALAXY_SHAPE_INTERP (gsi_mem));
    g_assert_cmpuint (nc_galaxy_shape_interp_get_n_pop (gsi_file), ==, 1);
    g_assert_cmpfloat (nc_galaxy_shape_interp_get_g_max (gsi_file), ==, nc_galaxy_shape_interp_get_g_max (gsi_mem));

    g_object_get (nc_galaxy_shape_interp_peek_tensor (gsi_file), "tree", &tree_file, NULL);
    g_object_get (nc_galaxy_shape_interp_peek_tensor (gsi_mem), "tree", &tree_mem, NULL);
    g_assert_true (g_variant_equal (tree_file, tree_mem));
    g_variant_unref (tree_file);
    g_variant_unref (tree_mem);
  }

  nc_data_cluster_wl_factor_data_prepare (test->dcwlf, test->mset);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL);
  g_assert_true (gsl_finite (m2lnL));

  nc_data_cluster_wl_factor_set_obs (test->dcwlf, obs_file);
  nc_data_cluster_wl_factor_data_prepare (test->dcwlf, test->mset);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_file);
  g_assert_cmpfloat (m2lnL_file, ==, m2lnL);

  g_assert_cmpint (g_remove (tables), ==, 0);
  g_assert_cmpint (g_remove (catalog), ==, 0);
  g_assert_cmpint (g_rmdir (dir), ==, 0);

  nc_galaxy_wl_obs_free (obs_file);
  nc_galaxy_wl_obs_free (obs_mem);
  ncm_serialize_free (ser);
  g_free (rec_name);
  g_free (catalog);
  g_free (tables);
  g_free (dir);
}

/*
 * nc_data_cluster_wl_factor_build_shape_interp() aborts, before it builds any interpolant,
 * when the shape factor is not a NcGalaxyShapeFactorSpectral, when the object that
 * receives the interpolants has another number of entries than the catalog has rows, and
 * when the range object gives a value that is not positive: the one of a
 * NcGalaxyShapeInterpRangeHalo for a row with m = -1 and c = 0.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_traps (void)
{
  g_test_trap_subprocess ("/nc/data_cluster_wl_factor/shape_interp/traps/shape_factor/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the shape factor NcGalaxyShapeFactorVarAdd is not a NcGalaxyShapeFactorSpectral.*");

  g_test_trap_subprocess ("/nc/data_cluster_wl_factor/shape_interp/traps/len/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the interpolants have 3 entries, the catalog 6 rows.*");

  g_test_trap_subprocess ("/nc/data_cluster_wl_factor/shape_interp/traps/range/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the range object gives the largest |g| * to row 2, it must be positive.*");
}

void
test_nc_data_cluster_wl_factor_shape_interp_shape_factor_subprocess (void)
{
  TestNcDataClusterWLFactorShapeInterp test;
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new (SHAPE_INTERP_NROWS);

  test_nc_data_cluster_wl_factor_shape_interp_new (&test, GINT_TO_POINTER (FALSE));
  nc_data_cluster_wl_factor_build_shape_interp (test.dcwlf, test.mset, NULL, si);
}

void
test_nc_data_cluster_wl_factor_shape_interp_len_subprocess (void)
{
  TestNcDataClusterWLFactorShapeInterp test;
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new (3);

  test_nc_data_cluster_wl_factor_shape_interp_new (&test, GINT_TO_POINTER (TRUE));
  nc_data_cluster_wl_factor_build_shape_interp (test.dcwlf, test.mset, NULL, si);
}

void
test_nc_data_cluster_wl_factor_shape_interp_range_subprocess (void)
{
  TestNcDataClusterWLFactorShapeInterp test;
  NcGalaxyWLObsShapeInterp *si     = nc_galaxy_wl_obs_shape_interp_new (SHAPE_INTERP_NROWS);
  NcGalaxyShapeInterpRangeHalo *rh = nc_galaxy_shape_interp_range_halo_new ();

  test_nc_data_cluster_wl_factor_shape_interp_new (&test, GINT_TO_POINTER (TRUE));
  ncm_catalog_set (NCM_CATALOG (test.obs), NC_GALAXY_SHAPE_FACTOR_COL_M, 2, -1.0, NULL);
  nc_data_cluster_wl_factor_set_obs (test.dcwlf, test.obs);
  nc_data_cluster_wl_factor_build_shape_interp (test.dcwlf, test.mset, NC_GALAXY_SHAPE_INTERP_RANGE (rh), si);
}

