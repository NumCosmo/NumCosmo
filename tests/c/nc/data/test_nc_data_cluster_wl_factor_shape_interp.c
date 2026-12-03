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
 * Tests of nc_data_cluster_wl_factor_write_shape_interp(): a catalog prepared with the
 * interpolants of a NcGalaxyShapeFactorSpectral gives, after a serialization round trip, the
 * -2 ln L of the dataset that prepared it, also with a free population parameter; another
 * shape factor aborts.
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
void test_nc_data_cluster_wl_factor_shape_interp_write (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_outer (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_outer_free_pop (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_outer_file (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
static void _test_nc_data_cluster_wl_factor_shape_interp_move_halo (TestNcDataClusterWLFactorShapeInterp *test);
static void _test_nc_data_cluster_wl_factor_shape_interp_outer (TestNcDataClusterWLFactorShapeInterp *test, const gdouble abstol);
void test_nc_data_cluster_wl_factor_shape_interp_shape_factor (void);
void test_nc_data_cluster_wl_factor_shape_interp_shape_factor_subprocess (void);
void test_nc_data_cluster_wl_factor_shape_interp_free_pop (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_new_pop (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_file (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_file_traps (void);
static void _test_nc_data_cluster_wl_factor_shape_interp_free_sigma (TestNcDataClusterWLFactorShapeInterp *test);
void test_nc_data_cluster_wl_factor_shape_interp_file_shape_factor_subprocess (void);
void test_nc_data_cluster_wl_factor_shape_interp_file_rows_subprocess (void);
void test_nc_data_cluster_wl_factor_shape_interp_file_create_subprocess (void);
void test_nc_data_cluster_wl_factor_shape_interp_outer_box (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_outer_box_topup (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_outer_box_mass (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_outer_box_file (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_outer_box_desc (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata);
void test_nc_data_cluster_wl_factor_shape_interp_outer_box_traps (void);
void test_nc_data_cluster_wl_factor_shape_interp_outer_box_unknown_subprocess (void);
void test_nc_data_cluster_wl_factor_shape_interp_outer_box_same_subprocess (void);
void test_nc_data_cluster_wl_factor_shape_interp_outer_box_empty_subprocess (void);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/write", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_write,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/outer", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_outer,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/outer/free_pop", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_outer_free_pop,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/outer/file", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_outer_file,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/shape_factor", &test_nc_data_cluster_wl_factor_shape_interp_shape_factor);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/shape_factor/subprocess",
                   &test_nc_data_cluster_wl_factor_shape_interp_shape_factor_subprocess);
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
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/file/traps", &test_nc_data_cluster_wl_factor_shape_interp_file_traps);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/file/shape_factor/subprocess",
                   &test_nc_data_cluster_wl_factor_shape_interp_file_shape_factor_subprocess);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/file/rows/subprocess",
                   &test_nc_data_cluster_wl_factor_shape_interp_file_rows_subprocess);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/file/create/subprocess",
                   &test_nc_data_cluster_wl_factor_shape_interp_file_create_subprocess);

  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/outer/box", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_outer_box,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/outer/box/topup", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_outer_box_topup,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/outer/box/mass", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_outer_box_mass,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/outer/box/file", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_outer_box_file,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add ("/nc/data_cluster_wl_factor/shape_interp/outer/box/desc", TestNcDataClusterWLFactorShapeInterp, GINT_TO_POINTER (TRUE),
              &test_nc_data_cluster_wl_factor_shape_interp_new,
              &test_nc_data_cluster_wl_factor_shape_interp_outer_box_desc,
              &test_nc_data_cluster_wl_factor_shape_interp_free);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/outer/box/traps", &test_nc_data_cluster_wl_factor_shape_interp_outer_box_traps);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/outer/box/unknown/subprocess",
                   &test_nc_data_cluster_wl_factor_shape_interp_outer_box_unknown_subprocess);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/outer/box/same/subprocess",
                   &test_nc_data_cluster_wl_factor_shape_interp_outer_box_same_subprocess);
  g_test_add_func ("/nc/data_cluster_wl_factor/shape_interp/outer/box/empty/subprocess",
                   &test_nc_data_cluster_wl_factor_shape_interp_outer_box_empty_subprocess);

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
 * A dataset of SHAPE_INTERP_NROWS generated galaxies around a halo at SHAPE_INTERP_Z_CL,
 * with a NcGalaxyShapeFactorSpectral using its interpolants when pdata is TRUE and a
 * NcGalaxyShapeFactorVarAdd otherwise.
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
 * The interpolants written into the catalog of the dataset leave its columns unchanged, and the
 * catalog read back from its serialization gives the same -2 ln L.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_write (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmData *data     = NCM_DATA (test->dcwlf);
  const guint64 key = ncm_catalog_get_key (NCM_CATALOG (test->obs));
  NcGalaxyWLObs *obs_dup;
  GVariant *obs_ser;
  gdouble m2lnL, m2lnL_dup;
  guint i;

  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, test->obs);
  g_assert_cmpuint (ncm_catalog_get_key (NCM_CATALOG (test->obs)), ==, key);
  g_assert_nonnull (nc_galaxy_wl_obs_peek_shape_interp_source (test->obs));

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
    g_assert_true (NCM_IS_SPECTRAL_TENSOR (nc_galaxy_wl_obs_peek_shape_interp (test->obs, i)));

  ncm_data_m2lnL_val (data, test->mset, &m2lnL);
  g_assert_true (gsl_finite (m2lnL));

  obs_ser = ncm_serialize_to_variant (ser, G_OBJECT (test->obs));
  ncm_serialize_reset (ser, FALSE);
  obs_dup = NC_GALAXY_WL_OBS (ncm_serialize_from_variant (ser, obs_ser));

  nc_data_cluster_wl_factor_set_obs (test->dcwlf, obs_dup);
  nc_data_cluster_wl_factor_data_prepare (test->dcwlf, test->mset);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_dup);
  g_assert_cmpfloat (m2lnL_dup, ==, m2lnL);

  g_variant_unref (obs_ser);
  nc_galaxy_wl_obs_free (obs_dup);
  ncm_serialize_free (ser);
}

/*
 * The outer interpolants: with the halo at log10MDelta 16 and its center 2e-3 degrees from the
 * first galaxy (the cut is applied only by resample()), shears of the galaxies
 * close to the center take the integral. nc_data_cluster_wl_factor_build_shape_interp_outer()
 * after that evaluation builds outer interpolants for them and writes them into the catalog;
 * -2 ln L changes by at most 2 times the number of galaxies times interp-abstol, a second
 * evaluation and a second call build nothing more, and the catalog read back from its
 * serialization, outer interpolants included, gives the same -2 ln L.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_outer (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  _test_nc_data_cluster_wl_factor_shape_interp_outer (test, 1.0e-5);
}

/*
 * The same with sigma a variable of the interpolants (_test_nc_data_cluster_wl_factor_shape_interp_free_sigma()),
 * at interp-abstol SHAPE_INTERP_POP_ABSTOL: the outer interpolants have sigma as a third variable.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_outer_free_pop (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  _test_nc_data_cluster_wl_factor_shape_interp_free_sigma (test);
  _test_nc_data_cluster_wl_factor_shape_interp_outer (test, SHAPE_INTERP_POP_ABSTOL);
}

/* The halo at log10MDelta 16 and its center 2e-3 degrees from the first galaxy */
static void
_test_nc_data_cluster_wl_factor_shape_interp_move_halo (TestNcDataClusterWLFactorShapeInterp *test)
{
  NcHaloDensityProfile *dp = NC_HALO_DENSITY_PROFILE (ncm_mset_peek (test->mset, nc_halo_density_profile_id ()));

  ncm_model_param_set_by_name (NCM_MODEL (nc_halo_density_profile_peek_mass_summary (dp)), "log10MDelta", 16.0, NULL);
  ncm_mset_param_set (test->mset, nc_halo_position_id (), NC_HALO_POSITION_RA,
                      ncm_catalog_get (NCM_CATALOG (test->obs), NC_GALAXY_POSITION_FACTOR_COL_RA, 0, NULL));
  ncm_mset_param_set (test->mset, nc_halo_position_id (), NC_HALO_POSITION_DEC,
                      ncm_catalog_get (NCM_CATALOG (test->obs), NC_GALAXY_POSITION_FACTOR_COL_DEC, 0, NULL) + 2.0e-3);
}

/*
 * The outer interpolants of a catalog whose interpolants are in a file
 * (nc_data_cluster_wl_factor_write_shape_interp_file()): without update_file the file stays as
 * it is and the catalog holds its interpolants in memory; with it, after the evaluation that selects the
 * galaxies, nc_data_cluster_wl_factor_build_shape_interp_outer() writes them into the file,
 * which the catalog still refers to, leaving no other file; -2 ln L changes by at most 2
 * times the number of galaxies times interp-abstol; and the catalog read back from its file,
 * whose interpolants are then read from the file, has the same outer interpolants and gives
 * the same -2 ln L.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_outer_file (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmData *data     = NCM_DATA (test->dcwlf);
  GError *error     = NULL;
  gchar *dir        = g_dir_make_tmp ("nc_shape_interp_XXXXXX", &error);
  gchar *tables, *catalog;
  NcGalaxyWLObs *obs_file;
  NcGalaxyWLObsShapeInterp *si;
  gdouble m2lnL_0, m2lnL_1, m2lnL_file;
  guint n_built, i;

  g_assert_no_error (error);
  tables  = g_build_filename (dir, "catalog.shape_interp.gvar", NULL);
  catalog = g_build_filename (dir, "catalog.gvar", NULL);

  nc_data_cluster_wl_factor_write_shape_interp_file (test->dcwlf, test->mset, test->obs, tables);
  nc_data_cluster_wl_factor_set_obs (test->dcwlf, test->obs);
  _test_nc_data_cluster_wl_factor_shape_interp_move_halo (test);

  ncm_data_m2lnL_val (data, test->mset, &m2lnL_0);
  g_assert_true (gsl_finite (m2lnL_0));

  /* Without update_file the file stays as it is, and the catalog holds the interpolants in memory */
  {
    NcGalaxyWLObs *obs_mem = NC_GALAXY_WL_OBS (ncm_serialize_dup_obj (ser, G_OBJECT (test->obs)));
    gchar *before, *after;
    gsize len_before, len_after;
    gdouble m2lnL_mem;

    ncm_serialize_reset (ser, TRUE);
    nc_data_cluster_wl_factor_set_obs (test->dcwlf, obs_mem);
    ncm_data_m2lnL_val (data, test->mset, &m2lnL_mem);
    g_assert_cmpfloat (m2lnL_mem, ==, m2lnL_0);

    g_assert_true (g_file_get_contents (tables, &before, &len_before, NULL));
    g_assert_cmpuint (nc_data_cluster_wl_factor_build_shape_interp_outer (test->dcwlf, test->mset, 0.99, FALSE), >, 0);
    g_assert_true (g_file_get_contents (tables, &after, &len_after, NULL));
    g_assert_cmpuint (len_before, ==, len_after);
    g_assert_cmpint (memcmp (before, after, len_before), ==, 0);

    g_object_get (obs_mem, "shape-interp", &si, NULL);
    g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_filename (si));
    nc_galaxy_wl_obs_shape_interp_free (si);

    g_free (before);
    g_free (after);
    nc_data_cluster_wl_factor_set_obs (test->dcwlf, test->obs);
    nc_galaxy_wl_obs_free (obs_mem);
  }

  ncm_data_m2lnL_val (data, test->mset, &m2lnL_0);
  n_built = nc_data_cluster_wl_factor_build_shape_interp_outer (test->dcwlf, test->mset, 0.99, TRUE);
  g_assert_cmpuint (n_built, >, 0);
  {
    GDir *d = g_dir_open (dir, 0, &error);
    const gchar *name;
    guint n_entries = 0;

    g_assert_no_error (error);

    while ((name = g_dir_read_name (d)) != NULL)
    {
      g_assert_cmpstr (name, ==, "catalog.shape_interp.gvar");
      n_entries++;
    }

    g_assert_cmpuint (n_entries, ==, 1);
    g_dir_close (d);
  }

  g_object_get (test->obs, "shape-interp", &si, NULL);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si), ==, tables);
  nc_galaxy_wl_obs_shape_interp_free (si);

  ncm_data_m2lnL_val (data, test->mset, &m2lnL_1);
  g_assert_cmpfloat (fabs (m2lnL_1 - m2lnL_0), <=, 2.0 * SHAPE_INTERP_NROWS * 1.0e-5);

  ncm_serialize_to_binfile (ser, G_OBJECT (test->obs), catalog);
  ncm_serialize_reset (ser, TRUE);
  obs_file = NC_GALAXY_WL_OBS (ncm_serialize_from_binfile (ser, catalog));
  ncm_serialize_reset (ser, TRUE);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    NcmSpectralTensor *st_file = nc_galaxy_wl_obs_peek_shape_interp_outer (obs_file, i);
    NcmSpectralTensor *st_obs  = nc_galaxy_wl_obs_peek_shape_interp_outer (test->obs, i);

    g_assert_true ((st_file != NULL) == (st_obs != NULL));

    if (st_file != NULL)
    {
      GVariant *tree_file, *tree_obs;

      g_object_get (st_file, "tree", &tree_file, NULL);
      g_object_get (st_obs, "tree", &tree_obs, NULL);
      g_assert_true (g_variant_equal (tree_file, tree_obs));
      g_variant_unref (tree_file);
      g_variant_unref (tree_obs);
    }
  }

  nc_data_cluster_wl_factor_set_obs (test->dcwlf, obs_file);
  nc_data_cluster_wl_factor_data_prepare (test->dcwlf, test->mset);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_file);
  g_assert_cmpfloat (m2lnL_file, ==, m2lnL_1);

  g_assert_cmpint (g_remove (tables), ==, 0);
  g_assert_cmpint (g_remove (catalog), ==, 0);
  g_assert_cmpint (g_rmdir (dir), ==, 0);

  nc_galaxy_wl_obs_free (obs_file);
  ncm_serialize_free (ser);
  g_free (catalog);
  g_free (tables);
  g_free (dir);
}

static void
_test_nc_data_cluster_wl_factor_shape_interp_outer (TestNcDataClusterWLFactorShapeInterp *test, const gdouble abstol)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmData *data     = NCM_DATA (test->dcwlf);
  NcGalaxyWLObs *obs_dup;
  GVariant *obs_ser;
  gdouble m2lnL_0, m2lnL_1, m2lnL_dup;
  guint n_built, n_outer = 0;
  guint i;

  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, test->obs);
  _test_nc_data_cluster_wl_factor_shape_interp_move_halo (test);

  ncm_data_m2lnL_val (data, test->mset, &m2lnL_0);
  g_assert_true (gsl_finite (m2lnL_0));

  n_built = nc_data_cluster_wl_factor_build_shape_interp_outer (test->dcwlf, test->mset, 0.99, TRUE);
  g_test_message ("outer interpolants built: %u", n_built);
  g_assert_cmpuint (n_built, >, 0);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    NcmSpectralTensor *st_outer = nc_galaxy_wl_obs_peek_shape_interp_outer (test->obs, i);

    if (st_outer != NULL)
    {
      g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (st_outer), ==, ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_peek_shape_interp (test->obs, i)));
      n_outer++;
    }
  }

  g_assert_cmpuint (n_outer, ==, n_built);

  ncm_data_m2lnL_val (data, test->mset, &m2lnL_1);
  g_test_message ("-2lnL %.15g, before the outer interpolants %.15g, difference %.3e", m2lnL_1, m2lnL_0, m2lnL_1 - m2lnL_0);
  g_assert_cmpfloat (fabs (m2lnL_1 - m2lnL_0), <=, 2.0 * SHAPE_INTERP_NROWS * abstol);
  g_assert_cmpuint (nc_data_cluster_wl_factor_build_shape_interp_outer (test->dcwlf, test->mset, 0.99, TRUE), ==, 0);

  obs_ser = ncm_serialize_to_variant (ser, G_OBJECT (test->obs));
  ncm_serialize_reset (ser, FALSE);
  obs_dup = NC_GALAXY_WL_OBS (ncm_serialize_from_variant (ser, obs_ser));

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
    g_assert_true ((nc_galaxy_wl_obs_peek_shape_interp_outer (obs_dup, i) != NULL) == (nc_galaxy_wl_obs_peek_shape_interp_outer (test->obs, i) != NULL));

  nc_data_cluster_wl_factor_set_obs (test->dcwlf, obs_dup);
  nc_data_cluster_wl_factor_data_prepare (test->dcwlf, test->mset);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_dup);
  g_assert_cmpfloat (m2lnL_dup, ==, m2lnL_1);

  g_variant_unref (obs_ser);
  nc_galaxy_wl_obs_free (obs_dup);
  ncm_serialize_free (ser);
}

/* A shape factor other than NcGalaxyShapeFactorSpectral aborts */
void
test_nc_data_cluster_wl_factor_shape_interp_shape_factor (void)
{
  g_test_trap_subprocess ("/nc/data_cluster_wl_factor/shape_interp/shape_factor/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the shape factor NcGalaxyShapeFactorVarAdd is not a NcGalaxyShapeFactorSpectral.*");
}

void
test_nc_data_cluster_wl_factor_shape_interp_shape_factor_subprocess (void)
{
  TestNcDataClusterWLFactorShapeInterp test;

  test_nc_data_cluster_wl_factor_shape_interp_new (&test, GINT_TO_POINTER (FALSE));
  nc_data_cluster_wl_factor_write_shape_interp (test.dcwlf, test.mset, test.obs);
}

/*
 * With sigma a variable (_test_nc_data_cluster_wl_factor_shape_interp_free_sigma()), the
 * interpolants written into the catalog have sigma as a third variable, and -2 ln L of the
 * dataset at sigma 0.25 and 0.29 agrees with the one of the same catalog without interpolants
 * (the integrals) within 2 times the number of galaxies times interp-abstol, the bound of the
 * change of each galaxy's ln P.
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

  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, test->obs);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
    g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_peek_shape_interp (test->obs, i)), ==, 3);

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
  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, test->obs);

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
 * nc_data_cluster_wl_factor_write_shape_interp_file() against
 * nc_data_cluster_wl_factor_write_shape_interp(), with sigma a variable of the interpolants
 * (_test_nc_data_cluster_wl_factor_shape_interp_free_sigma()): the temporary records file is
 * removed and a records file left by an earlier call is overwritten; the catalog given to the
 * call refers to the interpolants file, with the record; the catalog written next to that
 * file and read back refers to it too and gives, row by row, interpolants whose tree equals
 * the one built in memory, and the -2 ln L of the catalog prepared in memory.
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

  nc_data_cluster_wl_factor_write_shape_interp_file (test->dcwlf, test->mset, test->obs, tables);
  g_assert_false (g_file_test (rec_name, G_FILE_TEST_EXISTS));
  g_assert_nonnull (nc_galaxy_wl_obs_peek_shape_interp_source (test->obs));
  g_object_get (test->obs, "shape-interp", &si, NULL);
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

  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, obs_mem);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    NcmSpectralTensor *st_file = nc_galaxy_wl_obs_peek_shape_interp (obs_file, i);
    NcmSpectralTensor *st_mem  = nc_galaxy_wl_obs_peek_shape_interp (obs_mem, i);
    GVariant *tree_file, *tree_mem;

    g_assert_true (NCM_IS_SPECTRAL_TENSOR (st_file));
    g_assert_true (NCM_IS_SPECTRAL_TENSOR (st_mem));
    g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (st_file), ==, 3);

    g_object_get (st_file, "tree", &tree_file, NULL);
    g_object_get (st_mem, "tree", &tree_mem, NULL);
    g_assert_true (g_variant_equal (tree_file, tree_mem));
    g_variant_unref (tree_file);
    g_variant_unref (tree_mem);
  }

  nc_data_cluster_wl_factor_set_obs (test->dcwlf, obs_mem);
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
 * nc_data_cluster_wl_factor_write_shape_interp_file() aborts, before it builds any
 * interpolant, when the shape factor is not a NcGalaxyShapeFactorSpectral, when the catalog
 * has another number of rows than the dataset, and when the records file cannot be created.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_file_traps (void)
{
  g_test_trap_subprocess ("/nc/data_cluster_wl_factor/shape_interp/file/shape_factor/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the shape factor NcGalaxyShapeFactorVarAdd is not a NcGalaxyShapeFactorSpectral.*");

  g_test_trap_subprocess ("/nc/data_cluster_wl_factor/shape_interp/file/rows/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*the catalog has 3 rows, the dataset 6 galaxies.*");

  g_test_trap_subprocess ("/nc/data_cluster_wl_factor/shape_interp/file/create/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*cannot create *catalog.gvar.records*");
}

void
test_nc_data_cluster_wl_factor_shape_interp_file_shape_factor_subprocess (void)
{
  TestNcDataClusterWLFactorShapeInterp test;

  test_nc_data_cluster_wl_factor_shape_interp_new (&test, GINT_TO_POINTER (FALSE));
  nc_data_cluster_wl_factor_write_shape_interp_file (test.dcwlf, test.mset, test.obs, "catalog.gvar");
}

void
test_nc_data_cluster_wl_factor_shape_interp_file_rows_subprocess (void)
{
  TestNcDataClusterWLFactorShapeInterp test;
  NcGalaxyWLObs *obs;

  test_nc_data_cluster_wl_factor_shape_interp_new (&test, GINT_TO_POINTER (TRUE));
  obs = nc_galaxy_wl_obs_new (nc_galaxy_wl_obs_get_ellip_conv (test.obs), nc_galaxy_wl_obs_get_coord (test.obs), 3,
                              ncm_catalog_peek_columns (NCM_CATALOG (test.obs)), test_double_cols, g_strv_length (ncm_catalog_peek_columns (NCM_CATALOG (test.obs))));
  nc_data_cluster_wl_factor_write_shape_interp_file (test.dcwlf, test.mset, obs, "catalog.gvar");
}

void
test_nc_data_cluster_wl_factor_shape_interp_file_create_subprocess (void)
{
  TestNcDataClusterWLFactorShapeInterp test;
  gchar *filename = g_build_filename (g_get_tmp_dir (), "nc_shape_interp_no_such_directory", "catalog.gvar", NULL);

  test_nc_data_cluster_wl_factor_shape_interp_new (&test, GINT_TO_POINTER (TRUE));
  nc_data_cluster_wl_factor_write_shape_interp_file (test.dcwlf, test.mset, test.obs, filename);
}

#define OUTER_BOX_RA (1.0e-3)
#define OUTER_BOX_M_LO (15.5)
#define OUTER_BOX_M_HI (16.0)

void _test_outer_box_assert_tree_equal (NcmSpectralTensor *st_a, NcmSpectralTensor *st_b);

/*
 * The center and the mass free: the center over the area of the galaxies, [-0.2, 0.2] degrees,
 * and log10MDelta in [13, 16.2]
 */
static void
_test_outer_box_free_halo (TestNcDataClusterWLFactorShapeInterp *test)
{
  NcHaloDensityProfile *dp = NC_HALO_DENSITY_PROFILE (ncm_mset_peek (test->mset, nc_halo_density_profile_id ()));
  NcmModel *hms            = NCM_MODEL (nc_halo_density_profile_peek_mass_summary (dp));
  NcmModel *hp             = ncm_mset_peek (test->mset, nc_halo_position_id ());

  ncm_model_param_set_lower_bound (hp, NC_HALO_POSITION_RA, -0.2);
  ncm_model_param_set_upper_bound (hp, NC_HALO_POSITION_RA, 0.2);
  ncm_model_param_set_lower_bound (hp, NC_HALO_POSITION_DEC, -0.2);
  ncm_model_param_set_upper_bound (hp, NC_HALO_POSITION_DEC, 0.2);
  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_RA, NCM_PARAM_TYPE_FREE);
  ncm_model_param_set_ftype (hp, NC_HALO_POSITION_DEC, NCM_PARAM_TYPE_FREE);

  ncm_model_param_set_lower_bound (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, 13.0);
  ncm_model_param_set_upper_bound (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, 16.2);
  ncm_model_param_set_ftype (hms, NC_HALO_CM_PARAM_LOG10M_DELTA, NCM_PARAM_TYPE_FREE);

  ncm_mset_prepare_fparam_map (test->mset);
}

static void
_test_outer_box_gvalue_free (gpointer data)
{
  GValue *value = data;

  g_value_unset (value);
  g_free (value);
}

static GHashTable *
_test_outer_box_desc_new (void)
{
  return g_hash_table_new_full (g_str_hash, g_str_equal, NULL, _test_outer_box_gvalue_free);
}

static void
_test_outer_box_desc_add (GHashTable *desc, const gchar *key, const gdouble val)
{
  GValue *value = g_new0 (GValue, 1);

  g_value_init (value, G_TYPE_DOUBLE);
  g_value_set_double (value, val);
  g_hash_table_insert (desc, (gpointer) key, value);
}

static void
_test_outer_box_set (NcDataClusterWLFactor *dcwlf, const gchar *param, const gdouble lo, const gdouble hi)
{
  GHashTable *desc = _test_outer_box_desc_new ();
  GError *error    = NULL;

  _test_outer_box_desc_add (desc, "lower-bound", lo);
  _test_outer_box_desc_add (desc, "upper-bound", hi);
  nc_data_cluster_wl_factor_outer_box_set_desc (dcwlf, param, desc, &error);
  g_assert_no_error (error);
  g_hash_table_unref (desc);
}

/* The center of the box: 2e-3 degrees from the first galaxy, as in _test_nc_data_cluster_wl_factor_shape_interp_move_halo() */
static void
_test_outer_box_center (TestNcDataClusterWLFactorShapeInterp *test, gdouble *ra_c, gdouble *dec_c)
{
  *ra_c  = ncm_catalog_get (NCM_CATALOG (test->obs), NC_GALAXY_POSITION_FACTOR_COL_RA, 0, NULL);
  *dec_c = ncm_catalog_get (NCM_CATALOG (test->obs), NC_GALAXY_POSITION_FACTOR_COL_DEC, 0, NULL) + 2.0e-3;
}

/*
 * The box: the center within OUTER_BOX_RA of _test_outer_box_center(), log10MDelta in
 * [OUTER_BOX_M_LO, OUTER_BOX_M_HI], by its full name
 */
static void
_test_outer_box_set_box (TestNcDataClusterWLFactorShapeInterp *test)
{
  gchar *m_name = NULL;
  gdouble ra_c, dec_c;
  guint i;

  _test_outer_box_center (test, &ra_c, &dec_c);

  for (i = 0; i < ncm_mset_fparams_len (test->mset); i++)
    if (g_strcmp0 (ncm_mset_fparam_name (test->mset, i), "log10MDelta") == 0)
      m_name = g_strdup (ncm_mset_fparam_full_name (test->mset, i));

  g_assert_nonnull (m_name);
  g_assert_cmpstr (m_name, !=, "log10MDelta");

  _test_outer_box_set (test->dcwlf, "ra", ra_c - OUTER_BOX_RA, ra_c + OUTER_BOX_RA);
  _test_outer_box_set (test->dcwlf, "dec", dec_c - OUTER_BOX_RA, dec_c + OUTER_BOX_RA);
  _test_outer_box_set (test->dcwlf, m_name, OUTER_BOX_M_LO, OUTER_BOX_M_HI);
  nc_data_cluster_wl_factor_set_outer_mode (test->dcwlf, NC_DATA_CLUSTER_WL_OUTER_MODE_BOX);

  g_free (m_name);
}

/* The halo at (ra, dec) from the center of the box, with log10MDelta log10M */
static void
_test_outer_box_set_point (TestNcDataClusterWLFactorShapeInterp *test, const gdouble ra, const gdouble dec, const gdouble log10M)
{
  NcHaloDensityProfile *dp = NC_HALO_DENSITY_PROFILE (ncm_mset_peek (test->mset, nc_halo_density_profile_id ()));
  gdouble ra_c, dec_c;

  _test_outer_box_center (test, &ra_c, &dec_c);
  ncm_model_param_set (NCM_MODEL (nc_halo_density_profile_peek_mass_summary (dp)), NC_HALO_CM_PARAM_LOG10M_DELTA, log10M);
  ncm_mset_param_set (test->mset, nc_halo_position_id (), NC_HALO_POSITION_RA, ra_c + ra);
  ncm_mset_param_set (test->mset, nc_halo_position_id (), NC_HALO_POSITION_DEC, dec_c + dec);
}

/*
 * NC_DATA_CLUSTER_WL_OUTER_MODE_BOX in nc_data_cluster_wl_factor_write_shape_interp(): with the
 * center free over the galaxies and the mass up to 16.2, the box (the center within 1e-3
 * degrees of a point 2e-3 degrees from the first galaxy, log10MDelta in [15.5, 16]) gives
 * outer interpolants to some galaxies, written into the
 * catalog, and leaves the bounds of the fit as they were. At the corners, the midpoints of the
 * edges of the center box at the largest mass (one is the point closest to the first galaxy)
 * and the center of the box no shear takes the integral below outer-t-max: an evaluation of
 * the recorder there builds nothing (nc_data_cluster_wl_factor_build_shape_interp_outer()).
 * Inside the box -2 ln L is that of NC_DATA_CLUSTER_WL_OUTER_MODE_NONE, whose shears take the
 * integral, within 2 times the number of galaxies times interp-outer-abstol; NONE builds no
 * outer interpolant, and its interpolants are those of BOX: the pass over the box leaves the
 * bound of the fit to the interpolants.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_outer_box (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmData *data = NCM_DATA (test->dcwlf);
  NcmModel *hp  = ncm_mset_peek (test->mset, nc_halo_position_id ());
  NcGalaxyShapeFactorSpectral *gsfs;
  NcmSpectralTensor *st_box[SHAPE_INTERP_NROWS];
  gdouble m2lnL_box, m2lnL_none, outer_abstol;
  guint n_built, n_outer = 0;
  guint i, c;

  g_object_get (test->dcwlf, "shape-factor", &gsfs, NULL);
  outer_abstol = nc_galaxy_shape_factor_spectral_get_interp_outer_abstol (gsfs);
  nc_galaxy_shape_factor_spectral_free (gsfs);

  _test_outer_box_free_halo (test);
  _test_outer_box_set_box (test);

  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, test->obs);
  n_built = nc_data_cluster_wl_factor_get_outer_built (test->dcwlf);
  g_test_message ("outer interpolants built: %u", n_built);
  g_assert_cmpuint (n_built, >, 0);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    if (nc_galaxy_wl_obs_peek_shape_interp_outer (test->obs, i) != NULL)
      n_outer++;

    st_box[i] = ncm_spectral_tensor_ref (nc_galaxy_wl_obs_peek_shape_interp (test->obs, i));
  }

  g_assert_cmpuint (n_outer, ==, n_built);
  g_assert_cmpfloat (ncm_model_param_get_lower_bound (hp, NC_HALO_POSITION_RA), ==, -0.2);
  g_assert_cmpfloat (ncm_model_param_get_upper_bound (hp, NC_HALO_POSITION_DEC), ==, 0.2);

  for (c = 0; c < 13; c++)
  {
    const gdouble edge[4][2] = {
      {
        0.0, -OUTER_BOX_RA
      }, {
        0.0, OUTER_BOX_RA
      }, {
        -OUTER_BOX_RA, 0.0
      }, {
        OUTER_BOX_RA, 0.0
      }
    };
    gdouble m2lnL;

    if (c < 8)
      _test_outer_box_set_point (test, (c & 1) ? OUTER_BOX_RA : -OUTER_BOX_RA, (c & 2) ? OUTER_BOX_RA : -OUTER_BOX_RA,
                                 (c & 4) ? OUTER_BOX_M_HI : OUTER_BOX_M_LO);
    else if (c < 12)
      _test_outer_box_set_point (test, edge[c - 8][0], edge[c - 8][1], OUTER_BOX_M_HI);
    else
      _test_outer_box_set_point (test, 0.0, 0.0, 0.5 * (OUTER_BOX_M_LO + OUTER_BOX_M_HI));

    ncm_data_m2lnL_val (data, test->mset, &m2lnL);
    g_assert_true (gsl_finite (m2lnL));
  }

  g_assert_cmpuint (nc_data_cluster_wl_factor_build_shape_interp_outer (test->dcwlf, test->mset, nc_data_cluster_wl_factor_get_outer_t_max (test->dcwlf), FALSE), ==, 0);

  _test_outer_box_set_point (test, 0.5e-3, -0.7e-3, 15.9);
  ncm_data_m2lnL_val (data, test->mset, &m2lnL_box);

  nc_data_cluster_wl_factor_set_outer_mode (test->dcwlf, NC_DATA_CLUSTER_WL_OUTER_MODE_NONE);
  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, test->obs);
  g_assert_cmpuint (nc_data_cluster_wl_factor_get_outer_built (test->dcwlf), ==, 0);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    g_assert_null (nc_galaxy_wl_obs_peek_shape_interp_outer (test->obs, i));
    _test_outer_box_assert_tree_equal (st_box[i], nc_galaxy_wl_obs_peek_shape_interp (test->obs, i));
    ncm_spectral_tensor_free (st_box[i]);
  }

  ncm_data_m2lnL_val (data, test->mset, &m2lnL_none);
  g_test_message ("-2lnL box %.15g, none %.15g, difference %.3e", m2lnL_box, m2lnL_none, m2lnL_box - m2lnL_none);
  g_assert_cmpfloat (fabs (m2lnL_box - m2lnL_none), <=, 2.0 * SHAPE_INTERP_NROWS * outer_abstol);
}

/*
 * nc_data_cluster_wl_factor_build_shape_interp_outer_box() after a write without outer
 * interpolants (outer-mode NONE) builds those of the writer with BOX, leaving the
 * interpolants as they are, and a second call builds nothing.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_outer_box_topup (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser      = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObs *obs_box = NC_GALAXY_WL_OBS (ncm_serialize_dup_obj (ser, G_OBJECT (test->obs)));
  NcmSpectralTensor *st_in[SHAPE_INTERP_NROWS];
  guint n_box, n_topup, i;

  _test_outer_box_free_halo (test);
  _test_outer_box_set_box (test);

  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, obs_box);
  n_box = nc_data_cluster_wl_factor_get_outer_built (test->dcwlf);
  g_assert_cmpuint (n_box, >, 0);

  nc_data_cluster_wl_factor_set_outer_mode (test->dcwlf, NC_DATA_CLUSTER_WL_OUTER_MODE_NONE);
  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, test->obs);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
    st_in[i] = nc_galaxy_wl_obs_peek_shape_interp (test->obs, i);

  n_topup = nc_data_cluster_wl_factor_build_shape_interp_outer_box (test->dcwlf, test->mset, FALSE);
  g_assert_cmpuint (n_topup, ==, n_box);
  g_assert_cmpuint (nc_data_cluster_wl_factor_get_outer_built (test->dcwlf), ==, n_box);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    g_assert_true (nc_galaxy_wl_obs_peek_shape_interp (test->obs, i) == st_in[i]);
    _test_outer_box_assert_tree_equal (nc_galaxy_wl_obs_peek_shape_interp (obs_box, i), nc_galaxy_wl_obs_peek_shape_interp (test->obs, i));
    _test_outer_box_assert_tree_equal (nc_galaxy_wl_obs_peek_shape_interp_outer (obs_box, i), nc_galaxy_wl_obs_peek_shape_interp_outer (test->obs, i));
  }

  g_assert_cmpuint (nc_data_cluster_wl_factor_build_shape_interp_outer_box (test->dcwlf, test->mset, FALSE), ==, 0);

  nc_galaxy_wl_obs_free (obs_box);
  ncm_serialize_free (ser);
}

/*
 * The mass limit of the box reaches the profile: with the same center box, log10MDelta at
 * most 13.2 builds fewer outer interpolants than at most OUTER_BOX_M_HI, and the short and
 * the full name of the parameter give the same count.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_outer_box_mass (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  gchar *m_full = NULL;
  guint n_hi, n_lo_short, n_lo_full;
  gdouble ra_c, dec_c;
  guint i;

  _test_outer_box_free_halo (test);
  _test_outer_box_set_box (test);
  _test_outer_box_center (test, &ra_c, &dec_c);

  for (i = 0; i < ncm_mset_fparams_len (test->mset); i++)
    if (g_strcmp0 (ncm_mset_fparam_name (test->mset, i), "log10MDelta") == 0)
      m_full = g_strdup (ncm_mset_fparam_full_name (test->mset, i));

  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, test->obs);
  n_hi = nc_data_cluster_wl_factor_get_outer_built (test->dcwlf);

  nc_data_cluster_wl_factor_outer_box_clear (test->dcwlf);
  _test_outer_box_set (test->dcwlf, "ra", ra_c - OUTER_BOX_RA, ra_c + OUTER_BOX_RA);
  _test_outer_box_set (test->dcwlf, "dec", dec_c - OUTER_BOX_RA, dec_c + OUTER_BOX_RA);
  _test_outer_box_set (test->dcwlf, "log10MDelta", 13.0, 13.2);
  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, test->obs);
  n_lo_short = nc_data_cluster_wl_factor_get_outer_built (test->dcwlf);

  nc_data_cluster_wl_factor_outer_box_clear (test->dcwlf);
  _test_outer_box_set (test->dcwlf, "ra", ra_c - OUTER_BOX_RA, ra_c + OUTER_BOX_RA);
  _test_outer_box_set (test->dcwlf, "dec", dec_c - OUTER_BOX_RA, dec_c + OUTER_BOX_RA);
  _test_outer_box_set (test->dcwlf, m_full, 13.0, 13.2);
  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, test->obs);
  n_lo_full = nc_data_cluster_wl_factor_get_outer_built (test->dcwlf);

  g_test_message ("outer interpolants: log10MDelta <= %g: %u; <= 13.2: %u (short name), %u (%s)", OUTER_BOX_M_HI, n_hi, n_lo_short, n_lo_full, m_full);
  g_assert_cmpuint (n_lo_short, <, n_hi);
  g_assert_cmpuint (n_lo_full, ==, n_lo_short);

  g_free (m_full);
}

void
_test_outer_box_assert_tree_equal (NcmSpectralTensor *st_a, NcmSpectralTensor *st_b)
{
  g_assert_true ((st_a != NULL) == (st_b != NULL));

  if (st_a != NULL)
  {
    GVariant *tree_a, *tree_b;

    g_object_get (st_a, "tree", &tree_a, NULL);
    g_object_get (st_b, "tree", &tree_b, NULL);
    g_assert_true (g_variant_equal (tree_a, tree_b));
    g_variant_unref (tree_a);
    g_variant_unref (tree_b);
  }
}

/*
 * NC_DATA_CLUSTER_WL_OUTER_MODE_BOX in nc_data_cluster_wl_factor_write_shape_interp_file()
 * builds the same outer interpolants as nc_data_cluster_wl_factor_write_shape_interp(), and
 * the file holds them with the interpolants.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_outer_box_file (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser      = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObs *obs_mem = NC_GALAXY_WL_OBS (ncm_serialize_dup_obj (ser, G_OBJECT (test->obs)));
  GError *error          = NULL;
  gchar *dir             = g_dir_make_tmp ("nc_shape_interp_XXXXXX", &error);
  gchar *tables;
  guint n_mem, n_file, i;

  g_assert_no_error (error);
  tables = g_build_filename (dir, "catalog.shape_interp.gvar", NULL);

  _test_outer_box_free_halo (test);
  _test_outer_box_set_box (test);

  nc_data_cluster_wl_factor_write_shape_interp (test->dcwlf, test->mset, obs_mem);
  n_mem = nc_data_cluster_wl_factor_get_outer_built (test->dcwlf);
  g_assert_cmpuint (n_mem, >, 0);

  nc_data_cluster_wl_factor_write_shape_interp_file (test->dcwlf, test->mset, test->obs, tables);
  n_file = nc_data_cluster_wl_factor_get_outer_built (test->dcwlf);
  g_assert_cmpuint (n_file, ==, n_mem);

  for (i = 0; i < SHAPE_INTERP_NROWS; i++)
  {
    _test_outer_box_assert_tree_equal (nc_galaxy_wl_obs_peek_shape_interp (obs_mem, i), nc_galaxy_wl_obs_peek_shape_interp (test->obs, i));
    _test_outer_box_assert_tree_equal (nc_galaxy_wl_obs_peek_shape_interp_outer (obs_mem, i), nc_galaxy_wl_obs_peek_shape_interp_outer (test->obs, i));
  }

  nc_data_cluster_wl_factor_set_obs (test->dcwlf, test->obs);
  nc_galaxy_wl_obs_free (obs_mem);
  ncm_serialize_free (ser);

  g_assert_cmpint (g_remove (tables), ==, 0);
  g_assert_cmpint (g_rmdir (dir), ==, 0);
  g_free (tables);
  g_free (dir);
}

static void
_test_outer_box_assert_desc (NcDataClusterWLFactor *dcwlf, const gchar *param, const gdouble lo, const gdouble hi)
{
  GError *error    = NULL;
  GHashTable *desc = nc_data_cluster_wl_factor_outer_box_get_desc (dcwlf, param, &error);

  g_assert_no_error (error);
  g_assert_cmpfloat (g_value_get_double (g_hash_table_lookup (desc, "lower-bound")), ==, lo);
  g_assert_cmpfloat (g_value_get_double (g_hash_table_lookup (desc, "upper-bound")), ==, hi);
  g_assert_cmpuint (g_hash_table_size (desc), ==, 2);
  g_hash_table_unref (desc);
}

/*
 * The box of #NcDataClusterWLFactor:outer-box: limits not given are none, a second
 * descriptor changes only the limits it gives, other keys and values that are not doubles set
 * the error, a name not in the box has no descriptor, and the box, the mode and outer-t-max
 * survive a serialization of the dataset.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_outer_box_desc (TestNcDataClusterWLFactorShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  GError *error     = NULL;
  GHashTable *desc;
  GStrv names;
  GVariant *box;

  g_assert_cmpint (nc_data_cluster_wl_factor_get_outer_mode (test->dcwlf), ==, NC_DATA_CLUSTER_WL_OUTER_MODE_NONE);
  g_assert_cmpfloat (nc_data_cluster_wl_factor_get_outer_t_max (test->dcwlf), ==, 0.99);
  names = nc_data_cluster_wl_factor_outer_box_list (test->dcwlf);
  g_assert_cmpuint (g_strv_length (names), ==, 0);
  g_strfreev (names);
  g_object_get (test->dcwlf, "outer-box", &box, NULL);
  g_assert_null (box);

  desc = _test_outer_box_desc_new ();
  _test_outer_box_desc_add (desc, "lower-bound", -1.0e-3);
  nc_data_cluster_wl_factor_outer_box_set_desc (test->dcwlf, "ra", desc, &error);
  g_assert_no_error (error);
  g_hash_table_unref (desc);
  _test_outer_box_assert_desc (test->dcwlf, "ra", -1.0e-3, GSL_POSINF);

  desc = _test_outer_box_desc_new ();
  _test_outer_box_desc_add (desc, "upper-bound", 2.0e-3);
  nc_data_cluster_wl_factor_outer_box_set_desc (test->dcwlf, "ra", desc, &error);
  g_assert_no_error (error);
  g_hash_table_unref (desc);
  _test_outer_box_assert_desc (test->dcwlf, "ra", -1.0e-3, 2.0e-3);

  _test_outer_box_set (test->dcwlf, "log10MDelta", GSL_NEGINF, 15.5);

  names = nc_data_cluster_wl_factor_outer_box_list (test->dcwlf);
  g_assert_cmpuint (g_strv_length (names), ==, 2);
  g_assert_cmpstr (names[0], ==, "ra");
  g_assert_cmpstr (names[1], ==, "log10MDelta");
  g_strfreev (names);

  /* A key of the model that is not one of the box, and a value that is not a double */
  {
    GValue *value = g_new0 (GValue, 1);

    desc = _test_outer_box_desc_new ();
    g_value_init (value, G_TYPE_BOOLEAN);
    g_value_set_boolean (value, TRUE);
    g_hash_table_insert (desc, "fit", value);
    nc_data_cluster_wl_factor_outer_box_set_desc (test->dcwlf, "dec", desc, &error);
    g_assert_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_KEY);
    g_clear_error (&error);
    g_hash_table_unref (desc);

    value = g_new0 (GValue, 1);
    desc  = _test_outer_box_desc_new ();
    g_value_init (value, G_TYPE_INT);
    g_value_set_int (value, 3);
    g_hash_table_insert (desc, "lower-bound", value);
    nc_data_cluster_wl_factor_outer_box_set_desc (test->dcwlf, "ra", desc, &error);
    g_assert_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_TYPE);
    g_clear_error (&error);
    g_hash_table_unref (desc);
    _test_outer_box_assert_desc (test->dcwlf, "ra", -1.0e-3, 2.0e-3);
  }

  g_assert_null (nc_data_cluster_wl_factor_outer_box_get_desc (test->dcwlf, "Omega_c", &error));
  g_assert_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_NAME_NOT_FOUND);
  g_clear_error (&error);

  /* The property and a serialization */
  nc_data_cluster_wl_factor_set_outer_mode (test->dcwlf, NC_DATA_CLUSTER_WL_OUTER_MODE_BOX);
  nc_data_cluster_wl_factor_set_outer_t_max (test->dcwlf, 0.5);
  g_object_get (test->dcwlf, "outer-box", &box, NULL);
  g_assert_nonnull (box);
  nc_data_cluster_wl_factor_outer_box_clear (test->dcwlf);
  names = nc_data_cluster_wl_factor_outer_box_list (test->dcwlf);
  g_assert_cmpuint (g_strv_length (names), ==, 0);
  g_strfreev (names);
  g_object_set (test->dcwlf, "outer-box", box, NULL);
  g_variant_unref (box);

  {
    NcDataClusterWLFactor *dcwlf_dup = NC_DATA_CLUSTER_WL_FACTOR (ncm_serialize_dup_obj (ser, G_OBJECT (test->dcwlf)));

    g_assert_cmpint (nc_data_cluster_wl_factor_get_outer_mode (dcwlf_dup), ==, NC_DATA_CLUSTER_WL_OUTER_MODE_BOX);
    g_assert_cmpfloat (nc_data_cluster_wl_factor_get_outer_t_max (dcwlf_dup), ==, 0.5);
    names = nc_data_cluster_wl_factor_outer_box_list (dcwlf_dup);
    g_assert_cmpuint (g_strv_length (names), ==, 2);
    g_assert_cmpstr (names[0], ==, "ra");
    g_assert_cmpstr (names[1], ==, "log10MDelta");
    g_strfreev (names);
    _test_outer_box_assert_desc (dcwlf_dup, "ra", -1.0e-3, 2.0e-3);
    _test_outer_box_assert_desc (dcwlf_dup, "log10MDelta", GSL_NEGINF, 15.5);
    nc_data_cluster_wl_factor_free (dcwlf_dup);
  }

  ncm_serialize_free (ser);
}

/*
 * The writers abort on a box with a name that is not a free parameter, with two names of the
 * same parameter, and with an entry empty within the bounds of the fit.
 */
void
test_nc_data_cluster_wl_factor_shape_interp_outer_box_traps (void)
{
  g_test_trap_subprocess ("/nc/data_cluster_wl_factor/shape_interp/outer/box/unknown/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*outer-box*Omega_c*");

  g_test_trap_subprocess ("/nc/data_cluster_wl_factor/shape_interp/outer/box/same/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*outer-box: `ra' and `NcHaloPosition:ra' are the same parameter.*");

  g_test_trap_subprocess ("/nc/data_cluster_wl_factor/shape_interp/outer/box/empty/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*outer-box: the box of `dec' within the bounds of the fit is empty*");
}

static void
_test_outer_box_trap (const gchar *name_a, const gdouble lo_a, const gdouble hi_a, const gchar *name_b)
{
  TestNcDataClusterWLFactorShapeInterp test;

  test_nc_data_cluster_wl_factor_shape_interp_new (&test, GINT_TO_POINTER (TRUE));
  _test_outer_box_free_halo (&test);
  _test_outer_box_set (test.dcwlf, "ra", -OUTER_BOX_RA, OUTER_BOX_RA);
  _test_outer_box_set (test.dcwlf, name_a, lo_a, hi_a);

  if (name_b != NULL)
    _test_outer_box_set (test.dcwlf, name_b, -OUTER_BOX_RA, OUTER_BOX_RA);

  nc_data_cluster_wl_factor_set_outer_mode (test.dcwlf, NC_DATA_CLUSTER_WL_OUTER_MODE_BOX);
  nc_data_cluster_wl_factor_write_shape_interp (test.dcwlf, test.mset, test.obs);
}

void
test_nc_data_cluster_wl_factor_shape_interp_outer_box_unknown_subprocess (void)
{
  _test_outer_box_trap ("Omega_c", 0.2, 0.3, NULL);
}

void
test_nc_data_cluster_wl_factor_shape_interp_outer_box_same_subprocess (void)
{
  _test_outer_box_trap ("dec", -OUTER_BOX_RA, OUTER_BOX_RA, "NcHaloPosition:ra");
}

void
test_nc_data_cluster_wl_factor_shape_interp_outer_box_empty_subprocess (void)
{
  _test_outer_box_trap ("dec", 0.3, 0.4, NULL);
}

