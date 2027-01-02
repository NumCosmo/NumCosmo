/***************************************************************************
 *            test_nc_halo_cm_prior.c
 *
 *  Fri Jan 01 22:30:00 2027
 *  Copyright  2027  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_nc_halo_cm_prior.c
 * Copyright (C) 2027 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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
#include <glib.h>
#include <glib-object.h>
#include <gsl/gsl_integration.h>

#define TEST_Z (0.4)
#define TEST_SIGMA (0.11)

typedef struct _TestNcHaloCMPrior
{
  NcmMSet *mset;
  NcHaloMassSummary *hms;
  NcHaloMassSummary *relation;
  NcHICosmo *cosmo;
  NcHaloCMPrior *cmp;
} TestNcHaloCMPrior;

static void test_nc_halo_cm_prior_new (TestNcHaloCMPrior *test, gconstpointer pdata);
static void test_nc_halo_cm_prior_free (TestNcHaloCMPrior *test, gconstpointer pdata);

static void test_nc_halo_cm_prior_basic (TestNcHaloCMPrior *test, gconstpointer pdata);
static void test_nc_halo_cm_prior_norm (TestNcHaloCMPrior *test, gconstpointer pdata);
static void test_nc_halo_cm_prior_tails (TestNcHaloCMPrior *test, gconstpointer pdata);
static void test_nc_halo_cm_prior_likelihood (TestNcHaloCMPrior *test, gconstpointer pdata);
static void test_nc_halo_cm_prior_traps (TestNcHaloCMPrior *test, gconstpointer pdata);
static void test_nc_halo_cm_prior_no_relation_subprocess (void);
static void test_nc_halo_cm_prior_no_model_subprocess (TestNcHaloCMPrior *test, gconstpointer pdata);
static void test_nc_halo_cm_prior_mdef_subprocess (TestNcHaloCMPrior *test, gconstpointer pdata);
static void test_nc_halo_cm_prior_not_param_subprocess (void);
static void test_nc_halo_cm_prior_native_subprocess (void);
static void test_nc_halo_cm_prior_sigma_subprocess (TestNcHaloCMPrior *test, gconstpointer pdata);
static void test_nc_halo_cm_prior_negative_subprocess (TestNcHaloCMPrior *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add ("/nc/halo_cm_prior/basic", TestNcHaloCMPrior, NULL,
              &test_nc_halo_cm_prior_new, &test_nc_halo_cm_prior_basic, &test_nc_halo_cm_prior_free);
  g_test_add ("/nc/halo_cm_prior/norm", TestNcHaloCMPrior, NULL,
              &test_nc_halo_cm_prior_new, &test_nc_halo_cm_prior_norm, &test_nc_halo_cm_prior_free);
  g_test_add ("/nc/halo_cm_prior/tails", TestNcHaloCMPrior, NULL,
              &test_nc_halo_cm_prior_new, &test_nc_halo_cm_prior_tails, &test_nc_halo_cm_prior_free);
  g_test_add ("/nc/halo_cm_prior/likelihood", TestNcHaloCMPrior, NULL,
              &test_nc_halo_cm_prior_new, &test_nc_halo_cm_prior_likelihood, &test_nc_halo_cm_prior_free);
  g_test_add ("/nc/halo_cm_prior/traps", TestNcHaloCMPrior, NULL,
              &test_nc_halo_cm_prior_new, &test_nc_halo_cm_prior_traps, &test_nc_halo_cm_prior_free);
  g_test_add_func ("/nc/halo_cm_prior/no_relation/subprocess", &test_nc_halo_cm_prior_no_relation_subprocess);
  g_test_add ("/nc/halo_cm_prior/no_model/subprocess", TestNcHaloCMPrior, NULL,
              &test_nc_halo_cm_prior_new, &test_nc_halo_cm_prior_no_model_subprocess, &test_nc_halo_cm_prior_free);
  g_test_add ("/nc/halo_cm_prior/mdef/subprocess", TestNcHaloCMPrior, NULL,
              &test_nc_halo_cm_prior_new, &test_nc_halo_cm_prior_mdef_subprocess, &test_nc_halo_cm_prior_free);
  g_test_add_func ("/nc/halo_cm_prior/not_param/subprocess", &test_nc_halo_cm_prior_not_param_subprocess);
  g_test_add_func ("/nc/halo_cm_prior/native/subprocess", &test_nc_halo_cm_prior_native_subprocess);
  g_test_add ("/nc/halo_cm_prior/sigma/subprocess", TestNcHaloCMPrior, NULL,
              &test_nc_halo_cm_prior_new, &test_nc_halo_cm_prior_sigma_subprocess, &test_nc_halo_cm_prior_free);
  g_test_add ("/nc/halo_cm_prior/negative/subprocess", TestNcHaloCMPrior, NULL,
              &test_nc_halo_cm_prior_new, &test_nc_halo_cm_prior_negative_subprocess, &test_nc_halo_cm_prior_free);

  g_test_run ();

  return 0;
}

/* A model set with a halo of mass summary @hms */
static NcmMSet *
_test_mset_new (NcHICosmo *cosmo, NcHaloMassSummary *hms)
{
  NcHaloDensityProfile *dp = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_nfw_new (hms));
  NcDistance *dist         = nc_distance_new (5.0);
  NcHaloPosition *hp       = nc_halo_position_new (dist);
  NcmMSet *mset            = ncm_mset_new (NCM_MODEL (cosmo), NULL, NCM_MODEL (dp), NCM_MODEL (hp), NULL);

  ncm_model_param_set_by_name (NCM_MODEL (hp), "z", TEST_Z, NULL);

  nc_halo_density_profile_free (dp);
  nc_halo_position_free (hp);
  nc_distance_free (dist);

  return mset;
}

/* -2 ln P at the concentration @c */
static gdouble
_test_m2lnP (TestNcHaloCMPrior *test, const gdouble c)
{
  gdouble m2lnP;

  ncm_model_param_set_by_name (NCM_MODEL (test->hms), "cDelta", c, NULL);
  ncm_mset_func_eval (NCM_MSET_FUNC (test->cmp), test->mset, NULL, &m2lnP);

  return m2lnP;
}

static gdouble
_test_density (gdouble c, gpointer user_data)
{
  return exp (-0.5 * _test_m2lnP (user_data, c));
}

static void
test_nc_halo_cm_prior_new (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  test->cosmo    = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());
  test->hms      = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0));
  test->relation = NC_HALO_MASS_SUMMARY (nc_halo_cm_dutton14_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0));
  test->mset     = _test_mset_new (test->cosmo, test->hms);
  test->cmp      = nc_halo_cm_prior_new (test->relation, TEST_SIGMA);
}

static void
test_nc_halo_cm_prior_free (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  NCM_TEST_FREE (nc_halo_cm_prior_free, test->cmp);
  ncm_mset_free (test->mset);
  nc_halo_mass_summary_free (test->hms);
  nc_halo_mass_summary_free (test->relation);
  nc_hicosmo_free (test->cosmo);
}

/* The accessors, the dependence on c at fixed mass and the value after serialization. The mass
 * of the relation has no effect. */
static void
test_nc_halo_cm_prior_basic (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  NcmSerialize *ser  = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcHaloCMPrior *dup = NC_HALO_CM_PRIOR (ncm_serialize_dup_obj (ser, G_OBJECT (test->cmp)));
  const gdouble M    = nc_halo_mass_summary_mass (test->hms);
  const gdouble c_r  = nc_halo_mass_summary_concentration_at_mass (test->relation, test->cosmo, M, TEST_Z);
  const gdouble ref  = _test_m2lnP (test, c_r);
  const gdouble c[]  = {1.5, 3.0, 4.5, 8.0};
  gdouble dup_val;
  guint i;

  g_assert_true (ncm_prior_is_m2lnL (NCM_PRIOR (test->cmp)));
  g_assert_true (nc_halo_cm_prior_peek_relation (test->cmp) == test->relation);
  g_assert_cmpfloat (nc_halo_cm_prior_get_sigma_log10c (test->cmp), ==, TEST_SIGMA);

  for (i = 0; i < G_N_ELEMENTS (c); i++)
  {
    const gdouble expected = gsl_pow_2 (log10 (c[i] / c_r) / TEST_SIGMA) + 2.0 * log (c[i] / c_r);

    ncm_assert_cmpdouble_e (_test_m2lnP (test, c[i]) - ref, ==, expected, 1.0e-12, 1.0e-12);
  }

  ncm_model_param_set_by_name (NCM_MODEL (test->relation), "log10MDelta", 12.0, NULL);
  g_assert_cmpfloat (_test_m2lnP (test, c_r), ==, ref);

  ncm_mset_func_eval (NCM_MSET_FUNC (dup), test->mset, NULL, &dup_val);
  g_assert_cmpfloat (dup_val, ==, ref);

  NCM_TEST_FREE (nc_halo_cm_prior_free, dup);
  ncm_serialize_free (ser);
}

/* The density integrates to one between the limits of c, at every mass and for other limits,
 * zero and infinity included */
static void
test_nc_halo_cm_prior_norm (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  const guint cpid          = NC_HALO_CM_PARAM_C_DELTA;
  const gdouble limits[][2] = {
    {
      1.0, 10.0
    }, {
      2.0, 30.0
    }, {
      3.0, 5.0
    }
  };
  const gdouble log10M[]       = {12.0, 14.0, 15.5};
  gsl_integration_workspace *w = gsl_integration_workspace_alloc (1000);
  gsl_function F               = {&_test_density, test};
  guint i, j;

  for (i = 0; i < G_N_ELEMENTS (limits); i++)
  {
    ncm_model_param_set_upper_bound (NCM_MODEL (test->hms), cpid, limits[i][1]);
    ncm_model_param_set_lower_bound (NCM_MODEL (test->hms), cpid, limits[i][0]);

    for (j = 0; j < G_N_ELEMENTS (log10M); j++)
    {
      gdouble norm, err;

      ncm_model_param_set_by_name (NCM_MODEL (test->hms), "log10MDelta", log10M[j], NULL);
      /* The density is negligible above c = 1000 */
      gsl_integration_qag (&F, MAX (limits[i][0], 1.0e-3), MIN (limits[i][1], 1.0e3), 0.0, 1.0e-10, 1000, GSL_INTEG_GAUSS61, w, &norm, &err);
      ncm_assert_cmpdouble_e (norm, ==, 1.0, 1.0e-9, 0.0);
    }
  }

  gsl_integration_workspace_free (w);
}

/* The limits of c are 114 to 176 sigma above, and then 155 to 301 sigma below, the concentration
 * of the relation: the probability between them underflows, and the density still integrates
 * to one */
static void
test_nc_halo_cm_prior_tails (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  const guint cpid         = NC_HALO_CM_PARAM_C_DELTA;
  const gdouble M          = nc_halo_mass_summary_mass (test->hms);
  const gdouble c_r        = nc_halo_mass_summary_concentration_at_mass (test->relation, test->cosmo, M, TEST_Z);
  const gdouble sigma      = 1.0e-3;
  const gdouble shift[][2] = {
    {
      1.3, 1.5
    }, {
      0.5, 0.7
    }
  };
  gsl_integration_workspace *w = gsl_integration_workspace_alloc (1000);
  gsl_function F               = {&_test_density, test};
  guint i;

  nc_halo_cm_prior_clear (&test->cmp);
  test->cmp = nc_halo_cm_prior_new (test->relation, sigma);

  for (i = 0; i < G_N_ELEMENTS (shift); i++)
  {
    const gdouble lo = shift[i][0] * c_r;
    const gdouble hi = shift[i][1] * c_r;
    /* The density decreases away from the relation, by a factor e^-40 over this length */
    const gdouble len = 40.0 * gsl_pow_2 (sigma * M_LN10) * ((i == 0) ? lo : hi) / fabs (log ((i == 0) ? shift[i][0] : shift[i][1]));
    gdouble norm, err;

    ncm_model_param_set_lower_bound (NCM_MODEL (test->hms), cpid, 0.1);
    ncm_model_param_set_upper_bound (NCM_MODEL (test->hms), cpid, hi);
    ncm_model_param_set_lower_bound (NCM_MODEL (test->hms), cpid, lo);

    gsl_integration_qag (&F, (i == 0) ? lo : hi - len, (i == 0) ? lo + len : hi, 0.0, 1.0e-9, 1000, GSL_INTEG_GAUSS61, w, &norm, &err);
    ncm_assert_cmpdouble_e (norm, ==, 1.0, 1.0e-7, 0.0);
  }

  gsl_integration_workspace_free (w);
}

/* A likelihood adds the value of the prior to -2 ln L as it is */
static void
test_nc_halo_cm_prior_likelihood (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  NcmDataset *dset    = ncm_dataset_new ();
  NcmLikelihood *lh   = ncm_likelihood_new (dset);
  const gdouble m2lnP = _test_m2lnP (test, 4.0);
  gdouble total;

  ncm_likelihood_priors_add (lh, NCM_PRIOR (test->cmp));
  ncm_likelihood_priors_m2lnL_val (lh, test->mset, &total);
  g_assert_cmpfloat (total, ==, m2lnP);

  ncm_likelihood_free (lh);
  ncm_dataset_free (dset);
}

static void
test_nc_halo_cm_prior_traps (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  const gchar *cases[][2] = {
    {"/nc/halo_cm_prior/no_relation/subprocess", "*the prior needs a concentration-mass relation*"},
    {"/nc/halo_cm_prior/no_model/subprocess",    "*the model set has no NcHaloPosition*"},
    {"/nc/halo_cm_prior/mdef/subprocess",        "*the relation and the halo have different mass definitions*"},
    {"/nc/halo_cm_prior/not_param/subprocess",   "*the concentration of a NcHaloCMDutton14 is not a parameter*"},
    {"/nc/halo_cm_prior/native/subprocess",      "*NcHaloCMDutton14 is not calibrated at the mass definition of the halo*"},
    {"/nc/halo_cm_prior/sigma/subprocess",       "*must be positive*"},
    {"/nc/halo_cm_prior/negative/subprocess",    "*the lower limit of the concentration, -1, is negative*"},
  };
  guint i;

  for (i = 0; i < G_N_ELEMENTS (cases); i++)
  {
    g_test_trap_subprocess (cases[i][0], 0, 0);
    g_test_trap_assert_failed ();
    g_test_trap_assert_stderr (cases[i][1]);
  }
}

static void
test_nc_halo_cm_prior_no_relation_subprocess (void)
{
  g_object_new (NC_TYPE_HALO_CM_PRIOR, NULL);
}

static void
test_nc_halo_cm_prior_no_model_subprocess (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  ncm_mset_remove (test->mset, nc_halo_position_id ());
  _test_m2lnP (test, 4.0);
}

static void
test_nc_halo_cm_prior_mdef_subprocess (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  NcHaloMassSummary *relation = NC_HALO_MASS_SUMMARY (nc_halo_cm_dutton14_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 500.0));

  test->cmp = nc_halo_cm_prior_new (relation, TEST_SIGMA);
  _test_m2lnP (test, 4.0);
}

static void
test_nc_halo_cm_prior_not_param_subprocess (void)
{
  NcHICosmo *cosmo       = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());
  NcHaloMassSummary *hms = NC_HALO_MASS_SUMMARY (nc_halo_cm_dutton14_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0));
  NcHaloCMPrior *cmp     = nc_halo_cm_prior_new (hms, TEST_SIGMA);
  gdouble m2lnP;

  ncm_mset_func_eval (NCM_MSET_FUNC (cmp), _test_mset_new (cosmo, hms), NULL, &m2lnP);
}

/* The relation is attached to a profile, which could convert the concentration */
static void
test_nc_halo_cm_prior_native_subprocess (void)
{
  NcHICosmo *cosmo            = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());
  NcHaloMassSummary *hms      = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 500.0));
  NcHaloMassSummary *relation = NC_HALO_MASS_SUMMARY (nc_halo_cm_dutton14_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 500.0));
  NcHaloDensityProfile *dp    = NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_nfw_new (relation));
  NcHaloCMPrior *cmp          = nc_halo_cm_prior_new (relation, TEST_SIGMA);
  gdouble m2lnP;

  g_assert_nonnull (dp);
  ncm_mset_func_eval (NCM_MSET_FUNC (cmp), _test_mset_new (cosmo, hms), NULL, &m2lnP);
}

static void
test_nc_halo_cm_prior_sigma_subprocess (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  nc_halo_cm_prior_new (test->relation, 0.0);
}

static void
test_nc_halo_cm_prior_negative_subprocess (TestNcHaloCMPrior *test, gconstpointer pdata)
{
  ncm_model_param_set_lower_bound (NCM_MODEL (test->hms), NC_HALO_CM_PARAM_C_DELTA, -1.0);
  _test_m2lnP (test, 4.0);
}

