/***************************************************************************
 *            test_nc_hireion_camb_reparam_tau.c
 *
 *  Mon November 30 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_nc_hireion_camb_reparam_tau.c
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

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

#define TEST_TAU_INITIAL 0.06
#define TEST_TAU_RELTOL 1.0e-6

/* How a test writes one parameter. */
typedef enum _TestTauPath
{
  TEST_TAU_PATH_MODEL = 0,
  TEST_TAU_PATH_MSET_PARAM_SET,
  TEST_TAU_PATH_MSET_FPARAMS,
} TestTauPath;

/*
 * A cosmology with NcHIReionCamb under NcHIReionCambReparamTau and NcBBNParametrized,
 * with tau_reion = TEST_TAU_INITIAL, and the model set that holds them.
 */
typedef struct _TestTau
{
  NcHICosmo *cosmo;
  NcmModel *reion;
  NcmModel *bbn;
  NcmMSet *mset;
} TestTau;

static void test_nc_hireion_camb_reparam_tau_new (TestTau *test, gconstpointer pdata);
static void test_nc_hireion_camb_reparam_tau_free (TestTau *test, gconstpointer pdata);

static void test_nc_hireion_camb_reparam_tau_host_edit (TestTau *test, gconstpointer pdata);
static void test_nc_hireion_camb_reparam_tau_sibling_edit (TestTau *test, gconstpointer pdata);
static void test_nc_hireion_camb_reparam_tau_joint_fparams (TestTau *test, gconstpointer pdata);
static void test_nc_hireion_camb_reparam_tau_joint_param_set_vector (TestTau *test, gconstpointer pdata);
static void test_nc_hireion_camb_reparam_tau_joint_param_set_pi (TestTau *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_set_nonfatal_assertions ();

  g_test_add ("/nc/hireion_camb_reparam_tau/host_edit/model", TestTau, GINT_TO_POINTER (TEST_TAU_PATH_MODEL),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_host_edit, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/host_edit/mset_param_set", TestTau, GINT_TO_POINTER (TEST_TAU_PATH_MSET_PARAM_SET),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_host_edit, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/host_edit/mset_fparams", TestTau, GINT_TO_POINTER (TEST_TAU_PATH_MSET_FPARAMS),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_host_edit, &test_nc_hireion_camb_reparam_tau_free);

  g_test_add ("/nc/hireion_camb_reparam_tau/sibling_edit/model", TestTau, GINT_TO_POINTER (TEST_TAU_PATH_MODEL),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_sibling_edit, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/sibling_edit/mset_param_set", TestTau, GINT_TO_POINTER (TEST_TAU_PATH_MSET_PARAM_SET),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_sibling_edit, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/sibling_edit/mset_fparams", TestTau, GINT_TO_POINTER (TEST_TAU_PATH_MSET_FPARAMS),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_sibling_edit, &test_nc_hireion_camb_reparam_tau_free);

  g_test_add ("/nc/hireion_camb_reparam_tau/joint/fparams", TestTau, NULL,
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_joint_fparams, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/joint/param_set_vector", TestTau, NULL,
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_joint_param_set_vector, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/joint/param_set_pi", TestTau, NULL,
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_joint_param_set_pi, &test_nc_hireion_camb_reparam_tau_free);

  g_test_run ();
}

/* Writes the parameter @pid of @model, a model of @test, through @path. */
static void
_test_tau_set_param (TestTau *test, NcmModel *model, guint pid, const gdouble val, TestTauPath path)
{
  const NcmModelID mid = ncm_model_id (model);

  switch (path)
  {
    case TEST_TAU_PATH_MODEL:
      ncm_model_param_set (model, pid, val);
      break;
    case TEST_TAU_PATH_MSET_PARAM_SET:
      ncm_mset_param_set (test->mset, mid, pid, val);
      break;
    case TEST_TAU_PATH_MSET_FPARAMS:
    {
      NcmVector *x = ncm_vector_new (1);

      ncm_mset_param_set_all_ftype (test->mset, NCM_PARAM_TYPE_FIXED);
      ncm_mset_param_set_ftype (test->mset, mid, pid, NCM_PARAM_TYPE_FREE);
      ncm_mset_prepare_fparam_map (test->mset);
      g_assert_cmpuint (ncm_mset_fparams_len (test->mset), ==, 1);

      ncm_vector_set (x, 0, val);
      ncm_mset_fparams_set_vector (test->mset, x);
      ncm_vector_free (x);
      break;
    }
    default:
      g_assert_not_reached ();
      break;
  }
}

/*
 * The number of pkey increments of the reionization model for one tau conversion at the
 * state Yp = @Yp, tau_reion = @tau, measured on a second set of models: one increment of
 * the update and one for each trial redshift of the root search. The search starts from
 * a fixed bracket, so the number depends on the final state only.
 */
static guint64
_test_tau_one_conversion (const gdouble Yp, const gdouble tau)
{
  TestTau ref;
  guint64 pkey, n;

  test_nc_hireion_camb_reparam_tau_new (&ref, NULL);

  ncm_model_param_set (ref.bbn, NC_BBN_PARAMETRIZED_YP_4HE, Yp);

  pkey = ncm_model_state_get_pkey (ref.reion);
  ncm_model_param_set (ref.reion, NC_HIREION_CAMB_HII_HEII_Z, tau);
  n = ncm_model_state_get_pkey (ref.reion) - pkey;

  test_nc_hireion_camb_reparam_tau_free (&ref, NULL);

  return n;
}

static void
test_nc_hireion_camb_reparam_tau_new (TestTau *test, gconstpointer pdata)
{
  test->reion = NCM_MODEL (nc_hireion_camb_new ());
  test->bbn   = NCM_MODEL (nc_bbn_parametrized_new ());

  ncm_model_param_set (test->bbn, NC_BBN_PARAMETRIZED_YP_4HE, 0.24);

  test->cosmo = g_object_new (NC_TYPE_HICOSMO_DE_XCDM,
                              "reion", test->reion,
                              "bbn", test->bbn,
                              NULL);
  test->mset = ncm_mset_new (test->cosmo, NULL, NULL);

  nc_hireion_camb_z_to_tau (NC_HIREION_CAMB (test->reion), NULL);
  ncm_model_param_set (test->reion, NC_HIREION_CAMB_HII_HEII_Z, TEST_TAU_INITIAL);

  ncm_assert_cmpdouble_e (nc_hireion_get_tau (NC_HIREION (test->reion), test->cosmo), ==, TEST_TAU_INITIAL, TEST_TAU_RELTOL, 0.0);
}

static void
test_nc_hireion_camb_reparam_tau_free (TestTau *test, gconstpointer pdata)
{
  ncm_mset_free (test->mset);
  nc_hicosmo_free (test->cosmo);
  ncm_model_free (test->reion);
  ncm_model_free (test->bbn);
}

/* A change of Omegab alone keeps a fixed tau_reion; z_re is computed again. */
static void
test_nc_hireion_camb_reparam_tau_host_edit (TestTau *test, gconstpointer pdata)
{
  const TestTauPath path    = GPOINTER_TO_INT (pdata);
  const gdouble z_re_before = ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z);

  _test_tau_set_param (test, NCM_MODEL (test->cosmo), NC_HICOSMO_DE_OMEGA_B, 0.06, path);

  ncm_assert_cmpdouble_e (nc_hireion_get_tau (NC_HIREION (test->reion), test->cosmo), ==, TEST_TAU_INITIAL, TEST_TAU_RELTOL, 0.0);
  ncm_assert_cmpdouble_e (ncm_model_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z), ==, TEST_TAU_INITIAL, TEST_TAU_RELTOL, 0.0);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z), !=, z_re_before);
}

/*
 * A change of the helium fraction of NcBBN alone keeps a fixed tau_reion: the optical
 * depth reads Yp through the cosmology.
 */
static void
test_nc_hireion_camb_reparam_tau_sibling_edit (TestTau *test, gconstpointer pdata)
{
  const TestTauPath path    = GPOINTER_TO_INT (pdata);
  const gdouble z_re_before = ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z);

  _test_tau_set_param (test, test->bbn, NC_BBN_PARAMETRIZED_YP_4HE, 0.30, path);

  ncm_assert_cmpdouble_e (nc_hireion_get_tau (NC_HIREION (test->reion), test->cosmo), ==, TEST_TAU_INITIAL, TEST_TAU_RELTOL, 0.0);
  ncm_assert_cmpdouble_e (ncm_model_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z), ==, TEST_TAU_INITIAL, TEST_TAU_RELTOL, 0.0);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z), !=, z_re_before);
}

/*
 * One fit vector with Yp and a new tau_reion gives the new tau at the new Yp, with one
 * tau conversion.
 */
static void
test_nc_hireion_camb_reparam_tau_joint_fparams (TestTau *test, gconstpointer pdata)
{
  const NcmModelID bbn_mid   = ncm_model_id (test->bbn);
  const NcmModelID reion_mid = ncm_model_id (test->reion);
  const guint64 n_ref        = _test_tau_one_conversion (0.30, 0.07);
  NcmVector *x               = ncm_vector_new (2);
  guint64 pkey;

  ncm_mset_param_set_all_ftype (test->mset, NCM_PARAM_TYPE_FIXED);
  ncm_mset_param_set_ftype (test->mset, bbn_mid, NC_BBN_PARAMETRIZED_YP_4HE, NCM_PARAM_TYPE_FREE);
  ncm_mset_param_set_ftype (test->mset, reion_mid, NC_HIREION_CAMB_HII_HEII_Z, NCM_PARAM_TYPE_FREE);
  ncm_mset_prepare_fparam_map (test->mset);
  g_assert_cmpuint (ncm_mset_fparams_len (test->mset), ==, 2);

  ncm_vector_set (x, ncm_mset_fparam_get_fpi (test->mset, bbn_mid, NC_BBN_PARAMETRIZED_YP_4HE), 0.30);
  ncm_vector_set (x, ncm_mset_fparam_get_fpi (test->mset, reion_mid, NC_HIREION_CAMB_HII_HEII_Z), 0.07);

  pkey = ncm_model_state_get_pkey (test->reion);
  ncm_mset_fparams_set_vector (test->mset, x);

  g_assert_cmpuint (ncm_model_state_get_pkey (test->reion) - pkey, ==, n_ref);
  ncm_assert_cmpdouble (ncm_model_param_get (test->bbn, NC_BBN_PARAMETRIZED_YP_4HE), ==, 0.30);
  ncm_assert_cmpdouble_e (nc_hireion_get_tau (NC_HIREION (test->reion), test->cosmo), ==, 0.07, TEST_TAU_RELTOL, 0.0);

  ncm_vector_free (x);
}

/* ncm_mset_param_set_vector() with Yp and a new tau_reion: one tau conversion. */
static void
test_nc_hireion_camb_reparam_tau_joint_param_set_vector (TestTau *test, gconstpointer pdata)
{
  const guint64 n_ref = _test_tau_one_conversion (0.30, 0.07);
  NcmVector *params   = ncm_vector_new (ncm_mset_total_len (test->mset));
  TestTau ref;
  guint64 pkey;

  /* The full vector of a second set of models, with Yp and tau_reion changed. */
  test_nc_hireion_camb_reparam_tau_new (&ref, NULL);
  ncm_model_param_set (ref.bbn, NC_BBN_PARAMETRIZED_YP_4HE, 0.30);
  ncm_model_param_set (ref.reion, NC_HIREION_CAMB_HII_HEII_Z, 0.07);
  ncm_mset_param_get_vector (ref.mset, params);
  test_nc_hireion_camb_reparam_tau_free (&ref, NULL);

  pkey = ncm_model_state_get_pkey (test->reion);
  ncm_mset_param_set_vector (test->mset, params);

  g_assert_cmpuint (ncm_model_state_get_pkey (test->reion) - pkey, ==, n_ref);
  ncm_assert_cmpdouble (ncm_model_param_get (test->bbn, NC_BBN_PARAMETRIZED_YP_4HE), ==, 0.30);
  ncm_assert_cmpdouble_e (nc_hireion_get_tau (NC_HIREION (test->reion), test->cosmo), ==, 0.07, TEST_TAU_RELTOL, 0.0);

  ncm_vector_free (params);
}

/* ncm_mset_param_set_pi() with Yp and a new tau_reion: one tau conversion. */
static void
test_nc_hireion_camb_reparam_tau_joint_param_set_pi (TestTau *test, gconstpointer pdata)
{
  const guint64 n_ref = _test_tau_one_conversion (0.30, 0.07);
  NcmMSetPIndex pi[]  = {
    {ncm_model_id (test->bbn), NC_BBN_PARAMETRIZED_YP_4HE},
    {ncm_model_id (test->reion), NC_HIREION_CAMB_HII_HEII_Z},
  };
  const gdouble val[] = {0.30, 0.07};
  guint64 pkey;

  pkey = ncm_model_state_get_pkey (test->reion);
  ncm_mset_param_set_pi (test->mset, pi, val, 2);

  g_assert_cmpuint (ncm_model_state_get_pkey (test->reion) - pkey, ==, n_ref);
  ncm_assert_cmpdouble (ncm_model_param_get (test->bbn, NC_BBN_PARAMETRIZED_YP_4HE), ==, 0.30);
  ncm_assert_cmpdouble_e (nc_hireion_get_tau (NC_HIREION (test->reion), test->cosmo), ==, 0.07, TEST_TAU_RELTOL, 0.0);
}

