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
#include <glib/gstdio.h>

#define TEST_TAU_INITIAL 0.06
#define TEST_TAU_RELTOL 1.0e-6

/* How a test writes one parameter. */
typedef enum _TestTauPath
{
  TEST_TAU_PATH_MODEL = 0,
  TEST_TAU_PATH_MSET_PARAM_SET,
  TEST_TAU_PATH_MSET_FPARAMS,
} TestTauPath;

/* How a test copies the cosmology and its submodels. */
typedef enum _TestTauCopy
{
  TEST_TAU_COPY_DUP_OBJ = 0,
  TEST_TAU_COPY_YAML,
  TEST_TAU_COPY_MSET_DUP,
} TestTauCopy;

/* A copy flag: the copy uses NCM_SERIALIZE_OPT_NONE instead of NCM_SERIALIZE_OPT_KEEP_SHARED. */
#define TEST_TAU_COPY_OPT_NONE (1 << 8)

/* The order of the properties given to g_object_new() for the reionization model and the host. */
typedef enum _TestTauOrder
{
  TEST_TAU_ORDER_REPARAM_FIRST = 0,
  TEST_TAU_ORDER_REPARAM_LAST,
} TestTauOrder;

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
static void test_nc_hireion_camb_reparam_tau_copy (TestTau *test, gconstpointer pdata);
static void test_nc_hireion_camb_reparam_tau_construct_property (void);
static void test_nc_hireion_camb_reparam_tau_no_host (void);
static void test_nc_hireion_camb_reparam_tau_order (void);
static void test_nc_hireion_camb_reparam_tau_standalone_copy (void);
static void test_nc_hireion_camb_reparam_tau_kept_abort (void);
static void test_nc_hireion_camb_reparam_tau_kept_abort_subprocess (void);
static void test_nc_hireion_camb_reparam_tau_catalog (TestTau *test, gconstpointer pdata);
static void test_nc_hireion_camb_reparam_tau_calc_z_from_tau (TestTau *test, gconstpointer pdata);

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

  g_test_add ("/nc/hireion_camb_reparam_tau/copy/dup_obj", TestTau, GINT_TO_POINTER (TEST_TAU_COPY_DUP_OBJ),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_copy, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/copy/yaml", TestTau, GINT_TO_POINTER (TEST_TAU_COPY_YAML),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_copy, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/copy/mset_dup", TestTau, GINT_TO_POINTER (TEST_TAU_COPY_MSET_DUP),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_copy, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/copy/dup_obj/none", TestTau, GINT_TO_POINTER (TEST_TAU_COPY_DUP_OBJ | TEST_TAU_COPY_OPT_NONE),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_copy, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/copy/yaml/none", TestTau, GINT_TO_POINTER (TEST_TAU_COPY_YAML | TEST_TAU_COPY_OPT_NONE),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_copy, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/copy/mset_dup/none", TestTau, GINT_TO_POINTER (TEST_TAU_COPY_MSET_DUP | TEST_TAU_COPY_OPT_NONE),
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_copy, &test_nc_hireion_camb_reparam_tau_free);
  g_test_add ("/nc/hireion_camb_reparam_tau/copy/catalog", TestTau, NULL,
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_catalog, &test_nc_hireion_camb_reparam_tau_free);

  g_test_add_func ("/nc/hireion_camb_reparam_tau/construct_property", &test_nc_hireion_camb_reparam_tau_construct_property);
  g_test_add_func ("/nc/hireion_camb_reparam_tau/no_host", &test_nc_hireion_camb_reparam_tau_no_host);
  g_test_add_func ("/nc/hireion_camb_reparam_tau/order", &test_nc_hireion_camb_reparam_tau_order);
  g_test_add_func ("/nc/hireion_camb_reparam_tau/standalone_copy", &test_nc_hireion_camb_reparam_tau_standalone_copy);
  g_test_add_func ("/nc/hireion_camb_reparam_tau/kept/abort", &test_nc_hireion_camb_reparam_tau_kept_abort);
  g_test_add_func ("/nc/hireion_camb_reparam_tau/kept/abort/subprocess", &test_nc_hireion_camb_reparam_tau_kept_abort_subprocess);
  g_test_add ("/nc/hireion_camb_reparam_tau/calc_z_from_tau", TestTau, NULL,
              &test_nc_hireion_camb_reparam_tau_new, &test_nc_hireion_camb_reparam_tau_calc_z_from_tau, &test_nc_hireion_camb_reparam_tau_free);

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

/*
 * The cosmology of the order test: H0 = 60, Omegab = 0.045 and a reionization model with
 * z_re = 9 under NcHIReionCambReparamTau, both given with the reparametrization first
 * or last among the properties of g_object_new(). Returns the reionization model.
 */
static NcmModel *
_test_tau_order_build (TestTauOrder order_reion, TestTauOrder order_host, NcHICosmo **cosmo)
{
  NcHIReionCamb *reion0 = nc_hireion_camb_new ();
  NcmReparam *reparam   = NCM_REPARAM (nc_hireion_camb_reparam_tau_new (ncm_model_len (NCM_MODEL (reion0))));
  NcmModel *bbn         = NCM_MODEL (nc_bbn_parametrized_new ());
  NcmModel *reion;

  ncm_model_free (NCM_MODEL (reion0));

  if (order_reion == TEST_TAU_ORDER_REPARAM_FIRST)
    reion = g_object_new (NC_TYPE_HIREION_CAMB, "reparam", reparam, "z_re", 9.0, NULL);
  else
    reion = g_object_new (NC_TYPE_HIREION_CAMB, "z_re", 9.0, "reparam", reparam, NULL);

  if (order_host == TEST_TAU_ORDER_REPARAM_FIRST)
    *cosmo = g_object_new (NC_TYPE_HICOSMO_DE_XCDM, "reion", reion, "bbn", bbn, "H0", 60.0, "Omegab", 0.045, NULL);
  else
    *cosmo = g_object_new (NC_TYPE_HICOSMO_DE_XCDM, "H0", 60.0, "Omegab", 0.045, "reion", reion, "bbn", bbn, NULL);

  ncm_reparam_free (reparam);
  ncm_model_free (bbn);
  ncm_model_free (reion);

  return ncm_model_peek_submodel_by_mid (NCM_MODEL (*cosmo), nc_hireion_id ());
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

/*
 * A copy of the cosmology carries the reparametrization of its reionization model, with
 * the same tau_reion and z_re, and keeps tau_reion fixed when its own H0 changes.
 */
static void
test_nc_hireion_camb_reparam_tau_copy (TestTau *test, gconstpointer pdata)
{
  const gint flags       = GPOINTER_TO_INT (pdata);
  const TestTauCopy copy = flags & ~TEST_TAU_COPY_OPT_NONE;
  NcmSerialize *ser      = ncm_serialize_new ((flags & TEST_TAU_COPY_OPT_NONE) ? NCM_SERIALIZE_OPT_NONE : NCM_SERIALIZE_OPT_KEEP_SHARED);
  const gdouble z_re     = ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z);
  NcmMSet *mset_dup      = NULL;
  NcHICosmo *cosmo_dup   = NULL;
  NcmModel *reion_dup;

  switch (copy)
  {
    case TEST_TAU_COPY_DUP_OBJ:
      cosmo_dup = NC_HICOSMO (ncm_serialize_dup_obj (ser, G_OBJECT (test->cosmo)));
      break;
    case TEST_TAU_COPY_YAML:
    {
      gchar *yaml = ncm_serialize_to_yaml (ser, G_OBJECT (test->cosmo));

      ncm_serialize_reset (ser, TRUE);
      cosmo_dup = NC_HICOSMO (ncm_serialize_from_yaml (ser, yaml));
      g_free (yaml);
      break;
    }
    case TEST_TAU_COPY_MSET_DUP:
      mset_dup  = ncm_mset_dup (test->mset, ser);
      cosmo_dup = NC_HICOSMO (ncm_mset_get (mset_dup, nc_hicosmo_id ()));
      break;
    default:
      g_assert_not_reached ();
      break;
  }

  reion_dup = ncm_model_peek_submodel_by_mid (NCM_MODEL (cosmo_dup), nc_hireion_id ());

  g_assert_nonnull (reion_dup);
  g_assert_true (reion_dup != test->reion);
  g_assert_true (NC_IS_HIREION_CAMB_REPARAM_TAU (ncm_model_peek_reparam (reion_dup)));
  ncm_assert_cmpdouble (ncm_model_orig_param_get (reion_dup, NC_HIREION_CAMB_HII_HEII_Z), ==, z_re);
  ncm_assert_cmpdouble_e (ncm_model_param_get (reion_dup, NC_HIREION_CAMB_HII_HEII_Z), ==, TEST_TAU_INITIAL, TEST_TAU_RELTOL, 0.0);

  ncm_model_param_set (NCM_MODEL (cosmo_dup), NC_HICOSMO_DE_H0, 60.0);

  ncm_assert_cmpdouble_e (nc_hireion_get_tau (NC_HIREION (reion_dup), cosmo_dup), ==, TEST_TAU_INITIAL, TEST_TAU_RELTOL, 0.0);
  g_assert_cmpfloat (fabs (ncm_model_orig_param_get (reion_dup, NC_HIREION_CAMB_HII_HEII_Z) / z_re - 1.0), >, 1.0e-3);

  ncm_mset_clear (&mset_dup);
  nc_hicosmo_clear (&cosmo_dup);
  ncm_serialize_free (ser);
}

/*
 * A reparametrization that needs a host, given as a construction property of a model
 * without one, is kept until that model is attached and its host is constructed.
 */
static void
test_nc_hireion_camb_reparam_tau_construct_property (void)
{
  NcHIReionCamb *reion_camb = nc_hireion_camb_new ();
  NcHIReionCambReparamTau *reparam_tau;
  NcmModel *reion, *bbn;
  NcHICosmo *cosmo;
  NcmReparam *reparam_prop = NULL;
  gdouble tau;

  reparam_tau = nc_hireion_camb_reparam_tau_new (ncm_model_len (NCM_MODEL (reion_camb)));
  ncm_model_free (NCM_MODEL (reion_camb));

  reion = g_object_new (NC_TYPE_HIREION_CAMB, "reparam", reparam_tau, NULL);
  bbn   = NCM_MODEL (nc_bbn_parametrized_new ());

  g_assert_null (ncm_model_peek_reparam (reion));
  g_object_get (reion, "reparam", &reparam_prop, NULL);
  g_assert_true (reparam_prop == NCM_REPARAM (reparam_tau));
  ncm_reparam_clear (&reparam_prop);

  cosmo = g_object_new (NC_TYPE_HICOSMO_DE_XCDM,
                        "reion", reion,
                        "bbn", bbn,
                        NULL);

  g_assert_true (ncm_model_peek_reparam (reion) == NCM_REPARAM (reparam_tau));

  tau = nc_hireion_get_tau (NC_HIREION (reion), cosmo);
  ncm_assert_cmpdouble_e (ncm_model_param_get (reion, NC_HIREION_CAMB_HII_HEII_Z), ==, tau, TEST_TAU_RELTOL, 0.0);

  ncm_model_param_set (reion, NC_HIREION_CAMB_HII_HEII_Z, TEST_TAU_INITIAL);
  ncm_assert_cmpdouble_e (nc_hireion_get_tau (NC_HIREION (reion), cosmo), ==, TEST_TAU_INITIAL, TEST_TAU_RELTOL, 0.0);

  nc_hicosmo_free (cosmo);
  ncm_model_free (reion);
  ncm_model_free (bbn);
  ncm_reparam_free (NCM_REPARAM (reparam_tau));
}

/* ncm_model_set_reparam() on a model without a host reports an error and sets nothing. */
static void
test_nc_hireion_camb_reparam_tau_no_host (void)
{
  NcmModel *reion                      = NCM_MODEL (nc_hireion_camb_new ());
  NcHIReionCambReparamTau *reparam_tau = nc_hireion_camb_reparam_tau_new (ncm_model_len (reion));
  GError *error                        = NULL;

  g_assert_true (ncm_reparam_requires_host (NCM_REPARAM (reparam_tau)));

  ncm_model_set_reparam (reion, NCM_REPARAM (reparam_tau), &error);

  g_assert_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_REPARAM_INCOMPATIBLE);
  g_assert_null (ncm_model_peek_reparam (reion));

  g_clear_error (&error);
  ncm_reparam_free (NCM_REPARAM (reparam_tau));
  ncm_model_free (reion);
}

/*
 * nc_hireion_camb_calc_z_from_tau() changes no model: tau_reion and the redshift of
 * reionization are the same after it, and it returns the redshift a tau_reion of that
 * value gives.
 */
static void
test_nc_hireion_camb_reparam_tau_calc_z_from_tau (TestTau *test, gconstpointer pdata)
{
  const gdouble z_re   = ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z);
  const gdouble z_calc = nc_hireion_camb_calc_z_from_tau (NC_HIREION_CAMB (test->reion), test->cosmo, 0.07);

  ncm_assert_cmpdouble (ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z), ==, z_re);
  ncm_assert_cmpdouble (ncm_model_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z), ==, TEST_TAU_INITIAL);
  ncm_assert_cmpdouble_e (nc_hireion_get_tau (NC_HIREION (test->reion), test->cosmo), ==, TEST_TAU_INITIAL, TEST_TAU_RELTOL, 0.0);

  ncm_model_param_set (test->reion, NC_HIREION_CAMB_HII_HEII_Z, 0.07);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z), ==, z_calc);
}

/*
 * The order of the properties, in the reionization model and in the host, changes
 * nothing: z_re = 9 and tau_reion is the one of the final H0 and Omegab in every order.
 */
static void
test_nc_hireion_camb_reparam_tau_order (void)
{
  gdouble tau_ref = 0.0;
  guint i;

  for (i = 0; i < 4; i++)
  {
    NcHICosmo *cosmo;
    NcmModel *reion = _test_tau_order_build (i / 2, i % 2, &cosmo);
    gdouble tau;

    g_assert_true (NC_IS_HIREION_CAMB_REPARAM_TAU (ncm_model_peek_reparam (reion)));
    ncm_assert_cmpdouble (ncm_model_orig_param_get (reion, NC_HIREION_CAMB_HII_HEII_Z), ==, 9.0);
    ncm_assert_cmpdouble (ncm_model_orig_param_get (NCM_MODEL (cosmo), NC_HICOSMO_DE_H0), ==, 60.0);

    tau = nc_hireion_get_tau (NC_HIREION (reion), cosmo);
    ncm_assert_cmpdouble_e (ncm_model_param_get (reion, NC_HIREION_CAMB_HII_HEII_Z), ==, tau, TEST_TAU_RELTOL, 0.0);

    if (i == 0)
      tau_ref = ncm_model_param_get (reion, NC_HIREION_CAMB_HII_HEII_Z);
    else
      ncm_assert_cmpdouble (ncm_model_param_get (reion, NC_HIREION_CAMB_HII_HEII_Z), ==, tau_ref);

    nc_hicosmo_free (cosmo);
  }
}

/*
 * A reionization model without a host that keeps the reparametrization is copied with
 * it, still kept, through YAML with both serializer options, and the copy sets it once
 * attached.
 */
static void
test_nc_hireion_camb_reparam_tau_standalone_copy (void)
{
  NcHIReionCamb *reion0 = nc_hireion_camb_new ();
  NcmReparam *reparam   = NCM_REPARAM (nc_hireion_camb_reparam_tau_new (ncm_model_len (NCM_MODEL (reion0))));
  NcmModel *reion       = g_object_new (NC_TYPE_HIREION_CAMB, "reparam", reparam, "z_re", 9.0, NULL);
  guint i;

  ncm_model_free (NCM_MODEL (reion0));

  for (i = 0; i < 2; i++)
  {
    NcmSerialize *ser   = ncm_serialize_new ((i == 0) ? NCM_SERIALIZE_OPT_KEEP_SHARED : NCM_SERIALIZE_OPT_NONE);
    gchar *yaml         = ncm_serialize_to_yaml (ser, G_OBJECT (reion));
    NcmModel *reion_dup = NULL;
    NcmModel *bbn       = NCM_MODEL (nc_bbn_parametrized_new ());
    NcmReparam *kept    = NULL;
    NcHICosmo *cosmo;

    ncm_serialize_reset (ser, TRUE);
    reion_dup = NCM_MODEL (ncm_serialize_from_yaml (ser, yaml));

    g_assert_null (ncm_model_peek_reparam (reion_dup));
    g_object_get (reion_dup, "reparam", &kept, NULL);
    g_assert_true (NC_IS_HIREION_CAMB_REPARAM_TAU (kept));
    ncm_reparam_clear (&kept);
    ncm_assert_cmpdouble (ncm_model_orig_param_get (reion_dup, NC_HIREION_CAMB_HII_HEII_Z), ==, 9.0);

    cosmo = g_object_new (NC_TYPE_HICOSMO_DE_XCDM, "reion", reion_dup, "bbn", bbn, NULL);

    g_assert_true (NC_IS_HIREION_CAMB_REPARAM_TAU (ncm_model_peek_reparam (reion_dup)));
    ncm_assert_cmpdouble_e (ncm_model_param_get (reion_dup, NC_HIREION_CAMB_HII_HEII_Z), ==,
                            nc_hireion_get_tau (NC_HIREION (reion_dup), cosmo), TEST_TAU_RELTOL, 0.0);

    nc_hicosmo_free (cosmo);
    ncm_model_free (reion_dup);
    ncm_model_free (bbn);
    g_free (yaml);
    ncm_serialize_free (ser);
  }

  ncm_model_free (reion);
  ncm_reparam_free (reparam);
}

static void
test_nc_hireion_camb_reparam_tau_kept_abort (void)
{
  g_test_trap_subprocess ("/nc/hireion_camb_reparam_tau/kept/abort/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*ncm_model_param_get*keeps the reparametrization*NcHIReionCambReparamTau*");
}

/* The current parameters of a model that keeps the reparametrization are not defined. */
static void
test_nc_hireion_camb_reparam_tau_kept_abort_subprocess (void)
{
  NcHIReionCamb *reion0 = nc_hireion_camb_new ();
  NcmReparam *reparam   = NCM_REPARAM (nc_hireion_camb_reparam_tau_new (ncm_model_len (NCM_MODEL (reion0))));
  NcmModel *reion       = g_object_new (NC_TYPE_HIREION_CAMB, "reparam", reparam, NULL);

  ncm_model_param_get (reion, NC_HIREION_CAMB_HII_HEII_Z);
}

/*
 * A catalog of the model set, written to a FITS file and opened again, holds the
 * reparametrization with the same z_re and tau_reion: NcmMSetCatalogDesc copies the
 * model set, and the FITS storage writes it with NCM_SERIALIZE_OPT_NONE.
 */
static void
test_nc_hireion_camb_reparam_tau_catalog (TestTau *test, gconstpointer pdata)
{
  const gchar *names[]   = { "m2lnL", NULL };
  const gchar *symbols[] = { "-2\\ln(L)", NULL };
  GError *error          = NULL;
  gchar *tmpdir          = g_dir_make_tmp ("test_nc_hireion_camb_reparam_tau_XXXXXX", &error);
  gchar *filename        = g_build_filename (tmpdir, "catalog.fits", NULL);
  const gdouble z_re     = ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z);
  NcmMSetCatalogDesc *desc;
  NcmMSetCatalogStorageFits *storage_fits;
  NcmMSetCatalogDesc *desc_read;
  NcmModel *cosmo_read, *reion_read;

  g_assert_no_error (error);

  ncm_mset_param_set_ftype (test->mset, nc_hireion_id (), NC_HIREION_CAMB_HII_HEII_Z, NCM_PARAM_TYPE_FREE);
  ncm_mset_prepare_fparam_map (test->mset);

  desc = ncm_mset_catalog_desc_new (test->mset, 1, FALSE, names, symbols, 0, NCM_MSET_CATALOG_RTYPE_ESMCMC, &error);
  g_assert_no_error (error);

  storage_fits = ncm_mset_catalog_storage_fits_new (filename, FALSE, &error);
  g_assert_no_error (error);
  ncm_mset_catalog_storage_set_desc (NCM_MSET_CATALOG_STORAGE (storage_fits), desc, &error);
  g_assert_no_error (error);
  g_object_unref (storage_fits);

  storage_fits = ncm_mset_catalog_storage_fits_new (filename, TRUE, &error);
  g_assert_no_error (error);
  desc_read = ncm_mset_catalog_storage_peek_desc (NCM_MSET_CATALOG_STORAGE (storage_fits), &error);
  g_assert_no_error (error);
  g_assert_nonnull (desc_read);

  cosmo_read = ncm_mset_peek (ncm_mset_catalog_desc_peek_mset (desc_read), nc_hicosmo_id ());
  reion_read = ncm_model_peek_submodel_by_mid (cosmo_read, nc_hireion_id ());

  g_assert_true (NC_IS_HIREION_CAMB_REPARAM_TAU (ncm_model_peek_reparam (reion_read)));
  ncm_assert_cmpdouble (ncm_model_orig_param_get (reion_read, NC_HIREION_CAMB_HII_HEII_Z), ==, z_re);
  ncm_assert_cmpdouble_e (ncm_model_param_get (reion_read, NC_HIREION_CAMB_HII_HEII_Z), ==, TEST_TAU_INITIAL, TEST_TAU_RELTOL, 0.0);

  g_object_unref (storage_fits);
  ncm_mset_catalog_desc_free (desc);
  g_unlink (filename);
  g_rmdir (tmpdir);
  g_free (filename);
  g_free (tmpdir);
}

