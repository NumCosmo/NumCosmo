/***************************************************************************
 *            test_ncm_model_update.c
 *
 *  Mon November 30 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_ncm_model_update.c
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

/*
 * A reparametrization that copies the parameters unchanged and counts its conversions.
 * With n_trial > 0 its new2old also writes the first original parameter n_trial times
 * through ncm_model_orig_param_set(), as a root search inside a conversion does.
 */
#define TEST_TYPE_REPARAM_COUNT (test_reparam_count_get_type ())
G_DECLARE_FINAL_TYPE (TestReparamCount, test_reparam_count, TEST, REPARAM_COUNT, NcmReparam)

struct _TestReparamCount
{
  NcmReparam parent_instance;
  guint n_new2old;
  guint n_old2new;
  guint n_trial;
  guint seq;
};

G_DEFINE_TYPE (TestReparamCount, test_reparam_count, NCM_TYPE_REPARAM)

static guint test_reparam_count_seq = 0;

static gboolean
_test_reparam_count_new2old (NcmReparam *reparam, NcmModel *model)
{
  TestReparamCount *rc = TEST_REPARAM_COUNT (reparam);
  guint i;

  ncm_vector_memcpy (ncm_model_orig_params_peek_vector (model), ncm_reparam_peek_params (reparam));

  for (i = 0; i < rc->n_trial; i++)
    ncm_model_orig_param_set (model, 0, ncm_model_orig_param_get (model, 0));

  rc->n_new2old++;
  rc->seq = ++test_reparam_count_seq;

  return TRUE;
}

static gboolean
_test_reparam_count_old2new (NcmReparam *reparam, NcmModel *model)
{
  TestReparamCount *rc = TEST_REPARAM_COUNT (reparam);

  ncm_vector_memcpy (ncm_reparam_peek_params (reparam), ncm_model_orig_params_peek_vector (model));
  rc->n_old2new++;

  return TRUE;
}

static void
test_reparam_count_init (TestReparamCount *rc)
{
  rc->n_new2old = 0;
  rc->n_old2new = 0;
  rc->n_trial   = 0;
  rc->seq       = 0;
}

static void
test_reparam_count_class_init (TestReparamCountClass *klass)
{
  NcmReparamClass *reparam_class = NCM_REPARAM_CLASS (klass);

  reparam_class->new2old = &_test_reparam_count_new2old;
  reparam_class->old2new = &_test_reparam_count_old2new;
}

/*
 * A cosmology whose constructed changes the notification queue of GObject, to reproduce
 * a GObject that dispatches inside constructed (thaw before chaining up) or never at the
 * end of g_object_new() (freeze after chaining up).
 */
typedef enum _TestCosmoQueueMode
{
  TEST_COSMO_QUEUE_KEEP = 0,
  TEST_COSMO_QUEUE_THAW,
  TEST_COSMO_QUEUE_FREEZE,
} TestCosmoQueueMode;

#define TEST_TYPE_COSMO_QUEUE (test_cosmo_queue_get_type ())

/* NcHICosmoDEXcdm declares no autoptr cleanup, which G_DECLARE_FINAL_TYPE requires. */
typedef struct _TestCosmoQueue
{
  NcHICosmoDEXcdm parent_instance;
} TestCosmoQueue;

typedef struct _TestCosmoQueueClass
{
  NcHICosmoDEXcdmClass parent_class;
} TestCosmoQueueClass;

GType test_cosmo_queue_get_type (void);

G_DEFINE_TYPE (TestCosmoQueue, test_cosmo_queue, NC_TYPE_HICOSMO_DE_XCDM)

static TestCosmoQueueMode test_cosmo_queue_mode = TEST_COSMO_QUEUE_KEEP;

static void
_test_cosmo_queue_constructed (GObject *object)
{
  if (test_cosmo_queue_mode == TEST_COSMO_QUEUE_THAW)
    g_object_thaw_notify (object);

  /* Chain up : start */
  G_OBJECT_CLASS (test_cosmo_queue_parent_class)->constructed (object);

  if (test_cosmo_queue_mode == TEST_COSMO_QUEUE_FREEZE)
    g_object_freeze_notify (object);
}

static void
test_cosmo_queue_init (TestCosmoQueue *cq)
{
}

static void
test_cosmo_queue_class_init (TestCosmoQueueClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);

  object_class->constructed = &_test_cosmo_queue_constructed;
}

/* A cosmology with its three submodels, and the model set that holds them. */
typedef struct _TestNcmModelUpdate
{
  NcmModel *cosmo;
  NcmModel *reion;
  NcmModel *prim;
  NcmModel *bbn;
  NcmMSet *mset;
} TestNcmModelUpdate;

static void test_ncm_model_update_new (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_free (TestNcmModelUpdate *test, gconstpointer pdata);

static void test_ncm_model_update_input_models (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_host_edit (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_sibling_edit (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_orig_edit (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_order (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_trial_writes (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_set0_scope (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_once_fparams (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_once_param_set_vector (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_once_param_set_pi (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_reion_set_z_from_tau (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_reion_calc_z_from_tau (TestNcmModelUpdate *test, gconstpointer pdata);
static void test_ncm_model_update_absent_input (void);
static void test_ncm_model_update_cycle (void);
static void test_ncm_model_update_cycle_subprocess (void);
static void test_ncm_model_update_add_input_after_read (void);
static void test_ncm_model_update_add_input_after_read_subprocess (void);
static void test_ncm_model_update_queue_keep (void);
static void test_ncm_model_update_queue_thaw (void);
static void test_ncm_model_update_queue_thaw_subprocess (void);
static void test_ncm_model_update_queue_freeze (void);
static void test_ncm_model_update_queue_freeze_subprocess (void);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_set_nonfatal_assertions ();

  g_test_add ("/ncm/model/update/input_models", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_input_models, &test_ncm_model_update_free);
  g_test_add ("/ncm/model/update/host_edit", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_host_edit, &test_ncm_model_update_free);
  g_test_add ("/ncm/model/update/sibling_edit", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_sibling_edit, &test_ncm_model_update_free);
  g_test_add ("/ncm/model/update/orig_edit", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_orig_edit, &test_ncm_model_update_free);
  g_test_add ("/ncm/model/update/order", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_order, &test_ncm_model_update_free);
  g_test_add ("/ncm/model/update/trial_writes", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_trial_writes, &test_ncm_model_update_free);
  g_test_add ("/ncm/model/update/set0_scope", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_set0_scope, &test_ncm_model_update_free);
  g_test_add ("/ncm/model/update/once/fparams", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_once_fparams, &test_ncm_model_update_free);
  g_test_add ("/ncm/model/update/once/param_set_vector", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_once_param_set_vector, &test_ncm_model_update_free);
  g_test_add ("/ncm/model/update/once/param_set_pi", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_once_param_set_pi, &test_ncm_model_update_free);

  g_test_add ("/ncm/model/update/reion/set_z_from_tau", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_reion_set_z_from_tau, &test_ncm_model_update_free);
  g_test_add ("/ncm/model/update/reion/calc_z_from_tau", TestNcmModelUpdate, NULL,
              &test_ncm_model_update_new, &test_ncm_model_update_reion_calc_z_from_tau, &test_ncm_model_update_free);

  g_test_add_func ("/ncm/model/update/absent_input", &test_ncm_model_update_absent_input);
  g_test_add_func ("/ncm/model/update/cycle", &test_ncm_model_update_cycle);
  g_test_add_func ("/ncm/model/update/cycle/subprocess", &test_ncm_model_update_cycle_subprocess);
  g_test_add_func ("/ncm/model/update/add_input_after_read", &test_ncm_model_update_add_input_after_read);
  g_test_add_func ("/ncm/model/update/add_input_after_read/subprocess", &test_ncm_model_update_add_input_after_read_subprocess);
  g_test_add_func ("/ncm/model/update/queue/keep", &test_ncm_model_update_queue_keep);
  g_test_add_func ("/ncm/model/update/queue/thaw", &test_ncm_model_update_queue_thaw);
  g_test_add_func ("/ncm/model/update/queue/thaw/subprocess", &test_ncm_model_update_queue_thaw_subprocess);
  g_test_add_func ("/ncm/model/update/queue/freeze", &test_ncm_model_update_queue_freeze);
  g_test_add_func ("/ncm/model/update/queue/freeze/subprocess", &test_ncm_model_update_queue_freeze_subprocess);

  g_test_run ();
}

/*
 * A counting reparametrization for @model with the input models @mid0 and @mid1 (a
 * negative id is skipped), not yet set on @model.
 */
static TestReparamCount *
_test_reparam_count_new (NcmModel *model, NcmModelID mid0, NcmModelID mid1)
{
  TestReparamCount *rc = g_object_new (TEST_TYPE_REPARAM_COUNT,
                                       "length", ncm_model_len (model),
                                       NULL);

  ncm_reparam_set_compat_type (NCM_REPARAM (rc), NCM_TYPE_MODEL);

  if (mid0 >= 0)
    ncm_reparam_add_input_model (NCM_REPARAM (rc), mid0);

  if (mid1 >= 0)
    ncm_reparam_add_input_model (NCM_REPARAM (rc), mid1);

  return rc;
}

/* Sets @rc on @model and clears its counters: ncm_model_set_reparam() runs one old2new. */
static void
_test_reparam_count_attach (TestReparamCount *rc, NcmModel *model)
{
  ncm_model_set_reparam (model, NCM_REPARAM (rc), NULL);
  g_assert_cmpuint (rc->n_old2new, ==, 1);

  rc->n_new2old = 0;
  rc->n_old2new = 0;
}

/* The index of the parameter @pid of @model in a model set. */
static NcmMSetPIndex
_test_ncm_model_update_pi (NcmModel *model, guint pid)
{
  NcmMSetPIndex pi = {ncm_model_id (model), pid};

  return pi;
}

static void
test_ncm_model_update_new (TestNcmModelUpdate *test, gconstpointer pdata)
{
  test->reion = NCM_MODEL (nc_hireion_camb_new ());
  test->prim  = NCM_MODEL (nc_hiprim_power_law_new ());
  test->bbn   = NCM_MODEL (nc_bbn_parametrized_new ());
  test->cosmo = g_object_new (NC_TYPE_HICOSMO_DE_XCDM,
                              "reion", test->reion,
                              "prim", test->prim,
                              "bbn", test->bbn,
                              NULL);
  test->mset = ncm_mset_new (test->cosmo, NULL, NULL);

  g_assert_true (ncm_model_peek_host (test->reion) == test->cosmo);
  g_assert_true (ncm_model_peek_host (test->prim) == test->cosmo);
  g_assert_true (ncm_model_peek_host (test->bbn) == test->cosmo);
}

static void
test_ncm_model_update_free (TestNcmModelUpdate *test, gconstpointer pdata)
{
  ncm_mset_free (test->mset);
  ncm_model_free (test->cosmo);
  ncm_model_free (test->reion);
  ncm_model_free (test->prim);
  ncm_model_free (test->bbn);
}

/* The declared input models are read back in the order declared, without duplicates. */
static void
test_ncm_model_update_input_models (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc = _test_reparam_count_new (test->reion, nc_hicosmo_id (), nc_bbn_id ());
  NcmReparam *reparam  = NCM_REPARAM (rc);
  NcmReparam *tau      = NCM_REPARAM (nc_hireion_camb_reparam_tau_new (ncm_model_len (test->reion)));

  ncm_reparam_add_input_model (reparam, nc_hicosmo_id ());

  g_assert_cmpuint (ncm_reparam_get_input_models_len (reparam), ==, 2);
  g_assert_cmpint (ncm_reparam_get_input_model (reparam, 0), ==, nc_hicosmo_id ());
  g_assert_cmpint (ncm_reparam_get_input_model (reparam, 1), ==, nc_bbn_id ());

  g_assert_cmpuint (ncm_reparam_get_input_models_len (tau), ==, 2);
  g_assert_cmpint (ncm_reparam_get_input_model (tau, 0), ==, nc_hicosmo_id ());
  g_assert_cmpint (ncm_reparam_get_input_model (tau, 1), ==, nc_bbn_id ());

  ncm_reparam_free (tau);
  ncm_reparam_free (reparam);
}

/*
 * A write on the host converts the submodel that declares the host as input, once and
 * with a pkey increment; a write on a model that is not declared converts nothing.
 */
static void
test_ncm_model_update_host_edit (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc = _test_reparam_count_new (test->reion, nc_hicosmo_id (), -1);
  guint64 pkey;

  _test_reparam_count_attach (rc, test->reion);

  pkey = ncm_model_state_get_pkey (test->reion);
  ncm_model_param_set (test->cosmo, NC_HICOSMO_DE_H0, 71.0);

  g_assert_cmpuint (rc->n_new2old, ==, 1);
  g_assert_cmpuint (rc->n_old2new, ==, 0);
  g_assert_cmpuint (ncm_model_state_get_pkey (test->reion), ==, pkey + 1);

  ncm_model_param_set (test->bbn, NC_BBN_PARAMETRIZED_YP_4HE, 0.26);
  ncm_model_param_set (test->prim, 0, 3.1);

  g_assert_cmpuint (rc->n_new2old, ==, 1);
  g_assert_cmpuint (ncm_model_state_get_pkey (test->reion), ==, pkey + 1);

  ncm_reparam_free (NCM_REPARAM (rc));
}

/* A write on a submodel converts the other submodel that declares it as input. */
static void
test_ncm_model_update_sibling_edit (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc = _test_reparam_count_new (test->reion, nc_bbn_id (), -1);

  _test_reparam_count_attach (rc, test->reion);

  ncm_model_param_set (test->bbn, NC_BBN_PARAMETRIZED_YP_4HE, 0.26);
  g_assert_cmpuint (rc->n_new2old, ==, 1);

  ncm_model_param_set (test->cosmo, NC_HICOSMO_DE_H0, 71.0);
  g_assert_cmpuint (rc->n_new2old, ==, 1);

  ncm_reparam_free (NCM_REPARAM (rc));
}

/*
 * A write of the original parameters of an input model runs new2old on the model that
 * declares it; a write of the original parameters of the reparametrized model runs its
 * old2new only.
 */
static void
test_ncm_model_update_orig_edit (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc = _test_reparam_count_new (test->reion, nc_hicosmo_id (), -1);

  _test_reparam_count_attach (rc, test->reion);

  ncm_model_orig_param_set (test->cosmo, NC_HICOSMO_DE_H0, 71.0);
  g_assert_cmpuint (rc->n_new2old, ==, 1);
  g_assert_cmpuint (rc->n_old2new, ==, 0);

  ncm_model_orig_param_set (test->reion, 0, 9.0);
  g_assert_cmpuint (rc->n_new2old, ==, 1);
  g_assert_cmpuint (rc->n_old2new, ==, 1);
  ncm_assert_cmpdouble (ncm_model_param_get (test->reion, 0), ==, 9.0);

  ncm_reparam_free (NCM_REPARAM (rc));
}

/*
 * The conversions follow the declared inputs, against the slot order (reion, prim, bbn):
 * with reion reading bbn and prim reading reion, a write on bbn converts bbn, then
 * reion, then prim, each once.
 */
static void
test_ncm_model_update_order (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc_bbn   = _test_reparam_count_new (test->bbn, -1, -1);
  TestReparamCount *rc_reion = _test_reparam_count_new (test->reion, nc_bbn_id (), -1);
  TestReparamCount *rc_prim  = _test_reparam_count_new (test->prim, nc_hireion_id (), -1);

  _test_reparam_count_attach (rc_prim, test->prim);
  _test_reparam_count_attach (rc_reion, test->reion);
  _test_reparam_count_attach (rc_bbn, test->bbn);

  ncm_model_param_set (test->bbn, NC_BBN_PARAMETRIZED_YP_4HE, 0.26);

  g_assert_cmpuint (rc_bbn->n_new2old, ==, 1);
  g_assert_cmpuint (rc_reion->n_new2old, ==, 1);
  g_assert_cmpuint (rc_prim->n_new2old, ==, 1);
  g_assert_cmpuint (rc_bbn->seq, <, rc_reion->seq);
  g_assert_cmpuint (rc_reion->seq, <, rc_prim->seq);

  ncm_reparam_free (NCM_REPARAM (rc_bbn));
  ncm_reparam_free (NCM_REPARAM (rc_reion));
  ncm_reparam_free (NCM_REPARAM (rc_prim));
}

/*
 * The writes a conversion makes on its own model do not start conversions of the models
 * that read it: with three trial writes in the conversion of reion, prim is converted
 * once.
 */
static void
test_ncm_model_update_trial_writes (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc_reion = _test_reparam_count_new (test->reion, nc_hicosmo_id (), -1);
  TestReparamCount *rc_prim  = _test_reparam_count_new (test->prim, nc_hireion_id (), -1);

  rc_reion->n_trial = 3;

  _test_reparam_count_attach (rc_reion, test->reion);
  _test_reparam_count_attach (rc_prim, test->prim);

  ncm_model_param_set (test->cosmo, NC_HICOSMO_DE_H0, 71.0);

  g_assert_cmpuint (rc_reion->n_new2old, ==, 1);
  g_assert_cmpuint (rc_reion->n_old2new, ==, 3);
  g_assert_cmpuint (rc_prim->n_new2old, ==, 1);
  g_assert_cmpuint (rc_prim->n_old2new, ==, 0);

  ncm_reparam_free (NCM_REPARAM (rc_reion));
  ncm_reparam_free (NCM_REPARAM (rc_prim));
}

/*
 * ncm_model_param_set0() keeps its scope: the update of another model of the same host
 * does not convert the model written with it; its own update does.
 */
static void
test_ncm_model_update_set0_scope (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc   = _test_reparam_count_new (test->prim, -1, -1);
  const gdouble orig_val = ncm_model_orig_param_get (test->prim, 0);

  _test_reparam_count_attach (rc, test->prim);

  ncm_model_param_set0 (test->prim, 0, orig_val + 0.5);
  ncm_model_params_update (test->bbn);

  g_assert_cmpuint (rc->n_new2old, ==, 0);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (test->prim, 0), ==, orig_val);

  ncm_model_params_update (test->prim);

  g_assert_cmpuint (rc->n_new2old, ==, 1);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (test->prim, 0), ==, orig_val + 0.5);

  ncm_reparam_free (NCM_REPARAM (rc));
}

/*
 * One fit vector that writes the cosmology, bbn and reion converts reion once, although
 * reion is written and both of its input models change.
 */
static void
test_ncm_model_update_once_fparams (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc     = _test_reparam_count_new (test->reion, nc_hicosmo_id (), nc_bbn_id ());
  const NcmMSetPIndex pi[] = {
    _test_ncm_model_update_pi (test->cosmo, NC_HICOSMO_DE_H0),
    _test_ncm_model_update_pi (test->bbn, NC_BBN_PARAMETRIZED_YP_4HE),
    _test_ncm_model_update_pi (test->reion, 0),
  };
  const gdouble val[] = {71.0, 0.26, 9.0};
  NcmVector *x        = ncm_vector_new (3);
  guint i;

  _test_reparam_count_attach (rc, test->reion);

  ncm_mset_param_set_all_ftype (test->mset, NCM_PARAM_TYPE_FIXED);

  for (i = 0; i < 3; i++)
    ncm_mset_param_set_ftype (test->mset, pi[i].mid, pi[i].pid, NCM_PARAM_TYPE_FREE);

  ncm_mset_prepare_fparam_map (test->mset);
  g_assert_cmpuint (ncm_mset_fparams_len (test->mset), ==, 3);

  for (i = 0; i < 3; i++)
    ncm_vector_set (x, ncm_mset_fparam_get_fpi (test->mset, pi[i].mid, pi[i].pid), val[i]);

  ncm_mset_fparams_set_vector (test->mset, x);

  g_assert_cmpuint (rc->n_new2old, ==, 1);

  for (i = 0; i < 3; i++)
    ncm_assert_cmpdouble (ncm_mset_orig_param_get (test->mset, pi[i].mid, pi[i].pid), ==, val[i]);

  ncm_vector_free (x);
  ncm_reparam_free (NCM_REPARAM (rc));
}

/* ncm_mset_param_set_vector() writes every model and converts reion once. */
static void
test_ncm_model_update_once_param_set_vector (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc = _test_reparam_count_new (test->reion, nc_hicosmo_id (), nc_bbn_id ());
  NcmVector *params    = ncm_vector_new (ncm_mset_total_len (test->mset));

  _test_reparam_count_attach (rc, test->reion);

  ncm_mset_param_get_vector (test->mset, params);
  ncm_vector_scale (params, 1.01);
  ncm_mset_param_set_vector (test->mset, params);

  g_assert_cmpuint (rc->n_new2old, ==, 1);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (test->reion, 0), ==, ncm_model_param_get (test->reion, 0));

  ncm_vector_free (params);
  ncm_reparam_free (NCM_REPARAM (rc));
}

/* ncm_mset_param_set_pi() on the cosmology, bbn and reion converts reion once. */
static void
test_ncm_model_update_once_param_set_pi (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc = _test_reparam_count_new (test->reion, nc_hicosmo_id (), nc_bbn_id ());
  NcmMSetPIndex pi[]   = {
    _test_ncm_model_update_pi (test->cosmo, NC_HICOSMO_DE_H0),
    _test_ncm_model_update_pi (test->bbn, NC_BBN_PARAMETRIZED_YP_4HE),
    _test_ncm_model_update_pi (test->reion, 0),
  };
  const gdouble val[] = {71.0, 0.26, 9.0};
  guint i;

  _test_reparam_count_attach (rc, test->reion);

  ncm_mset_param_set_pi (test->mset, pi, val, 3);

  g_assert_cmpuint (rc->n_new2old, ==, 1);

  for (i = 0; i < 3; i++)
    ncm_assert_cmpdouble (ncm_mset_orig_param_get (test->mset, pi[i].mid, pi[i].pid), ==, val[i]);

  ncm_reparam_free (NCM_REPARAM (rc));
}

/*
 * nc_hireion_camb_set_z_from_tau() on the reionization submodel, an input model of the
 * reparametrization of prim, runs one conversion: the trial redshifts of its root
 * search run none.
 */
static void
test_ncm_model_update_reion_set_z_from_tau (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc = _test_reparam_count_new (test->prim, nc_hireion_id (), -1);

  _test_reparam_count_attach (rc, test->prim);

  nc_hireion_camb_set_z_from_tau (NC_HIREION_CAMB (test->reion), 0.07, NULL);

  g_assert_cmpuint (rc->n_new2old, ==, 1);
  ncm_assert_cmpdouble_e (nc_hireion_get_tau (NC_HIREION (test->reion), NC_HICOSMO (test->cosmo)), ==, 0.07, 1.0e-6, 0.0);

  ncm_reparam_free (NCM_REPARAM (rc));
}

/*
 * nc_hireion_camb_calc_z_from_tau() changes no model: the redshift of reionization and
 * the pkey of prim are the same after it, and no conversion runs.
 */
static void
test_ncm_model_update_reion_calc_z_from_tau (TestNcmModelUpdate *test, gconstpointer pdata)
{
  TestReparamCount *rc = _test_reparam_count_new (test->prim, nc_hireion_id (), -1);
  gdouble z_re, z_calc;
  guint64 pkey;

  _test_reparam_count_attach (rc, test->prim);

  z_re   = ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z);
  pkey   = ncm_model_state_get_pkey (test->prim);
  z_calc = nc_hireion_camb_calc_z_from_tau (NC_HIREION_CAMB (test->reion), NC_HICOSMO (test->cosmo), 0.07);

  g_assert_cmpuint (rc->n_new2old, ==, 0);
  g_assert_cmpuint (ncm_model_state_get_pkey (test->prim), ==, pkey);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z), ==, z_re);
  ncm_assert_cmpdouble (z_calc, !=, z_re);

  nc_hireion_camb_set_z_from_tau (NC_HIREION_CAMB (test->reion), 0.07, NULL);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (test->reion, NC_HIREION_CAMB_HII_HEII_Z), ==, z_calc);

  ncm_reparam_free (NCM_REPARAM (rc));
}

/* An input model that is not attached is ignored: a model without a host updates alone. */
static void
test_ncm_model_update_absent_input (void)
{
  NcmModel *reion      = NCM_MODEL (nc_hireion_camb_new ());
  TestReparamCount *rc = _test_reparam_count_new (reion, nc_hicosmo_id (), nc_bbn_id ());

  _test_reparam_count_attach (rc, reion);

  ncm_model_param_set (reion, 0, 9.0);

  g_assert_cmpuint (rc->n_new2old, ==, 1);
  ncm_assert_cmpdouble (ncm_model_orig_param_get (reion, 0), ==, 9.0);

  ncm_reparam_free (NCM_REPARAM (rc));
  ncm_model_free (reion);
}

static void
test_ncm_model_update_cycle (void)
{
  g_test_trap_subprocess ("/ncm/model/update/cycle/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*depend on each other in a cycle*");
}

/* reion reading prim and prim reading reion: setting the second reparametrization aborts. */
static void
test_ncm_model_update_cycle_subprocess (void)
{
  TestNcmModelUpdate test;
  TestReparamCount *rc_reion, *rc_prim;

  test_ncm_model_update_new (&test, NULL);

  rc_reion = _test_reparam_count_new (test.reion, nc_hiprim_id (), -1);
  rc_prim  = _test_reparam_count_new (test.prim, nc_hireion_id (), -1);

  ncm_model_set_reparam (test.reion, NCM_REPARAM (rc_reion), NULL);
  ncm_model_set_reparam (test.prim, NCM_REPARAM (rc_prim), NULL);
}

static void
test_ncm_model_update_add_input_after_read (void)
{
  g_test_trap_subprocess ("/ncm/model/update/add_input_after_read/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*were already read*");
}

/* Once the reparametrization is set on a model, its input models are fixed. */
static void
test_ncm_model_update_add_input_after_read_subprocess (void)
{
  NcmModel *reion      = NCM_MODEL (nc_hireion_camb_new ());
  TestReparamCount *rc = _test_reparam_count_new (reion, nc_hicosmo_id (), -1);

  ncm_model_set_reparam (reion, NCM_REPARAM (rc), NULL);
  ncm_reparam_add_input_model (NCM_REPARAM (rc), nc_bbn_id ());
}

/* A model built by g_object_new() is added to a model set. */
static void
test_ncm_model_update_queue_keep (void)
{
  NcmModel *cosmo;
  NcmMSet *mset;

  test_cosmo_queue_mode = TEST_COSMO_QUEUE_KEEP;

  cosmo = g_object_new (TEST_TYPE_COSMO_QUEUE, NULL);
  mset  = ncm_mset_new (cosmo, NULL, NULL);

  g_assert_true (ncm_mset_peek (mset, nc_hicosmo_id ()) == cosmo);

  ncm_mset_free (mset);
  ncm_model_free (cosmo);
}

static void
test_ncm_model_update_queue_thaw (void)
{
  g_test_trap_subprocess ("/ncm/model/update/queue/thaw/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*dispatched a notification of `TestCosmoQueue' inside its constructed*");
}

/* Notifications not held during construction: the construction aborts. */
static void
test_ncm_model_update_queue_thaw_subprocess (void)
{
  test_cosmo_queue_mode = TEST_COSMO_QUEUE_THAW;

  g_object_new (TEST_TYPE_COSMO_QUEUE, NULL);
}

static void
test_ncm_model_update_queue_freeze (void)
{
  g_test_trap_subprocess ("/ncm/model/update/queue/freeze/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*construction of `TestCosmoQueue' ended without dispatching*");
}

/* Notifications never dispatched at the end of construction: adding the model aborts. */
static void
test_ncm_model_update_queue_freeze_subprocess (void)
{
  NcmModel *cosmo;

  test_cosmo_queue_mode = TEST_COSMO_QUEUE_FREEZE;

  cosmo = g_object_new (TEST_TYPE_COSMO_QUEUE, NULL);
  ncm_mset_new (cosmo, NULL, NULL);
}

