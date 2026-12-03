/***************************************************************************
 *            ncm_model.c
 *
 *  Fri February 24 21:18:21 2012
 *  Copyright  2012  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Sandro Dias Pinto Vitenti 2012 <vitenti@uel.br>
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

/**
 * NcmModel:
 *
 * Abstract class for a model: a vector of parameters with their descriptions.
 *
 * A subclass declares, in its class initialization, scalar parameters
 * (ncm_model_class_set_sparam()) and vector parameters (ncm_model_class_set_vparam()),
 * which become the properties `name` and `name-fit` for a scalar, and `name`,
 * `name-length` and `name-fit` for a vector; the parameters are laid out scalars first,
 * then each vector (ncm_model_vparam_index()). Every parameter starts FIXED;
 * ncm_model_params_set_default_ftype() applies the fit types of the descriptions.
 * Submodels are attached at construction, through the slots declared with
 * ncm_model_class_set_submodel().
 *
 * A #NcmReparam, once set (ncm_model_set_reparam()), defines the current parameters:
 * the ncm_model_param_*() functions read and write them and the ncm_model_orig_param_*()
 * functions the original ones, kept in step on every update. Every change of the
 * parameters increments the pkey (ncm_model_state_get_pkey()) that #NcmModelCtrl
 * compares. A reparametrization that reads the host or another submodel of the host
 * (ncm_reparam_add_input_model()) is converted again when that model changes, see
 * ncm_model_params_update(). A reparametrization whose class requires a host
 * (ncm_reparam_requires_host()), given as the NcmModel:reparam property of a model
 * without a constructed host, is kept and set when the host is constructed: at the end
 * of g_object_new(), after all its properties, see NcmModel:reparam. Models are combined
 * in an #NcmMSet by their registered model id.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "ncm/model/ncm_model.h"
#include "ncm/model/ncm_model_private.h"
#include "ncm/model/ncm_mset.h"
#include "ncm/core/ncm_serialize.h"
#include "ncm/core/ncm_cfg.h"
#include "ncm/core/ncm_util.h"
#include "ncm/core/ncm_obj_array.h"

/* The recorded parameter write of a model: none, the current or the original parameters. */
typedef enum _NcmModelEdit
{
  NCM_MODEL_EDIT_NONE = 0,
  NCM_MODEL_EDIT_NEW,
  NCM_MODEL_EDIT_ORIG,
} NcmModelEdit;

typedef struct _NcmModelPrivate
{
  NcmReparam *reparam;
  NcmObjArray *sparams;
  NcmVector *params;
  NcmVector *p;
  GArray *sparam_modified;
  GArray *vparam_pos;
  GArray *vparam_len;
  GArray *ptypes;
  GHashTable *sparams_name_id;
  GHashTable *submodel_mid_pos;
  GPtrArray *submodel_array;
  guint total_len;
  guint64 pkey;
  guint64 skey;
  guint64 slkey[NCM_MODEL_MAX_STATES];
  gdouble *params_ptr;
  gboolean constructed;

  /* Weak reference to the host this model is a submodel of, set once by
   * _ncm_model_add_submodel(); submodels are never replaced or detached, so it
   * changes only when the host is freed. */
  GWeakRef host_wr;

  /*
   * State of the update of a host and its submodels, see _ncm_model_edit(). The first
   * four fields are used on the host only: the order in which the host and its
   * submodels are converted, whether that order is current, whether an update is
   * running, and the number of open batches (_ncm_model_batch_begin()). Every model
   * holds its own recorded write and whether it changed in the running update.
   */
  GPtrArray *update_order;
  gboolean update_order_valid;
  gboolean update_running;
  guint batch_depth;
  NcmModelEdit edit;
  gboolean changed;

  /*
   * Construction of a host, see _ncm_model_dispatch_properties_changed(): a
   * reparametrization given as property and kept until the host is constructed, whether
   * the end of construction is still to be dispatched, and whether the notification that
   * marks it is being queued.
   */
  NcmReparam *pending_reparam;
  gboolean ready_pending;
  gboolean in_ready_notify;
} NcmModelPrivate;

enum
{
  PROP_0,
  PROP_NAME,
  PROP_NICK,
  PROP_SPARAMS_LEN,
  PROP_VPARAMS_LEN,
  PROP_IMPLEMENTATION,
  PROP_SPARAM_ARRAY,
  PROP_PTYPES,
  PROP_REPARAM,
  PROP_SUBMODEL_ARRAY,
};

/* *INDENT-OFF* */
G_DEFINE_QUARK (ncm-model-error, ncm_model_error) 
/* *INDENT-ON* */

G_DEFINE_ABSTRACT_TYPE_WITH_PRIVATE (NcmModel, ncm_model, G_TYPE_OBJECT)

static gboolean _ncm_model_class_param_was_removed (NcmModelClass *model_class, const gchar *name);

static GParamSpec *_ncm_model_submodel_array_pspec = NULL;

static GArray *_ncm_model_class_removed_indices (NcmModelClass *model_class);
static gint _ncm_model_cmp_guint (gconstpointer a, gconstpointer b);

typedef struct _NcmModelSubmodelSlot
{
  gchar *name;
  gchar *symbol;
  GType submodel_type;
} NcmModelSubmodelSlot;

/* LCOV_EXCL_START: a class's slot array is only freed on class
 * destruction, which never happens for static types. */
static void
_ncm_model_submodel_slot_free (gpointer ptr)
{
  NcmModelSubmodelSlot *slot = ptr;

  g_free (slot->name);
  g_free (slot->symbol);
  g_slice_free (NcmModelSubmodelSlot, slot);
}

/* LCOV_EXCL_STOP */

static void
ncm_model_init (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  gint i;

  self->sparams         = g_ptr_array_new_with_free_func ((GDestroyNotify) & ncm_sparam_free);
  self->sparams_name_id = g_hash_table_new_full (&g_str_hash, &g_str_equal, &g_free, NULL);
  self->sparam_modified = g_array_new (FALSE, TRUE, sizeof (gboolean));
  self->params          = NULL;
  self->params_ptr      = NULL;
  self->p               = NULL;
  self->vparam_len      = g_array_sized_new (TRUE, TRUE, sizeof (guint), 0);
  self->vparam_pos      = g_array_sized_new (TRUE, TRUE, sizeof (guint), 0);
  self->pkey            = 1;
  self->skey            = 0;

  for (i = 0; i < NCM_MODEL_MAX_STATES; i++)
    self->slkey[i] = 0;

  self->reparam          = NULL;
  self->ptypes           = g_array_new (FALSE, TRUE, sizeof (NcmParamType));
  self->submodel_array   = g_ptr_array_new ();
  self->submodel_mid_pos = g_hash_table_new_full (g_direct_hash, g_direct_equal, NULL, NULL);
  self->constructed      = FALSE;

  g_weak_ref_init (&self->host_wr, NULL);

  self->update_order       = g_ptr_array_new ();
  self->update_order_valid = FALSE;
  self->update_running     = FALSE;
  self->batch_depth        = 0;
  self->edit               = NCM_MODEL_EDIT_NONE;
  self->changed            = FALSE;
  self->pending_reparam    = NULL;
  self->ready_pending      = FALSE;
  self->in_ready_notify    = FALSE;

  g_ptr_array_set_free_func (self->submodel_array, (GDestroyNotify) ncm_model_free);
}

static void
_ncm_model_set_sparams (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  NcmModelClass *model_class   = NCM_MODEL_GET_CLASS (model);
  guint i;

  g_hash_table_remove_all (self->sparams_name_id);
  g_ptr_array_set_size (self->sparams, 0);
  g_ptr_array_set_size (self->sparams, self->total_len);
  g_array_set_size (self->sparam_modified, self->total_len);

  for (i = 0; i < model_class->sparam_len; i++)
  {
    NcmSParam *sp = g_ptr_array_index (model_class->sparam, i);

    g_array_index (self->ptypes, NcmParamType, i)      = NCM_PARAM_TYPE_FIXED;
    g_ptr_array_index (self->sparams, i)               = ncm_sparam_copy (sp);
    g_array_index (self->sparam_modified, gboolean, i) = FALSE;
    g_hash_table_insert (self->sparams_name_id, g_strdup (ncm_sparam_name (sp)), GUINT_TO_POINTER (i));
  }

  for (i = 0; i < model_class->vparam_len; i++)
  {
    const guint len = g_array_index (self->vparam_len, guint, i);
    const guint pos = g_array_index (self->vparam_pos, guint, i);
    NcmVParam *vp   = ncm_vparam_copy (g_ptr_array_index (model_class->vparam, i));
    guint j;

    ncm_vparam_set_len (vp, len);

    for (j = 0; j < len; j++)
    {
      const guint n = pos + j;
      NcmSParam *sp = ncm_vparam_peek_sparam (vp, j);

      g_array_index (self->ptypes, NcmParamType, n)      = NCM_PARAM_TYPE_FIXED;
      g_ptr_array_index (self->sparams, n)               = ncm_sparam_ref (sp);
      g_array_index (self->sparam_modified, gboolean, n) = FALSE;
      g_hash_table_insert (self->sparams_name_id, g_strdup (ncm_sparam_name (sp)), GUINT_TO_POINTER (n));
    }

    ncm_vparam_free (vp);
  }
}

static void
_ncm_model_set_sparams_from_dict (NcmModel *model, NcmObjDictInt *modified_sparams)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  if (modified_sparams != NULL)
  {
    GHashTableIter iter;
    gint *key;
    NcmSParam *value;

    g_hash_table_iter_init (&iter, modified_sparams);

    while (g_hash_table_iter_next (&iter, (gpointer *) &key, (gpointer *) &value))
    {
      const gchar *name = ncm_sparam_name (value);
      gpointer n_ptr;
      guint n;
      NcmSParam *current_sp;

      /* Placed by name: removing a parameter shifts the index of every later one. */
      if (!g_hash_table_lookup_extended (self->sparams_name_id, name, NULL, &n_ptr))
      {
        if (_ncm_model_class_param_was_removed (NCM_MODEL_GET_CLASS (model), name))
          continue;

        g_error ("_ncm_model_set_sparams_from_dict: model `%s' has no parameter `%s'.",
                 G_OBJECT_TYPE_NAME (model), name);
      }

      n          = GPOINTER_TO_UINT (n_ptr);
      current_sp = g_ptr_array_index (self->sparams, n);
      g_assert_nonnull (current_sp);

      g_hash_table_remove (self->sparams_name_id, ncm_sparam_name (current_sp));
      ncm_sparam_clear ((NcmSParam **) &g_ptr_array_index (self->sparams, n));

      g_array_index (self->sparam_modified, gboolean, n) = TRUE;
      g_ptr_array_index (self->sparams, n)               = ncm_sparam_copy (value);
      g_hash_table_insert (self->sparams_name_id, g_strdup (ncm_sparam_name (value)), GUINT_TO_POINTER (n));
    }
  }
}

static void
_ncm_model_constructed (GObject *object)
{
  /* Chain up : start */
  G_OBJECT_CLASS (ncm_model_parent_class)->constructed (object);
  {
    NcmModel *model              = NCM_MODEL (object);
    NcmModelPrivate * const self = ncm_model_get_instance_private (model);
    NcmModelClass *model_class   = NCM_MODEL_GET_CLASS (model);
    guint i;

    self->total_len = model_class->sparam_len;

    for (i = 0; i < model_class->vparam_len; i++)
    {
      g_array_index (self->vparam_pos, guint, i) = self->total_len;
      self->total_len                           += g_array_index (self->vparam_len, guint, i);
    }

    /* A model without parameters keeps a one-element placeholder. No parameter ever sets
     * it, so it is zeroed here: ncm_model_params_equal() and every other reader of the
     * whole vector would otherwise read uninitialized memory. */
    self->params = ncm_vector_new (self->total_len == 0 ? 1 : self->total_len);
    ncm_vector_set_zero (self->params);
    self->params_ptr = ncm_vector_data (self->params);
    self->p          = ncm_vector_ref (self->params);
    g_array_set_size (self->ptypes, self->total_len);
    _ncm_model_set_sparams (model);
    ncm_model_params_set_default (model);

    self->constructed = TRUE;

    /* GObject holds this notification until g_object_new() has set every property and
     * dispatches it then, see _ncm_model_dispatch_properties_changed(). */
    self->ready_pending   = TRUE;
    self->in_ready_notify = TRUE;
    g_object_notify_by_pspec (object, _ncm_model_submodel_array_pspec);
    self->in_ready_notify = FALSE;
  }
}

static void _ncm_model_set_pending_reparams (NcmModel *model);

/*
 * The end of the construction of @object: the first dispatch after _ncm_model_constructed()
 * queued its notification, at the end of g_object_new(). It sets the reparametrizations
 * kept by the submodels (NcmModel:reparam) and chains up. A dispatch while that
 * notification is being queued means GObject does not hold notifications during
 * construction, and aborts.
 */
static void
_ncm_model_dispatch_properties_changed (GObject *object, guint n_pspecs, GParamSpec **pspecs)
{
  NcmModel *model              = NCM_MODEL (object);
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  if (self->in_ready_notify)
    g_error ("_ncm_model_dispatch_properties_changed: GObject dispatched a notification of `%s' "
             "inside its constructed: NcmModel requires notifications to be held until the "
             "end of g_object_new().", G_OBJECT_TYPE_NAME (object));

  if (self->ready_pending)
  {
    self->ready_pending = FALSE;
    _ncm_model_set_pending_reparams (model);
  }

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_model_parent_class)->dispatch_properties_changed (object, n_pspecs, pspecs);
}

/* Whether @model is attached to a host whose construction has ended. */
static gboolean
_ncm_model_host_is_ready (NcmModel *model)
{
  NcmModel *host = ncm_model_peek_host (model);

  if (host == NULL)
  {
    return FALSE;
  }
  else
  {
    NcmModelPrivate * const host_self = ncm_model_get_instance_private (host);

    return host_self->constructed && !host_self->ready_pending;
  }
}

/* Sets the reparametrization kept by each submodel of @model, see NcmModel:reparam. */
static void
_ncm_model_set_pending_reparams (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  guint i;

  for (i = 0; i < self->submodel_array->len; i++)
  {
    NcmModel *submodel                    = g_ptr_array_index (self->submodel_array, i);
    NcmModelPrivate * const submodel_self = ncm_model_get_instance_private (submodel);

    if (submodel_self->pending_reparam != NULL)
    {
      NcmReparam *reparam = submodel_self->pending_reparam;

      submodel_self->pending_reparam = NULL;
      ncm_model_set_reparam (submodel, reparam, NULL);
      ncm_reparam_free (reparam);
    }
  }
}

/*
 * The setter of NcmModel:reparam: keeps a reparametrization that requires a host while
 * @model has no constructed host, and sets any other one.
 */
static void
_ncm_model_set_reparam_property (NcmModel *model, NcmReparam *reparam)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  if ((reparam != NULL) && ncm_reparam_requires_host (reparam) && !_ncm_model_host_is_ready (model))
  {
    ncm_reparam_ref (reparam);
    ncm_reparam_clear (&self->pending_reparam);
    self->pending_reparam = reparam;
  }
  else
  {
    ncm_model_set_reparam (model, reparam, NULL);
  }
}

/*
 * Aborts when @model keeps a reparametrization that requires a host (NcmModel:reparam):
 * its current parameters are not defined until that reparametrization is set.
 */
static inline void
_ncm_model_check_no_kept_reparam (NcmModel *model, NcmModelPrivate * const self, const gchar *func)
{
  if (G_UNLIKELY (self->pending_reparam != NULL))
    g_error ("%s: `%s' keeps the reparametrization `%s', which requires a host, and is not "
             "attached to a constructed host: its current parameters are not defined.",
             func, G_OBJECT_TYPE_NAME (model), G_OBJECT_TYPE_NAME (self->pending_reparam));
}

void
_ncm_model_check_ready (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  guint i;

  if (self->ready_pending)
    g_error ("_ncm_model_check_ready: the construction of `%s' ended without dispatching its "
             "notifications: NcmModel requires GObject to dispatch them at the end of "
             "g_object_new().", G_OBJECT_TYPE_NAME (model));

  for (i = 0; i < self->submodel_array->len; i++)
  {
    NcmModel *submodel                    = g_ptr_array_index (self->submodel_array, i);
    NcmModelPrivate * const submodel_self = ncm_model_get_instance_private (submodel);

    if (submodel_self->pending_reparam != NULL)
      g_error ("_ncm_model_check_ready: the submodel `%s' of `%s' still keeps its "
               "reparametrization `%s' after the construction of its host.",
               G_OBJECT_TYPE_NAME (submodel), G_OBJECT_TYPE_NAME (model),
               G_OBJECT_TYPE_NAME (submodel_self->pending_reparam));
  }
}

static void
_ncm_model_dispose (GObject *object)
{
  NcmModel *model              = NCM_MODEL (object);
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  ncm_vector_clear (&self->params);
  ncm_vector_clear (&self->p);

  ncm_reparam_clear (&self->reparam);
  ncm_reparam_clear (&self->pending_reparam);

  g_clear_pointer (&self->vparam_len,       g_array_unref);
  g_clear_pointer (&self->vparam_pos,       g_array_unref);
  g_clear_pointer (&self->ptypes,           g_array_unref);
  g_clear_pointer (&self->sparams,          g_ptr_array_unref);
  g_clear_pointer (&self->sparams_name_id,  g_hash_table_unref);
  g_clear_pointer (&self->sparam_modified,  g_array_unref);

  g_clear_pointer (&self->update_order,     g_ptr_array_unref);
  g_clear_pointer (&self->submodel_array,   g_ptr_array_unref);
  g_clear_pointer (&self->submodel_mid_pos, g_hash_table_unref);

  g_weak_ref_clear (&self->host_wr);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_model_parent_class)->dispose (object);
}

static void
_ncm_model_finalize (GObject *object)
{
  /* Chain up : end */
  G_OBJECT_CLASS (ncm_model_parent_class)->finalize (object);
}

static NcmSParam *_ncm_model_param_peek_desc (NcmModel *model, guint n, gboolean *is_original);
static NcmSParam *_ncm_model_orig_param_peek_desc (NcmModel *model, guint n);

static void
_ncm_model_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcmModel *model = NCM_MODEL (object);

  g_return_if_fail (NCM_IS_MODEL (object));

  switch (prop_id)
  {
    case PROP_SPARAM_ARRAY:
      _ncm_model_set_sparams_from_dict (model, g_value_get_boxed (value));
      break;
    case PROP_REPARAM:
      _ncm_model_set_reparam_property (model, g_value_get_object (value));
      break;
    case PROP_SUBMODEL_ARRAY:
    {
      NcmObjArray *oa = (NcmObjArray *) g_value_get_boxed (value);

      if (oa != NULL)
      {
        guint i;

        for (i = 0; i < oa->len; i++)
        {
          NcmModel *submodel = NCM_MODEL (ncm_obj_array_peek (oa, i));

          if (!NCM_MODEL_GET_CLASS (submodel)->is_submodel)
            g_error ("_ncm_model_set_property: NcmModel submodel array can only contain submodels `%s'.",
                     G_OBJECT_TYPE_NAME (submodel));

          ncm_model_add_submodel (model, submodel);
        }
      }

      break;
    }
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_ncm_model_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcmModel *model              = NCM_MODEL (object);
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  NcmModelClass *model_class   = NCM_MODEL_GET_CLASS (object);

  g_return_if_fail (NCM_IS_MODEL (object));

  switch (prop_id)
  {
    case PROP_NAME:
      g_value_set_string (value, model_class->name);
      break;
    case PROP_NICK:
      g_value_set_string (value, model_class->nick);
      break;
    case PROP_SPARAMS_LEN:
      g_value_set_uint (value, model_class->sparam_len);
      break;
    case PROP_VPARAMS_LEN:
      g_value_set_uint (value, model_class->vparam_len);
      break;
    case PROP_IMPLEMENTATION:
      g_value_set_uint64 (value, model_class->impl_flag);
      break;
    case PROP_SPARAM_ARRAY:
    {
      NcmObjDictInt *modified_sparams = ncm_obj_dict_int_new ();
      guint i;

      for (i = 0; i < self->sparam_modified->len; i++)
      {
        if (g_array_index (self->sparam_modified, gboolean, i))
          ncm_obj_dict_int_add (modified_sparams, i,
                                G_OBJECT (_ncm_model_orig_param_peek_desc (model, i)));
      }

      g_value_take_boxed (value, modified_sparams);
      break;
    }
    case PROP_REPARAM:
      g_value_set_object (value, (self->reparam != NULL) ? self->reparam : self->pending_reparam);
      break;
    case PROP_PTYPES:
      g_value_set_boxed (value, self->ptypes);
      break;
    case PROP_SUBMODEL_ARRAY:
    {
      NcmObjArray *oa = ncm_obj_array_new ();
      guint i;

      for (i = 0; i < self->submodel_array->len; i++)
      {
        NcmModel *submodel = g_ptr_array_index (self->submodel_array, i);

        ncm_obj_array_add (oa, G_OBJECT (submodel));
      }

      g_value_take_boxed (value, oa);
      break;
    }
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static gboolean
_ncm_model_valid (NcmModel *model)
{
  NCM_UNUSED (model);

  return TRUE;
}

static void _ncm_model_add_submodel (NcmModel *model, NcmModel *submodel);
static gboolean _ncm_model_class_has_slot_for (NcmModelClass *model_class, GType submodel_type);

static void
ncm_model_class_init (NcmModelClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);

  object_class->constructed                 = &_ncm_model_constructed;
  object_class->set_property                = &_ncm_model_set_property;
  object_class->get_property                = &_ncm_model_get_property;
  object_class->dispose                     = &_ncm_model_dispose;
  object_class->finalize                    = &_ncm_model_finalize;
  object_class->dispatch_properties_changed = &_ncm_model_dispatch_properties_changed;

  klass->valid        = &_ncm_model_valid;
  klass->set_property = NULL;
  klass->get_property = NULL;

  klass->model_id          = -1;
  klass->can_stack         = FALSE;
  klass->main_model_id     = -1;
  klass->is_submodel       = FALSE;
  klass->name              = NULL;
  klass->nick              = NULL;
  klass->nonparam_prop_len = 0;
  klass->sparam_len        = 0;
  klass->vparam_len        = 0;
  klass->sparam            = NULL;
  klass->vparam            = NULL;

  klass->submodel_slot_len        = 0;
  klass->parent_submodel_slot_len = 0;
  klass->submodel_slot            = NULL;
  klass->removed_param            = NULL;
  klass->removed_param_index      = NULL;

  /**
   * NcmModel:name:
   *
   * The name of the model class.
   */
  g_object_class_install_property (object_class,
                                   PROP_NAME,
                                   g_param_spec_string ("name",
                                                        NULL,
                                                        "Model's name",
                                                        NULL,
                                                        G_PARAM_READABLE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmModel:nick:
   *
   * The nickname of the model class.
   */
  g_object_class_install_property (object_class,
                                   PROP_NICK,
                                   g_param_spec_string ("nick",
                                                        NULL,
                                                        "Model's nick",
                                                        NULL,
                                                        G_PARAM_READABLE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmModel:scalar-params-len:
   *
   * The number of scalar parameters.
   */
  g_object_class_install_property (object_class,
                                   PROP_SPARAMS_LEN,
                                   g_param_spec_uint ("scalar-params-len",
                                                      NULL,
                                                      "Number of scalar parameters",
                                                      0, G_MAXUINT, 0,
                                                      G_PARAM_READABLE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmModel:vector-params-len:
   *
   * The number of vector parameters (not their lengths).
   */
  g_object_class_install_property (object_class,
                                   PROP_VPARAMS_LEN,
                                   g_param_spec_uint ("vector-params-len",
                                                      NULL,
                                                      "Number of vector parameters",
                                                      0, G_MAXUINT, 0,
                                                      G_PARAM_READABLE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmModel:implementation:
   *
   * The implementation flags of the model class, see ncm_model_check_impl_flag().
   */
  g_object_class_install_property (object_class,
                                   PROP_IMPLEMENTATION,
                                   g_param_spec_uint64  ("implementation",
                                                         NULL,
                                                         "Bitwise specification of functions implementation",
                                                         0, G_MAXUINT64, 0,
                                                         G_PARAM_READABLE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmModel:params-types:
   *
   * The #NcmParamType of each parameter.
   */
  g_object_class_install_property (object_class,
                                   PROP_PTYPES,
                                   g_param_spec_boxed  ("params-types",
                                                        NULL,
                                                        "Parameters' types",
                                                        G_TYPE_ARRAY,
                                                        G_PARAM_READABLE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmModel:sparam-array:
   *
   * The parameter descriptions that differ from the class ones, #NcmSParam keyed by
   * parameter index. Each one is placed by its parameter name: a description of a
   * parameter declared with ncm_model_class_add_removed_param() is skipped, and one of
   * any other unknown parameter aborts.
   */
  g_object_class_install_property (object_class,
                                   PROP_SPARAM_ARRAY,
                                   g_param_spec_boxed ("sparam-array",
                                                       NULL,
                                                       "NcmModel array of NcmSParam",
                                                       NCM_TYPE_OBJ_DICT_INT,
                                                       G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmModel:reparam:
   *
   * The reparametrization, see ncm_model_set_reparam(). A reparametrization whose class
   * requires a host (ncm_reparam_requires_host()), given to a model without a
   * constructed host, is kept and read back by this property, while
   * ncm_model_peek_reparam() returns %NULL. It is set when the host is constructed, at
   * the end of g_object_new() for the host, after all its properties. Until then the
   * current parameters of the model are not defined, and the ncm_model_param_*()
   * functions that read or write them abort. The properties, and so serialization, and
   * the ncm_model_orig_param_*() functions keep working.
   */
  g_object_class_install_property (object_class,
                                   PROP_REPARAM,
                                   g_param_spec_object  ("reparam",
                                                         NULL,
                                                         "Model reparametrization",
                                                         NCM_TYPE_REPARAM,
                                                         G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmModel:submodel-array:
   *
   * The submodels, attached at construction.
   */
  _ncm_model_submodel_array_pspec = g_param_spec_boxed ("submodel-array",
                                                        NULL,
                                                        "NcmModel array of submodels",
                                                        NCM_TYPE_OBJ_ARRAY,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB);
  g_object_class_install_property (object_class, PROP_SUBMODEL_ARRAY, _ncm_model_submodel_array_pspec);
  klass->add_submodel = &_ncm_model_add_submodel;
}

/*
 * The get_property of every model with parameters, installed by
 * ncm_model_class_add_params(): the property ids of a class are its own
 * non-parameter properties, then its scalar parameters, vector parameters, vector
 * lengths, scalar fit types, vector fit types and submodel slots, each block past the
 * parent class's.
 */
static void
ncm_model_class_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcmModel *model              = NCM_MODEL (object);
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  NcmModelClass *model_class   = NCM_MODEL_CLASS (g_type_class_peek_static (pspec->owner_type));
  const guint sparam_id        = prop_id       - model_class->nonparam_prop_len + model_class->parent_sparam_len;
  const guint vparam_id        = sparam_id     - model_class->sparam_len        + model_class->parent_vparam_len;
  const guint vparam_len_id    = vparam_id     - model_class->vparam_len        + model_class->parent_vparam_len;
  const guint sparam_fit_id    = vparam_len_id - model_class->vparam_len        + model_class->parent_sparam_len;
  const guint vparam_fit_id    = sparam_fit_id - model_class->sparam_len        + model_class->parent_vparam_len;
  const guint submodel_slot_id = vparam_fit_id - model_class->vparam_len        + model_class->parent_submodel_slot_len;

  if ((prop_id < model_class->nonparam_prop_len) && model_class->get_property)
  {
    model_class->get_property (object, prop_id, value, pspec);
  }
  else if (sparam_id < model_class->sparam_len)
  {
    g_value_set_double (value, ncm_model_orig_param_get (model, sparam_id));
  }
  else if (vparam_id < model_class->vparam_len)
  {
    NcmVector *vp = ncm_model_orig_vparam_get_vector (model, vparam_id);

    g_value_take_object (value, vp);
  }
  else if (vparam_len_id < model_class->vparam_len)
  {
    g_value_set_uint (value, ncm_model_vparam_len (model, vparam_len_id));
  }
  else if (sparam_fit_id < model_class->sparam_len)
  {
    g_value_set_boolean (value, ncm_model_param_get_ftype (model, sparam_fit_id) == NCM_PARAM_TYPE_FREE ? TRUE : FALSE);
  }
  else if (vparam_fit_id < model_class->vparam_len)
  {
    gsize n = g_array_index (self->vparam_len, guint, vparam_fit_id);
    GVariantBuilder builder;
    GVariant *var;
    guint i;

    g_variant_builder_init (&builder, G_VARIANT_TYPE ("ab"));

    for (i = 0; i < n; i++)
    {
      guint pid      = ncm_model_vparam_index (model, vparam_fit_id, i);
      gboolean tofit = ncm_model_param_get_ftype (model, pid) == NCM_PARAM_TYPE_FREE ? TRUE : FALSE;

      g_variant_builder_add (&builder, "b", tofit);
    }

    var = g_variant_builder_end (&builder);
    g_variant_ref_sink (var);

    g_value_take_variant (value, var);
  }

  /* LCOV_EXCL_START: slot properties are write-only, GObject never routes a
   * read here; kept so the dispatcher stays total over its property range. */
  else if (submodel_slot_id < model_class->submodel_slot_len)
  {
    NcmModelSubmodelSlot *slot = g_ptr_array_index (model_class->submodel_slot, submodel_slot_id);
    NcmModelID mid             = ncm_model_id_by_type (slot->submodel_type, NULL);
    NcmModel *submodel         = (mid >= 0) ? ncm_model_peek_submodel_by_mid (model, mid) : NULL;

    g_value_set_object (value, submodel);
  }
  /* LCOV_EXCL_STOP */
  else
  {
    g_assert_not_reached ();
  }
}

/*
 * The set_property of every model with parameters, with the property ids laid out as
 * in ncm_model_class_get_property().
 */
static void
ncm_model_class_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcmModel *model              = NCM_MODEL (object);
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  NcmModelClass *model_class   = NCM_MODEL_CLASS (g_type_class_peek_static (pspec->owner_type));
  const guint sparam_id        = prop_id       - model_class->nonparam_prop_len + model_class->parent_sparam_len;
  const guint vparam_id        = sparam_id     - model_class->sparam_len        + model_class->parent_vparam_len;
  const guint vparam_len_id    = vparam_id     - model_class->vparam_len        + model_class->parent_vparam_len;
  const guint sparam_fit_id    = vparam_len_id - model_class->vparam_len        + model_class->parent_sparam_len;
  const guint vparam_fit_id    = sparam_fit_id - model_class->sparam_len        + model_class->parent_vparam_len;
  const guint submodel_slot_id = vparam_fit_id - model_class->vparam_len        + model_class->parent_submodel_slot_len;

  if ((prop_id < model_class->nonparam_prop_len) && model_class->set_property)
  {
    model_class->set_property (object, prop_id, value, pspec);
  }
  else if (sparam_id < model_class->sparam_len)
  {
    gdouble val = g_value_get_double (value);

    ncm_model_orig_param_set (model, sparam_id, val);
  }
  else if (vparam_id < model_class->vparam_len)
  {
    NcmVector *vals = g_value_get_object (value);
    guint n         = ncm_vector_len (vals);

    if (n != g_array_index (self->vparam_len, guint, vparam_id))
      g_error ("set_property: cannot set value of vector parameter, vector contains %u elements but vparam dimension is %u",
               n, ncm_model_vparam_len (model, vparam_id));

    ncm_model_orig_vparam_set_vector (model, vparam_id, vals);
  }
  else if (vparam_len_id < model_class->vparam_len)
  {
    NcmModelClass *inst_class = NCM_MODEL_GET_CLASS (model);
    guint psize               = g_value_get_uint (value);

    if (self->vparam_len->len == 0)
    {
      g_array_set_size (self->vparam_len, inst_class->vparam_len);
      g_array_set_size (self->vparam_pos, inst_class->vparam_len);
    }
    else
    {
      g_assert_cmpuint (self->vparam_len->len, ==, inst_class->vparam_len);
      g_assert_cmpuint (self->vparam_pos->len, ==, inst_class->vparam_len);
    }

    g_array_index (self->vparam_len, guint, vparam_len_id) = psize;
  }
  else if (sparam_fit_id < model_class->sparam_len)
  {
    gboolean tofit = g_value_get_boolean (value);

    ncm_model_param_set_ftype (model, sparam_fit_id, tofit ? NCM_PARAM_TYPE_FREE : NCM_PARAM_TYPE_FIXED);
  }
  else if (vparam_fit_id < model_class->vparam_len)
  {
    GVariant *var = g_value_get_variant (value);
    gsize n       = g_variant_n_children (var);
    gsize nv      = g_array_index (self->vparam_len, guint, vparam_fit_id);
    guint i;

    if (n == 1)
    {
      gboolean tofit;
      GVariant *varc = g_variant_get_child_value (var, 0);

      if (g_variant_is_of_type (varc, G_VARIANT_TYPE ("b")))
        tofit = g_variant_get_boolean (varc);
      else if (g_variant_is_of_type (varc, G_VARIANT_TYPE ("i")))
        tofit = g_variant_get_int32 (varc) != 0;
      else
        g_error ("set_property: Cannot convert `%s' variant to an array of booleans", g_variant_get_type_string (varc));

      g_variant_unref (varc);

      for (i = 0; i < nv; i++)
      {
        guint pid = ncm_model_vparam_index (model, vparam_fit_id, i);

        ncm_model_param_set_ftype (model, pid, tofit ? NCM_PARAM_TYPE_FREE : NCM_PARAM_TYPE_FIXED);
      }
    }
    else if (n != nv)
    {
      g_error ("set_property: cannot set fit type of vector parameter, variant contains %zu children but vector dimension is %u", n, g_array_index (self->vparam_len, guint, vparam_fit_id));
    }
    else
    {
      if (g_variant_is_of_type (var, G_VARIANT_TYPE ("ab")))
      {
        for (i = 0; i < n; i++)
        {
          guint pid = ncm_model_vparam_index (model, vparam_fit_id, i);
          gboolean tofit;

          g_variant_get_child (var, i, "b", &tofit);
          ncm_model_param_set_ftype (model, pid, tofit ? NCM_PARAM_TYPE_FREE : NCM_PARAM_TYPE_FIXED);
        }
      }
      else if (g_variant_is_of_type (var, G_VARIANT_TYPE ("ai")))
      {
        for (i = 0; i < n; i++)
        {
          guint pid = ncm_model_vparam_index (model, vparam_fit_id, i);
          gint tofit;

          g_variant_get_child (var, i, "i", &tofit);
          ncm_model_param_set_ftype (model, pid, tofit ? NCM_PARAM_TYPE_FREE : NCM_PARAM_TYPE_FIXED);
        }
      }
      else
      {
        g_error ("set_property: Cannot convert `%s' variant to an array of booleans", g_variant_get_type_string (var));
      }
    }
  }
  else if (submodel_slot_id < model_class->submodel_slot_len)
  {
    NcmModel *submodel = g_value_get_object (value);

    if (submodel != NULL)
      ncm_model_add_submodel (model, submodel);
  }
  else
  {
    g_assert_not_reached ();
  }
}

/**
 * ncm_model_class_add_params:
 * @model_class: a #NcmModelClass
 * @sparam_len: number of scalar parameters the class adds
 * @vparam_len: number of vector parameters the class adds
 * @nonparam_prop_len: the class's own property count, including PROP_0
 *
 * For the class initialization of a model: adds @sparam_len scalar and @vparam_len
 * vector parameters to those of the parent class and installs the property dispatchers
 * (see ncm_model_class_check_params_info()).
 */
void
ncm_model_class_add_params (NcmModelClass *model_class, guint sparam_len, guint vparam_len, guint nonparam_prop_len)
{
  GObjectClass *object_class = G_OBJECT_CLASS (model_class);

  object_class->set_property            = &ncm_model_class_set_property;
  object_class->get_property            = &ncm_model_class_get_property;
  model_class->parent_sparam_len        = model_class->sparam_len;
  model_class->parent_vparam_len        = model_class->vparam_len;
  model_class->parent_submodel_slot_len = model_class->submodel_slot_len;
  model_class->sparam_len              += sparam_len;
  model_class->vparam_len              += vparam_len;
  model_class->nonparam_prop_len        = nonparam_prop_len;

  if (model_class->sparam_len > 0)
  {
    if (model_class->sparam == NULL)
    {
      model_class->sparam = g_ptr_array_new_with_free_func ((GDestroyNotify) & ncm_sparam_free);
      g_ptr_array_set_size (model_class->sparam, model_class->sparam_len);
    }
    else
    {
      GPtrArray *sparam = g_ptr_array_new_with_free_func ((GDestroyNotify) & ncm_sparam_free);
      guint i;

      g_ptr_array_set_size (sparam, model_class->sparam_len);

      /* Copy all parent params info */
      for (i = 0; i < model_class->parent_sparam_len; i++)
        g_ptr_array_index (sparam, i) = ncm_sparam_copy (g_ptr_array_index (model_class->sparam, i));

      model_class->sparam = sparam;
    }
  }

  if (model_class->vparam_len > 0)
  {
    if (model_class->vparam == NULL)
    {
      model_class->vparam = g_ptr_array_new_with_free_func ((GDestroyNotify) & ncm_vparam_free);
      g_ptr_array_set_size (model_class->vparam, model_class->vparam_len);
    }
    else
    {
      GPtrArray *vparam = g_ptr_array_new_with_free_func ((GDestroyNotify) & ncm_vparam_free);
      guint i;

      g_ptr_array_set_size (vparam, model_class->vparam_len);

      /* Copy all parent params info */
      for (i = 0; i < model_class->parent_vparam_len; i++)
        g_ptr_array_index (vparam, i) = ncm_vparam_copy (g_ptr_array_index (model_class->vparam, i));

      model_class->vparam = vparam;
    }
  }
}

/**
 * ncm_model_class_set_name_nick:
 * @model_class: a #NcmModelClass
 * @name: name or short description of the model
 * @nick: model nickname
 *
 * Sets the name and nickname of the model class; a subclass replaces those it
 * inherits.
 */
void
ncm_model_class_set_name_nick (NcmModelClass *model_class, const gchar *name, const gchar *nick)
{
  /* The inherited strings belong to the parent class. */
  model_class->name = g_strdup (name);
  model_class->nick = g_strdup (nick);
}

/**
 * ncm_model_class_set_sparam_obj:
 * @model_class: a #NcmModelClass
 * @sparam_id: id of the scalar parameter
 * @sparam: a #NcmSParam
 *
 * Sets @sparam as the scalar parameter @sparam_id of the class and installs its
 * `name` and `name-fit` properties.
 */
void
ncm_model_class_set_sparam_obj (NcmModelClass *model_class, guint sparam_id, NcmSParam *sparam)
{
  GObjectClass *object_class = G_OBJECT_CLASS (model_class);
  const guint prop_id        = sparam_id - model_class->parent_sparam_len + model_class->nonparam_prop_len;
  const guint prop_fit_id    = prop_id + (model_class->sparam_len - model_class->parent_sparam_len) + 2 * (model_class->vparam_len - model_class->parent_vparam_len);

  if (sparam_id >= model_class->sparam_len)
    g_error ("ncm_model_class_set_sparam_obj: cannot set parameter `%s' in model `%s': "
             "id %u is out of range (0-%u).",
             ncm_sparam_name (sparam), model_class->name, sparam_id, model_class->sparam_len - 1);

  g_assert_cmpint (prop_id, >, 0);

  if (g_ptr_array_index (model_class->sparam, sparam_id) != NULL)
    g_error ("ncm_model_class_set_sparam_obj: scalar parameter %u is already set.", sparam_id);

  g_ptr_array_index (model_class->sparam, sparam_id) = ncm_sparam_ref (sparam);

  g_object_class_install_property (object_class, prop_id,
                                   g_param_spec_double (ncm_sparam_name (sparam), NULL, ncm_sparam_symbol (sparam),
 /*ncm_sparam_get_lower_bound (sparam), ncm_sparam_get_upper_bound (sparam),*/ /*old behavior*/
                                                        -G_MAXDOUBLE, +G_MAXDOUBLE,
                                                        ncm_sparam_get_default_value (sparam),
                                                        G_PARAM_READWRITE));

  {
    gchar *param_fit_name   = g_strdup_printf ("%s-fit", ncm_sparam_name (sparam));
    gchar *param_fit_symbol = g_strdup_printf ("%s:fit", ncm_sparam_symbol (sparam));

    g_object_class_install_property (object_class, prop_fit_id,
                                     g_param_spec_boolean (param_fit_name, NULL, param_fit_symbol,
                                                           ncm_sparam_get_fit_type (sparam) == NCM_PARAM_TYPE_FREE ? TRUE : FALSE,
                                                           G_PARAM_READWRITE));
    g_free (param_fit_name);
    g_free (param_fit_symbol);
  }
}

/**
 * ncm_model_class_set_vparam_obj:
 * @model_class: a #NcmModelClass
 * @vparam_id: id of the vector parameter
 * @vparam: a #NcmVParam
 *
 * Sets @vparam as the vector parameter @vparam_id of the class and installs its
 * `name`, `name-length` and `name-fit` properties.
 */
void
ncm_model_class_set_vparam_obj (NcmModelClass *model_class, guint vparam_id, NcmVParam *vparam)
{
  GObjectClass *object_class = G_OBJECT_CLASS (model_class);
  const guint prop_id        = vparam_id + model_class->nonparam_prop_len - model_class->parent_vparam_len + (model_class->sparam_len - model_class->parent_sparam_len);
  const guint prop_len_id    = prop_id + (model_class->vparam_len - model_class->parent_vparam_len);
  const guint prop_fit_id    = prop_len_id + (model_class->vparam_len - model_class->parent_vparam_len) + (model_class->sparam_len - model_class->parent_sparam_len);

  if (vparam_id >= model_class->vparam_len)
    g_error ("ncm_model_class_set_vparam_obj: cannot set parameter `%s' in model `%s': "
             "id %u is out of range (0-%u).",
             ncm_vparam_name (vparam), model_class->name, vparam_id, model_class->vparam_len - 1);

  g_assert (prop_id > 0);
  g_assert (prop_len_id > 0);

  if (g_ptr_array_index (model_class->vparam, vparam_id) != NULL)
    g_error ("ncm_model_class_set_vparam_obj: vector parameter %u is already set.", vparam_id);

  g_ptr_array_index (model_class->vparam, vparam_id) = ncm_vparam_ref (vparam);
  g_object_class_install_property (object_class, prop_id,
                                   g_param_spec_object (ncm_vparam_name (vparam), NULL, ncm_vparam_symbol (vparam),
                                                        NCM_TYPE_VECTOR,
                                                        G_PARAM_READWRITE));
  {
    gchar *param_length_name   = g_strdup_printf ("%s-length", ncm_vparam_name (vparam));
    gchar *param_length_symbol = g_strdup_printf ("%s:length", ncm_vparam_symbol (vparam));
    gchar *param_fit_name      = g_strdup_printf ("%s-fit", ncm_vparam_name (vparam));
    gchar *param_fit_symbol    = g_strdup_printf ("%s:fit", ncm_vparam_symbol (vparam));

    g_object_class_install_property (object_class, prop_len_id,
                                     g_param_spec_uint (param_length_name,
                                                        NULL,
                                                        param_length_symbol,
                                                        0, G_MAXUINT, ncm_vparam_len (vparam),
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY));

    g_object_class_install_property (object_class, prop_fit_id,
                                     g_param_spec_variant (param_fit_name, NULL, param_fit_symbol,
                                                           G_VARIANT_TYPE ("ab"), NULL,
                                                           G_PARAM_READWRITE));
    g_free (param_length_name);
    g_free (param_length_symbol);
    g_free (param_fit_name);
    g_free (param_fit_symbol);
  }
}

/**
 * ncm_model_class_set_sparam:
 * @model_class: a #NcmModelClass
 * @sparam_id: id of the scalar parameter
 * @symbol: symbol of the scalar parameter
 * @name: name of the scalar parameter
 * @lower_bound: lower-bound value
 * @upper_bound: upper-bound value
 * @scale: parameter scale
 * @abstol: parameter absolute tolerance
 * @default_value: default value
 * @ppt: a #NcmParamType
 *
 * Same as ncm_model_class_set_sparam_obj() with a #NcmSParam built by ncm_sparam_new().
 */
void
ncm_model_class_set_sparam (NcmModelClass *model_class, guint sparam_id, const gchar *symbol, const gchar *name, gdouble lower_bound, gdouble upper_bound, gdouble scale, gdouble abstol, gdouble default_value, NcmParamType ppt)
{
  NcmSParam *sparam = ncm_sparam_new (name, symbol, lower_bound, upper_bound, scale, abstol, default_value, ppt);

  ncm_model_class_set_sparam_obj (model_class, sparam_id, sparam);

  ncm_sparam_free (sparam);
}

/**
 * ncm_model_class_set_vparam:
 * @model_class: a #NcmModelClass
 * @vparam_id: id of the vector parameter
 * @default_length: default length of the vector parameter
 * @symbol: symbol of the vector parameter
 * @name: name of the vector parameter
 * @lower_bound: parameter lower bound
 * @upper_bound: parameter upper bound
 * @scale: parameter scale
 * @abstol: parameter absolute tolerance
 * @default_value: default value
 * @ppt: a #NcmParamType
 *
 * Same as ncm_model_class_set_vparam_obj() with a #NcmVParam built by
 * ncm_vparam_full_new().
 */
void
ncm_model_class_set_vparam (NcmModelClass *model_class, guint vparam_id, guint default_length, const gchar *symbol, const gchar *name, gdouble lower_bound, gdouble upper_bound, gdouble scale, gdouble abstol, gdouble default_value, NcmParamType ppt)
{
  NcmVParam *vparam = ncm_vparam_full_new (default_length, name, symbol, lower_bound, upper_bound, scale, abstol, default_value, ppt);

  ncm_model_class_set_vparam_obj (model_class, vparam_id, vparam);

  ncm_vparam_free (vparam);
}

/**
 * ncm_model_class_add_submodels:
 * @model_class: a #NcmModelClass
 * @submodel_slot_len: number of submodel slots to add
 *
 * Class function to be used when implementing NcmModels. It declares that the
 * model has @submodel_slot_len submodel slots, in addition to any inherited
 * from the parent class. Submodels can only be attached at construction time,
 * through the slots declared with ncm_model_class_set_submodel(). It must be
 * called after ncm_model_class_add_params().
 */
void
ncm_model_class_add_submodels (NcmModelClass *model_class, guint submodel_slot_len)
{
  model_class->submodel_slot_len += submodel_slot_len;

  if (model_class->submodel_slot_len > 0)
  {
    if (model_class->submodel_slot == NULL)
    {
      model_class->submodel_slot = g_ptr_array_new_with_free_func (&_ncm_model_submodel_slot_free);
      g_ptr_array_set_size (model_class->submodel_slot, model_class->submodel_slot_len);
    }
    else
    {
      GPtrArray *submodel_slot = g_ptr_array_new_with_free_func (&_ncm_model_submodel_slot_free);
      guint i;

      g_ptr_array_set_size (submodel_slot, model_class->submodel_slot_len);

      /* Copy all parent submodel slot info */
      for (i = 0; i < model_class->parent_submodel_slot_len; i++)
      {
        NcmModelSubmodelSlot *pslot = g_ptr_array_index (model_class->submodel_slot, i);
        NcmModelSubmodelSlot *slot  = g_slice_new0 (NcmModelSubmodelSlot);

        slot->name                           = g_strdup (pslot->name);
        slot->symbol                         = g_strdup (pslot->symbol);
        slot->submodel_type                  = pslot->submodel_type;
        g_ptr_array_index (submodel_slot, i) = slot;
      }

      model_class->submodel_slot = submodel_slot;
    }
  }
}

/**
 * ncm_model_class_set_submodel:
 * @model_class: a #NcmModelClass
 * @submodel_slot_id: id of the submodel slot
 * @name: name of the submodel slot
 * @symbol: symbol of the submodel slot
 * @submodel_type: the #GType of the submodel accepted by the slot
 *
 * Sets the @submodel_slot_id-th submodel slot of the model. The slot is
 * exposed as a construct-only, type-checked object property named @name. The
 * submodel is therefore part of the model's structure, fixed at construction.
 */
void
ncm_model_class_set_submodel (NcmModelClass *model_class, guint submodel_slot_id, const gchar *name, const gchar *symbol, GType submodel_type)
{
  GObjectClass *object_class = G_OBJECT_CLASS (model_class);
  const guint base           = model_class->nonparam_prop_len
                               + 2 * (model_class->sparam_len - model_class->parent_sparam_len)
                               + 3 * (model_class->vparam_len - model_class->parent_vparam_len);
  const guint prop_id = base + (submodel_slot_id - model_class->parent_submodel_slot_len);
  NcmModelSubmodelSlot *slot;

  g_assert (g_type_is_a (submodel_type, NCM_TYPE_MODEL));

  if (submodel_slot_id >= model_class->submodel_slot_len)
    g_error ("ncm_model_class_set_submodel: setting submodel slot %u-th of %u declared for model ``%s''.",
             submodel_slot_id + 1, model_class->submodel_slot_len, model_class->name);

  g_assert_cmpint (prop_id, >, 0);

  if (g_ptr_array_index (model_class->submodel_slot, submodel_slot_id) != NULL)
    g_error ("ncm_model_class_set_submodel: submodel slot %u is already set.", submodel_slot_id);

  slot                = g_slice_new0 (NcmModelSubmodelSlot);
  slot->name          = g_strdup (name);
  slot->symbol        = g_strdup (symbol);
  slot->submodel_type = submodel_type;

  g_ptr_array_index (model_class->submodel_slot, submodel_slot_id) = slot;

  g_object_class_install_property (object_class, prop_id,
                                   g_param_spec_object (name, NULL, symbol,
                                                        submodel_type,
                                                        G_PARAM_WRITABLE | G_PARAM_CONSTRUCT_ONLY));
}

/**
 * ncm_model_class_add_removed_param:
 * @model_class: a #NcmModelClass
 * @name: name of a parameter the class no longer has
 * @index: index the parameter had among the class's scalar parameters
 *
 * Declares @name, formerly the parameter of index @index, as removed from the class. A
 * stored description of it in #NcmModel:sparam-array is skipped, and a stored
 * #NcmReparam written when the class still had it is rebuilt with its descriptions moved
 * to the current indices (ncm_model_set_reparam()). Subclasses inherit the declaration.
 */
void
ncm_model_class_add_removed_param (NcmModelClass *model_class, const gchar *name, guint index)
{
  NcmModelClass *parent = g_type_class_peek_parent (model_class);

  /* A subclass inherits its parent's pointers; it gets arrays of its own. */
  if ((model_class->removed_param == NULL) ||
      (NCM_IS_MODEL_CLASS (parent) && (model_class->removed_param == parent->removed_param)))
  {
    model_class->removed_param       = g_ptr_array_new_with_free_func (g_free);
    model_class->removed_param_index = g_array_new (FALSE, FALSE, sizeof (guint));
  }

  g_ptr_array_add (model_class->removed_param, g_strdup (name));
  g_array_append_val (model_class->removed_param_index, index);
}

static gboolean
_ncm_model_class_param_was_removed (NcmModelClass *model_class, const gchar *name)
{
  gpointer klass = model_class;

  while (NCM_IS_MODEL_CLASS (klass))
  {
    GPtrArray *removed = NCM_MODEL_CLASS (klass)->removed_param;
    guint i;

    if (removed != NULL)
    {
      for (i = 0; i < removed->len; i++)
      {
        if (g_strcmp0 (g_ptr_array_index (removed, i), name) == 0)
          return TRUE;
      }
    }

    klass = g_type_class_peek_parent (klass);
  }

  return FALSE;
}

/**
 * ncm_model_class_check_params_info:
 * @model_class: a #NcmModelClass
 *
 * For the end of the class initialization of a model: aborts when a declared
 * parameter was not set, when the class replaced the property dispatchers
 * installed by ncm_model_class_add_params(), or when it has properties of its own
 * but no NcmModelClass set_property/get_property.
 */
void
ncm_model_class_check_params_info (NcmModelClass *model_class)
{
  gulong i;
  guint total_params_len = model_class->sparam_len + model_class->vparam_len;

  if ((total_params_len == 0) && (model_class->nonparam_prop_len == 0))
    g_error ("Class size or params not initialized, call ncm_model_class_add_params.");

  for (i = 0; i < model_class->sparam_len; i++)
  {
    if (g_ptr_array_index (model_class->sparam, i) == NULL)
      g_error ("Class (%s) did not set scalar parameter %lu/%u", model_class->name ? model_class->name : "no-name", i + 1, model_class->sparam_len);
  }

  for (i = 0; i < model_class->vparam_len; i++)
  {
    if (g_ptr_array_index (model_class->vparam, i) == NULL)
      g_error ("Class (%s) did not set vector parameter %lu/%u", model_class->name ? model_class->name : "no-name", i + 1, model_class->vparam_len);
  }

  {
    GObjectClass *object_class = G_OBJECT_CLASS (model_class);

    if (object_class->set_property != &ncm_model_class_set_property)
      g_error ("Class (%s) is using object_class set_property, use model_class set_property instead.", model_class->name ? model_class->name : "no-name");

    if (object_class->get_property != &ncm_model_class_get_property)
      g_error ("Class (%s) is using object_class get_property, use model_class get_property instead.", model_class->name ? model_class->name : "no-name");
  }

  {
    if (model_class->nonparam_prop_len > 1)
    {
      if (model_class->set_property == NULL)
        g_error ("Class (%s) uses non parameter properties but does not set model_class->set_property.", model_class->name ? model_class->name : "no-name");

      if (model_class->get_property == NULL)
        g_error ("Class (%s) uses non parameter properties but does not set model_class->get_property.", model_class->name ? model_class->name : "no-name");
    }
  }
}

/**
 * ncm_model_class_add_impl_opts: (skip)
 * @model_class: a #NcmModelClass
 * @opt1: first option
 * @...: other options, must end with -1
 *
 * For the class initialization of a model: adds the implementation options
 * @opt1, ... to the class's implementation flags.
 */
void
ncm_model_class_add_impl_opts (NcmModelClass *model_class, gint opt1, ...)
{
  gint opt_i;
  va_list ap;

  va_start (ap, opt1);

  model_class->impl_flag = model_class->impl_flag | NCM_MODEL_OPT2IMPL (opt1);

  while ((opt_i = va_arg (ap, gint)) != -1)
  {
    model_class->impl_flag = model_class->impl_flag | NCM_MODEL_OPT2IMPL (opt_i);
  }

  va_end (ap);
}

/**
 * ncm_model_class_add_impl_flag: (skip)
 * @model_class: a #NcmModelClass
 * @flag: implementation flag
 *
 * For the class initialization of a model: adds @flag to the class's
 * implementation flags.
 */
void
ncm_model_class_add_impl_flag (NcmModelClass *model_class, guint64 flag)
{
  model_class->impl_flag = model_class->impl_flag | flag;
}

/**
 * ncm_model_dup:
 * @model: a #NcmModel
 * @ser: a #NcmSerialize
 *
 * Duplicates @model by serializing and deserializing it.
 *
 * Returns: (transfer full): a duplicate of @model
 */
NcmModel *
ncm_model_dup (NcmModel *model, NcmSerialize *ser)
{
  return NCM_MODEL (ncm_serialize_dup_obj (ser, G_OBJECT (model)));
}

/**
 * ncm_model_ref:
 * @model: a #NcmModel
 *
 * Increments the reference count of @model by one.
 *
 * Returns: (transfer full): @model
 */
NcmModel *
ncm_model_ref (NcmModel *model)
{
  return g_object_ref (model);
}

/**
 * ncm_model_free:
 * @model: a #NcmModel
 *
 * Atomically decrements the reference count of @model by one. If the reference count drops to 0,
 * all memory allocated by @model is released.
 */
void
ncm_model_free (NcmModel *model)
{
  g_object_unref (model);
}

/**
 * ncm_model_clear:
 * @model: a #NcmModel
 *
 * If *@model is not %NULL, decrements its reference count and sets *@model to %NULL.
 */
void
ncm_model_clear (NcmModel **model)
{
  g_clear_object (model);
}

/*
 * The type of a property @reparam declares beyond NcmReparam's own, or %NULL
 * if it declares none.
 *
 * Rebuilding a reparametrization carries over length, params-desc and
 * compat-type. That is the whole of a NcmReparam, but not of a subclass that
 * adds state: NcmReparamLinear's matrix and vector are sized to the old
 * length, and a rebuild would leave them unset. Such a subclass cannot be
 * resized here, whatever its descriptors say.
 */
static const gchar *
_ncm_model_reparam_extra_state (NcmReparam *reparam)
{
  GParamSpec **pspecs = NULL;
  const gchar *extra  = NULL;
  guint n             = 0;
  guint i;

  pspecs = g_object_class_list_properties (G_OBJECT_GET_CLASS (reparam), &n);

  for (i = 0; i < n; i++)
  {
    if (!g_type_is_a (NCM_TYPE_REPARAM, pspecs[i]->owner_type))
    {
      extra = g_param_spec_get_name (pspecs[i]);
      break;
    }
  }

  g_free (pspecs);

  return extra;
}

/*
 * A copy of @reparam sized for @model, or %NULL if it cannot be rebuilt there -- in
 * which case @reason says why.
 *
 * A NcmReparam stores no parameter *values*: length, params-desc and compat-type are
 * all it carries, and the working vector is allocated empty at construction and filled
 * from the model by old2new(). Rebuilding one at a different length therefore loses
 * nothing -- and since NcmReparam:length is construct-only, agreeing with the model
 * means a new instance.
 *
 * The descriptions are keyed by parameter index. When the stored length is the model's
 * length plus the number of parameters declared removed (ncm_model_class_add_removed_param()),
 * the reparametrization was written before the removal: each key moves down by the
 * number of removed indices below it, and a key of a removed parameter is refused. Any
 * other length keeps the keys, which must then lie before the first removed index and
 * inside the model, where both layouts agree. The length is the only mark of the layout:
 * a reparametrization of the old length built in code today, with the descriptions its
 * constructor sets at the current indices, would be moved too. Deserialization does not
 * hit that, since a stored params-desc replaces the constructor's.
 */
static NcmReparam *
_ncm_model_reparam_resize (NcmModel *model, NcmReparam *reparam, gchar **reason)
{
  const guint length   = ncm_model_len (model);
  const guint rlength  = ncm_reparam_get_length (reparam);
  GArray *removed      = _ncm_model_class_removed_indices (NCM_MODEL_GET_CLASS (model));
  const gboolean old   = (removed->len > 0) && (rlength == length + removed->len);
  const guint first_rm = (removed->len > 0) ? g_array_index (removed, guint, 0) : length;
  NcmObjDictInt *desc  = NULL;
  NcmObjDictInt *moved = NULL;
  const gchar *extra   = _ncm_model_reparam_extra_state (reparam);
  NcmReparam *out;

  if (extra != NULL)
  {
    *reason = g_strdup_printf ("it carries state of its own (property `%s') that no rebuild can size", extra);
    g_array_unref (removed);

    return NULL;
  }

  g_object_get (reparam, "params-desc", &desc, NULL);

  if (desc != NULL)
  {
    GArray *keys = ncm_obj_dict_int_keys (desc);
    guint i;

    moved = ncm_obj_dict_int_new ();

    for (i = 0; i < keys->len; i++)
    {
      const gint key = g_array_index (keys, gint, i);
      gint new_key   = key;

      if (key < 0)
      {
        *reason = g_strdup_printf ("it reparametrizes parameter %d, which no longer exists", key);
      }
      else if (old)
      {
        guint j;

        for (j = 0; j < removed->len; j++)
        {
          const guint r = g_array_index (removed, guint, j);

          if ((guint) key == r)
            *reason = g_strdup_printf ("it reparametrizes parameter %d, which was removed from the model", key);
          else if (r < (guint) key)
            new_key--;
        }
      }
      else if ((guint) key >= length)
      {
        *reason = g_strdup_printf ("it reparametrizes parameter %d, which no longer exists", key);
      }
      else if ((guint) key >= first_rm)
      {
        *reason = g_strdup_printf ("it reparametrizes parameter %d, at or after the removed parameter %u, "
                                   "and its length is not the %u the model had before the removal",
                                   key, first_rm, length + removed->len);
      }

      if (*reason != NULL)
      {
        g_array_unref (keys);
        g_array_unref (removed);
        ncm_obj_dict_int_unref (moved);
        ncm_obj_dict_int_unref (desc);

        return NULL;
      }

      ncm_obj_dict_int_add (moved, new_key, ncm_obj_dict_int_peek (desc, key));
    }

    g_array_unref (keys);
    ncm_obj_dict_int_unref (desc);
  }

  g_array_unref (removed);

  out = g_object_new (G_OBJECT_TYPE (reparam),
                      "length", length,
                      "compat-type", g_type_name (ncm_reparam_get_compat_type (reparam)),
                      NULL);

  if (moved != NULL)
  {
    g_object_set (out, "params-desc", moved, NULL);
    ncm_obj_dict_int_unref (moved);
  }

  return out;
}

/* The indices declared removed along the class chain of @model_class, sorted, each once. */
static GArray *
_ncm_model_class_removed_indices (NcmModelClass *model_class)
{
  GArray *indices = g_array_new (FALSE, FALSE, sizeof (guint));
  gpointer klass  = model_class;
  guint i, j;

  while (NCM_IS_MODEL_CLASS (klass))
  {
    GArray *removed = NCM_MODEL_CLASS (klass)->removed_param_index;

    if (removed != NULL)
    {
      for (i = 0; i < removed->len; i++)
      {
        const guint r = g_array_index (removed, guint, i);
        gboolean seen = FALSE;

        for (j = 0; j < indices->len; j++)
          seen = seen || (g_array_index (indices, guint, j) == r);

        if (!seen)
          g_array_append_val (indices, r);
      }
    }

    klass = g_type_class_peek_parent (klass);
  }

  g_array_sort (indices, _ncm_model_cmp_guint);

  return indices;
}

static gint
_ncm_model_cmp_guint (gconstpointer a, gconstpointer b)
{
  const guint ua = *(const guint *) a;
  const guint ub = *(const guint *) b;

  return (ua > ub) - (ua < ub);
}

static NcmModel *_ncm_model_peek_update_host (NcmModel *model);
static void _ncm_model_update_order_build (NcmModel *host);

/**
 * ncm_model_set_reparam:
 * @model: a #NcmModel
 * @reparam: (allow-none): a #NcmReparam
 * @error: a #GError
 *
 * Sets the reparametrization of @model to @reparam and computes its parameters from the
 * original ones. A reparametrization for another length is rebuilt at the model's
 * length when it carries nothing but descriptions of existing parameters; one written
 * before a parameter was removed (ncm_model_class_add_removed_param()) has its
 * descriptions moved to the current indices. It cannot be removed: %NULL does nothing on
 * a model without one and aborts on a model with one. Reports an error when @reparam
 * requires a host (ncm_reparam_requires_host()) and @model is not attached to one; the
 * NcmModel:reparam property keeps such a reparametrization instead. Aborts when the
 * input models declared by the reparametrizations of the host and of its submodels
 * (ncm_reparam_add_input_model()) depend on each other in a cycle.
 */
void
ncm_model_set_reparam (NcmModel *model, NcmReparam *reparam, GError **error)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  NcmReparam *resized          = NULL;
  gchar *reason                = NULL;

  g_return_if_fail (error == NULL || *error == NULL);

  if (reparam != NULL)
  {
    GType compat_type = ncm_reparam_get_compat_type (reparam);

    if (!g_type_is_a (G_OBJECT_TYPE (model), compat_type))
    {
      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_REPARAM_INCOMPATIBLE,
                                  "ncm_model_set_reparam: model `%s' is not compatible with the reparametrization `%s'",
                                  g_type_name (G_OBJECT_TYPE (model)), g_type_name (compat_type));

      return;
    }

    if (ncm_reparam_requires_host (reparam) && (ncm_model_peek_host (model) == NULL))
    {
      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_REPARAM_INCOMPATIBLE,
                                  "ncm_model_set_reparam: the reparametrization `%s' requires a host, "
                                  "and model `%s' is not attached to one.",
                                  g_type_name (G_OBJECT_TYPE (reparam)), g_type_name (G_OBJECT_TYPE (model)));

      return;
    }

    /* A model can lose a parameter between a file being written and read --
     * NcHICosmoDE dropping Yp to the NcBBN submodel is the case this was
     * written for -- which leaves every stored reparametrization one slot too
     * long. Adopting it regardless aborted inside ncm_vector_memcpy(). */
    if (ncm_reparam_get_length (reparam) != ncm_model_len (model))
    {
      resized = _ncm_model_reparam_resize (model, reparam, &reason);

      if (resized == NULL)
      {
        ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_REPARAM_INCOMPATIBLE,
                                    "ncm_model_set_reparam: reparametrization `%s' is for %u parameters "
                                    "but model `%s' has %u, and %s.",
                                    g_type_name (G_OBJECT_TYPE (reparam)), ncm_reparam_get_length (reparam),
                                    g_type_name (G_OBJECT_TYPE (model)), ncm_model_len (model), reason);

        g_free (reason);

        return;
      }

      reparam = resized;
    }

    if (self->reparam != reparam)
    {
      ncm_reparam_clear (&self->reparam);
      self->reparam = ncm_reparam_ref (reparam);
    }

    if (self->p != ncm_reparam_peek_params (self->reparam))
    {
      ncm_vector_clear (&self->p);
      self->p = ncm_vector_ref (ncm_reparam_peek_params (self->reparam));
    }

    ncm_reparam_old2new (self->reparam, model);

    ncm_reparam_clear (&resized);
    ncm_reparam_clear (&self->pending_reparam);

    _ncm_model_update_order_build (_ncm_model_peek_update_host (model));
  }
  else if (self->reparam != NULL)
  {
    g_error ("ncm_model_set_reparam: model `%s' already has a reparametrization, which cannot be removed.",
             G_OBJECT_TYPE_NAME (model));
  }
}

/**
 * ncm_model_is_equal:
 * @model1: a #NcmModel
 * @model2: a #NcmModel
 *
 * Returns: whether @model1 and @model2 are of the same type and length and either both
 * have no reparametrization or both have one of the same type
 */
gboolean
ncm_model_is_equal (NcmModel *model1, NcmModel *model2)
{
  NcmModelPrivate * const self1 = ncm_model_get_instance_private (model1);
  NcmModelPrivate * const self2 = ncm_model_get_instance_private (model2);

  if (G_OBJECT_TYPE (model1) != G_OBJECT_TYPE (model2))
    return FALSE;

  if (self1->total_len != self2->total_len)
    return FALSE;

  if ((self1->reparam == NULL) != (self2->reparam == NULL))
    return FALSE;

  if ((self1->reparam != NULL) && (G_OBJECT_TYPE (self1->reparam) != G_OBJECT_TYPE (self2->reparam)))
    return FALSE;

  return TRUE;
}

/**
 * ncm_model_params_equal:
 * @model1: a #NcmModel
 * @model2: a #NcmModel
 * @reltol: relative tolerance
 * @abstol: absolute tolerance
 *
 * Compares the original parameters of @model1 and @model2 one by one with ncm_cmp() at
 * @reltol and @abstol. Models that differ in the sense of ncm_model_is_equal() are not
 * compared.
 *
 * Returns: whether @model1 and @model2 are equal in the sense of ncm_model_is_equal() and
 * every original parameter of @model1 is equal to that of @model2 within the tolerances
 */
gboolean
ncm_model_params_equal (NcmModel *model1, NcmModel *model2, const gdouble reltol, const gdouble abstol)
{
  if (!ncm_model_is_equal (model1, model2))
    return FALSE;

  return ncm_vector_cmp2 (ncm_model_orig_params_peek_vector (model1), ncm_model_orig_params_peek_vector (model2), reltol, abstol) == 0;
}

/**
 * ncm_model_params_set_default:
 * @model: a #NcmModel
 *
 * Sets every parameter to the default value of its description; a new parameter of a
 * reparametrization without a description of its own takes the original's.
 */
void
ncm_model_params_set_default (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  guint i;

  for (i = 0; i < self->total_len; i++)
  {
    const NcmSParam *p = _ncm_model_param_peek_desc (model, i, NULL);

    ncm_vector_set (self->p, i, ncm_sparam_get_default_value (p));
  }

  ncm_model_params_update (model);
}

/**
 * ncm_model_params_save_as_default:
 * @model: a #NcmModel
 *
 * Saves the current parameters as the default values of their descriptions, with the
 * same fallback as ncm_model_params_set_default().
 */
void
ncm_model_params_save_as_default (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  guint i;

  for (i = 0; i < self->total_len; i++)
  {
    gboolean is_original;
    NcmSParam *p = _ncm_model_param_peek_desc (model, i, &is_original);

    ncm_sparam_set_default_value (p, ncm_vector_get (self->p, i));

    if (is_original)
      g_array_index (self->sparam_modified, gboolean, i) = TRUE;
  }
}

/**
 * ncm_model_params_copyto:
 * @model: a #NcmModel
 * @model_dest: a #NcmModel
 *
 * Copies the parameters of @model to @model_dest; the two must be equal in the sense of
 * ncm_model_is_equal().
 */
void
ncm_model_params_copyto (NcmModel *model, NcmModel *model_dest)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  _ncm_model_check_no_kept_reparam (model, self, G_STRFUNC);

  g_assert (ncm_model_is_equal (model, model_dest));
  ncm_model_params_set_vector (model_dest, self->p);
}

/**
 * ncm_model_params_set_all:
 * @model: a #NcmModel
 * @...: a list of doubles
 *
 * Sets all parameters of @model to the values passed as arguments.
 * The number of arguments must be equal to the number of parameters.
 *
 */
void
ncm_model_params_set_all (NcmModel *model, ...)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  guint i;
  va_list ap;

  _ncm_model_check_no_kept_reparam (model, self, G_STRFUNC);

  va_start (ap, model);

  for (i = 0; i < self->total_len; i++)
    ncm_vector_set (self->p, i, va_arg (ap, gdouble));

  va_end (ap);

  ncm_model_params_update (model);

  return;
}

/**
 * ncm_model_params_set_all_data:
 * @model: a #NcmModel
 * @data: an array of doubles
 *
 * Sets all parameters of @model to the values passed as arguments.
 * The size of the array must be equal to the number of parameters.
 *
 */
void
ncm_model_params_set_all_data (NcmModel *model, gdouble *data)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  guint i;

  _ncm_model_check_no_kept_reparam (model, self, G_STRFUNC);

  for (i = 0; i < self->total_len; i++)
    ncm_vector_set (self->p, i, data[i]);

  ncm_model_params_update (model);

  return;
}

/**
 * ncm_model_params_set_vector:
 * @model: a #NcmModel
 * @v: a #NcmVector
 *
 * Sets all parameters of @model to the values of @v.
 * The size of @v must be equal to the number of parameters.
 *
 */
void
ncm_model_params_set_vector (NcmModel *model, NcmVector *v)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  _ncm_model_check_no_kept_reparam (model, self, G_STRFUNC);

  ncm_vector_memcpy (self->p, v);
  ncm_model_params_update (model);
}

/**
 * ncm_model_params_set_model:
 * @model: a #NcmModel
 * @model_src: a #NcmModel
 *
 * Sets the parameters of @model to those of @model_src; the two must be equal in the
 * sense of ncm_model_is_equal().
 */
void
ncm_model_params_set_model (NcmModel *model, NcmModel *model_src)
{
  NcmModelPrivate * const self_src = ncm_model_get_instance_private (model_src);

  g_assert (ncm_model_is_equal (model, model_src));
  ncm_model_params_set_vector (model, self_src->p);
}

/**
 * ncm_model_params_print_all: (skip)
 * @model: a #NcmModel
 * @out: a file handle
 *
 * Prints all parameters of @model to @out.
 *
 */
void
ncm_model_params_print_all (NcmModel *model, FILE *out)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  guint i;

  for (i = 0; i < self->total_len; i++)
    fprintf (out, "  % 22.16g", ncm_vector_get (self->p, i));

  fprintf (out, "\n");
  fflush (out);

  return;
}

/**
 * ncm_model_orig_params_log_all:
 * @model: a #NcmModel
 *
 * Logs all original parameters of @model. That is if there is a reparametrization
 * set, it return the values of the original parameters.
 *
 */
void
ncm_model_orig_params_log_all (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  guint i;

  for (i = 0; i < self->total_len; i++)
    g_message ("  % 20.16g", ncm_vector_fast_get (self->params, i));

  g_message ("\n");

  return;
}

/**
 * ncm_model_params_log_all:
 * @model: a #NcmModel
 *
 * Logs all parameters of @model. It prints the values of the parameters
 * in the current reparametrization.
 *
 */
void
ncm_model_params_log_all (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  guint i;

  for (i = 0; i < self->total_len; i++)
    g_message ("  % 22.16g", ncm_vector_get (self->p, i));

  g_message ("\n");

  return;
}

/**
 * ncm_model_params_get_all:
 * @model: a #NcmModel
 *
 * Creates a #NcmVector with all parameters of @model.
 *
 * Returns: (transfer full): a #NcmVector with all parameters of @model.
 */
NcmVector *
ncm_model_params_get_all (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  _ncm_model_check_no_kept_reparam (model, self, G_STRFUNC);

  return ncm_vector_dup (self->p);
}

/**
 * ncm_model_params_valid:
 * @model: a #NcmModel
 *
 * Returns: whether the parameters are valid for the model (NcmModelClass valid)
 */
gboolean
ncm_model_params_valid (NcmModel *model)
{
  NcmModelClass *model_class = NCM_MODEL_GET_CLASS (model);

  return model_class->valid (model);
}

/**
 * ncm_model_params_valid_bounds:
 * @model: a #NcmModel
 *
 * Returns: whether every parameter is within its bounds
 */
gboolean
ncm_model_params_valid_bounds (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  guint i;

  for (i = 0; i < self->total_len; i++)
  {
    const gdouble lb  = ncm_model_param_get_lower_bound (model, i);
    const gdouble ub  = ncm_model_param_get_upper_bound (model, i);
    const gdouble val = ncm_model_param_get (model, i);

    if ((val < lb) || (val > ub))
      return FALSE;
  }

  return TRUE;
}

/**
 * ncm_model_id:
 * @model: a #NcmModel
 *
 * Gets the model id of @model.
 *
 * Returns: The model id of @model.
 */
NcmModelID
ncm_model_id (NcmModel *model)
{
  return NCM_MODEL_GET_CLASS (model)->model_id;
}

/**
 * ncm_model_id_by_type:
 * @model_type: a GType
 * @error: a #GError
 *
 * Gets the model id of @model_type; a type that is not a #NcmModel is an error.
 *
 * Returns: the model id of @model_type, or -1 on error
 */
NcmModelID
ncm_model_id_by_type (GType model_type, GError **error)
{
  g_return_val_if_fail (error == NULL || *error == NULL, 0);

  if (!g_type_is_a (model_type, NCM_TYPE_MODEL))
  {
    ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_INVALID_TYPE,
                                "ncm_model_id_by_type: type (%s) is not a %s",
                                g_type_name (model_type),
                                g_type_name (NCM_TYPE_MODEL));

    return -1;
  }
  else
  {
    NcmModelClass *model_class = NCM_MODEL_CLASS (g_type_class_ref (model_type));
    NcmModelID id              = model_class->model_id;

    g_type_class_unref (model_class);

    return id;
  }
}

/**
 * ncm_model_check_impl_flag:
 * @model: a #NcmModel
 * @impl: implementation flag
 *
 * Checks if the model implements the @impl flag.
 *
 * Returns: TRUE if the model implements the @impl flag.
 */
gboolean
ncm_model_check_impl_flag (NcmModel *model, guint64 impl)
{
  if (impl == 0)
    return TRUE;
  else
    return ((NCM_MODEL_GET_CLASS (model)->impl_flag & impl) == impl);
}

/**
 * ncm_model_check_impl_opt:
 * @model: a #NcmModel
 * @opt: implementation option
 *
 * Checks if the model implements the @opt option.
 *
 * Returns: TRUE if the model implements the @opt option.
 */
gboolean
ncm_model_check_impl_opt (NcmModel *model, gint opt)
{
  guint64 flag = NCM_MODEL_OPT2IMPL (opt);

  return ncm_model_check_impl_flag (model, flag);
}

/**
 * ncm_model_check_impl_opts:
 * @model: a #NcmModel
 * @opt1: first implementation option
 * @...: implementation options, must end with -1
 *
 * Returns: whether the model implements every option @opt1, ... (the list ends with -1)
 */
gboolean
ncm_model_check_impl_opts (NcmModel *model, gint opt1, ...)
{
  guint64 flag = 0;
  gint opt_i;

  va_list ap;

  va_start (ap, opt1);

  flag = flag | NCM_MODEL_OPT2IMPL (opt1);

  while ((opt_i = va_arg (ap, gint)) != -1)
  {
    flag = flag | NCM_MODEL_OPT2IMPL (opt_i);
  }

  va_end (ap);

  return ncm_model_check_impl_flag (model, flag);
}

/**
 * ncm_model_len:
 * @model: a #NcmModel
 *
 * Count the total number of parameters of the model.
 *
 * Returns: the total number of parameters of the model.
 */
guint
ncm_model_len (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return self->total_len;
}

/**
 * ncm_model_state_is_update:
 * @model: a #NcmModel
 *
 * Check if the model is updated.
 *
 * Returns: TRUE if the model is updated.
 */
gboolean
ncm_model_state_is_update (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return self->pkey == self->skey;
}

/**
 * ncm_model_state_set_update:
 * @model: a #NcmModel
 *
 * Set the model as updated.
 *
 */
void
ncm_model_state_set_update (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  self->skey = self->pkey;
}

/**
 * ncm_model_lstate_is_update:
 * @model: a #NcmModel
 * @i: lstate index
 *
 * Check if the @i-th lstate is updated.
 * The parameter @i must be smaller than #NCM_MODEL_MAX_STATES.
 *
 * Returns: whether the @i-th lstate is updated.
 */
gboolean
ncm_model_lstate_is_update (NcmModel *model, guint i)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return self->pkey == self->slkey[i];
}

/**
 * ncm_model_lstate_set_update:
 * @model: a #NcmModel
 * @i: lstate index
 *
 * Sets the @i-th lstate as updated. The parameter @i must be smaller than
 * #NCM_MODEL_MAX_STATES.
 *
 */
void
ncm_model_lstate_set_update (NcmModel *model, guint i)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  self->slkey[i] = self->pkey;
}

/**
 * ncm_model_state_mark_outdated:
 * @model: a #NcmModel
 *
 * Set the model as outdated.
 *
 */
void
ncm_model_state_mark_outdated (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  self->pkey++;
}

/**
 * ncm_model_state_get_pkey:
 * @model: a #NcmModel
 *
 * Get the current pkey of the model.
 *
 * Returns: the current pkey of the model.
 */
guint64
ncm_model_state_get_pkey (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return self->pkey;
}

/**
 * ncm_model_sparam_len:
 * @model: a #NcmModel
 *
 * Count the number of scalar parameters of the model.
 *
 * Returns: the number of scalar parameters of the model.
 */
guint
ncm_model_sparam_len (NcmModel *model)
{
  return NCM_MODEL_GET_CLASS (model)->sparam_len;
}

/**
 * ncm_model_vparam_array_len:
 * @model: a #NcmModel
 *
 * Count the number of vector parameters of the model.
 * Note that this function returns the number of vector parameters
 * of the model, not the length of the vector parameters.
 *
 * Returns: the number of vector parameters of the model.
 */
guint
ncm_model_vparam_array_len (NcmModel *model)
{
  return NCM_MODEL_GET_CLASS (model)->vparam_len;
}

/**
 * ncm_model_name:
 * @model: a #NcmModel
 *
 * Get the name of the model.
 *
 * Returns: (transfer none): the name of the model.
 */
const gchar *
ncm_model_name (NcmModel *model)
{
  return NCM_MODEL_GET_CLASS (model)->name;
}

/**
 * ncm_model_nick:
 * @model: a #NcmModel
 *
 * Get the nick of the model.
 *
 * Returns: (transfer none): the nick of the model.
 */
const gchar *
ncm_model_nick (NcmModel *model)
{
  return NCM_MODEL_GET_CLASS (model)->nick;
}

/**
 * ncm_model_peek_reparam:
 * @model: a #NcmModel
 *
 * Peeks the current reparametrization of @model.
 *
 * Returns: (transfer none) (nullable): the reparametrization of @model, %NULL when it has none
 */
NcmReparam *
ncm_model_peek_reparam (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return self->reparam;
}

/**
 * ncm_model_param_finite:
 * @model: a #NcmModel
 * @i: parameter index
 *
 * Returns: whether parameter @i is finite
 */
gboolean
ncm_model_param_finite (NcmModel *model, guint i)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  _ncm_model_check_no_kept_reparam (model, self, G_STRFUNC);

  return gsl_finite (ncm_vector_get (self->p, i));
}

/**
 * ncm_model_params_finite:
 * @model: a #NcmModel
 *
 * Returns: whether every parameter is finite
 */
gboolean
ncm_model_params_finite (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  guint i;

  _ncm_model_check_no_kept_reparam (model, self, G_STRFUNC);

  for (i = 0; i < self->total_len; i++)
  {
    if (!gsl_finite (ncm_vector_get (self->p, i)))
      return FALSE;
  }

  return TRUE;
}

static void _ncm_model_edit (NcmModel *model, NcmModelEdit edit);

/**
 * ncm_model_params_update:
 * @model: a #NcmModel
 *
 * Completes a write of the current parameters of @model: increments the pkey and, under
 * a reparametrization, computes the original parameters from the new ones
 * (ncm_reparam_new2old()). Then, among the host of @model and its submodels, every model
 * whose reparametrization declares a changed model as input
 * (ncm_reparam_add_input_model()) gets a pkey increment and ncm_reparam_new2old(): its
 * current parameters are kept and its original parameters are computed again. Each
 * conversion runs once, after the models it reads.
 */
void
ncm_model_params_update (NcmModel *model)
{
  _ncm_model_edit (model, NCM_MODEL_EDIT_NEW);
}

/**
 * ncm_model_orig_params_update:
 * @model: a #NcmModel
 *
 * Completes a write of the original parameters of @model: increments the pkey and,
 * under a reparametrization, computes the new parameters from the original ones
 * (ncm_reparam_old2new()). The other models of the same host are then updated as in
 * ncm_model_params_update().
 */
void
ncm_model_orig_params_update (NcmModel *model)
{
  _ncm_model_edit (model, NCM_MODEL_EDIT_ORIG);
}

static void _ncm_model_convert (NcmModel *model, NcmModelEdit edit);
static void _ncm_model_update_pass (NcmModel *host);

/*
 * Completes the write @edit of @model and updates the host of @model and its submodels,
 * in one pass. Inside a batch the write is recorded and the pass runs at the end of the
 * batch. A write made while a pass is running on the host comes from a conversion of
 * that pass (the trial values of a root search, for example): it gets the pkey increment
 * and the conversion of @model only.
 */
static void
_ncm_model_edit (NcmModel *model, NcmModelEdit edit)
{
  NcmModelPrivate * const self      = ncm_model_get_instance_private (model);
  NcmModel *host                    = _ncm_model_peek_update_host (model);
  NcmModelPrivate * const host_self = ncm_model_get_instance_private (host);

  if (host_self->update_running)
  {
    _ncm_model_convert (model, edit);

    return;
  }

  if ((self->edit != NCM_MODEL_EDIT_NONE) && (self->edit != edit))
    g_error ("_ncm_model_edit: the current and the original parameters of model `%s' "
             "were both written in one batch.",
             G_OBJECT_TYPE_NAME (model));

  self->edit = edit;

  if (host_self->batch_depth == 0)
    _ncm_model_update_pass (host);
}

void
_ncm_model_batch_begin (NcmModel *model)
{
  NcmModelPrivate * const host_self = ncm_model_get_instance_private (_ncm_model_peek_update_host (model));

  host_self->batch_depth++;
}

void
_ncm_model_batch_end (NcmModel *model)
{
  NcmModel *host                    = _ncm_model_peek_update_host (model);
  NcmModelPrivate * const host_self = ncm_model_get_instance_private (host);

  g_assert_cmpuint (host_self->batch_depth, >, 0);

  host_self->batch_depth--;

  if (host_self->batch_depth == 0)
    _ncm_model_update_pass (host);
}

/* The host of @model, or @model itself when it has none. */
static NcmModel *
_ncm_model_peek_update_host (NcmModel *model)
{
  if (NCM_MODEL_GET_CLASS (model)->is_submodel)
  {
    NcmModel *host = ncm_model_peek_host (model);

    if (host != NULL)
      return host;
  }

  return model;
}

/* Increments the pkey of @model and converts its parameters in the direction of @edit. */
static void
_ncm_model_convert (NcmModel *model, NcmModelEdit edit)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  self->pkey++;

  if (self->reparam != NULL)
  {
    if (edit == NCM_MODEL_EDIT_NEW)
      ncm_reparam_new2old (self->reparam, model);
    else
      ncm_reparam_old2new (self->reparam, model);
  }
}

static gboolean _ncm_model_input_changed (NcmModel *host, NcmModel *member);

/*
 * Visits @host and its submodels in the order of _ncm_model_update_order_build(). A
 * model with a pending write is converted in the direction of the write. A model
 * without one, whose reparametrization declares as input a model already changed in
 * this pass, gets ncm_reparam_new2old().
 */
static void
_ncm_model_update_pass (NcmModel *host)
{
  NcmModelPrivate * const host_self = ncm_model_get_instance_private (host);
  guint i;

  if (!host_self->update_order_valid)
    _ncm_model_update_order_build (host);

  host_self->update_running = TRUE;

  for (i = 0; i < host_self->update_order->len; i++)
  {
    NcmModel *member             = g_ptr_array_index (host_self->update_order, i);
    NcmModelPrivate * const self = ncm_model_get_instance_private (member);
    NcmModelEdit edit            = self->edit;

    if ((edit == NCM_MODEL_EDIT_NONE) && _ncm_model_input_changed (host, member))
      edit = NCM_MODEL_EDIT_NEW;

    if (edit != NCM_MODEL_EDIT_NONE)
    {
      _ncm_model_convert (member, edit);
      self->changed = TRUE;
    }
  }

  for (i = 0; i < host_self->update_order->len; i++)
  {
    NcmModel *member             = g_ptr_array_index (host_self->update_order, i);
    NcmModelPrivate * const self = ncm_model_get_instance_private (member);

    self->edit    = NCM_MODEL_EDIT_NONE;
    self->changed = FALSE;
  }

  host_self->update_running = FALSE;
}

static gboolean _ncm_model_inputs_in_order (NcmModel *host, NcmModel *member);

/*
 * Builds the order in which @host and its submodels are converted: a model comes after
 * the models its reparametrization declares as input (ncm_reparam_add_input_model()),
 * and otherwise @host comes first and the submodels follow in the order they were
 * added. Aborts when the declared inputs form a cycle.
 */
static void
_ncm_model_update_order_build (NcmModel *host)
{
  NcmModelPrivate * const host_self = ncm_model_get_instance_private (host);
  const guint n                     = 1 + host_self->submodel_array->len;

  g_ptr_array_set_size (host_self->update_order, 0);

  while (host_self->update_order->len < n)
  {
    gboolean found = FALSE;
    guint i;

    for (i = 0; i < n; i++)
    {
      NcmModel *member = (i == 0) ? host : g_ptr_array_index (host_self->submodel_array, i - 1);

      if (g_ptr_array_find (host_self->update_order, member, NULL))
        continue;

      if (_ncm_model_inputs_in_order (host, member))
      {
        g_ptr_array_add (host_self->update_order, member);
        found = TRUE;
        break;
      }
    }

    if (!found)
      g_error ("_ncm_model_update_order_build: the reparametrizations of `%s' and of its "
               "submodels declare input models that depend on each other in a cycle.",
               G_OBJECT_TYPE_NAME (host));
  }

  host_self->update_order_valid = TRUE;
}

static NcmModel *_ncm_model_peek_input (NcmModel *host, NcmModel *member, guint i);

/* Whether every input model of the reparametrization of @member is already in the order. */
static gboolean
_ncm_model_inputs_in_order (NcmModel *host, NcmModel *member)
{
  NcmModelPrivate * const host_self = ncm_model_get_instance_private (host);
  NcmModelPrivate * const self      = ncm_model_get_instance_private (member);
  guint i;

  if (self->reparam == NULL)
    return TRUE;

  for (i = 0; i < ncm_reparam_get_input_models_len (self->reparam); i++)
  {
    NcmModel *input = _ncm_model_peek_input (host, member, i);

    if ((input != NULL) && !g_ptr_array_find (host_self->update_order, input, NULL))
      return FALSE;
  }

  return TRUE;
}

/*
 * The @i-th input model of the reparametrization of @member: @host or one of its
 * submodels. %NULL when no such model is attached or when it is @member itself.
 */
static NcmModel *
_ncm_model_peek_input (NcmModel *host, NcmModel *member, guint i)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (member);
  const NcmModelID mid         = ncm_reparam_get_input_model (self->reparam, i);
  NcmModel *input              = (ncm_model_id (host) == mid) ? host : ncm_model_peek_submodel_by_mid (host, mid);

  return (input != member) ? input : NULL;
}

/* Whether an input model of the reparametrization of @member changed in the running pass. */
static gboolean
_ncm_model_input_changed (NcmModel *host, NcmModel *member)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (member);
  guint i;

  if (self->reparam == NULL)
    return FALSE;

  for (i = 0; i < ncm_reparam_get_input_models_len (self->reparam); i++)
  {
    NcmModel *input = _ncm_model_peek_input (host, member, i);

    if (input != NULL)
    {
      NcmModelPrivate * const input_self = ncm_model_get_instance_private (input);

      if (input_self->changed)
        return TRUE;
    }
  }

  return FALSE;
}

/**
 * ncm_model_orig_params_peek_vector:
 * @model: a #NcmModel
 *
 * Peeks the original parameters vector. This functions is provided for
 * reparametrization implementations and subclassing, do not use it in other contexts.
 *
 * The returned vector is the original parameters vector, that is, the parameters
 * before the reparametrization. It is guaranteed that the returned vector is
 * always the same and will stay valid until the model is destroyed.
 * The vector also always have stride 1, so it is safe to call ncm_vector_fast_get().
 *
 * Returns: (transfer none): the original parameters #NcmVector
 */
NcmVector *
ncm_model_orig_params_peek_vector (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return self->params;
}

/**
 * ncm_model_vparam_index:
 * @model: a #NcmModel
 * @n: vector parameter index
 * @i: vector component index
 *
 * Given a vector parameter index and a component index, returns the index of the
 * @i-th component of the @n-th vector in the full parameter vector.
 *
 * Returns: index of the i-th component of the n-th vector
 */
guint
ncm_model_vparam_index (NcmModel *model, guint n, guint i)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return g_array_index (self->vparam_pos, guint, n) + i;
}

/**
 * ncm_model_vparam_len:
 * @model: a #NcmModel
 * @n: vector parameter index
 *
 * Given a vector parameter index, returns the length of the @n-th vector.
 *
 * Returns: length of the n-th vector
 */
guint
ncm_model_vparam_len (NcmModel *model, guint n)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return g_array_index (self->vparam_len, guint, n);
}

/**
 * ncm_model_set_vparam_len:
 * @model: a #NcmModel
 * @n: vector parameter index
 * @len: vector length
 *
 * Given a vector parameter index, sets the length of the @n-th vector to @len.
 * This function is provided for model implementations, do not use it in
 * other contexts. It will be removed in future versions.
 */
void
ncm_model_set_vparam_len (NcmModel *model, guint n, guint len)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  g_array_index (self->vparam_len, guint, n) = len;
}

/**
 * ncm_model_param_set0:
 * @model: a #NcmModel
 * @n: parameter index
 * @val: a double
 *
 * Sets the @n-th parameter of @model to @val. This function does not
 * update the model after setting the parameter. It is provided when
 * multiple parameters are set at once the model is updated only once.
 * ncm_model_params_update() must be called after setting all parameters.
 *
 */
void
ncm_model_param_set0 (NcmModel *model, guint n, gdouble val)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  ncm_vector_set (self->p, n, val);
}

/**
 * ncm_model_param_set:
 * @model: a #NcmModel
 * @n: parameter index
 * @val: a double
 *
 * Sets the @n-th parameter of @model to @val.
 *
 */
void
ncm_model_param_set (NcmModel *model, guint n, gdouble val)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  _ncm_model_check_no_kept_reparam (model, self, G_STRFUNC);

  ncm_vector_set (self->p, n, val);
  ncm_model_params_update (model);

  return;
}

/**
 * ncm_model_param_set_default:
 * @model: a #NcmModel
 * @n: a parameter index
 *
 * Sets the @n-th parameter of @model to its default value.
 *
 */
void
ncm_model_param_set_default (NcmModel *model, guint n)
{
  ncm_model_param_set (model, n, ncm_sparam_get_default_value (_ncm_model_param_peek_desc (model, n, NULL)));
}

static NcmSParam *
_ncm_model_orig_param_peek_desc (NcmModel *model, guint n)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  g_assert_cmpuint (n, <, self->total_len);

  return g_ptr_array_index (self->sparams, n);
}

static NcmSParam *
_ncm_model_param_peek_desc (NcmModel *model, guint n, gboolean *is_original)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  NcmReparam *reparam          = ncm_model_peek_reparam (model);

  g_assert_cmpuint (n, <, self->total_len);

  if (is_original != NULL)
    *is_original = TRUE;

  if (reparam != NULL)
  {
    NcmSParam *sp = ncm_reparam_peek_param_desc (reparam, n);

    if (sp != NULL)
    {
      if (is_original != NULL)
        *is_original = FALSE;

      return sp;
    }
  }

  return _ncm_model_orig_param_peek_desc (model, n);
}

/**
 * ncm_model_param_get:
 * @model: a #NcmModel
 * @n: a parameter index
 *
 * Gets the @n-th parameter of @model.
 *
 * Returns: the @n-th parameter of @model.
 */
gdouble
ncm_model_param_get (NcmModel *model, guint n)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  _ncm_model_check_no_kept_reparam (model, self, G_STRFUNC);

  return ncm_vector_get (self->p, n);
}

/**
 * ncm_model_orig_param_set:
 * @model: a #NcmModel
 * @n: a parameter index
 * @val: a double
 *
 * Sets the @n-th original parameter of @model using the original
 * parametrization to @val.
 *
 */
void
ncm_model_orig_param_set (NcmModel *model, guint n, gdouble val)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  ncm_vector_set (self->params, n, val);
  ncm_model_orig_params_update (model);

  return;
}

/**
 * ncm_model_orig_param_get:
 * @model: a #NcmModel
 * @n: a parameter index
 *
 * Gets the @n-th original parameter of @model using the original
 * parametrization.
 *
 * Returns: the @n-th original parameter of @model.
 */
gdouble
ncm_model_orig_param_get (NcmModel *model, guint n)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return self->params_ptr[n];
}

/**
 * ncm_model_orig_vparam_set:
 * @model: a #NcmModel
 * @n: a vector parameter index
 * @i: a vector component index
 * @val: a double
 *
 * Sets component @i of the original vector parameter @n to @val.
 */
void
ncm_model_orig_vparam_set (NcmModel *model, guint n, guint i, gdouble val)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  ncm_vector_set (self->params, ncm_model_vparam_index (model, n, i), val);
  ncm_model_orig_params_update (model);

  return;
}

/**
 * ncm_model_orig_vparam_get:
 * @model: a #NcmModel
 * @n: a vector parameter index
 * @i: a vector component index
 *
 * Returns: component @i of the original vector parameter @n
 */
gdouble
ncm_model_orig_vparam_get (NcmModel *model, guint n, guint i)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return ncm_vector_fast_get (self->params, ncm_model_vparam_index (model, n, i));
}

/**
 * ncm_model_orig_vparam_set_vector:
 * @model: a #NcmModel
 * @n: a vector parameter index
 * @val: a #NcmVector
 *
 * Sets the original vector parameter @n to @val; aborts when the length of @val is not
 * that of the vector parameter.
 */
void
ncm_model_orig_vparam_set_vector (NcmModel *model, guint n, NcmVector *val)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  if (ncm_vector_len (val) != ncm_model_vparam_len (model, n))
    g_error ("ncm_model_orig_vparam_set_vector: the vector has %u elements but the vector parameter %u has %u.",
             ncm_vector_len (val), n, ncm_model_vparam_len (model, n));

  ncm_vector_memcpy2 (self->params, val,
                      ncm_model_vparam_index (model, n, 0), 0,
                      ncm_model_vparam_len (model, n));
  ncm_model_orig_params_update (model);
}

/**
 * ncm_model_orig_vparam_get_vector:
 * @model: a #NcmModel
 * @n: a vector parameter index
 *
 * Returns: (transfer full) (nullable): a copy of the original vector parameter @n, %NULL
 * when its length is zero
 */
NcmVector *
ncm_model_orig_vparam_get_vector (NcmModel *model, guint n)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  const guint vparam_len       = ncm_model_vparam_len (model, n);

  if (vparam_len > 0)
  {
    NcmVector *val = ncm_vector_new (vparam_len);

    ncm_vector_memcpy2 (val, self->params,
                        0, ncm_model_vparam_index (model, n, 0),
                        ncm_model_vparam_len (model, n));

    return val;
  }
  else
  {
    return NULL;
  }
}

/**
 * ncm_model_orig_param_get_scale:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the scale of the original @n-th parameter.
 *
 * Returns: the scale of the original @n-th parameter.
 */
gdouble
ncm_model_orig_param_get_scale (NcmModel *model, guint n)
{
  const gdouble scale = ncm_sparam_get_scale (_ncm_model_orig_param_peek_desc (model, n));

  return scale;
}

/**
 * ncm_model_orig_param_get_lower_bound:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the lower bound of the original @n-th parameter.
 *
 * Returns: the lower bound of the original @n-th parameter.
 */
gdouble
ncm_model_orig_param_get_lower_bound (NcmModel *model, guint n)
{
  const gdouble lb = ncm_sparam_get_lower_bound (_ncm_model_orig_param_peek_desc (model, n));

  return lb;
}

/**
 * ncm_model_orig_param_get_upper_bound:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the upper bound of the original @n-th parameter.
 *
 * Returns: the upper bound of the original @n-th parameter.
 */
gdouble
ncm_model_orig_param_get_upper_bound (NcmModel *model, guint n)
{
  const gdouble ub = ncm_sparam_get_upper_bound (_ncm_model_orig_param_peek_desc (model, n));

  return ub;
}

/**
 * ncm_model_orig_param_get_abstol:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the absolute tolerance of the original @n-th parameter.
 *
 * Returns: the absolute tolerance of the original @n-th parameter.
 */
gdouble
ncm_model_orig_param_get_abstol (NcmModel *model, guint n)
{
  const gdouble abstol = ncm_sparam_get_absolute_tolerance (_ncm_model_orig_param_peek_desc (model, n));

  return abstol;
}

/**
 * ncm_model_param_get_scale:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the scale of the @n-th parameter.
 *
 * Returns: the scale of the @n-th parameter.
 */
gdouble
ncm_model_param_get_scale (NcmModel *model, guint n)
{
  const gdouble scale = ncm_sparam_get_scale (_ncm_model_param_peek_desc (model, n, NULL));

  return scale;
}

/**
 * ncm_model_param_get_lower_bound:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the lower bound of the @n-th parameter.
 *
 * Returns: the lower bound of the @n-th parameter.
 */
gdouble
ncm_model_param_get_lower_bound (NcmModel *model, guint n)
{
  const gdouble lb = ncm_sparam_get_lower_bound (_ncm_model_param_peek_desc (model, n, NULL));

  return lb;
}

/**
 * ncm_model_param_get_upper_bound:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the upper bound of the @n-th parameter.
 *
 * Returns: the upper bound of the @n-th parameter.
 */
gdouble
ncm_model_param_get_upper_bound (NcmModel *model, guint n)
{
  const gdouble ub = ncm_sparam_get_upper_bound (_ncm_model_param_peek_desc (model, n, NULL));

  return ub;
}

/**
 * ncm_model_param_get_abstol:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the absolute tolerance of the @n-th parameter.
 *
 * Returns: the absolute tolerance of the @n-th parameter.
 */
gdouble
ncm_model_param_get_abstol (NcmModel *model, guint n)
{
  const gdouble abstol = ncm_sparam_get_absolute_tolerance (_ncm_model_param_peek_desc (model, n, NULL));

  return abstol;
}

/**
 * ncm_model_param_get_ftype:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the fitting type of the @n-th parameter.
 *
 * Returns: the fitting type of the @n-th parameter.
 */
NcmParamType
ncm_model_param_get_ftype (NcmModel *model, guint n)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return g_array_index (self->ptypes, NcmParamType, n);
}

/**
 * ncm_model_param_set_scale:
 * @model: a #NcmModel
 * @n: parameter index
 * @scale: a double
 *
 * Sets @scale as the scale of the @n-th parameter.
 *
 */
void
ncm_model_param_set_scale (NcmModel *model, guint n, const gdouble scale)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  gboolean is_original;

  ncm_sparam_set_scale (_ncm_model_param_peek_desc (model, n, &is_original), scale);

  if (is_original)
    g_array_index (self->sparam_modified, gboolean, n) = TRUE;

  ncm_model_state_mark_outdated (model);
}

/**
 * ncm_model_param_set_lower_bound:
 * @model: a #NcmModel
 * @n: parameter index
 * @lb: lower-bound value
 *
 * Sets @lb as the lower-bound value of the @n-th parameter.
 *
 */
void
ncm_model_param_set_lower_bound (NcmModel *model, guint n, const gdouble lb)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  gboolean is_original;

  ncm_sparam_set_lower_bound (_ncm_model_param_peek_desc (model, n, &is_original), lb);

  if (is_original)
    g_array_index (self->sparam_modified, gboolean, n) = TRUE;

  ncm_model_state_mark_outdated (model);
}

/**
 * ncm_model_param_set_upper_bound:
 * @model: a #NcmModel
 * @n: parameter index
 * @ub: upper-bound value
 *
 * Sets @ub as the upper-bound value of the @n-th parameter.
 *
 */
void
ncm_model_param_set_upper_bound (NcmModel *model, guint n, const gdouble ub)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  gboolean is_original;

  ncm_sparam_set_upper_bound (_ncm_model_param_peek_desc (model, n, &is_original), ub);

  if (is_original)
    g_array_index (self->sparam_modified, gboolean, n) = TRUE;

  ncm_model_state_mark_outdated (model);
}

/**
 * ncm_model_param_set_abstol:
 * @model: a #NcmModel
 * @n: parameter index
 * @abstol: the absolute tolerance
 *
 * Sets @abstol as the absolute tolerance of the @n-th parameter.
 *
 */
void
ncm_model_param_set_abstol (NcmModel *model, guint n, const gdouble abstol)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  gboolean is_original;

  ncm_sparam_set_absolute_tolerance (_ncm_model_param_peek_desc (model, n, &is_original), abstol);

  if (is_original)
    g_array_index (self->sparam_modified, gboolean, n) = TRUE;

  ncm_model_state_mark_outdated (model);
}

/**
 * ncm_model_param_set_ftype:
 * @model: a #NcmModel
 * @n: parameter index
 * @ptype: a #NcmParamType
 *
 * Sets @ptype as #NcmParamType of the @n-th parameter.
 *
 */
void
ncm_model_param_set_ftype (NcmModel *model, guint n, const NcmParamType ptype)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  g_array_index (self->ptypes, NcmParamType, n) = ptype;
}

/**
 * ncm_model_params_set_default_ftype:
 * @model: a #NcmModel
 *
 * Sets all parameters #NcmParamType to their default values.
 *
 */
void
ncm_model_params_set_default_ftype (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  guint i;

  for (i = 0; i < self->total_len; i++)
  {
    const NcmSParam *p = _ncm_model_param_peek_desc (model, i, NULL);

    g_array_index (self->ptypes, NcmParamType, i) = ncm_sparam_get_fit_type (p);
  }
}

static void
_ncm_model_gvalue_free (gpointer data)
{
  GValue *value = data;

  g_value_unset (value);
  g_free (value);
}

/**
 * ncm_model_param_get_desc:
 * @model: a #NcmModel
 * @param: parameter name
 * @error: a #GError
 *
 * Gets the description of the parameter @param (found as in
 * ncm_model_param_index_from_name_full()), with the keys "name" and "symbol" (strings),
 * "scale", "lower-bound", "upper-bound", "abstol" and "value" (doubles) and "fit"
 * (boolean).
 *
 * Returns: (transfer full) (element-type utf8 GValue): the description of @param
 */
GHashTable *
ncm_model_param_get_desc (NcmModel *model, const gchar *param, GError **error)
{
  g_return_val_if_fail (error == NULL || *error == NULL, NULL);

  {
    NcmModel *target;
    guint i;
    const gboolean has_param = ncm_model_param_index_from_name_full (model, param, &target, &i, error);

    if (!has_param)
    {
      NCM_UTIL_ON_ERROR_RETURN (error, , NULL);

      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_NAME_NOT_FOUND,
                                  "ncm_model_param_get_desc: model `%s' does not have a parameter called `%s'.",
                                  G_OBJECT_TYPE_NAME (model), param);

      return NULL;
    }
    else
    {
      GHashTable *desc = g_hash_table_new_full (g_str_hash, g_str_equal, g_free, _ncm_model_gvalue_free);

      {
        GValue *value = g_new0 (GValue, 1);

        g_value_init (value, G_TYPE_STRING);
        g_value_set_string (value, ncm_model_param_name (target, i));
        g_hash_table_insert (desc, g_strdup ("name"), value);
      }

      {
        GValue *value = g_new0 (GValue, 1);

        g_value_init (value, G_TYPE_STRING);
        g_value_set_string (value, ncm_model_param_symbol (target, i));
        g_hash_table_insert (desc, g_strdup ("symbol"), value);
      }

      {
        GValue *value = g_new0 (GValue, 1);

        g_value_init (value, G_TYPE_DOUBLE);
        g_value_set_double (value, ncm_model_param_get_scale (target, i));
        g_hash_table_insert (desc, g_strdup ("scale"), value);
      }

      {
        GValue *value = g_new0 (GValue, 1);

        g_value_init (value, G_TYPE_DOUBLE);
        g_value_set_double (value, ncm_model_param_get_lower_bound (target, i));
        g_hash_table_insert (desc, g_strdup ("lower-bound"), value);
      }

      {
        GValue *value = g_new0 (GValue, 1);

        g_value_init (value, G_TYPE_DOUBLE);
        g_value_set_double (value, ncm_model_param_get_upper_bound (target, i));
        g_hash_table_insert (desc, g_strdup ("upper-bound"), value);
      }

      {
        GValue *value = g_new0 (GValue, 1);

        g_value_init (value, G_TYPE_DOUBLE);
        g_value_set_double (value, ncm_model_param_get_abstol (target, i));
        g_hash_table_insert (desc, g_strdup ("abstol"), value);
      }

      {
        GValue *value = g_new0 (GValue, 1);

        g_value_init (value, G_TYPE_BOOLEAN);
        g_value_set_boolean (value, (ncm_model_param_get_ftype (target, i) == NCM_PARAM_TYPE_FREE) ? TRUE : FALSE);
        g_hash_table_insert (desc, g_strdup ("fit"), value);
      }

      {
        GValue *value = g_new0 (GValue, 1);

        g_value_init (value, G_TYPE_DOUBLE);
        g_value_set_double (value, ncm_model_param_get (target, i));
        g_hash_table_insert (desc, g_strdup ("value"), value);
      }

      return desc;
    }
  }
}

/**
 * ncm_model_param_set_desc:
 * @model: a #NcmModel
 * @param: parameter name
 * @desc: (element-type utf8 GValue): a GHashTable
 * @error: a #GError pointer
 *
 * Sets, for the parameter @param (found as in ncm_model_param_index_from_name_full()),
 * the entries of @desc among "scale", "lower-bound", "upper-bound", "abstol" and "value"
 * (doubles) and "fit" (boolean). Any other key, or a value of the wrong type, sets
 * @error and stops; the entries applied before it stay applied.
 */
void
ncm_model_param_set_desc (NcmModel *model, const gchar *param, GHashTable *desc, GError **error)
{
  g_return_if_fail (error == NULL || *error == NULL);

  {
    NcmModel *target;
    guint i;
    const gboolean has_param = ncm_model_param_index_from_name_full (model, param, &target, &i, error);
    GHashTableIter iter;
    gpointer key, value;

    if (!has_param)
    {
      NCM_UTIL_ON_ERROR_RETURN (error, , );

      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_NAME_NOT_FOUND,
                                  "ncm_model_param_set_desc: model `%s' does not have a parameter called `%s'.",
                                  G_OBJECT_TYPE_NAME (model), param);

      return;
    }

    g_hash_table_iter_init (&iter, desc);

    while (g_hash_table_iter_next (&iter, &key, &value))
    {
      const gchar *k = key;

      if (g_strcmp0 (k, "scale") == 0)
      {
        if (!G_VALUE_HOLDS_DOUBLE (value))
        {
          ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_TYPE,
                                      "ncm_model_param_set_desc: scale must be a double.");

          return;
        }

        ncm_model_param_set_scale (target, i, g_value_get_double (value));
        continue;
      }

      if (g_strcmp0 (k, "lower-bound") == 0)
      {
        if (!G_VALUE_HOLDS_DOUBLE (value))
        {
          ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_TYPE,
                                      "ncm_model_param_set_desc: lower-bound must be a double.");

          return;
        }

        ncm_model_param_set_lower_bound (target, i, g_value_get_double (value));
        continue;
      }

      if (g_strcmp0 (k, "upper-bound") == 0)
      {
        if (!G_VALUE_HOLDS_DOUBLE (value))
        {
          ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_TYPE,
                                      "ncm_model_param_set_desc: upper-bound must be a double.");

          return;
        }

        ncm_model_param_set_upper_bound (target, i, g_value_get_double (value));
        continue;
      }

      if (g_strcmp0 (k, "abstol") == 0)
      {
        if (!G_VALUE_HOLDS_DOUBLE (value))
        {
          ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_TYPE,
                                      "ncm_model_param_set_desc: abstol must be a double.");

          return;
        }

        ncm_model_param_set_abstol (target, i, g_value_get_double (value));
        continue;
      }

      if (g_strcmp0 (k, "fit") == 0)
      {
        if (!G_VALUE_HOLDS_BOOLEAN (value))
        {
          ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_TYPE,
                                      "ncm_model_param_set_desc: fit must be a boolean.");

          return;
        }

        ncm_model_param_set_ftype (target, i, g_value_get_boolean (value) ? NCM_PARAM_TYPE_FREE : NCM_PARAM_TYPE_FIXED);
        continue;
      }

      if (g_strcmp0 (k, "value") == 0)
      {
        if (!G_VALUE_HOLDS_DOUBLE (value))
        {
          ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_TYPE,
                                      "ncm_model_param_set_desc: value must be a double.");

          return;
        }

        ncm_model_param_set (target, i, g_value_get_double (value));
        continue;
      }

      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_KEY,
                                  "ncm_model_param_set_desc: invalid key `%s'.", k);

      return;
    }
  }
}

/**
 * ncm_model_orig_param_name:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the name of the @n-th original parameter of @model.
 *
 * Returns: (transfer none): the parameter name.
 */
const gchar *
ncm_model_orig_param_name (NcmModel *model, guint n)
{
  return ncm_sparam_name (_ncm_model_orig_param_peek_desc (model, n));
}

/**
 * ncm_model_param_name:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the name of the @n-th parameter of @model.
 *
 * Returns: (transfer none): the parameter name.
 */
const gchar *
ncm_model_param_name (NcmModel *model, guint n)
{
  return ncm_sparam_name (_ncm_model_param_peek_desc (model, n, NULL));
}

/**
 * ncm_model_orig_param_symbol:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the symbol of the @n-th original parameter of @model.
 *
 * Returns: (transfer none): the parameter symbol.
 */
const gchar *
ncm_model_orig_param_symbol (NcmModel *model, guint n)
{
  return ncm_sparam_symbol (_ncm_model_orig_param_peek_desc (model, n));
}

/**
 * ncm_model_param_names:
 * @model: a #NcmModel
 *
 * Gets an array containing the parameters names.
 *
 * Returns: (transfer container) (element-type utf8): an array containing the parameters names.
 */
GPtrArray *
ncm_model_param_names (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  GPtrArray *names             = g_ptr_array_new ();
  guint i;

  g_ptr_array_set_free_func (names, g_free);

  for (i = 0; i < self->sparams->len; i++)
  {
    gchar *name = g_strdup (ncm_sparam_name (_ncm_model_param_peek_desc (model, i, NULL)));

    g_ptr_array_add (names, name);
  }

  return names;
}

/**
 * ncm_model_param_symbol:
 * @model: a #NcmModel
 * @n: parameter index
 *
 * Gets the symbol of the @n-th parameter of @model.
 *
 * Returns: (transfer none): the parameter symbol.
 */
const gchar *
ncm_model_param_symbol (NcmModel *model, guint n)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  g_assert (n < self->total_len);

  return ncm_sparam_symbol (_ncm_model_param_peek_desc (model, n, NULL));
}

/**
 * ncm_model_orig_param_index_from_name:
 * @model: a #NcmModel
 * @param_name: parameter name
 * @i: (out): parameter index
 *
 * Looks for the original parameter named @param_name and sets @i to its index, or to
 * %G_MAXUINT when there is none.
 *
 * Returns: whether the parameter was found
 */
gboolean
ncm_model_orig_param_index_from_name (NcmModel *model, const gchar *param_name, guint *i)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  gpointer param_id;
  gboolean found = g_hash_table_lookup_extended (self->sparams_name_id, param_name, NULL, &param_id);

  *i = found ? GPOINTER_TO_UINT (param_id) : G_MAXUINT;

  return found;
}

/**
 * ncm_model_param_index_from_name:
 * @model: a #NcmModel
 * @param_name: parameter name
 * @i: (out): parameter index
 * @error: a #GError
 *
 * Looks for the parameter named @param_name among the current parameters and sets @i to
 * its index. A name of the reparametrization is found first; an original name is found
 * only when the reparametrization does not describe that parameter, and otherwise sets
 * %NCM_MODEL_ERROR_PARAM_CHANGED.
 *
 * Returns: whether the parameter was found
 */
gboolean
ncm_model_param_index_from_name (NcmModel *model, const gchar *param_name, guint *i, GError **error)
{
  NcmReparam *reparam = ncm_model_peek_reparam (model);

  g_return_val_if_fail (error == NULL || *error == NULL, FALSE);

  if (reparam != NULL)
  {
    if (ncm_reparam_index_from_name (reparam, param_name, i))
    {
      return TRUE;
    }
    else if (ncm_model_orig_param_index_from_name (model, param_name, i))
    {
      if (ncm_reparam_peek_param_desc (reparam, *i) != NULL)
      {
        ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_CHANGED,
                                    "ncm_model_param_index_from_name: parameter (%s) was changed by a NcmReparam, it is now named (%s).",
                                    param_name, ncm_sparam_name (ncm_reparam_peek_param_desc (reparam, *i)));

        return FALSE;
      }
      else
      {
        return TRUE;
      }
    }
    else
    {
      return FALSE;
    }
  }
  else
  {
    return ncm_model_orig_param_index_from_name (model, param_name, i);
  }
}

/*
 * Finds @model's attached submodel occupying the construction-only typed
 * slot named @slot_name (see ncm_model_class_set_submodel()), or %NULL if
 * there is no such slot on @model's class, or the slot is declared but
 * currently unattached.
 */
static NcmModel *
_ncm_model_peek_submodel_by_slot_name (NcmModel *model, const gchar *slot_name)
{
  NcmModelClass *model_class = NCM_MODEL_GET_CLASS (model);
  guint i;

  if (model_class->submodel_slot == NULL)
    return NULL;

  for (i = 0; i < model_class->submodel_slot_len; i++)
  {
    NcmModelSubmodelSlot *slot = g_ptr_array_index (model_class->submodel_slot, i);

    if ((slot != NULL) && (g_strcmp0 (slot->name, slot_name) == 0))
    {
      NcmModelPrivate * const self = ncm_model_get_instance_private (model);
      guint j;

      for (j = 0; j < self->submodel_array->len; j++)
      {
        NcmModel *submodel = g_ptr_array_index (self->submodel_array, j);

        if (g_type_is_a (G_OBJECT_TYPE (submodel), slot->submodel_type))
          return submodel;
      }

      return NULL;
    }
  }

  return NULL;
}

/**
 * ncm_model_param_index_from_name_full:
 * @model: a #NcmModel
 * @param_name: parameter name, optionally qualified as "slot:param"
 * @target: (out) (transfer none): the model that actually owns the parameter
 * @i: (out): the parameter index within @target
 * @error: a #GError
 *
 * Like ncm_model_param_index_from_name(), but also reaches into @model's
 * attached submodels when the parameter is not found on @model itself.
 *
 * @param_name may be qualified as "slot:param", where "slot" is the
 * submodel slot's construction-property name (e.g. "reion", "prim", see
 * ncm_model_class_set_submodel()), to address a specific submodel's
 * parameter directly. An unqualified name matching more than one attached
 * submodel is an error (%NCM_MODEL_ERROR_PARAM_NAME_AMBIGUOUS) -- use the
 * qualified form to disambiguate. A name present on @model itself always
 * takes precedence over any submodel match.
 *
 * If @param_name is not found anywhere (on @model or any attached
 * submodel), @error is left untouched (%FALSE is returned), matching
 * ncm_model_param_index_from_name()'s own convention for the plain
 * not-found case -- callers are expected to report that with their own,
 * function-specific message. Any other failure (e.g. the name was
 * changed by an active #NcmReparam, or a qualified slot name does not
 * exist) does set @error.
 *
 * Returns: %TRUE if the parameter was found, in which case @target and @i
 * are set.
 */
gboolean
ncm_model_param_index_from_name_full (NcmModel *model, const gchar *param_name, NcmModel **target, guint *i, GError **error)
{
  g_return_val_if_fail (error == NULL || *error == NULL, FALSE);
  {
    gchar *colon = strchr (param_name, ':');

    if (colon != NULL)
    {
      gchar *slot_name       = g_strndup (param_name, colon - param_name);
      const gchar *bare_name = colon + 1;
      NcmModel *submodel     = _ncm_model_peek_submodel_by_slot_name (model, slot_name);

      if (submodel == NULL)
      {
        ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_NAME_NOT_FOUND,
                                    "ncm_model_param_index_from_name_full: model `%s' has no attached "
                                    "submodel slot `%s'.", G_OBJECT_TYPE_NAME (model), slot_name);
        g_free (slot_name);

        return FALSE;
      }

      if (ncm_model_param_index_from_name (submodel, bare_name, i, error))
      {
        *target = submodel;
        g_free (slot_name);

        return TRUE;
      }

      if ((error == NULL) || (*error == NULL))
        ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_NAME_NOT_FOUND,
                                    "ncm_model_param_index_from_name_full: submodel slot `%s' of model "
                                    "`%s' does not have a parameter called `%s'.",
                                    slot_name, G_OBJECT_TYPE_NAME (model), bare_name);

      g_free (slot_name);

      return FALSE;
    }
    else
    {
      GError *local_error = NULL;

      if (ncm_model_param_index_from_name (model, param_name, i, &local_error))
      {
        *target = model;

        return TRUE;
      }

      if (local_error != NULL)
      {
        /* A genuine error (e.g. the name was changed by a NcmReparam) --
         * not a plain "not found", forward it as-is instead of masking
         * it by searching submodels. */
        g_propagate_error (error, local_error);

        return FALSE;
      }

      /* Plain not-found on the host -- search attached submodels. */
      {
        NcmModelPrivate * const self = ncm_model_get_instance_private (model);
        NcmModel *found_in           = NULL;
        guint found_i                = 0;
        guint n_matches              = 0;
        guint j;

        GError *sub_error = NULL;

        /* A submodel whose reparametrization renamed the parameter answers with an
         * error, which is reported when no submodel has the name. */
        for (j = 0; j < self->submodel_array->len; j++)
        {
          NcmModel *submodel = g_ptr_array_index (self->submodel_array, j);
          GError *this_error = NULL;
          guint sub_i;

          if (ncm_model_param_index_from_name (submodel, param_name, &sub_i, &this_error))
          {
            found_in = submodel;
            found_i  = sub_i;
            n_matches++;
          }
          else if ((this_error != NULL) && (sub_error == NULL))
          {
            sub_error = this_error;
          }
          else
          {
            g_clear_error (&this_error);
          }
        }

        if (n_matches == 1)
        {
          g_clear_error (&sub_error);
          *target = found_in;
          *i      = found_i;

          return TRUE;
        }
        else if (n_matches > 1)
        {
          g_clear_error (&sub_error);
          ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_NAME_AMBIGUOUS,
                                      "ncm_model_param_index_from_name_full: parameter `%s' is ambiguous -- "
                                      "present in %u attached submodels of `%s'; use the qualified "
                                      "`slot:param' form to disambiguate.",
                                      param_name, n_matches, G_OBJECT_TYPE_NAME (model));

          return FALSE;
        }
        else if (sub_error != NULL)
        {
          ncm_util_forward_or_call_error (error, sub_error, "ncm_model_param_index_from_name_full: ");

          return FALSE;
        }
        else
        {
          /* Not found anywhere: @error stays unset, as for the plain not-found case. */
          return FALSE;
        }
      }
    }
  }
}

/**
 * ncm_model_param_set_by_name:
 * @model: a #NcmModel
 * @param_name: parameter name
 * @val: parameter value
 * @error: a #GError
 *
 * Sets the parameter value @val by @param_name.
 *
 */
void
ncm_model_param_set_by_name (NcmModel *model, const gchar *param_name, gdouble val, GError **error)
{
  g_return_if_fail (error == NULL || *error == NULL);
  {
    NcmModel *target;
    guint i;
    const gboolean has_param = ncm_model_param_index_from_name_full (model, param_name, &target, &i, error);

    if (!has_param)
    {
      NCM_UTIL_ON_ERROR_RETURN (error, , );

      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_NAME_NOT_FOUND,
                                  "ncm_model_param_set_by_name: model `%s' does not have a parameter called `%s'. "
                                  "Use the method ncm_model_param_index_from_name() to check if the parameter exists.",
                                  G_OBJECT_TYPE_NAME (model), param_name);

      return;
    }

    ncm_model_param_set (target, i, val);
  }
}

/**
 * ncm_model_orig_param_set_by_name:
 * @model: a #NcmModel
 * @param_name: parameter name
 * @val: parameter value
 * @error: a #GError
 *
 * Sets the parameter value @val by @param_name.
 *
 */
void
ncm_model_orig_param_set_by_name (NcmModel *model, const gchar *param_name, gdouble val, GError **error)
{
  g_return_if_fail (error == NULL || *error == NULL);
  {
    guint i;
    const gboolean has_param = ncm_model_orig_param_index_from_name (model, param_name, &i);

    if (!has_param)
    {
      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_ORIG_PARAM_NAME_NOT_FOUND,
                                  "ncm_model_orig_param_set_by_name: model `%s' does not have a parameter called `%s'. "
                                  "Use the method ncm_model_orig_param_index_from_name() to check if the parameter exists.",
                                  G_OBJECT_TYPE_NAME (model), param_name);

      return;
    }

    ncm_model_orig_param_set (model, i, val);
  }
}

/**
 * ncm_model_param_get_by_name:
 * @model: a #NcmModel
 * @param_name: parameter name
 * @error: a #GError
 *
 * Gets the parameter value by @param_name.
 *
 * Returns: parameter value.
 */
gdouble
ncm_model_param_get_by_name (NcmModel *model, const gchar *param_name, GError **error)
{
  g_return_val_if_fail (error == NULL || *error == NULL, GSL_NAN);
  {
    NcmModel *target;
    guint i;
    const gboolean has_param = ncm_model_param_index_from_name_full (model, param_name, &target, &i, error);

    if (!has_param)
    {
      NCM_UTIL_ON_ERROR_RETURN (error, , GSL_NAN);

      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_NAME_NOT_FOUND,
                                  "ncm_model_param_get_by_name: model `%s' does not have a parameter called `%s'. "
                                  "Use the method ncm_model_param_index_from_name() to check if the parameter exists.",
                                  G_OBJECT_TYPE_NAME (model), param_name);

      return GSL_NAN;
    }

    return ncm_model_param_get (target, i);
  }
}

/**
 * ncm_model_orig_param_get_by_name:
 * @model: a #NcmModel
 * @param_name: parameter name
 * @error: a #GError
 *
 * Gets the original parameter value by @param_name.
 *
 * Returns: parameter value.
 */
gdouble
ncm_model_orig_param_get_by_name (NcmModel *model, const gchar *param_name, GError **error)
{
  g_return_val_if_fail (error == NULL || *error == NULL, GSL_NAN);
  {
    guint i;
    const gboolean has_param = ncm_model_orig_param_index_from_name (model, param_name, &i);

    if (!has_param)
    {
      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_ORIG_PARAM_NAME_NOT_FOUND,
                                  "ncm_model_orig_param_get_by_name: model `%s' does not have a parameter called `%s'. "
                                  "Use the method ncm_model_orig_param_index_from_name() to check if the parameter exists.",
                                  G_OBJECT_TYPE_NAME (model), param_name);

      return GSL_NAN;
    }

    return ncm_model_orig_param_get (model, i);
  }
}

/**
 * ncm_model_type_is_submodel:
 * @model_type: a GType
 *
 * Returns: whether the class of @model_type is declared a submodel type
 * (NcmModelClass is_submodel)
 */
gboolean
ncm_model_type_is_submodel (GType model_type)
{
  g_assert (g_type_is_a (model_type, NCM_TYPE_MODEL));
  {
    NcmModelClass *model_class = g_type_class_ref (model_type);
    gboolean is_submodel       = model_class->is_submodel;

    g_type_class_unref (model_class);

    return is_submodel;
  }
}

/**
 * ncm_model_type_main_model:
 * @model_type: a GType
 *
 * If @model_type is a submodel returns the #NcmModelID of its
 * main model, otherwise returns -1.
 *
 * Returns: main model #NcmModelID or -1.
 */
NcmModelID
ncm_model_type_main_model (GType model_type)
{
  g_assert (g_type_is_a (model_type, NCM_TYPE_MODEL));
  {
    NcmModelClass *model_class = g_type_class_ref (model_type);
    NcmModelID main_model_id   = model_class->main_model_id;

    g_type_class_unref (model_class);

    return main_model_id;
  }
}

/**
 * ncm_model_is_submodel:
 * @model: a #NcmModel
 *
 * Returns: whether the class of @model is declared a submodel type (NcmModelClass
 * is_submodel)
 */
gboolean
ncm_model_is_submodel (NcmModel *model)
{
  return NCM_MODEL_GET_CLASS (model)->is_submodel;
}

/**
 * ncm_model_main_model:
 * @model: a #NcmModel
 *
 * If @model is a submodel returns the #NcmModelID of its
 * main model, otherwise returns -1.
 *
 * Returns: main model #NcmModelID or -1.
 */
NcmModelID
ncm_model_main_model (NcmModel *model)
{
  return NCM_MODEL_GET_CLASS (model)->main_model_id;
}

/**
 * ncm_model_add_submodel: (virtual add_submodel)
 * @model: a #NcmModel
 * @submodel: a #NcmModel
 *
 * Attaches @submodel to @model. Submodels are construction-fixed: they are given while
 * @model is being constructed, through its submodel slot properties. Attaching after
 * construction is deprecated, kept only for 0.27 compatibility and dropped in 1.0; do
 * not use it. Aborts when @submodel already belongs to another host, when @model
 * already has a submodel with the model id of @submodel, and, on the deprecated path,
 * when @model's class declares no slot for @submodel's type. An override must chain up.
 */
void
ncm_model_add_submodel (NcmModel *model, NcmModel *submodel)
{
  NCM_MODEL_GET_CLASS (model)->add_submodel (model, submodel);
}

static void
_ncm_model_add_submodel (NcmModel *model, NcmModel *submodel)
{
  NcmModelPrivate * const self          = ncm_model_get_instance_private (model);
  NcmModelPrivate * const submodel_self = ncm_model_get_instance_private (submodel);
  NcmModelClass *submodel_class         = NCM_MODEL_GET_CLASS (submodel);
  const NcmModelID main_model_id        = submodel_class->main_model_id;
  const gboolean is_submodel            = submodel_class->is_submodel;
  const NcmModelID submodel_mid         = ncm_model_id (submodel);

  g_assert (is_submodel);
  g_assert_cmpint (main_model_id, ==, ncm_model_id (model));

  /* Deprecated post-construction attach, 0.27 compatibility, dropped in 1.0. */
  if (self->constructed && !_ncm_model_class_has_slot_for (NCM_MODEL_GET_CLASS (model), G_OBJECT_TYPE (submodel)))
    g_error ("_ncm_model_add_submodel: `%s' declares no submodel slot for `%s'.",
             G_OBJECT_TYPE_NAME (model), G_OBJECT_TYPE_NAME (submodel));

  {
    NcmModel *current_host = g_weak_ref_get (&submodel_self->host_wr);

    if ((current_host != NULL) && (current_host != model))
      g_error ("_ncm_model_add_submodel: `%s' is already attached to a `%s' host -- a submodel "
               "can only ever belong to one host for its lifetime.",
               G_OBJECT_TYPE_NAME (submodel), G_OBJECT_TYPE_NAME (current_host));

    g_clear_object (&current_host);
  }

  if (g_hash_table_contains (self->submodel_mid_pos, GINT_TO_POINTER (submodel_mid)))
    g_error ("_ncm_model_add_submodel: `%s' already carries a `%s' submodel -- submodels are "
             "construction-fixed and cannot be replaced.",
             G_OBJECT_TYPE_NAME (model), G_OBJECT_TYPE_NAME (submodel));

  {
    gint pos = self->submodel_array->len;

    ncm_model_ref (submodel);
    g_ptr_array_add (self->submodel_array, submodel);
    g_hash_table_insert (self->submodel_mid_pos, GINT_TO_POINTER (submodel_mid), GINT_TO_POINTER (pos));
  }

  g_weak_ref_set (&submodel_self->host_wr, model);

  _ncm_model_update_order_build (model);

  if (self->constructed && !self->ready_pending)
    _ncm_model_set_pending_reparams (model);
}

static gboolean
_ncm_model_class_has_slot_for (NcmModelClass *model_class, GType submodel_type)
{
  guint i;

  if (model_class->submodel_slot == NULL)
    return FALSE;

  for (i = 0; i < model_class->submodel_slot_len; i++)
  {
    NcmModelSubmodelSlot *slot = g_ptr_array_index (model_class->submodel_slot, i);

    if ((slot != NULL) && g_type_is_a (submodel_type, slot->submodel_type))
      return TRUE;
  }

  return FALSE;
}

/**
 * ncm_model_get_submodel_len:
 * @model: a #NcmModel
 *
 * Returns: the number of submodels of @model
 */
guint
ncm_model_get_submodel_len (NcmModel *model)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  return self->submodel_array->len;
}

/**
 * ncm_model_peek_submodel:
 * @model: a #NcmModel
 * @i: submodel position
 *
 * Returns: (transfer none): the submodel at position @i
 */
NcmModel *
ncm_model_peek_submodel (NcmModel *model, guint i)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);

  g_assert_cmpuint (i, <, ncm_model_get_submodel_len (model));

  return g_ptr_array_index (self->submodel_array, i);
}

/**
 * ncm_model_peek_submodel_by_mid:
 * @model: a #NcmModel
 * @mid: a #NcmModelID
 *
 * Returns: (transfer none) (nullable): the submodel with model id @mid, %NULL when
 * there is none
 */
NcmModel *
ncm_model_peek_submodel_by_mid (NcmModel *model, NcmModelID mid)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  gpointer pos_ptr, orig_key;

  if (g_hash_table_lookup_extended (self->submodel_mid_pos, GINT_TO_POINTER (mid), &orig_key, &pos_ptr))
  {
    gint pos = GPOINTER_TO_INT (pos_ptr);

    g_assert_cmpint (pos, >, -1);
    g_assert_cmpint (pos, <, self->submodel_array->len);

    return g_ptr_array_index (self->submodel_array, pos);
  }
  else
  {
    return NULL;
  }
}

/**
 * ncm_model_peek_host:
 * @submodel: a #NcmModel
 *
 * If @submodel is currently attached as a submodel of some host #NcmModel
 * (through ncm_model_add_submodel()), gets that host without increasing
 * its reference count. This is a pure function of @submodel's own current
 * attachment state -- it never reaches outside @submodel itself.
 *
 * Returns: (transfer none) (nullable): the host #NcmModel, or %NULL if
 * @submodel is not currently attached to any host.
 */
NcmModel *
ncm_model_peek_host (NcmModel *submodel)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (submodel);
  NcmModel *host               = g_weak_ref_get (&self->host_wr);

  /* Downgrading transfer-full -> transfer-none is safe here: @submodel is
   * alive throughout this call, and the host->submodel strong-ref
   * invariant means a non-NULL host_wr cannot point at a host that is
   * mid-dispose. */
  if (host != NULL)
    g_object_unref (host);

  return host;
}

/**
 * ncm_model_peek_submodel_pos_by_mid:
 * @model: a #NcmModel
 * @mid: a #NcmModelID
 *
 * Returns: the position of the submodel with model id @mid, -1 when there is none
 */
gint
ncm_model_peek_submodel_pos_by_mid (NcmModel *model, NcmModelID mid)
{
  NcmModelPrivate * const self = ncm_model_get_instance_private (model);
  gpointer pos_ptr, orig_key;

  if (g_hash_table_lookup_extended (self->submodel_mid_pos, GINT_TO_POINTER (mid), &orig_key, &pos_ptr))
  {
    gint pos = GPOINTER_TO_INT (pos_ptr);

    g_assert_cmpint (pos, >, -1);
    g_assert_cmpint (pos, <, self->submodel_array->len);

    return pos;
  }
  else
  {
    return -1;
  }
}

/**
 * ncm_model___getitem__:
 * @model: a #NcmModel
 * @param: parameter name
 * @error: a #GError
 *
 * Same as ncm_model_param_get_by_name().
 *
 * Returns: the parameter value
 */
gdouble
ncm_model___getitem__ (NcmModel *model, const gchar *param, GError **error)
{
  return ncm_model_param_get_by_name (model, param, error);
}

/**
 * ncm_model___setitem__:
 * @model: a #NcmModel
 * @param: parameter name
 * @val: parameter value
 * @error: a #GError
 *
 * Same as ncm_model_param_set_by_name().
 */
void
ncm_model___setitem__ (NcmModel *model, const gchar *param, gdouble val, GError **error)
{
  ncm_model_param_set_by_name (model, param, val, error);
}

