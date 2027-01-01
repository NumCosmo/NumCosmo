/***************************************************************************
 *            nc_galaxy_wl_obs_shape_interp.c
 *
 *  Wed November 25 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_galaxy_wl_obs_shape_interp.c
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

/**
 * NcGalaxyWLObsShapeInterp:
 *
 * The interpolants of $\ln P(\epsilon_\mathrm{obs} \mid g)$ of the galaxies of a
 * #NcGalaxyWLObs, with the record of what built them.
 *
 * The object holds an array of #NcGalaxyWLObsShapeInterp:len entries, one
 * #NcGalaxyShapeInterp per row of the catalog in row order, the record (objects keyed by
 * their role, see nc_galaxy_shape_factor_spectral_get_interp_source()) and the data hash of
 * the rows the interpolants describe (ncm_catalog_get_data_hash()). An entry is empty until
 * nc_galaxy_wl_obs_shape_interp_set_interp() sets it. An object with an empty entry is not
 * complete (nc_galaxy_wl_obs_shape_interp_is_complete()): serializing it aborts, and a
 * catalog does not accept it (nc_galaxy_wl_obs_set_shape_interp()).
 *
 * The interpolants are either in memory or in a file, the binary serialization of an
 * object of this type that holds them in memory
 * (nc_galaxy_wl_obs_shape_interp_new_from_file()). Serializing an object in memory writes
 * the interpolants; serializing one backed by a file writes the name of the file, the
 * number of entries, the record and the data hash. The file is read at the first call of
 * nc_galaxy_wl_obs_shape_interp_peek_interp(), and its data hash and number of entries
 * must equal those of the object. A change of the interpolants, of the record or of the
 * data hash of an object backed by a file first reads the file; the object then holds the
 * interpolants in memory.
 *
 * An object created by nc_galaxy_wl_obs_shape_interp_create_empty() writes its file:
 * nc_galaxy_wl_obs_shape_interp_set_interp() appends each interpolant to a temporary file,
 * and nc_galaxy_wl_obs_shape_interp_close() writes the file from it when it has an
 * interpolant for every row, after which the object is backed by the file. The interpolants
 * are never held in memory together.
 *
 * The name of the file is absolute in memory. A relative name given at construction is
 * resolved against the directory of ncm_serialize_context_peek_current(), which is the
 * directory of the file being read during deserialization. Written into a file, the name is
 * the bare file name when that file is in the same directory; writing it into a file of
 * another directory aborts with an error. Serialized without a file, as by
 * ncm_serialize_dup_obj(), the name is absolute.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/galaxy/nc_galaxy_wl_obs_shape_interp.h"
#include "ncm/core/ncm_serialize.h"
#include "ncm/core/ncm_util.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <errno.h>
#include <stdio.h>
#include <string.h>
#include <glib/gstdio.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#endif /* NUMCOSMO_GIR_SCAN */

/* *INDENT-OFF* */
G_DEFINE_QUARK (nc-galaxy-wl-obs-shape-interp-error, nc_galaxy_wl_obs_shape_interp_error)
/* *INDENT-ON* */

struct _NcGalaxyWLObsShapeInterp
{
  /*< private >*/
  GObject parent_instance;
  GPtrArray *interp; /* len entries in row order, NULL when empty; NULL until a file is read */
  guint len;         /* number of entries */
  guint n_set;       /* entries of interp that are not empty */
  NcmObjDictStr *source;
  gchar *data_hash;
  gchar *filename;     /* absolute, NULL in memory */
  gint loaded;         /* whether the file was read, read atomically */
  FILE *records;       /* open between create_empty and close, NULL otherwise */
  gchar *records_name; /* filename with the suffix .records while writing */
  gboolean write_failed;
  GMutex lock; /* serializes the read of the file and every set_interp */
};

enum
{
  PROP_0,
  PROP_LEN,
  PROP_INTERP,
  PROP_SOURCE,
  PROP_DATA_HASH,
  PROP_FILENAME,
};

G_DEFINE_TYPE (NcGalaxyWLObsShapeInterp, nc_galaxy_wl_obs_shape_interp, G_TYPE_OBJECT)

static void
nc_galaxy_wl_obs_shape_interp_init (NcGalaxyWLObsShapeInterp *si)
{
  si->interp       = NULL;
  si->len          = 0;
  si->n_set        = 0;
  si->source       = NULL;
  si->data_hash    = NULL;
  si->filename     = NULL;
  si->loaded       = FALSE;
  si->records      = NULL;
  si->records_name = NULL;
  si->write_failed = FALSE;
  g_mutex_init (&si->lock);
}

/* The element free function of the array of entries: an empty entry is NULL */
static void
_nc_galaxy_wl_obs_shape_interp_entry_free (gpointer entry)
{
  if (entry != NULL)
    g_object_unref (entry);
}

/* A new array of len empty entries */
static GPtrArray *
_nc_galaxy_wl_obs_shape_interp_entries_new (const guint len)
{
  GPtrArray *entries = g_ptr_array_new_full (len, &_nc_galaxy_wl_obs_shape_interp_entry_free);

  g_ptr_array_set_size (entries, len);

  return entries;
}

static void
_nc_galaxy_wl_obs_shape_interp_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcGalaxyWLObsShapeInterp *si = NC_GALAXY_WL_OBS_SHAPE_INTERP (object);

  switch (prop_id)
  {
    case PROP_LEN:
      si->len = g_value_get_uint (value);
      break;
    case PROP_INTERP:
    {
      NcmObjArray *oa = g_value_get_boxed (value);

      g_clear_pointer (&si->interp, g_ptr_array_unref);
      si->n_set = 0;

      if (oa != NULL)
      {
        const guint n = ncm_obj_array_len (oa);
        guint i;

        si->interp = _nc_galaxy_wl_obs_shape_interp_entries_new (n);

        for (i = 0; i < n; i++)
        {
          GObject *entry = ncm_obj_array_peek (oa, i);

          if (entry != NULL)
          {
            g_ptr_array_index (si->interp, i) = g_object_ref (entry);
            si->n_set++;
          }
        }
      }

      break;
    }
    case PROP_SOURCE:
      ncm_obj_dict_str_clear (&si->source);
      si->source = g_value_dup_boxed (value);
      break;
    case PROP_DATA_HASH:
      g_clear_pointer (&si->data_hash, g_free);
      si->data_hash = g_value_dup_string (value);
      break;
    case PROP_FILENAME:
    {
      const gchar *filename = g_value_get_string (value);

      g_clear_pointer (&si->filename, g_free);

      /* A relative name is relative to the file being read, or to the base directory */
      if ((filename != NULL) && (filename[0] != '\0'))
        si->filename = g_canonicalize_filename (filename, ncm_serialize_context_peek_dir (ncm_serialize_context_peek_current ()));

      break;
    }
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static gchar *_nc_galaxy_wl_obs_shape_interp_written_name (NcGalaxyWLObsShapeInterp *si);

static void
_nc_galaxy_wl_obs_shape_interp_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcGalaxyWLObsShapeInterp *si = NC_GALAXY_WL_OBS_SHAPE_INTERP (object);

  switch (prop_id)
  {
    case PROP_LEN:
      g_value_set_uint (value, si->len);
      break;
    case PROP_INTERP:

      /* Backed by a file, the object is written without its interpolants */
      if (si->filename == NULL)
      {
        gchar *reason = NULL;
        NcmObjArray *oa;
        guint i;

        if (!nc_galaxy_wl_obs_shape_interp_is_complete (si, &reason))
          g_error ("nc_galaxy_wl_obs_shape_interp: the interpolants are not complete, %s; "
                   "only a complete object is serialized.", reason);

        oa = ncm_obj_array_sized_new (si->len);

        for (i = 0; i < si->len; i++)
          ncm_obj_array_add (oa, g_ptr_array_index (si->interp, i));

        g_value_take_boxed (value, oa);
      }

      break;
    case PROP_SOURCE:
      g_value_set_boxed (value, si->source);
      break;
    case PROP_DATA_HASH:
      g_value_set_string (value, si->data_hash);
      break;
    case PROP_FILENAME:

      if (si->records != NULL)
        g_error ("nc_galaxy_wl_obs_shape_interp: the file %s is being written; "
                 "nc_galaxy_wl_obs_shape_interp_close() must run first.", si->filename);

      if (si->filename != NULL)
        g_value_take_string (value, _nc_galaxy_wl_obs_shape_interp_written_name (si));

      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_wl_obs_shape_interp_constructed (GObject *object)
{
  NcGalaxyWLObsShapeInterp *si = NC_GALAXY_WL_OBS_SHAPE_INTERP (object);

  /* Chain up : start */
  G_OBJECT_CLASS (nc_galaxy_wl_obs_shape_interp_parent_class)->constructed (object);

  if (si->filename != NULL)
  {
    if (si->interp != NULL)
      g_error ("nc_galaxy_wl_obs_shape_interp: an object backed by the file %s also holds interpolants.", si->filename);

    if (si->data_hash == NULL)
      g_error ("nc_galaxy_wl_obs_shape_interp: an object backed by the file %s has no data hash.", si->filename);
  }
  else if (si->interp == NULL)
  {
    si->interp = _nc_galaxy_wl_obs_shape_interp_entries_new (si->len);
  }
  else if (si->len == 0)
  {
    /* The array alone gives the number of entries */
    si->len = si->interp->len;
  }
  else if (si->len != si->interp->len)
  {
    g_error ("nc_galaxy_wl_obs_shape_interp: the object has %u entries (NcGalaxyWLObsShapeInterp:len) and an array of %u "
             "interpolants.", si->len, si->interp->len);
  }
}

static void
_nc_galaxy_wl_obs_shape_interp_dispose (GObject *object)
{
  NcGalaxyWLObsShapeInterp *si = NC_GALAXY_WL_OBS_SHAPE_INTERP (object);

  g_clear_pointer (&si->interp, g_ptr_array_unref);
  ncm_obj_dict_str_clear (&si->source);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_galaxy_wl_obs_shape_interp_parent_class)->dispose (object);
}

static void
_nc_galaxy_wl_obs_shape_interp_finalize (GObject *object)
{
  NcGalaxyWLObsShapeInterp *si = NC_GALAXY_WL_OBS_SHAPE_INTERP (object);

  /* An object never closed writes no file */
  if (si->records != NULL)
  {
    fclose (si->records);
    g_remove (si->records_name);
  }

  g_clear_pointer (&si->records_name, g_free);
  g_clear_pointer (&si->data_hash, g_free);
  g_clear_pointer (&si->filename, g_free);
  g_mutex_clear (&si->lock);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_galaxy_wl_obs_shape_interp_parent_class)->finalize (object);
}

static void
nc_galaxy_wl_obs_shape_interp_class_init (NcGalaxyWLObsShapeInterpClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);

  object_class->set_property = &_nc_galaxy_wl_obs_shape_interp_set_property;
  object_class->get_property = &_nc_galaxy_wl_obs_shape_interp_get_property;
  object_class->constructed  = &_nc_galaxy_wl_obs_shape_interp_constructed;
  object_class->dispose      = &_nc_galaxy_wl_obs_shape_interp_dispose;
  object_class->finalize     = &_nc_galaxy_wl_obs_shape_interp_finalize;

  /**
   * NcGalaxyWLObsShapeInterp:len:
   *
   * The number of entries, one per row of the catalog. An object constructed in memory
   * with #NcGalaxyWLObsShapeInterp:interp and without this property has the length of
   * that array; the two values, when both are given and differ, abort.
   */
  g_object_class_install_property (object_class,
                                   PROP_LEN,
                                   g_param_spec_uint ("len",
                                                      "Length",
                                                      "Number of entries, one per row of the catalog",
                                                      0, G_MAXUINT, 0,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));

  /**
   * NcGalaxyWLObsShapeInterp:interp:
   *
   * The interpolants, a #NcGalaxyShapeInterp per row in row order; %NULL for an object
   * backed by a file. Reading the property of an object in memory that is not complete
   * (nc_galaxy_wl_obs_shape_interp_is_complete()) aborts.
   */
  g_object_class_install_property (object_class,
                                   PROP_INTERP,
                                   g_param_spec_boxed ("interp",
                                                       "Interpolants",
                                                       "Interpolants of ln P in g of the galaxies",
                                                       NCM_TYPE_OBJ_ARRAY,
                                                       G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));

  /**
   * NcGalaxyWLObsShapeInterp:source:
   *
   * The record of what built the interpolants, objects keyed by their role (see
   * nc_galaxy_shape_factor_spectral_get_interp_source()).
   */
  g_object_class_install_property (object_class,
                                   PROP_SOURCE,
                                   g_param_spec_boxed ("source",
                                                       "Source",
                                                       "Record of what built the interpolants",
                                                       NCM_TYPE_OBJ_DICT_STR,
                                                       G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));

  /**
   * NcGalaxyWLObsShapeInterp:data-hash:
   *
   * The data hash (ncm_catalog_get_data_hash()) of the rows the interpolants describe.
   */
  g_object_class_install_property (object_class,
                                   PROP_DATA_HASH,
                                   g_param_spec_string ("data-hash",
                                                        "Data hash",
                                                        "Data hash of the rows the interpolants describe",
                                                        NULL,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));

  /**
   * NcGalaxyWLObsShapeInterp:filename:
   *
   * The file that holds the interpolants, %NULL when they are in memory. A relative name
   * is resolved against the directory of ncm_serialize_context_peek_current(). Read, the
   * property gives the bare file name inside a file function of #NcmSerialize writing to
   * the same directory, aborts inside one writing to another directory, and gives the
   * absolute name otherwise.
   */
  g_object_class_install_property (object_class,
                                   PROP_FILENAME,
                                   g_param_spec_string ("filename",
                                                        "File name",
                                                        "File that holds the interpolants",
                                                        NULL,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));
}

/*
 * The name of the file of si as written: the bare file name when the current
 * NcmSerializeContext is a file in the same directory, the absolute name when it is the base
 * context. A file of another directory aborts.
 */
static gchar *
_nc_galaxy_wl_obs_shape_interp_written_name (NcGalaxyWLObsShapeInterp *si)
{
  NcmSerializeContext *ctx = ncm_serialize_context_peek_current ();
  gchar *dir;
  gchar *name;

  if (!ncm_serialize_context_has_file (ctx))
    return g_strdup (si->filename);

  dir = g_path_get_dirname (si->filename);

  if (!g_str_equal (dir, ncm_serialize_context_peek_dir (ctx)))
    g_error ("nc_galaxy_wl_obs_shape_interp: the interpolants are in %s, which is not in %s, the "
             "directory of the file being written.", si->filename, ncm_serialize_context_peek_dir (ctx));

  name = g_path_get_basename (si->filename);
  g_free (dir);

  return name;
}

/*
 * Reads the interpolants from the file of si, once: the file must hold a complete object of
 * this type in memory with the data hash and the number of entries of si. An object in
 * memory has nothing to read.
 */
static void
_nc_galaxy_wl_obs_shape_interp_load (NcGalaxyWLObsShapeInterp *si, GError **error)
{
  if ((si->filename == NULL) || g_atomic_int_get (&si->loaded))
    return;

  if (si->records != NULL)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE,
                                "the file %s is being written; nc_galaxy_wl_obs_shape_interp_close() must run first.",
                                si->filename);

    return;
  }

  g_mutex_lock (&si->lock);

  if (!g_atomic_int_get (&si->loaded))
  {
    GError *local_error = NULL;
    GMappedFile *mfile  = g_mapped_file_new (si->filename, FALSE, &local_error);
    NcGalaxyWLObsShapeInterp *file_si;
    NcmSerialize *ser;
    GObject *obj;

    /* Mapped first: NcmSerialize aborts on a file it cannot open */
    if (mfile == NULL)
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                  "cannot read %s: %s.", si->filename, local_error->message);
      g_error_free (local_error);
      g_mutex_unlock (&si->lock);

      return;
    }

    if (g_mapped_file_get_length (mfile) == 0)
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                  "the file %s is empty.", si->filename);
      g_mapped_file_unref (mfile);
      g_mutex_unlock (&si->lock);

      return;
    }

    g_mapped_file_unref (mfile);

    ser = ncm_serialize_new (NCM_SERIALIZE_OPT_KEEP_SHARED);
    obj = ncm_serialize_from_binfile (ser, si->filename);
    ncm_serialize_free (ser);

    if (!NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (obj))
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                  "the file %s holds a %s, not a NcGalaxyWLObsShapeInterp.",
                                  si->filename, G_OBJECT_TYPE_NAME (obj));
      g_object_unref (obj);
      g_mutex_unlock (&si->lock);

      return;
    }

    file_si = NC_GALAXY_WL_OBS_SHAPE_INTERP (obj);

    if (file_si->filename != NULL)
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                  "the file %s refers to the file %s instead of holding the interpolants.",
                                  si->filename, file_si->filename);
      nc_galaxy_wl_obs_shape_interp_free (file_si);
      g_mutex_unlock (&si->lock);

      return;
    }

    if (g_strcmp0 (file_si->data_hash, si->data_hash) != 0)
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_DATA_HASH,
                                  "the file %s holds the interpolants of the data hash %s, not %s.",
                                  si->filename, file_si->data_hash, si->data_hash);
      nc_galaxy_wl_obs_shape_interp_free (file_si);
      g_mutex_unlock (&si->lock);

      return;
    }

    if ((file_si->len != si->len) || (file_si->n_set != file_si->len))
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                  "the file %s holds %u interpolants in %u entries, not the interpolants of %u rows.",
                                  si->filename, file_si->n_set, file_si->len, si->len);
      nc_galaxy_wl_obs_shape_interp_free (file_si);
      g_mutex_unlock (&si->lock);

      return;
    }

    si->interp = g_ptr_array_ref (file_si->interp);
    si->n_set  = si->len;
    nc_galaxy_wl_obs_shape_interp_free (file_si);

    g_atomic_int_set (&si->loaded, TRUE);
  }

  g_mutex_unlock (&si->lock);
}

/*
 * Reads the file of si, when it has one, and keeps the interpolants in memory only. An object
 * being written stays in that state.
 */
static void
_nc_galaxy_wl_obs_shape_interp_to_memory (NcGalaxyWLObsShapeInterp *si, GError **error)
{
  if (si->records != NULL)
    return;

  _nc_galaxy_wl_obs_shape_interp_load (si, error);
  NCM_UTIL_ON_ERROR_RETURN (error, , );

  g_mutex_lock (&si->lock);
  g_clear_pointer (&si->filename, g_free);
  g_mutex_unlock (&si->lock);
}

/**
 * nc_galaxy_wl_obs_shape_interp_new:
 * @len: the number of entries, the number of rows of the catalog
 *
 * Creates an object in memory with @len empty entries, no record and no data hash.
 *
 * Returns: (transfer full): a new #NcGalaxyWLObsShapeInterp.
 */
NcGalaxyWLObsShapeInterp *
nc_galaxy_wl_obs_shape_interp_new (const guint len)
{
  return g_object_new (NC_TYPE_GALAXY_WL_OBS_SHAPE_INTERP,
                       "len", len,
                       NULL);
}

/**
 * nc_galaxy_wl_obs_shape_interp_new_from_file:
 * @filename: the file that holds the interpolants
 * @len: the number of entries of the file
 * @data_hash: the data hash of the rows they describe
 * @source: (nullable): the record of what built them
 *
 * Creates an object backed by the file @filename, the binary serialization of a complete
 * #NcGalaxyWLObsShapeInterp in memory with @len entries and the data hash @data_hash. The
 * file is read at the first call of nc_galaxy_wl_obs_shape_interp_peek_interp(). A relative
 * @filename is resolved against the directory of ncm_serialize_context_peek_current().
 *
 * Returns: (transfer full): a new #NcGalaxyWLObsShapeInterp.
 */
NcGalaxyWLObsShapeInterp *
nc_galaxy_wl_obs_shape_interp_new_from_file (const gchar *filename, const guint len, const gchar *data_hash, NcmObjDictStr *source)
{
  g_return_val_if_fail (filename != NULL, NULL);
  g_return_val_if_fail (data_hash != NULL, NULL);

  return g_object_new (NC_TYPE_GALAXY_WL_OBS_SHAPE_INTERP,
                       "filename", filename,
                       "len", len,
                       "data-hash", data_hash,
                       "source", source,
                       NULL);
}

/**
 * nc_galaxy_wl_obs_shape_interp_create_empty:
 * @filename: the file to write
 * @len: the number of entries, the number of rows of the catalog
 * @error: a #GError
 *
 * Creates an object that writes the interpolants of @len rows to @filename, for
 * interpolants that should not be held in memory together. Each
 * nc_galaxy_wl_obs_shape_interp_set_interp() appends the interpolant as one record (its
 * row, its byte length and its #GVariant) to a temporary file, @filename with the suffix
 * `.records`; an existing temporary file is overwritten. The record of what built the
 * interpolants and the data hash are set with nc_galaxy_wl_obs_shape_interp_set_source()
 * and nc_galaxy_wl_obs_shape_interp_set_data_hash(), and
 * nc_galaxy_wl_obs_shape_interp_close() writes @filename. Until then, the object is not
 * complete, reading an interpolant fails with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE
 * and serializing the object aborts. An object freed before
 * nc_galaxy_wl_obs_shape_interp_close() removes the temporary file and writes nothing. A
 * relative @filename is resolved against the directory of
 * ncm_serialize_context_peek_current(). An empty @filename or a temporary file that cannot
 * be created fails with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE.
 *
 * Returns: (transfer full): a new #NcGalaxyWLObsShapeInterp, or %NULL on error.
 */
NcGalaxyWLObsShapeInterp *
nc_galaxy_wl_obs_shape_interp_create_empty (const gchar *filename, const guint len, GError **error)
{
  NcGalaxyWLObsShapeInterp *si;

  g_return_val_if_fail (filename != NULL, NULL);

  if (filename[0] == '\0')
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                "nc_galaxy_wl_obs_shape_interp_create_empty: the file name is empty.");

    return NULL;
  }

  si = nc_galaxy_wl_obs_shape_interp_new (len);
  g_clear_pointer (&si->interp, g_ptr_array_unref);
  si->filename     = g_canonicalize_filename (filename, ncm_serialize_context_peek_dir (ncm_serialize_context_peek_current ()));
  si->records_name = g_strconcat (si->filename, ".records", NULL);
  si->records      = g_fopen (si->records_name, "wb");

  if (si->records == NULL)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                "nc_galaxy_wl_obs_shape_interp_create_empty: cannot create %s: %s.",
                                si->records_name, g_strerror (errno));
    nc_galaxy_wl_obs_shape_interp_free (si);

    return NULL;
  }

  return si;
}

typedef struct _NcGalaxyWLObsShapeInterpRecord
{
  guint64 row;
  guint64 seq;
  gsize off;
  gsize len;
} NcGalaxyWLObsShapeInterpRecord;

static gint
_nc_galaxy_wl_obs_shape_interp_record_cmp (gconstpointer a, gconstpointer b)
{
  const NcGalaxyWLObsShapeInterpRecord *ra = a;
  const NcGalaxyWLObsShapeInterpRecord *rb = b;

  if (ra->row != rb->row)
    return (ra->row < rb->row) ? -1 : 1;

  return (ra->seq < rb->seq) ? -1 : ((ra->seq > rb->seq) ? 1 : 0);
}

static void _nc_galaxy_wl_obs_shape_interp_drop_file (NcGalaxyWLObsShapeInterp *si);
static GVariant *_nc_galaxy_wl_obs_shape_interp_assemble (NcGalaxyWLObsShapeInterp *si, GBytes *all, GError **error);
static void _nc_galaxy_wl_obs_shape_interp_store (GVariant *final, const gchar *filename, GError **error);

/**
 * nc_galaxy_wl_obs_shape_interp_close:
 * @si: a #NcGalaxyWLObsShapeInterp created by nc_galaxy_wl_obs_shape_interp_create_empty()
 * @error: a #GError
 *
 * Writes the file of @si, the binary serialization of a #NcGalaxyWLObsShapeInterp in memory
 * with the interpolants of the records, the record of what built them and the data hash of
 * @si, and removes the temporary file. The records must hold an interpolant for every row;
 * for a row set more than once, the last interpolant is written. @si is then backed by the
 * file (nc_galaxy_wl_obs_shape_interp_new_from_file()). The records are mapped and become
 * the entries of the interpolants, in row order, without being parsed, and the file is
 * written through a second mapping, as the file name with the suffix `.part` renamed to the
 * file name: neither the interpolants nor the bytes of the file are allocated, and an
 * existing file is replaced, never truncated. Every
 * nc_galaxy_wl_obs_shape_interp_set_interp() must have returned.
 *
 * An object not being written, or without a data hash, fails with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE and stays as it was. Records that lack a row
 * fail with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_INCOMPLETE, a records file that does not
 * hold whole records with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT, and a file that
 * cannot be read, written, renamed or removed with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE; after these the object is in memory with every
 * entry empty and no file is written, except when only the removal of the temporary file
 * fails: the object is then backed by the written file.
 */
void
nc_galaxy_wl_obs_shape_interp_close (NcGalaxyWLObsShapeInterp *si, GError **error)
{
  GError *local_error = NULL;
  gboolean failed;
  GMappedFile *map;
  GVariant *final;
  GBytes *all;

  g_return_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si));

  if (si->records == NULL)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE,
                                "nc_galaxy_wl_obs_shape_interp_close: the object is not being written.");

    return;
  }

  if (si->data_hash == NULL)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE,
                                "nc_galaxy_wl_obs_shape_interp_close: the object writing %s has no data hash.",
                                si->filename);

    return;
  }

  /* From here on a failure leaves an object with no interpolants and no file */
  failed      = (fclose (si->records) != 0) || si->write_failed;
  si->records = NULL;

  if (failed)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                "nc_galaxy_wl_obs_shape_interp_close: cannot write %s.", si->records_name);
    _nc_galaxy_wl_obs_shape_interp_drop_file (si);

    return;
  }

  map = g_mapped_file_new (si->records_name, FALSE, &local_error);

  if (map == NULL)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                "nc_galaxy_wl_obs_shape_interp_close: cannot read %s: %s.",
                                si->records_name, local_error->message);
    g_error_free (local_error);
    _nc_galaxy_wl_obs_shape_interp_drop_file (si);

    return;
  }

  all   = g_mapped_file_get_bytes (map);
  final = _nc_galaxy_wl_obs_shape_interp_assemble (si, all, error);
  NCM_UTIL_ON_ERROR_FORWARD (error, { g_bytes_unref (all);
                                      g_mapped_file_unref (map);
                                      _nc_galaxy_wl_obs_shape_interp_drop_file (si);
                             }, ,
                             "nc_galaxy_wl_obs_shape_interp_close: ");

  _nc_galaxy_wl_obs_shape_interp_store (final, si->filename, error);
  g_variant_unref (final);
  g_bytes_unref (all);
  g_mapped_file_unref (map);
  NCM_UTIL_ON_ERROR_FORWARD (error, _nc_galaxy_wl_obs_shape_interp_drop_file (si), ,
                             "nc_galaxy_wl_obs_shape_interp_close: ");

  if (g_remove (si->records_name) != 0)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                "nc_galaxy_wl_obs_shape_interp_close: cannot remove %s: %s.",
                                si->records_name, g_strerror (errno));
    g_clear_pointer (&si->records_name, g_free);

    return;
  }

  g_clear_pointer (&si->records_name, g_free);
}

/*
 * After a failed close: removes the records file, forgets the file name and leaves si in
 * memory with every entry empty.
 */
static void
_nc_galaxy_wl_obs_shape_interp_drop_file (NcGalaxyWLObsShapeInterp *si)
{
  g_remove (si->records_name);
  g_clear_pointer (&si->records_name, g_free);
  g_clear_pointer (&si->filename, g_free);
  si->interp = _nc_galaxy_wl_obs_shape_interp_entries_new (si->len);
  si->n_set  = 0;
}

/*
 * The variant of a NcGalaxyWLObsShapeInterp in memory with the interpolants of the records
 * in all (row, byte length, the GVariant of the interpolant padded to 8 bytes), the number
 * of entries, the record and the data hash of si. The records become its entries in row
 * order without being parsed; of the records of one row, the last written is kept. Fails
 * when a row has no record.
 */
static GVariant *
_nc_galaxy_wl_obs_shape_interp_assemble (NcGalaxyWLObsShapeInterp *si, GBytes *all, GError **error)
{
  GArray *recs = g_array_new (FALSE, FALSE, sizeof (NcGalaxyWLObsShapeInterpRecord));
  gsize size   = 0;
  gsize off    = 0;
  GVariantBuilder entries, props;
  const guint8 *base;
  guint64 seq;
  guint n_rows;
  guint i;

  base = g_bytes_get_data (all, &size);

  for (seq = 0; off < size; seq++)
  {
    NcGalaxyWLObsShapeInterpRecord rec;
    guint64 head[2];

    if (size - off < sizeof (head))
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                  "%s ends inside a record.", si->records_name);
      g_array_unref (recs);

      return NULL;
    }

    memcpy (head, base + off, sizeof (head));
    off += sizeof (head);

    if ((head[0] >= si->len) || (head[1] > size - off))
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                  "%s has a record of row %" G_GUINT64_FORMAT " and %" G_GUINT64_FORMAT " bytes, "
                                  "outside the rows or the file.", si->records_name, head[0], head[1]);
      g_array_unref (recs);

      return NULL;
    }

    rec.row = head[0];
    rec.seq = seq;
    rec.off = off;
    rec.len = head[1];
    g_array_append_val (recs, rec);

    off += head[1] + (8 - head[1] % 8) % 8;
  }

  g_array_sort (recs, &_nc_galaxy_wl_obs_shape_interp_record_cmp);

  /* Sorted, the last records of the rows are those of rows 0 to len - 1 when no row lacks one */
  for (i = 0, n_rows = 0; i < recs->len; i++)
  {
    const NcGalaxyWLObsShapeInterpRecord *rec = &g_array_index (recs, NcGalaxyWLObsShapeInterpRecord, i);

    if ((i + 1 == recs->len) || (g_array_index (recs, NcGalaxyWLObsShapeInterpRecord, i + 1).row != rec->row))
    {
      if (rec->row != n_rows)
        break;

      n_rows++;
    }
  }

  if (n_rows != si->len)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_INCOMPLETE,
                                "%s has no interpolant of row %u, of %u rows.", si->records_name, n_rows, si->len);
    g_array_unref (recs);

    return NULL;
  }

  g_variant_builder_init (&entries, G_VARIANT_TYPE (NCM_SERIALIZE_OBJECT_ARRAY_TYPE));

  for (i = 0; i < recs->len; i++)
  {
    const NcGalaxyWLObsShapeInterpRecord *rec = &g_array_index (recs, NcGalaxyWLObsShapeInterpRecord, i);

    if ((i + 1 == recs->len) || (g_array_index (recs, NcGalaxyWLObsShapeInterpRecord, i + 1).row != rec->row))
    {
      GBytes *bytes   = g_bytes_new_from_bytes (all, rec->off, rec->len);
      GVariant *child = g_variant_new_from_bytes (G_VARIANT_TYPE (NCM_SERIALIZE_OBJECT_TYPE), bytes, TRUE);

      g_variant_builder_add_value (&entries, child);
      g_bytes_unref (bytes);
    }
  }

  g_variant_builder_init (&props, G_VARIANT_TYPE (NCM_SERIALIZE_PROPERTIES_TYPE));
  g_variant_builder_add (&props, "{sv}", "len", g_variant_new_uint32 (si->len));
  g_variant_builder_add (&props, "{sv}", "interp", g_variant_builder_end (&entries));

  if (si->source != NULL)
  {
    NcmSerialize *ser    = ncm_serialize_new (NCM_SERIALIZE_OPT_CLEAN_DUP);
    GVariant *source_var = ncm_serialize_dict_str_to_variant (ser, si->source);

    g_variant_builder_add (&props, "{sv}", "source", source_var);
    g_variant_unref (source_var);
    ncm_serialize_free (ser);
  }

  g_variant_builder_add (&props, "{sv}", "data-hash", g_variant_new_string (si->data_hash));
  g_array_unref (recs);

  return g_variant_ref_sink (g_variant_new (NCM_SERIALIZE_OBJECT_FORMAT, G_OBJECT_TYPE_NAME (si), g_variant_builder_end (&props)));
}

/*
 * Writes final into filename through a file mapped at its final size, filename with the
 * suffix .part, renamed to filename: the bytes are copied from the mapped records to the
 * mapped output (g_variant_get_data() would allocate them all), and an existing filename is
 * replaced, never truncated, since another object may have it mapped.
 */
static void
_nc_galaxy_wl_obs_shape_interp_store (GVariant *final, const gchar *filename, GError **error)
{
  const gsize out_size = g_variant_get_size (final);
  gchar *part_name     = g_strconcat (filename, ".part", NULL);
  const gint fd        = g_open (part_name, O_RDWR | O_CREAT | O_TRUNC, 0666);
  gpointer out;

  if (fd < 0)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                "cannot create %s: %s.", part_name, g_strerror (errno));
    g_free (part_name);

    return;
  }

  if (ftruncate (fd, (off_t) out_size) != 0)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                "cannot set the size of %s: %s.", part_name, g_strerror (errno));
    close (fd);
    g_remove (part_name);
    g_free (part_name);

    return;
  }

  out = mmap (NULL, out_size, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);

  if (out == MAP_FAILED)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                "cannot map %s: %s.", part_name, g_strerror (errno));
    close (fd);
    g_remove (part_name);
    g_free (part_name);

    return;
  }

  g_variant_store (final, out);

  {
    const gboolean synced   = (msync (out, out_size, MS_SYNC) == 0);
    const gboolean unmapped = (munmap (out, out_size) == 0);
    const gboolean closed   = (close (fd) == 0);

    if (!(synced && unmapped && closed))
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                  "cannot write %s: %s.", part_name, g_strerror (errno));
      g_remove (part_name);
      g_free (part_name);

      return;
    }
  }

  if (g_rename (part_name, filename) != 0)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                "cannot rename %s to %s: %s.", part_name, filename, g_strerror (errno));
    g_remove (part_name);
    g_free (part_name);

    return;
  }

  g_free (part_name);
}

/**
 * nc_galaxy_wl_obs_shape_interp_ref:
 * @si: a #NcGalaxyWLObsShapeInterp
 *
 * Increases the reference count of @si.
 *
 * Returns: (transfer full): @si.
 */
NcGalaxyWLObsShapeInterp *
nc_galaxy_wl_obs_shape_interp_ref (NcGalaxyWLObsShapeInterp *si)
{
  return g_object_ref (si);
}

/**
 * nc_galaxy_wl_obs_shape_interp_free:
 * @si: a #NcGalaxyWLObsShapeInterp
 *
 * Decreases the reference count of @si.
 */
void
nc_galaxy_wl_obs_shape_interp_free (NcGalaxyWLObsShapeInterp *si)
{
  g_object_unref (si);
}

/**
 * nc_galaxy_wl_obs_shape_interp_clear:
 * @si: a #NcGalaxyWLObsShapeInterp
 *
 * Decreases the reference count of *@si when it is not %NULL, and sets *@si to %NULL.
 */
void
nc_galaxy_wl_obs_shape_interp_clear (NcGalaxyWLObsShapeInterp **si)
{
  g_clear_object (si);
}

/**
 * nc_galaxy_wl_obs_shape_interp_set_interp:
 * @si: a #NcGalaxyWLObsShapeInterp
 * @i: row index
 * @gsi: the interpolant of row @i
 * @error: a #GError
 *
 * Sets the interpolant of row @i, replacing the one it had. An object in memory references
 * @gsi. An object backed by a file reads it first and then holds the interpolants in memory;
 * a file that cannot be read fails as nc_galaxy_wl_obs_shape_interp_peek_interp() does, and
 * the object stays as it was. An object created by
 * nc_galaxy_wl_obs_shape_interp_create_empty() appends the serialization of @gsi to its
 * records file and does not keep @gsi; a failed write fails with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE, and so does the later
 * nc_galaxy_wl_obs_shape_interp_close(). A row that is not below the number of entries
 * fails with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE. Calls on the same object may run
 * in parallel.
 */
void
nc_galaxy_wl_obs_shape_interp_set_interp (NcGalaxyWLObsShapeInterp *si, const guint i, NcGalaxyShapeInterp *gsi, GError **error)
{
  g_return_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si));
  g_return_if_fail (NC_IS_GALAXY_SHAPE_INTERP (gsi));

  if (i >= si->len)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE,
                                "nc_galaxy_wl_obs_shape_interp_set_interp: the row %u is not below the number of entries, %u.",
                                i, si->len);

    return;
  }

  if (si->records != NULL)
  {
    /* Serialized outside the lock: only the write is one thread at a time */
    NcmSerialize *ser       = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
    GVariant *var           = ncm_serialize_to_variant (ser, G_OBJECT (gsi));
    const guint64 head[2]   = {(guint64) i, (guint64) g_variant_get_size (var)};
    const gsize pad         = (8 - head[1] % 8) % 8;
    const gchar zeros[8]    = {0};
    const gconstpointer buf = g_variant_get_data (var);
    gboolean written;

    g_mutex_lock (&si->lock);

    written = (fwrite (head, sizeof (guint64), 2, si->records) == 2) && (fwrite (buf, 1, head[1], si->records) == head[1]) &&
              (fwrite (zeros, 1, pad, si->records) == pad);

    if (!written)
      si->write_failed = TRUE;

    g_mutex_unlock (&si->lock);

    g_variant_unref (var);
    ncm_serialize_free (ser);

    if (!written)
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                  "nc_galaxy_wl_obs_shape_interp_set_interp: cannot write the record of row %u to %s.",
                                  i, si->records_name);
  }
  else
  {
    _nc_galaxy_wl_obs_shape_interp_to_memory (si, error);
    NCM_UTIL_ON_ERROR_FORWARD (error, , , "nc_galaxy_wl_obs_shape_interp_set_interp: ");

    g_mutex_lock (&si->lock);

    if (g_ptr_array_index (si->interp, i) == NULL)
      si->n_set++;
    else
      g_object_unref (g_ptr_array_index (si->interp, i));

    g_ptr_array_index (si->interp, i) = nc_galaxy_shape_interp_ref (gsi);
    g_mutex_unlock (&si->lock);
  }
}

/**
 * nc_galaxy_wl_obs_shape_interp_peek_interp:
 * @si: a #NcGalaxyWLObsShapeInterp
 * @i: row index
 * @error: a #GError
 *
 * Gets the interpolant of row @i, reading the file of @si at the first call. A file that
 * cannot be read fails with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE; an empty file, a file
 * that holds another type of object, refers to another file, has another number of entries
 * or has an empty entry, and an object of another type stored for row @i fail with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT; a file of another data hash fails with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_DATA_HASH; an object being written fails with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE. A file that is not a binary serialization
 * aborts in #NcmSerialize. After a failure the file is read again at the next call.
 *
 * Returns: (transfer none) (nullable): the interpolant of row @i, or %NULL when its entry is
 * empty, when @i is not below the number of entries, or on error.
 */
NcGalaxyShapeInterp *
nc_galaxy_wl_obs_shape_interp_peek_interp (NcGalaxyWLObsShapeInterp *si, const guint i, GError **error)
{
  GObject *interp;

  g_return_val_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si), NULL);

  _nc_galaxy_wl_obs_shape_interp_load (si, error);
  NCM_UTIL_ON_ERROR_FORWARD (error, , NULL, "nc_galaxy_wl_obs_shape_interp_peek_interp: ");

  if (i >= si->len)
    return NULL;

  interp = g_ptr_array_index (si->interp, i);

  if ((interp != NULL) && !NC_IS_GALAXY_SHAPE_INTERP (interp))
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                "nc_galaxy_wl_obs_shape_interp_peek_interp: the interpolant of row %u is a %s, not a NcGalaxyShapeInterp.",
                                i, G_OBJECT_TYPE_NAME (interp));

    return NULL;
  }

  return (NcGalaxyShapeInterp *) interp;
}

/**
 * nc_galaxy_wl_obs_shape_interp_len:
 * @si: a #NcGalaxyWLObsShapeInterp
 *
 * Returns: the number of entries of @si (#NcGalaxyWLObsShapeInterp:len), empty or not,
 * without reading its file.
 */
guint
nc_galaxy_wl_obs_shape_interp_len (NcGalaxyWLObsShapeInterp *si)
{
  g_return_val_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si), 0);

  return si->len;
}

/**
 * nc_galaxy_wl_obs_shape_interp_is_complete:
 * @si: a #NcGalaxyWLObsShapeInterp
 * @reason: (out) (optional) (nullable) (transfer full): what is missing, %NULL when complete
 *
 * Whether @si has an interpolant for every row, without reading its file: an object in
 * memory with no empty entry, or an object backed by a file, which holds a complete object.
 * An object created by nc_galaxy_wl_obs_shape_interp_create_empty() is not complete until
 * nc_galaxy_wl_obs_shape_interp_close().
 *
 * Returns: %TRUE when @si is complete
 */
gboolean
nc_galaxy_wl_obs_shape_interp_is_complete (NcGalaxyWLObsShapeInterp *si, gchar **reason)
{
  gboolean complete = TRUE;
  gchar *why        = NULL;

  g_return_val_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si), FALSE);

  /*
   * The entries are tested only in an object in memory. Those of an object backed by a file
   * are written when the file is read, which another thread may be doing.
   */
  if (si->records != NULL)
  {
    complete = FALSE;
    why      = g_strdup_printf ("the file %s is being written", si->filename);
  }
  else if ((si->filename == NULL) && (si->n_set != si->len))
  {
    guint i = 0;

    while ((i < si->len) && (g_ptr_array_index (si->interp, i) != NULL))
      i++;

    complete = FALSE;
    why      = g_strdup_printf ("row %u has no interpolant (%u of %u rows have one)", i, si->n_set, si->len);
  }

  if (reason != NULL)
    *reason = why;
  else
    g_free (why);

  return complete;
}

/**
 * nc_galaxy_wl_obs_shape_interp_set_source:
 * @si: a #NcGalaxyWLObsShapeInterp
 * @source: the record of what built the interpolants
 * @error: a #GError
 *
 * Sets the record, referencing @source. An object backed by a file reads it first and then
 * holds the interpolants in memory; a file that cannot be read fails as
 * nc_galaxy_wl_obs_shape_interp_peek_interp() does, and the object stays as it was.
 */
void
nc_galaxy_wl_obs_shape_interp_set_source (NcGalaxyWLObsShapeInterp *si, NcmObjDictStr *source, GError **error)
{
  g_return_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si));
  g_return_if_fail (source != NULL);

  _nc_galaxy_wl_obs_shape_interp_to_memory (si, error);
  NCM_UTIL_ON_ERROR_FORWARD (error, , , "nc_galaxy_wl_obs_shape_interp_set_source: ");

  ncm_obj_dict_str_ref (source);
  ncm_obj_dict_str_clear (&si->source);
  si->source = source;
}

/**
 * nc_galaxy_wl_obs_shape_interp_peek_source:
 * @si: a #NcGalaxyWLObsShapeInterp
 *
 * Gets the record of what built the interpolants, without reading the file of @si.
 *
 * Returns: (transfer none) (nullable): the record, or %NULL when there is none.
 */
NcmObjDictStr *
nc_galaxy_wl_obs_shape_interp_peek_source (NcGalaxyWLObsShapeInterp *si)
{
  g_return_val_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si), NULL);

  return si->source;
}

/**
 * nc_galaxy_wl_obs_shape_interp_set_data_hash:
 * @si: a #NcGalaxyWLObsShapeInterp
 * @data_hash: the data hash of the rows the interpolants describe
 * @error: a #GError
 *
 * Sets the data hash (ncm_catalog_get_data_hash()). An object backed by a file reads it
 * first and then holds the interpolants in memory; a file that cannot be read fails as
 * nc_galaxy_wl_obs_shape_interp_peek_interp() does, and the object stays as it was.
 */
void
nc_galaxy_wl_obs_shape_interp_set_data_hash (NcGalaxyWLObsShapeInterp *si, const gchar *data_hash, GError **error)
{
  g_return_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si));
  g_return_if_fail (data_hash != NULL);

  _nc_galaxy_wl_obs_shape_interp_to_memory (si, error);
  NCM_UTIL_ON_ERROR_FORWARD (error, , , "nc_galaxy_wl_obs_shape_interp_set_data_hash: ");

  g_free (si->data_hash);
  si->data_hash = g_strdup (data_hash);
}

/**
 * nc_galaxy_wl_obs_shape_interp_peek_data_hash:
 * @si: a #NcGalaxyWLObsShapeInterp
 *
 * Returns: (transfer none) (nullable): the data hash of the rows the interpolants describe,
 * or %NULL when it was not set.
 */
const gchar *
nc_galaxy_wl_obs_shape_interp_peek_data_hash (NcGalaxyWLObsShapeInterp *si)
{
  g_return_val_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si), NULL);

  return si->data_hash;
}

/**
 * nc_galaxy_wl_obs_shape_interp_peek_filename:
 * @si: a #NcGalaxyWLObsShapeInterp
 *
 * Returns: (transfer none) (nullable): the absolute name of the file that holds the
 * interpolants, or of the file being written, or %NULL when they are in memory.
 */
const gchar *
nc_galaxy_wl_obs_shape_interp_peek_filename (NcGalaxyWLObsShapeInterp *si)
{
  g_return_val_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si), NULL);

  return si->filename;
}

