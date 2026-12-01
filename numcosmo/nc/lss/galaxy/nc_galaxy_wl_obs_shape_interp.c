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
 * The object holds a #NcmSpectralTensor for each row that has an interpolant, keyed by
 * the row, the record (objects keyed by their role, see
 * nc_galaxy_shape_factor_spectral_set_obs_source()) and the data hash of the rows the
 * interpolants describe (ncm_catalog_get_data_hash()). A row may also have an outer
 * interpolant (nc_galaxy_shape_factor_spectral_build_interp_outer()), held apart, keyed by the row
 * (#NcGalaxyWLObsShapeInterp:interp-outer), and written and read with the others. An object
 * serialized without them, as one written before the outer interpolants existed, has none.
 *
 * The interpolants are either in memory or in a file, the binary serialization of an
 * object of this type that holds them in memory
 * (nc_galaxy_wl_obs_shape_interp_new_from_file()). Serializing an object in memory writes
 * the interpolants; serializing one backed by a file writes the name of the file, the
 * record and the data hash. The file is read at the first call of
 * nc_galaxy_wl_obs_shape_interp_peek_interp(), and its data hash must equal the one of the
 * object. A change of the interpolants, of the record or of the data hash of an object
 * backed by a file first reads the file; the object then holds the interpolants in memory.
 *
 * An object created by nc_galaxy_wl_obs_shape_interp_create_empty() writes its file:
 * nc_galaxy_wl_obs_shape_interp_set_interp() appends each interpolant to a temporary file,
 * and nc_galaxy_wl_obs_shape_interp_close() writes the file from it, after which the object
 * is backed by the file. The interpolants are never held in memory together.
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
#include <sys/file.h>
#include <sys/stat.h>
#endif /* NUMCOSMO_GIR_SCAN */

/* *INDENT-OFF* */
G_DEFINE_QUARK (nc-galaxy-wl-obs-shape-interp-error, nc_galaxy_wl_obs_shape_interp_error)
/* *INDENT-ON* */

struct _NcGalaxyWLObsShapeInterp
{
  /*< private >*/
  GObject parent_instance;
  NcmObjDictInt *interp;       /* row -> NcmSpectralTensor, NULL until a file is read */
  NcmObjDictInt *interp_outer; /* row -> the outer NcmSpectralTensor, NULL until a file is read */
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
  PROP_INTERP,
  PROP_INTERP_OUTER,
  PROP_SOURCE,
  PROP_DATA_HASH,
  PROP_FILENAME,
};

G_DEFINE_TYPE (NcGalaxyWLObsShapeInterp, nc_galaxy_wl_obs_shape_interp, G_TYPE_OBJECT)

static void
nc_galaxy_wl_obs_shape_interp_init (NcGalaxyWLObsShapeInterp *si)
{
  si->interp       = NULL;
  si->interp_outer = NULL;
  si->source       = NULL;
  si->data_hash    = NULL;
  si->filename     = NULL;
  si->loaded       = FALSE;
  si->records      = NULL;
  si->records_name = NULL;
  si->write_failed = FALSE;
  g_mutex_init (&si->lock);
}

static void
_nc_galaxy_wl_obs_shape_interp_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcGalaxyWLObsShapeInterp *si = NC_GALAXY_WL_OBS_SHAPE_INTERP (object);

  switch (prop_id)
  {
    case PROP_INTERP:
      ncm_obj_dict_int_clear (&si->interp);
      si->interp = g_value_dup_boxed (value);
      break;
    case PROP_INTERP_OUTER:
      ncm_obj_dict_int_clear (&si->interp_outer);
      si->interp_outer = g_value_dup_boxed (value);
      break;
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
    case PROP_INTERP:

      /* Backed by a file, the object is written without its interpolants */
      if (si->filename == NULL)
        g_value_set_boxed (value, si->interp);

      break;
    case PROP_INTERP_OUTER:

      if (si->filename == NULL)
        g_value_set_boxed (value, si->interp_outer);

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
    if ((si->interp != NULL) || (si->interp_outer != NULL))
      g_error ("nc_galaxy_wl_obs_shape_interp: an object backed by the file %s also holds interpolants.", si->filename);

    if (si->data_hash == NULL)
      g_error ("nc_galaxy_wl_obs_shape_interp: an object backed by the file %s has no data hash.", si->filename);
  }
  else
  {
    if (si->interp == NULL)
      si->interp = ncm_obj_dict_int_new ();

    /* An object serialized without outer interpolants has none */
    if (si->interp_outer == NULL)
      si->interp_outer = ncm_obj_dict_int_new ();
  }
}

static void
_nc_galaxy_wl_obs_shape_interp_dispose (GObject *object)
{
  NcGalaxyWLObsShapeInterp *si = NC_GALAXY_WL_OBS_SHAPE_INTERP (object);

  ncm_obj_dict_int_clear (&si->interp);
  ncm_obj_dict_int_clear (&si->interp_outer);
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
   * NcGalaxyWLObsShapeInterp:interp:
   *
   * The interpolants, a #NcmSpectralTensor for each row that has one, keyed by the row;
   * %NULL for an object backed by a file.
   */
  g_object_class_install_property (object_class,
                                   PROP_INTERP,
                                   g_param_spec_boxed ("interp",
                                                       "Interpolants",
                                                       "Interpolants of ln P in g of the galaxies",
                                                       NCM_TYPE_OBJ_DICT_INT,
                                                       G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));

  /**
   * NcGalaxyWLObsShapeInterp:interp-outer:
   *
   * The outer interpolants (nc_galaxy_shape_factor_spectral_build_interp_outer()), a #NcmSpectralTensor
   * for each row that has one, keyed by the row; %NULL for an object backed by a file. An
   * object in memory constructed without it has none.
   */
  g_object_class_install_property (object_class,
                                   PROP_INTERP_OUTER,
                                   g_param_spec_boxed ("interp-outer",
                                                       "Outer interpolants",
                                                       "Outer interpolants of ln P in g of the galaxies",
                                                       NCM_TYPE_OBJ_DICT_INT,
                                                       G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));

  /**
   * NcGalaxyWLObsShapeInterp:source:
   *
   * The record of what built the interpolants, objects keyed by their role (see
   * nc_galaxy_shape_factor_spectral_set_obs_source()).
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
 * Reads the interpolants from the file of si, once: the file must hold an object of this
 * type in memory with the data hash of si. An object in memory has nothing to read.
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

    si->interp       = ncm_obj_dict_int_ref (file_si->interp);
    si->interp_outer = ncm_obj_dict_int_ref (file_si->interp_outer);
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
 *
 * Creates an object with no interpolants in memory, no record and no data hash.
 *
 * Returns: (transfer full): a new #NcGalaxyWLObsShapeInterp.
 */
NcGalaxyWLObsShapeInterp *
nc_galaxy_wl_obs_shape_interp_new (void)
{
  return g_object_new (NC_TYPE_GALAXY_WL_OBS_SHAPE_INTERP, NULL);
}

/**
 * nc_galaxy_wl_obs_shape_interp_new_from_file:
 * @filename: the file that holds the interpolants
 * @data_hash: the data hash of the rows they describe
 * @source: (nullable): the record of what built them
 *
 * Creates an object backed by the file @filename, the binary serialization of a
 * #NcGalaxyWLObsShapeInterp in memory with the data hash @data_hash. The file is read at
 * the first call of nc_galaxy_wl_obs_shape_interp_peek_interp(). A relative @filename is
 * resolved against the directory of ncm_serialize_context_peek_current().
 *
 * Returns: (transfer full): a new #NcGalaxyWLObsShapeInterp.
 */
NcGalaxyWLObsShapeInterp *
nc_galaxy_wl_obs_shape_interp_new_from_file (const gchar *filename, const gchar *data_hash, NcmObjDictStr *source)
{
  g_return_val_if_fail (filename != NULL, NULL);
  g_return_val_if_fail (data_hash != NULL, NULL);

  return g_object_new (NC_TYPE_GALAXY_WL_OBS_SHAPE_INTERP,
                       "filename", filename,
                       "data-hash", data_hash,
                       "source", source,
                       NULL);
}

/**
 * nc_galaxy_wl_obs_shape_interp_create_empty:
 * @filename: the file to write
 * @error: a #GError
 *
 * Creates an object that writes its interpolants to @filename, for interpolants that should
 * not be held in memory together. Each nc_galaxy_wl_obs_shape_interp_set_interp() and
 * nc_galaxy_wl_obs_shape_interp_set_interp_outer() appends the interpolant as one record (its
 * row, its kind, its byte length and its #GVariant) to a temporary file, @filename with the suffix `.records`; an existing temporary file is overwritten.
 * The record of what built the interpolants and the data hash are set with
 * nc_galaxy_wl_obs_shape_interp_set_source() and
 * nc_galaxy_wl_obs_shape_interp_set_data_hash(), and
 * nc_galaxy_wl_obs_shape_interp_close() writes @filename. Until then, reading an
 * interpolant fails with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE and serializing the
 * object aborts. An object freed before nc_galaxy_wl_obs_shape_interp_close() removes the
 * temporary file and writes nothing. A relative @filename is resolved against the directory
 * of ncm_serialize_context_peek_current(). An empty @filename or a temporary file that
 * cannot be created fails with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE.
 *
 * Returns: (transfer full): a new #NcGalaxyWLObsShapeInterp, or %NULL on error.
 */
NcGalaxyWLObsShapeInterp *
nc_galaxy_wl_obs_shape_interp_create_empty (const gchar *filename, GError **error)
{
  NcGalaxyWLObsShapeInterp *si;

  g_return_val_if_fail (filename != NULL, NULL);

  if (filename[0] == '\0')
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                "nc_galaxy_wl_obs_shape_interp_create_empty: the file name is empty.");

    return NULL;
  }

  si = nc_galaxy_wl_obs_shape_interp_new ();
  ncm_obj_dict_int_clear (&si->interp);
  ncm_obj_dict_int_clear (&si->interp_outer);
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

/* The kind of a record: the interpolant of its row, or its outer interpolant */
#define NC_GALAXY_WL_OBS_SHAPE_INTERP_KIND_INTERP (0)
#define NC_GALAXY_WL_OBS_SHAPE_INTERP_KIND_OUTER (1)

typedef struct _NcGalaxyWLObsShapeInterpRecord
{
  guint64 row;
  guint64 kind;
  guint64 seq;
  gsize off;
  gsize len; /* 0: the removal of the interpolant of that kind */
} NcGalaxyWLObsShapeInterpRecord;

static gint
_nc_galaxy_wl_obs_shape_interp_record_cmp (gconstpointer a, gconstpointer b)
{
  const NcGalaxyWLObsShapeInterpRecord *ra = a;
  const NcGalaxyWLObsShapeInterpRecord *rb = b;

  if (ra->kind != rb->kind)
    return (ra->kind < rb->kind) ? -1 : 1;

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
 * @si, and removes the temporary file. For a row set more than once, the last interpolant
 * is written. @si is then backed by the file (nc_galaxy_wl_obs_shape_interp_new_from_file()).
 * The records are mapped and become the entries of the interpolants, in row order, without
 * being parsed, and the file is written through a second mapping, as the file name with the
 * suffix `.part.` and six random characters renamed to the file name: neither the interpolants nor the bytes of the file
 * are allocated, and an existing file is replaced, never truncated. Every
 * nc_galaxy_wl_obs_shape_interp_set_interp() must have returned.
 *
 * An object not being written, or without a data hash, fails with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE and stays as it was. A records file that does
 * not hold whole records fails with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT, and a file
 * that cannot be read, written, renamed or removed with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE; after these the object holds no interpolants and
 * no file is written, except when only the removal of the temporary file fails: the object is
 * then backed by the written file.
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
 * memory with no interpolants.
 */
static void
_nc_galaxy_wl_obs_shape_interp_drop_file (NcGalaxyWLObsShapeInterp *si)
{
  g_remove (si->records_name);
  g_clear_pointer (&si->records_name, g_free);
  g_clear_pointer (&si->filename, g_free);
  si->interp       = ncm_obj_dict_int_new ();
  si->interp_outer = ncm_obj_dict_int_new ();
}

/*
 * The variant of a NcGalaxyWLObsShapeInterp in memory with the interpolants of the records
 * in all (row, kind, byte length, the GVariant of the interpolant padded to 8 bytes), the
 * record and the data hash of si. The records become the entries of interp or interp-outer,
 * by their kind, in row order without being parsed; of the records of one row and kind, the
 * last written is kept, and none when it is a removal (byte length 0).
 */
static GVariant *
_nc_galaxy_wl_obs_shape_interp_assemble (NcGalaxyWLObsShapeInterp *si, GBytes *all, GError **error)
{
  GArray *recs = g_array_new (FALSE, FALSE, sizeof (NcGalaxyWLObsShapeInterpRecord));
  gsize size   = 0;
  gsize off    = 0;
  GVariantBuilder dict, dict_outer, props;
  const guint8 *base;
  guint64 seq;
  guint i;

  base = g_bytes_get_data (all, &size);

  for (seq = 0; off < size; seq++)
  {
    NcGalaxyWLObsShapeInterpRecord rec;
    guint64 head[3];

    if (size - off < sizeof (head))
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                  "%s ends inside a record.", si->records_name);
      g_array_unref (recs);

      return NULL;
    }

    memcpy (head, base + off, sizeof (head));
    off += sizeof (head);

    if ((head[0] > G_MAXINT32) || (head[1] > NC_GALAXY_WL_OBS_SHAPE_INTERP_KIND_OUTER) || (head[2] > size - off))
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                  "%s has a record of row %" G_GUINT64_FORMAT ", kind %" G_GUINT64_FORMAT " and %" G_GUINT64_FORMAT " bytes, "
                                  "outside the rows, the kinds or the file.", si->records_name, head[0], head[1], head[2]);
      g_array_unref (recs);

      return NULL;
    }

    rec.row  = head[0];
    rec.kind = head[1];
    rec.seq  = seq;
    rec.off  = off;
    rec.len  = head[2];
    g_array_append_val (recs, rec);

    off += head[2] + (8 - head[2] % 8) % 8;
  }

  g_array_sort (recs, &_nc_galaxy_wl_obs_shape_interp_record_cmp);
  g_variant_builder_init (&dict, G_VARIANT_TYPE (NCM_SERIALIZE_OBJECT_DICT_INT_TYPE));
  g_variant_builder_init (&dict_outer, G_VARIANT_TYPE (NCM_SERIALIZE_OBJECT_DICT_INT_TYPE));

  for (i = 0; i < recs->len; i++)
  {
    const NcGalaxyWLObsShapeInterpRecord *rec  = &g_array_index (recs, NcGalaxyWLObsShapeInterpRecord, i);
    const NcGalaxyWLObsShapeInterpRecord *next = (i + 1 < recs->len) ? &g_array_index (recs, NcGalaxyWLObsShapeInterpRecord, i + 1) : NULL;

    if (((next == NULL) || (next->row != rec->row) || (next->kind != rec->kind)) && (rec->len > 0))
    {
      GBytes *bytes   = g_bytes_new_from_bytes (all, rec->off, rec->len);
      GVariant *child = g_variant_new_from_bytes (G_VARIANT_TYPE (NCM_SERIALIZE_OBJECT_TYPE), bytes, TRUE);

      g_variant_builder_add_value ((rec->kind == NC_GALAXY_WL_OBS_SHAPE_INTERP_KIND_OUTER) ? &dict_outer : &dict,
                                   g_variant_new_dict_entry (g_variant_new_int32 ((gint32) rec->row), child));
      g_bytes_unref (bytes);
    }
  }

  g_variant_builder_init (&props, G_VARIANT_TYPE (NCM_SERIALIZE_PROPERTIES_TYPE));
  g_variant_builder_add (&props, "{sv}", "interp", g_variant_builder_end (&dict));
  g_variant_builder_add (&props, "{sv}", "interp-outer", g_variant_builder_end (&dict_outer));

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
 * Writes final into filename through a file mapped at its final size, a new file next to it
 * named filename with the suffix .part. and six random characters, renamed to filename: the
 * bytes are copied from the mapped records to the mapped output (g_variant_get_data() would
 * allocate them all), an existing filename is replaced, never truncated, since another object
 * may have it mapped, and two calls for the same filename never write the same file.
 */
static void
_nc_galaxy_wl_obs_shape_interp_store (GVariant *final, const gchar *filename, GError **error)
{
  const gsize out_size = g_variant_get_size (final);
  gchar *part_name     = g_strconcat (filename, ".part.XXXXXX", NULL);
  const gint fd        = g_mkstemp_full (part_name, O_RDWR, 0666);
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

/*
 * Sets the interpolant of the kind kind of row i (interp or interp_outer), or removes it when
 * st is NULL. An object being written appends a record of three words, the row, the kind and
 * the byte length (0 for a removal), followed by the GVariant of st padded to 8 bytes. func
 * prefixes the errors.
 */
static void
_nc_galaxy_wl_obs_shape_interp_set_kind (NcGalaxyWLObsShapeInterp *si, const guint64 kind, const guint i, NcmSpectralTensor *st,
                                         const gchar *func, GError **error)
{
  /* Rows are serialized as gint32 keys */
  if (i > G_MAXINT32)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE,
                                "%s: the row %u is above %d.", func, i, G_MAXINT32);

    return;
  }

  if (si->records != NULL)
  {
    /* Serialized outside the lock: only the write is one thread at a time */
    NcmSerialize *ser       = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
    GVariant *var           = (st != NULL) ? ncm_serialize_to_variant (ser, G_OBJECT (st)) : NULL;
    const guint64 head[3]   = {(guint64) i, kind, (var != NULL) ? (guint64) g_variant_get_size (var) : 0};
    const gsize pad         = (8 - head[2] % 8) % 8;
    const gchar zeros[8]    = {0};
    const gconstpointer buf = (var != NULL) ? g_variant_get_data (var) : NULL;
    gboolean written;

    g_mutex_lock (&si->lock);

    written = (fwrite (head, sizeof (guint64), 3, si->records) == 3) &&
              ((head[2] == 0) || (fwrite (buf, 1, head[2], si->records) == head[2])) &&
              (fwrite (zeros, 1, pad, si->records) == pad);

    if (!written)
      si->write_failed = TRUE;

    g_mutex_unlock (&si->lock);

    if (var != NULL)
      g_variant_unref (var);

    ncm_serialize_free (ser);

    if (!written)
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                  "%s: cannot write the record of row %u to %s.", func, i, si->records_name);
  }
  else
  {
    NcmObjDictInt *dict;

    _nc_galaxy_wl_obs_shape_interp_to_memory (si, error);
    NCM_UTIL_ON_ERROR_FORWARD (error, , , "%s: ", func);

    g_mutex_lock (&si->lock);
    dict = (kind == NC_GALAXY_WL_OBS_SHAPE_INTERP_KIND_OUTER) ? si->interp_outer : si->interp;

    if (st != NULL)
    {
      ncm_obj_dict_int_set (dict, i, G_OBJECT (st));
    }
    else
    {
      const gint key = i;

      g_hash_table_remove ((GHashTable *) dict, &key);
    }

    g_mutex_unlock (&si->lock);
  }
}

/**
 * nc_galaxy_wl_obs_shape_interp_set_interp:
 * @si: a #NcGalaxyWLObsShapeInterp
 * @i: row index
 * @st: the interpolant of row @i
 * @error: a #GError
 *
 * Sets the interpolant of row @i, replacing the one it had. An object in memory references
 * @st. An object backed by a file reads it first and then holds the interpolants in memory;
 * a file that cannot be read fails as nc_galaxy_wl_obs_shape_interp_peek_interp() does, and
 * the object stays as it was. An object created by
 * nc_galaxy_wl_obs_shape_interp_create_empty() appends the serialization of @st to its
 * records file and does not keep @st; a failed write fails with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE, and so does the later
 * nc_galaxy_wl_obs_shape_interp_close(). A row above %G_MAXINT32 fails with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE. Calls on the same object may run in parallel.
 */
void
nc_galaxy_wl_obs_shape_interp_set_interp (NcGalaxyWLObsShapeInterp *si, const guint i, NcmSpectralTensor *st, GError **error)
{
  g_return_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si));
  g_return_if_fail (NCM_IS_SPECTRAL_TENSOR (st));

  _nc_galaxy_wl_obs_shape_interp_set_kind (si, NC_GALAXY_WL_OBS_SHAPE_INTERP_KIND_INTERP, i, st, "nc_galaxy_wl_obs_shape_interp_set_interp", error);
}

/**
 * nc_galaxy_wl_obs_shape_interp_set_interp_outer:
 * @si: a #NcGalaxyWLObsShapeInterp
 * @i: row index
 * @st: (nullable): the outer interpolant of row @i, or %NULL for none
 * @error: a #GError
 *
 * Sets the outer interpolant of row @i (nc_galaxy_shape_factor_spectral_build_interp_outer()),
 * replacing the one it had, or removes it when @st is %NULL, as
 * nc_galaxy_wl_obs_shape_interp_set_interp() does for the interpolant of the row, with the
 * same errors. An object created by nc_galaxy_wl_obs_shape_interp_create_empty() appends a
 * record of the removal for %NULL.
 */
void
nc_galaxy_wl_obs_shape_interp_set_interp_outer (NcGalaxyWLObsShapeInterp *si, const guint i, NcmSpectralTensor *st, GError **error)
{
  g_return_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si));
  g_return_if_fail ((st == NULL) || NCM_IS_SPECTRAL_TENSOR (st));

  _nc_galaxy_wl_obs_shape_interp_set_kind (si, NC_GALAXY_WL_OBS_SHAPE_INTERP_KIND_OUTER, i, st, "nc_galaxy_wl_obs_shape_interp_set_interp_outer", error);
}

/* Releases a reference of an object, or nothing for NULL */
static void
_nc_galaxy_wl_obs_shape_interp_unref_or_null (gpointer obj)
{
  if (obj != NULL)
    g_object_unref (obj);
}

/*
 * Opens filename and takes an exclusive lock (flock()) on the file it names, opening it again
 * when another writer replaced it in between, so that the lock is on the current file: a
 * writer holding it reads, merges and renames over the file before the next one reads it.
 * Returns the descriptor, whose close releases the lock, or -1 with errno set.
 */
static gint
_nc_galaxy_wl_obs_shape_interp_lock_file (const gchar *filename)
{
  while (TRUE)
  {
    struct stat st_fd, st_path;
    const gint fd = g_open (filename, O_RDONLY, 0);

    if (fd < 0)
      return -1;

    if (flock (fd, LOCK_EX) != 0)
    {
      const gint err = errno;

      close (fd);
      errno = err;

      return -1;
    }

    if ((fstat (fd, &st_fd) == 0) && (stat (filename, &st_path) == 0) && (st_fd.st_dev == st_path.st_dev) && (st_fd.st_ino == st_path.st_ino))
      return fd;

    close (fd);
  }
}

/**
 * nc_galaxy_wl_obs_shape_interp_add_interp_outer:
 * @si: a #NcGalaxyWLObsShapeInterp
 * @rows: (element-type guint): the rows
 * @sts: (element-type NcmSpectralTensor): the outer interpolant of each row of @rows
 * @error: a #GError
 *
 * Sets the outer interpolant of each row of @rows (nc_galaxy_shape_factor_spectral_build_interp_outer()),
 * replacing the one it had. An object in memory references them, as
 * nc_galaxy_wl_obs_shape_interp_set_interp_outer() does. An object backed by a file stays
 * backed by it: the file is written again with them, its other entries (the interpolants, the
 * other outer interpolants, the record and the data hash) copied from the mapped file without
 * being parsed, through a new file next to it renamed to the file name, so that an object that
 * has the file mapped keeps reading the former one. The update holds an exclusive lock
 * (flock()) on the file from its read to its rename, so that the calls of several objects or
 * processes on the same file run one after the other, each on the file the former one wrote,
 * and none loses the outer interpolants of another. A row whose outer interpolant in the file
 * covers $t = \min(|g|, 1/|g|)$ at least as far toward 1, with the same variables, keeps it,
 * so that a narrower update never shrinks what another one wrote. The file must hold the
 * record of @si: an object that read a file written again since, by another build, fails
 * with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_SOURCE. When the object
 * already read the file, its interpolants in memory get them too. Only the outer
 * interpolants of @rows are serialized: a catalog whose interpolants are in a file gets its
 * outer interpolants without holding the others in memory.
 *
 * An object being written (nc_galaxy_wl_obs_shape_interp_create_empty()) fails with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE, a file that cannot be read or does not hold an
 * object of this type in memory with the data hash of @si with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE, #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT or
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_DATA_HASH, and a file that cannot be written with
 * #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE; the object and its file then stay as they were.
 */
void
nc_galaxy_wl_obs_shape_interp_add_interp_outer (NcGalaxyWLObsShapeInterp *si, GArray *rows, GPtrArray *sts, GError **error)
{
  const gchar *func = "nc_galaxy_wl_obs_shape_interp_add_interp_outer";
  guint k;

  g_return_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si));
  g_return_if_fail (rows->len == sts->len);

  for (k = 0; k < rows->len; k++)
  {
    if (g_array_index (rows, guint, k) > G_MAXINT32)
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE,
                                  "%s: the row %u is above %d.", func, g_array_index (rows, guint, k), G_MAXINT32);

      return;
    }

    g_return_if_fail (NCM_IS_SPECTRAL_TENSOR (g_ptr_array_index (sts, k)));
  }

  if (si->records != NULL)
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE,
                                "%s: the file %s is being written; nc_galaxy_wl_obs_shape_interp_close() must run first.",
                                func, si->filename);

    return;
  }

  if (si->filename == NULL)
  {
    for (k = 0; k < rows->len; k++)
    {
      _nc_galaxy_wl_obs_shape_interp_set_kind (si, NC_GALAXY_WL_OBS_SHAPE_INTERP_KIND_OUTER, g_array_index (rows, guint, k),
                                               g_ptr_array_index (sts, k), func, error);
      NCM_UTIL_ON_ERROR_RETURN (error, , );
    }

    return;
  }

  g_mutex_lock (&si->lock);

  {
    const gint lock_fd  = _nc_galaxy_wl_obs_shape_interp_lock_file (si->filename);
    GError *local_error = NULL;
    GMappedFile *mfile  = (lock_fd >= 0) ? g_mapped_file_new (si->filename, FALSE, &local_error) : NULL;
    NcmSerialize *ser   = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
    GHashTable *new_row = g_hash_table_new (g_direct_hash, g_direct_equal);
    GPtrArray *kept     = g_ptr_array_new_full (rows->len, &_nc_galaxy_wl_obs_shape_interp_unref_or_null);
    GVariant *file_var  = NULL;
    GVariant *props     = NULL;
    GVariant *final     = NULL;
    GVariantBuilder props_b, outer_b;
    GVariantIter iter;
    const gchar *key;
    GVariant *value;
    gchar *type_name = NULL;
    gchar *data_hash = NULL;

    if (lock_fd < 0)
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                  "%s: cannot lock %s: %s.", func, si->filename, g_strerror (errno));
      goto out;
    }

    if (mfile == NULL)
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE,
                                  "%s: cannot read %s: %s.", func, si->filename, local_error->message);
      g_error_free (local_error);
      goto out;
    }

    if (g_mapped_file_get_length (mfile) == 0)
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                  "%s: the file %s is empty.", func, si->filename);
      goto out;
    }

    {
      GBytes *bytes = g_mapped_file_get_bytes (mfile);

      file_var = g_variant_ref_sink (g_variant_new_from_bytes (G_VARIANT_TYPE (NCM_SERIALIZE_OBJECT_TYPE), bytes, FALSE));
      g_bytes_unref (bytes);
    }

    g_variant_get (file_var, "(s@" NCM_SERIALIZE_PROPERTIES_TYPE ")", &type_name, &props);

    if (!g_str_equal (type_name, G_OBJECT_TYPE_NAME (si)))
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                  "%s: the file %s holds a %s, not a %s.", func, si->filename, type_name, G_OBJECT_TYPE_NAME (si));
      goto out;
    }

    g_variant_lookup (props, "data-hash", "s", &data_hash);

    if (g_strcmp0 (data_hash, si->data_hash) != 0)
    {
      ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_DATA_HASH,
                                  "%s: the file %s holds the interpolants of the data hash %s, not %s.",
                                  func, si->filename, data_hash, si->data_hash);
      goto out;
    }

    /* The record of the interpolants the outer ones were built on: another build of the file holds another */
    {
      GVariant *file_source = g_variant_lookup_value (props, "source", NULL);
      GVariant *source      = NULL;
      gboolean same;

      /* Both serialized by the same serializer: the file may have been written with other options */
      if (si->source != NULL)
      {
        NcmSerialize *ser_src = ncm_serialize_new (NCM_SERIALIZE_OPT_CLEAN_DUP);

        source = ncm_serialize_dict_str_to_variant (ser_src, si->source);
        ncm_serialize_free (ser_src);
      }

      if (file_source != NULL)
      {
        NcmSerialize *ser_src = ncm_serialize_new (NCM_SERIALIZE_OPT_CLEAN_DUP);
        NcmObjDictStr *dict   = ncm_serialize_dict_str_from_variant (ser_src, file_source);

        ncm_serialize_reset (ser_src, TRUE);
        g_variant_unref (file_source);
        file_source = ncm_serialize_dict_str_to_variant (ser_src, dict);
        ncm_obj_dict_str_unref (dict);
        ncm_serialize_free (ser_src);
      }

      same = ((file_source == NULL) && (source == NULL)) ||
             ((file_source != NULL) && (source != NULL) && g_variant_equal (file_source, source));

      g_clear_pointer (&file_source, g_variant_unref);
      g_clear_pointer (&source, g_variant_unref);

      if (!same)
      {
        ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_SOURCE,
                                    "%s: the file %s holds interpolants of another record than the one of the object: "
                                    "it was written again since the object read it.", func, si->filename);
        goto out;
      }
    }

    for (k = 0; k < rows->len; k++)
    {
      g_hash_table_insert (new_row, GINT_TO_POINTER ((gint) g_array_index (rows, guint, k)), GUINT_TO_POINTER (k + 1));
      g_ptr_array_add (kept, NULL);
    }

    /*
     * The outer interpolants: those of the file whose row is not in rows; of a row in rows, the
     * one of the file when it covers t at least as far toward 1 (its radial range starts at a v
     * not above the one of the new one) with the same variables, otherwise the new one
     */
    g_variant_builder_init (&outer_b, G_VARIANT_TYPE (NCM_SERIALIZE_OBJECT_DICT_INT_TYPE));
    g_variant_builder_init (&props_b, G_VARIANT_TYPE (NCM_SERIALIZE_PROPERTIES_TYPE));
    g_variant_iter_init (&iter, props);

    while (g_variant_iter_next (&iter, "{&sv}", &key, &value))
    {
      if (g_str_equal (key, "interp-outer"))
      {
        GVariantIter dict_iter;
        GVariant *entry;

        g_variant_iter_init (&dict_iter, value);

        while ((entry = g_variant_iter_next_value (&dict_iter)) != NULL)
        {
          gint32 row;

          g_variant_get_child (entry, 0, "i", &row);

          if (!g_hash_table_contains (new_row, GINT_TO_POINTER (row)))
          {
            g_variant_builder_add_value (&outer_b, entry);
          }
          else
          {
            const guint kk            = GPOINTER_TO_UINT (g_hash_table_lookup (new_row, GINT_TO_POINTER (row))) - 1;
            NcmSpectralTensor *st_new = g_ptr_array_index (sts, kk);
            GVariant *child           = g_variant_get_child_value (entry, 1);
            GObject *obj              = ncm_serialize_from_variant (ser, child);
            gdouble lo_old, hi_old, lo_new, hi_new;

            ncm_serialize_reset (ser, FALSE);
            g_variant_unref (child);

            if (NCM_IS_SPECTRAL_TENSOR (obj) &&
                (ncm_spectral_tensor_get_n_vars (NCM_SPECTRAL_TENSOR (obj)) == ncm_spectral_tensor_get_n_vars (st_new)))
            {
              ncm_spectral_tensor_get_range (NCM_SPECTRAL_TENSOR (obj), 0, &lo_old, &hi_old);
              ncm_spectral_tensor_get_range (st_new, 0, &lo_new, &hi_new);

              if (lo_old <= lo_new)
              {
                g_variant_builder_add_value (&outer_b, entry);
                g_ptr_array_index (kept, kk) = ncm_spectral_tensor_ref (NCM_SPECTRAL_TENSOR (obj));
              }
            }

            g_object_unref (obj);
          }

          g_variant_unref (entry);
        }
      }
      else
      {
        g_variant_builder_add (&props_b, "{sv}", key, value);
      }

      g_variant_unref (value);
    }

    for (k = 0; k < rows->len; k++)
    {
      GVariant *child;

      if (g_ptr_array_index (kept, k) != NULL)
        continue;

      child = ncm_serialize_to_variant (ser, G_OBJECT (g_ptr_array_index (sts, k)));

      ncm_serialize_reset (ser, FALSE);
      g_variant_builder_add_value (&outer_b, g_variant_new_dict_entry (g_variant_new_int32 ((gint32) g_array_index (rows, guint, k)), child));
      g_variant_unref (child);
    }

    g_variant_builder_add (&props_b, "{sv}", "interp-outer", g_variant_builder_end (&outer_b));
    final = g_variant_ref_sink (g_variant_new (NCM_SERIALIZE_OBJECT_FORMAT, type_name, g_variant_builder_end (&props_b)));

    _nc_galaxy_wl_obs_shape_interp_store (final, si->filename, error);
    NCM_UTIL_ON_ERROR_FORWARD (error, goto out, , "%s: ", func);

    if (g_atomic_int_get (&si->loaded))
    {
      if (si->interp_outer == NULL)
        si->interp_outer = ncm_obj_dict_int_new ();

      for (k = 0; k < rows->len; k++)
        ncm_obj_dict_int_set (si->interp_outer, g_array_index (rows, guint, k),
                              G_OBJECT ((g_ptr_array_index (kept, k) != NULL) ? g_ptr_array_index (kept, k) : g_ptr_array_index (sts, k)));
    }

out:
    g_clear_pointer (&final, g_variant_unref);
    g_clear_pointer (&props, g_variant_unref);
    g_clear_pointer (&file_var, g_variant_unref);
    g_clear_pointer (&mfile, g_mapped_file_unref);
    g_free (type_name);
    g_free (data_hash);
    g_hash_table_unref (new_row);
    g_ptr_array_unref (kept);
    ncm_serialize_free (ser);

    if (lock_fd >= 0)
      close (lock_fd);
  }

  g_mutex_unlock (&si->lock);
}

/**
 * nc_galaxy_wl_obs_shape_interp_peek_interp:
 * @si: a #NcGalaxyWLObsShapeInterp
 * @i: row index
 * @error: a #GError
 *
 * Gets the interpolant of row @i, reading the file of @si at the first call. A file that
 * cannot be read fails with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE; an empty file, a file
 * that holds another type of object or refers to another file, and an object of another type
 * stored for row @i fail with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT; a file of another
 * data hash fails with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_DATA_HASH; an object being
 * written fails with #NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE. A file that is not a
 * binary serialization aborts in #NcmSerialize. After a failure the file is read again at the
 * next call.
 *
 * Returns: (transfer none) (nullable): the interpolant of row @i, or %NULL when the row has
 * none or on error.
 */
NcmSpectralTensor *
nc_galaxy_wl_obs_shape_interp_peek_interp (NcGalaxyWLObsShapeInterp *si, const guint i, GError **error)
{
  GObject *interp;

  g_return_val_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si), NULL);

  _nc_galaxy_wl_obs_shape_interp_load (si, error);
  NCM_UTIL_ON_ERROR_FORWARD (error, , NULL, "nc_galaxy_wl_obs_shape_interp_peek_interp: ");

  interp = ncm_obj_dict_int_peek (si->interp, i);

  if ((interp != NULL) && !NCM_IS_SPECTRAL_TENSOR (interp))
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                "nc_galaxy_wl_obs_shape_interp_peek_interp: the interpolant of row %u is a %s, not a NcmSpectralTensor.",
                                i, G_OBJECT_TYPE_NAME (interp));

    return NULL;
  }

  return (NcmSpectralTensor *) interp;
}

/**
 * nc_galaxy_wl_obs_shape_interp_peek_interp_outer:
 * @si: a #NcGalaxyWLObsShapeInterp
 * @i: row index
 * @error: a #GError
 *
 * Gets the outer interpolant of row @i (nc_galaxy_shape_factor_spectral_build_interp_outer()), reading
 * the file of @si at the first call, with the errors of
 * nc_galaxy_wl_obs_shape_interp_peek_interp().
 *
 * Returns: (transfer none) (nullable): the outer interpolant of row @i, or %NULL when the row
 * has none or on error.
 */
NcmSpectralTensor *
nc_galaxy_wl_obs_shape_interp_peek_interp_outer (NcGalaxyWLObsShapeInterp *si, const guint i, GError **error)
{
  GObject *interp;

  g_return_val_if_fail (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (si), NULL);

  _nc_galaxy_wl_obs_shape_interp_load (si, error);
  NCM_UTIL_ON_ERROR_FORWARD (error, , NULL, "nc_galaxy_wl_obs_shape_interp_peek_interp_outer: ");

  interp = ncm_obj_dict_int_peek (si->interp_outer, i);

  if ((interp != NULL) && !NCM_IS_SPECTRAL_TENSOR (interp))
  {
    ncm_util_set_or_call_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT,
                                "nc_galaxy_wl_obs_shape_interp_peek_interp_outer: the outer interpolant of row %u is a %s, not a NcmSpectralTensor.",
                                i, G_OBJECT_TYPE_NAME (interp));

    return NULL;
  }

  return (NcmSpectralTensor *) interp;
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

