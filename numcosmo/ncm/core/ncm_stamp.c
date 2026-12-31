/***************************************************************************
 *            ncm_stamp.c
 *
 *  Thu Dec 31 14:06:45 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * ncm_stamp.c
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
 * NcmStamp:
 *
 * Identifier of the moment an object or a file was created. An object or a file that
 * holds a stamp is recognized later by comparing stamps with ncm_stamp_equal().
 *
 * A stamp has two fields, the creation time #NcmStamp:time and the random identifier
 * #NcmStamp:id. Both are set at construction and never change. Two stamps are equal
 * when both fields are equal. Uniqueness comes from the random identifier, not from
 * the time.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "ncm/core/ncm_stamp.h"

enum
{
  PROP_0,
  PROP_TIME,
  PROP_ID,
  PROP_SIZE,
};

struct _NcmStamp
{
  /*< private >*/
  GObject parent_instance;
  gint64 time;
  gchar *id;
};

G_DEFINE_TYPE (NcmStamp, ncm_stamp, G_TYPE_OBJECT)

static void
ncm_stamp_init (NcmStamp *stamp)
{
  stamp->time = 0;
  stamp->id   = NULL;
}

static void
_ncm_stamp_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcmStamp *stamp = NCM_STAMP (object);

  g_return_if_fail (NCM_IS_STAMP (object));

  switch (prop_id)
  {
    case PROP_TIME:
      stamp->time = g_value_get_int64 (value);
      break;
    case PROP_ID:
      stamp->id = g_value_dup_string (value);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_ncm_stamp_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcmStamp *stamp = NCM_STAMP (object);

  g_return_if_fail (NCM_IS_STAMP (object));

  switch (prop_id)
  {
    case PROP_TIME:
      g_value_set_int64 (value, ncm_stamp_get_time (stamp));
      break;
    case PROP_ID:
      g_value_set_string (value, ncm_stamp_peek_id (stamp));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

/* Sets a field not given at construction: the current time, a new random identifier. */
static void
_ncm_stamp_constructed (GObject *object)
{
  /* Chain up : start */
  G_OBJECT_CLASS (ncm_stamp_parent_class)->constructed (object);
  {
    NcmStamp *stamp = NCM_STAMP (object);

    if (stamp->time == 0)
      stamp->time = g_get_real_time ();

    if (stamp->id == NULL)
      stamp->id = g_uuid_string_random ();
  }
}

static void
_ncm_stamp_finalize (GObject *object)
{
  NcmStamp *stamp = NCM_STAMP (object);

  g_clear_pointer (&stamp->id, g_free);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_stamp_parent_class)->finalize (object);
}

static void
ncm_stamp_class_init (NcmStampClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);

  object_class->set_property = &_ncm_stamp_set_property;
  object_class->get_property = &_ncm_stamp_get_property;
  object_class->constructed  = &_ncm_stamp_constructed;
  object_class->finalize     = &_ncm_stamp_finalize;

  /**
   * NcmStamp:time:
   *
   * The creation time in UTC, in microseconds since the Unix epoch. Zero, the default,
   * is replaced at construction by the current time, g_get_real_time().
   */
  g_object_class_install_property (object_class,
                                   PROP_TIME,
                                   g_param_spec_int64 ("time",
                                                       NULL,
                                                       "Creation time in UTC, in microseconds since the Unix epoch",
                                                       0, G_MAXINT64, 0,
                                                       G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmStamp:id:
   *
   * The random identifier, a UUID string. %NULL, the default, is replaced at
   * construction by a new identifier, g_uuid_string_random().
   */
  g_object_class_install_property (object_class,
                                   PROP_ID,
                                   g_param_spec_string ("id",
                                                        NULL,
                                                        "Random identifier",
                                                        NULL,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));
}

/**
 * ncm_stamp_new:
 *
 * Creates a stamp of the current moment: the current time and a new random identifier.
 *
 * Returns: (transfer full): a new #NcmStamp.
 */
NcmStamp *
ncm_stamp_new (void)
{
  NcmStamp *stamp = g_object_new (NCM_TYPE_STAMP, NULL);

  return stamp;
}

/**
 * ncm_stamp_ref:
 * @stamp: a #NcmStamp
 *
 * Increases the reference count of @stamp by one.
 *
 * Returns: (transfer full): @stamp.
 */
NcmStamp *
ncm_stamp_ref (NcmStamp *stamp)
{
  return g_object_ref (stamp);
}

/**
 * ncm_stamp_free:
 * @stamp: a #NcmStamp
 *
 * Decreases the reference count of @stamp by one.
 */
void
ncm_stamp_free (NcmStamp *stamp)
{
  g_object_unref (stamp);
}

/**
 * ncm_stamp_clear:
 * @stamp: a #NcmStamp
 *
 * Decreases the reference count of *@stamp by one and sets *@stamp to %NULL.
 */
void
ncm_stamp_clear (NcmStamp **stamp)
{
  g_clear_object (stamp);
}

/**
 * ncm_stamp_get_time:
 * @stamp: a #NcmStamp
 *
 * Returns: the creation time of @stamp in UTC, in microseconds since the Unix epoch.
 */
gint64
ncm_stamp_get_time (NcmStamp *stamp)
{
  return stamp->time;
}

/**
 * ncm_stamp_peek_id:
 * @stamp: a #NcmStamp
 *
 * Returns: (transfer none): the random identifier of @stamp.
 */
const gchar *
ncm_stamp_peek_id (NcmStamp *stamp)
{
  return stamp->id;
}

/**
 * ncm_stamp_equal:
 * @a: a #NcmStamp
 * @b: a #NcmStamp
 *
 * Compares the time and the identifier of @a with those of @b.
 *
 * Returns: %TRUE if both fields are equal, %FALSE otherwise.
 */
gboolean
ncm_stamp_equal (NcmStamp *a, NcmStamp *b)
{
  return (a->time == b->time) && g_str_equal (a->id, b->id);
}

/**
 * ncm_stamp___eq__:
 * @stamp: a #NcmStamp
 * @other: (nullable): a #GValue
 *
 * The Python `stamp == other`, for @other of any type, `None` included.
 *
 * Returns: %TRUE if @other holds a #NcmStamp equal to @stamp (ncm_stamp_equal()), %FALSE otherwise.
 */
gboolean
ncm_stamp___eq__ (NcmStamp *stamp, GValue *other)
{
  if ((other != NULL) && G_VALUE_HOLDS (other, NCM_TYPE_STAMP))
  {
    NcmStamp *other_stamp = g_value_get_object (other);

    return (other_stamp != NULL) && ncm_stamp_equal (stamp, other_stamp);
  }

  return FALSE;
}

/**
 * ncm_stamp___ne__:
 * @stamp: a #NcmStamp
 * @other: (nullable): a #GValue
 *
 * The Python `stamp != other`, for @other of any type, `None` included.
 *
 * Returns: %FALSE if @other holds a #NcmStamp equal to @stamp (ncm_stamp_equal()), %TRUE otherwise.
 */
gboolean
ncm_stamp___ne__ (NcmStamp *stamp, GValue *other)
{
  return !ncm_stamp___eq__ (stamp, other);
}

/**
 * ncm_stamp___hash__:
 * @stamp: a #NcmStamp
 *
 * The Python `hash (stamp)`. Equal stamps have equal hashes.
 *
 * Returns: a hash of the time and the identifier of @stamp.
 */
guint
ncm_stamp___hash__ (NcmStamp *stamp)
{
  return g_str_hash (stamp->id) ^ g_int64_hash (&stamp->time);
}

