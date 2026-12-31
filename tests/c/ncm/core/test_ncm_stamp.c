/***************************************************************************
 *            test_ncm_stamp.c
 *
 *  Thu Dec 31 14:06:45 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_ncm_stamp.c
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

#include <glib.h>
#include <glib-object.h>

/* Largest accepted difference between a new stamp's time and the clock, in microseconds */
#define _TEST_NCM_STAMP_TIME_TOL (5 * G_USEC_PER_SEC)
#define _TEST_NCM_STAMP_NSTAMPS 1000

void test_ncm_stamp_new (void);
void test_ncm_stamp_properties (void);
void test_ncm_stamp_equal (void);
void test_ncm_stamp_serialize (void);
void test_ncm_stamp_distinct (void);
void test_ncm_stamp_special_methods (void);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_set_nonfatal_assertions ();

  g_test_add_func ("/ncm/stamp/new", &test_ncm_stamp_new);
  g_test_add_func ("/ncm/stamp/properties", &test_ncm_stamp_properties);
  g_test_add_func ("/ncm/stamp/equal", &test_ncm_stamp_equal);
  g_test_add_func ("/ncm/stamp/serialize", &test_ncm_stamp_serialize);
  g_test_add_func ("/ncm/stamp/distinct", &test_ncm_stamp_distinct);
  g_test_add_func ("/ncm/stamp/special_methods", &test_ncm_stamp_special_methods);

  g_test_run ();
}

void
test_ncm_stamp_new (void)
{
  NcmStamp *stamp      = ncm_stamp_new ();
  const gint64 now     = g_get_real_time ();
  const gint64 stamp_t = ncm_stamp_get_time (stamp);
  const gchar *id      = ncm_stamp_peek_id (stamp);

  g_assert_nonnull (id);
  g_assert_cmpstr (id, !=, "");
  g_assert_true (g_uuid_string_is_valid (id));

  g_assert_cmpint (stamp_t, >=, now - _TEST_NCM_STAMP_TIME_TOL);
  g_assert_cmpint (stamp_t, <=, now + _TEST_NCM_STAMP_TIME_TOL);

  ncm_stamp_free (stamp);
}

void
test_ncm_stamp_properties (void)
{
  const gint64 stamp_t = G_GINT64_CONSTANT (1798736805123456);
  const gchar *id      = "3d6c8a4e-1f0b-4c59-9a57-2f6f0d1e7b90";
  NcmStamp *stamp      = g_object_new (NCM_TYPE_STAMP, "time", stamp_t, "id", id, NULL);
  gint64 prop_time     = 0;
  gchar *prop_id       = NULL;

  /* The values given at construction are kept unchanged */
  g_assert_cmpint (ncm_stamp_get_time (stamp), ==, stamp_t);
  g_assert_cmpstr (ncm_stamp_peek_id (stamp), ==, id);

  g_object_get (stamp, "time", &prop_time, "id", &prop_id, NULL);
  g_assert_cmpint (prop_time, ==, stamp_t);
  g_assert_cmpstr (prop_id, ==, id);

  g_free (prop_id);
  ncm_stamp_free (stamp);

  /* A field not given at construction is the current time or a new identifier */
  {
    const gint64 now = g_get_real_time ();

    stamp = g_object_new (NCM_TYPE_STAMP, "id", id, NULL);
    g_assert_cmpstr (ncm_stamp_peek_id (stamp), ==, id);
    g_assert_cmpint (ncm_stamp_get_time (stamp), >=, now - _TEST_NCM_STAMP_TIME_TOL);
    g_assert_cmpint (ncm_stamp_get_time (stamp), <=, now + _TEST_NCM_STAMP_TIME_TOL);
    ncm_stamp_free (stamp);

    stamp = g_object_new (NCM_TYPE_STAMP, "time", stamp_t, NULL);
    g_assert_cmpint (ncm_stamp_get_time (stamp), ==, stamp_t);
    g_assert_true (g_uuid_string_is_valid (ncm_stamp_peek_id (stamp)));
    g_assert_cmpstr (ncm_stamp_peek_id (stamp), !=, id);
    ncm_stamp_free (stamp);
  }
}

void
test_ncm_stamp_equal (void)
{
  const gint64 stamp_t  = G_GINT64_CONSTANT (1798736805123456);
  const gchar *id       = "3d6c8a4e-1f0b-4c59-9a57-2f6f0d1e7b90";
  const gchar *other_id = "3d6c8a4e-1f0b-4c59-9a57-2f6f0d1e7b91";
  NcmStamp *stamp0      = ncm_stamp_new ();
  NcmStamp *stamp1      = ncm_stamp_new ();
  NcmStamp *ref         = g_object_new (NCM_TYPE_STAMP, "time", stamp_t, "id", id, NULL);
  NcmStamp *same        = g_object_new (NCM_TYPE_STAMP, "time", stamp_t, "id", id, NULL);
  NcmStamp *diff_time   = g_object_new (NCM_TYPE_STAMP, "time", stamp_t + 1, "id", id, NULL);
  NcmStamp *diff_id     = g_object_new (NCM_TYPE_STAMP, "time", stamp_t, "id", other_id, NULL);

  g_assert_true (ncm_stamp_equal (stamp0, stamp0));
  g_assert_false (ncm_stamp_equal (stamp0, stamp1));
  g_assert_false (ncm_stamp_equal (stamp1, stamp0));

  /* Two stamps are equal only when both the time and the identifier are equal */
  g_assert_true (ncm_stamp_equal (ref, same));
  g_assert_true (ncm_stamp_equal (same, ref));
  g_assert_false (ncm_stamp_equal (ref, diff_time));
  g_assert_false (ncm_stamp_equal (ref, diff_id));

  ncm_stamp_free (stamp0);
  ncm_stamp_free (stamp1);
  ncm_stamp_free (ref);
  ncm_stamp_free (same);
  ncm_stamp_free (diff_time);
  ncm_stamp_free (diff_id);
}

void
test_ncm_stamp_serialize (void)
{
  /*
   * A serializer without options writes the properties in every call, never a reference
   * to an object it has named.
   */
  NcmSerialize *ser  = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmStamp *stamp    = ncm_stamp_new ();
  NcmStamp *dup      = NCM_STAMP (ncm_serialize_dup_obj (ser, G_OBJECT (stamp)));
  gchar *yaml        = ncm_serialize_to_yaml (ser, G_OBJECT (stamp));
  NcmStamp *dup_yaml = NCM_STAMP (ncm_serialize_from_yaml (ser, yaml));

  g_assert_true (dup != stamp);
  g_assert_true (ncm_stamp_equal (stamp, dup));
  g_assert_cmpint (ncm_stamp_get_time (dup), ==, ncm_stamp_get_time (stamp));
  g_assert_cmpstr (ncm_stamp_peek_id (dup), ==, ncm_stamp_peek_id (stamp));

  g_assert_true (dup_yaml != stamp);
  g_assert_true (dup_yaml != dup);
  g_assert_true (ncm_stamp_equal (stamp, dup_yaml));
  g_assert_cmpint (ncm_stamp_get_time (dup_yaml), ==, ncm_stamp_get_time (stamp));
  g_assert_cmpstr (ncm_stamp_peek_id (dup_yaml), ==, ncm_stamp_peek_id (stamp));

  g_free (yaml);
  ncm_stamp_free (stamp);
  ncm_stamp_free (dup);
  ncm_stamp_free (dup_yaml);
  ncm_serialize_free (ser);
}

void
test_ncm_stamp_distinct (void)
{
  GHashTable *ids = g_hash_table_new_full (g_str_hash, g_str_equal, g_free, NULL);
  guint i;

  for (i = 0; i < _TEST_NCM_STAMP_NSTAMPS; i++)
  {
    NcmStamp *stamp = ncm_stamp_new ();

    g_hash_table_add (ids, g_strdup (ncm_stamp_peek_id (stamp)));
    ncm_stamp_free (stamp);
  }

  g_assert_cmpuint (g_hash_table_size (ids), ==, _TEST_NCM_STAMP_NSTAMPS);

  g_hash_table_unref (ids);
}

void
test_ncm_stamp_special_methods (void)
{
  const gint64 stamp_t = G_GINT64_CONSTANT (1798736805123456);
  const gchar *id      = "3d6c8a4e-1f0b-4c59-9a57-2f6f0d1e7b90";
  NcmStamp *ref        = g_object_new (NCM_TYPE_STAMP, "time", stamp_t, "id", id, NULL);
  NcmStamp *same       = g_object_new (NCM_TYPE_STAMP, "time", stamp_t, "id", id, NULL);
  NcmStamp *other      = ncm_stamp_new ();
  GValue value         = G_VALUE_INIT;

  /* A value that holds an equal stamp, another stamp, and no stamp */
  g_value_init (&value, NCM_TYPE_STAMP);

  g_value_set_object (&value, same);
  g_assert_true (ncm_stamp___eq__ (ref, &value));
  g_assert_false (ncm_stamp___ne__ (ref, &value));

  g_value_set_object (&value, other);
  g_assert_false (ncm_stamp___eq__ (ref, &value));
  g_assert_true (ncm_stamp___ne__ (ref, &value));

  g_value_set_object (&value, NULL);
  g_assert_false (ncm_stamp___eq__ (ref, &value));
  g_assert_true (ncm_stamp___ne__ (ref, &value));

  g_value_unset (&value);

  /* A value of another type, and no value */
  g_value_init (&value, G_TYPE_INT);
  g_value_set_int (&value, 3);
  g_assert_false (ncm_stamp___eq__ (ref, &value));
  g_assert_true (ncm_stamp___ne__ (ref, &value));
  g_value_unset (&value);

  g_assert_false (ncm_stamp___eq__ (ref, NULL));
  g_assert_true (ncm_stamp___ne__ (ref, NULL));

  /* Equal stamps have equal hashes */
  g_assert_cmpuint (ncm_stamp___hash__ (ref), ==, ncm_stamp___hash__ (same));

  ncm_stamp_free (ref);
  ncm_stamp_free (same);
  ncm_stamp_free (other);
}

