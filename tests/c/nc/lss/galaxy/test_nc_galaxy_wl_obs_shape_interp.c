/***************************************************************************
 *            test_nc_galaxy_wl_obs_shape_interp.c
 *
 *  Wed November 25 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_nc_galaxy_wl_obs_shape_interp.c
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
#include <glib/gstdio.h>

/* The environment variables that give the abort tests their files */
#define TEST_SHAPE_INTERP_FILE_ENV "NC_GALAXY_WL_OBS_SHAPE_INTERP_TEST_FILE"
#define TEST_SHAPE_INTERP_OUT_ENV "NC_GALAXY_WL_OBS_SHAPE_INTERP_TEST_OUT"

/* The data hash of the tests: any string, compared as written */
#define TEST_SHAPE_INTERP_HASH "0123abcd"

/* The number of rows of the tests; the interpolant of row i has TEST_SHAPE_INTERP_N_VARS (i) variables */
#define TEST_SHAPE_INTERP_LEN (4)
#define TEST_SHAPE_INTERP_N_VARS(i) (((i) == 3) ? 3 : 2)

typedef struct _TestNcGalaxyWLObsShapeInterp
{
  NcGalaxyWLObsShapeInterp *si;
  NcmObjDictStr *source;
  gchar *dir;
  gchar *filename;
} TestNcGalaxyWLObsShapeInterp;

static void _test_nc_galaxy_wl_obs_shape_interp_trap (const gchar *filename, const gchar *out, const gchar *subprocess, const gchar *pattern);
static NcGalaxyShapeInterp *_test_nc_galaxy_wl_obs_shape_interp_gsi_new (const guint n_vars);
static guint _test_nc_galaxy_wl_obs_shape_interp_n_vars (NcGalaxyWLObsShapeInterp *si, const guint i);
static void _test_nc_galaxy_wl_obs_shape_interp_fill (NcGalaxyWLObsShapeInterp *si);

static void test_nc_galaxy_wl_obs_shape_interp_new (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_free (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);

static void test_nc_galaxy_wl_obs_shape_interp_memory (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_incomplete (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_file (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_lazy (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_write (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_read_errors (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_write_errors (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_traps (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_other_dir_subprocess (void);
static void test_nc_galaxy_wl_obs_shape_interp_both_subprocess (void);
static void test_nc_galaxy_wl_obs_shape_interp_no_hash_subprocess (void);
static void test_nc_galaxy_wl_obs_shape_interp_writing_serialize_subprocess (void);
static void test_nc_galaxy_wl_obs_shape_interp_incomplete_serialize_subprocess (void);
static void test_nc_galaxy_wl_obs_shape_interp_len_subprocess (void);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add ("/nc/galaxy_wl_obs_shape_interp/memory", TestNcGalaxyWLObsShapeInterp, NULL,
              &test_nc_galaxy_wl_obs_shape_interp_new,
              &test_nc_galaxy_wl_obs_shape_interp_memory,
              &test_nc_galaxy_wl_obs_shape_interp_free);
  g_test_add ("/nc/galaxy_wl_obs_shape_interp/incomplete", TestNcGalaxyWLObsShapeInterp, NULL,
              &test_nc_galaxy_wl_obs_shape_interp_new,
              &test_nc_galaxy_wl_obs_shape_interp_incomplete,
              &test_nc_galaxy_wl_obs_shape_interp_free);
  g_test_add ("/nc/galaxy_wl_obs_shape_interp/file", TestNcGalaxyWLObsShapeInterp, NULL,
              &test_nc_galaxy_wl_obs_shape_interp_new,
              &test_nc_galaxy_wl_obs_shape_interp_file,
              &test_nc_galaxy_wl_obs_shape_interp_free);
  g_test_add ("/nc/galaxy_wl_obs_shape_interp/lazy", TestNcGalaxyWLObsShapeInterp, NULL,
              &test_nc_galaxy_wl_obs_shape_interp_new,
              &test_nc_galaxy_wl_obs_shape_interp_lazy,
              &test_nc_galaxy_wl_obs_shape_interp_free);
  g_test_add ("/nc/galaxy_wl_obs_shape_interp/write", TestNcGalaxyWLObsShapeInterp, NULL,
              &test_nc_galaxy_wl_obs_shape_interp_new,
              &test_nc_galaxy_wl_obs_shape_interp_write,
              &test_nc_galaxy_wl_obs_shape_interp_free);
  g_test_add ("/nc/galaxy_wl_obs_shape_interp/read_errors", TestNcGalaxyWLObsShapeInterp, NULL,
              &test_nc_galaxy_wl_obs_shape_interp_new,
              &test_nc_galaxy_wl_obs_shape_interp_read_errors,
              &test_nc_galaxy_wl_obs_shape_interp_free);
  g_test_add ("/nc/galaxy_wl_obs_shape_interp/write_errors", TestNcGalaxyWLObsShapeInterp, NULL,
              &test_nc_galaxy_wl_obs_shape_interp_new,
              &test_nc_galaxy_wl_obs_shape_interp_write_errors,
              &test_nc_galaxy_wl_obs_shape_interp_free);
  g_test_add ("/nc/galaxy_wl_obs_shape_interp/traps", TestNcGalaxyWLObsShapeInterp, NULL,
              &test_nc_galaxy_wl_obs_shape_interp_new,
              &test_nc_galaxy_wl_obs_shape_interp_traps,
              &test_nc_galaxy_wl_obs_shape_interp_free);
  g_test_add_func ("/nc/galaxy_wl_obs_shape_interp/other_dir/subprocess", &test_nc_galaxy_wl_obs_shape_interp_other_dir_subprocess);
  g_test_add_func ("/nc/galaxy_wl_obs_shape_interp/both/subprocess", &test_nc_galaxy_wl_obs_shape_interp_both_subprocess);
  g_test_add_func ("/nc/galaxy_wl_obs_shape_interp/no_hash/subprocess", &test_nc_galaxy_wl_obs_shape_interp_no_hash_subprocess);
  g_test_add_func ("/nc/galaxy_wl_obs_shape_interp/writing_serialize/subprocess", &test_nc_galaxy_wl_obs_shape_interp_writing_serialize_subprocess);
  g_test_add_func ("/nc/galaxy_wl_obs_shape_interp/incomplete_serialize/subprocess", &test_nc_galaxy_wl_obs_shape_interp_incomplete_serialize_subprocess);
  g_test_add_func ("/nc/galaxy_wl_obs_shape_interp/len/subprocess", &test_nc_galaxy_wl_obs_shape_interp_len_subprocess);

  g_test_run ();

  return 0;
}

/*
 * Runs the test subprocess with filename and out in the environment, and asserts that it
 * aborts with a message that matches pattern.
 */
static void
_test_nc_galaxy_wl_obs_shape_interp_trap (const gchar *filename, const gchar *out, const gchar *subprocess, const gchar *pattern)
{
  g_setenv (TEST_SHAPE_INTERP_FILE_ENV, filename, TRUE);
  g_setenv (TEST_SHAPE_INTERP_OUT_ENV, (out != NULL) ? out : "", TRUE);
  g_test_trap_subprocess (subprocess, 0, 0);
  g_unsetenv (TEST_SHAPE_INTERP_FILE_ENV);
  g_unsetenv (TEST_SHAPE_INTERP_OUT_ENV);

  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr (pattern);
}

/* A new interpolant of a galaxy, a tensor of n_vars variables with a domain and no panel */
static NcGalaxyShapeInterp *
_test_nc_galaxy_wl_obs_shape_interp_gsi_new (const guint n_vars)
{
  NcmSpectralTensor *tensor = ncm_spectral_tensor_new (n_vars);
  GArray *lower             = g_array_new (FALSE, TRUE, sizeof (gdouble));
  GArray *upper             = g_array_new (FALSE, TRUE, sizeof (gdouble));
  NcGalaxyShapeInterp *gsi;
  guint i;

  g_array_set_size (lower, n_vars);
  g_array_set_size (upper, n_vars);

  for (i = 0; i < n_vars; i++)
    g_array_index (upper, gdouble, i) = 1.0 + i;

  ncm_spectral_tensor_set_domain (tensor, n_vars, &g_array_index (lower, gdouble, 0), n_vars, &g_array_index (upper, gdouble, 0));
  gsi = nc_galaxy_shape_interp_new (tensor, 0.1, 1.0, 0.0);

  g_array_unref (lower);
  g_array_unref (upper);
  ncm_spectral_tensor_free (tensor);

  return gsi;
}

/* The number of variables of the interpolant of row i of si, which must have one */
static guint
_test_nc_galaxy_wl_obs_shape_interp_n_vars (NcGalaxyWLObsShapeInterp *si, const guint i)
{
  NcGalaxyShapeInterp *gsi = nc_galaxy_wl_obs_shape_interp_peek_interp (si, i, NULL);

  g_assert_true (NC_IS_GALAXY_SHAPE_INTERP (gsi));

  return ncm_spectral_tensor_get_n_vars (nc_galaxy_shape_interp_peek_tensor (gsi));
}

/* Sets the interpolant of each of the TEST_SHAPE_INTERP_LEN rows of si */
static void
_test_nc_galaxy_wl_obs_shape_interp_fill (NcGalaxyWLObsShapeInterp *si)
{
  guint i;

  for (i = 0; i < TEST_SHAPE_INTERP_LEN; i++)
  {
    NcGalaxyShapeInterp *gsi = _test_nc_galaxy_wl_obs_shape_interp_gsi_new (TEST_SHAPE_INTERP_N_VARS (i));

    nc_galaxy_wl_obs_shape_interp_set_interp (si, i, gsi, NULL);
    nc_galaxy_shape_interp_free (gsi);
  }
}

/*
 * An object in memory with the interpolants of its TEST_SHAPE_INTERP_LEN rows, a record and
 * the data hash TEST_SHAPE_INTERP_HASH, written to test->filename in a new directory.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_new (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser          = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyShapePopGauss *pop = nc_galaxy_shape_pop_gauss_new ();
  GError *error              = NULL;

  test->dir = g_dir_make_tmp ("nc_wl_obs_shape_interp_XXXXXX", &error);
  g_assert_no_error (error);
  test->filename = g_build_filename (test->dir, "tables.gvar", NULL);

  test->source = ncm_obj_dict_str_new ();
  ncm_obj_dict_str_add (test->source, "shape-pop", G_OBJECT (pop));

  test->si = nc_galaxy_wl_obs_shape_interp_new (TEST_SHAPE_INTERP_LEN);
  _test_nc_galaxy_wl_obs_shape_interp_fill (test->si);
  nc_galaxy_wl_obs_shape_interp_set_source (test->si, test->source, NULL);
  nc_galaxy_wl_obs_shape_interp_set_data_hash (test->si, TEST_SHAPE_INTERP_HASH, NULL);

  ncm_serialize_to_binfile (ser, G_OBJECT (test->si), test->filename);

  nc_galaxy_shape_pop_gauss_free (pop);
  ncm_serialize_free (ser);
}

static void
test_nc_galaxy_wl_obs_shape_interp_free (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  g_assert_cmpint (g_remove (test->filename), ==, 0);
  g_assert_cmpint (g_rmdir (test->dir), ==, 0);

  NCM_TEST_FREE (nc_galaxy_wl_obs_shape_interp_free, test->si);
  ncm_obj_dict_str_unref (test->source);
  g_free (test->filename);
  g_free (test->dir);
}

/*
 * In memory: the number of entries, the interpolants in row order, the record and the data
 * hash; no file; a copy made through a variant holds the same;
 * nc_galaxy_wl_obs_shape_interp_ref() and nc_galaxy_wl_obs_shape_interp_clear() manage the
 * reference count.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_memory (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObsShapeInterp *dup, *ref;
  guint i;

  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_filename (test->si));
  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (test->si), ==, TEST_SHAPE_INTERP_LEN);
  g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (test->si, NULL));
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (test->si, TEST_SHAPE_INTERP_LEN, NULL));
  g_assert_true (nc_galaxy_wl_obs_shape_interp_peek_source (test->si) == test->source);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (test->si), ==, TEST_SHAPE_INTERP_HASH);

  dup = NC_GALAXY_WL_OBS_SHAPE_INTERP (ncm_serialize_dup_obj (ser, G_OBJECT (test->si)));
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_filename (dup));
  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (dup), ==, TEST_SHAPE_INTERP_LEN);
  g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (dup, NULL));
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (dup), ==, TEST_SHAPE_INTERP_HASH);
  g_assert_true (NC_IS_GALAXY_SHAPE_POP_GAUSS (ncm_obj_dict_str_peek (nc_galaxy_wl_obs_shape_interp_peek_source (dup), "shape-pop")));

  for (i = 0; i < TEST_SHAPE_INTERP_LEN; i++)
  {
    g_assert_cmpuint (_test_nc_galaxy_wl_obs_shape_interp_n_vars (test->si, i), ==, TEST_SHAPE_INTERP_N_VARS (i));
    g_assert_cmpuint (_test_nc_galaxy_wl_obs_shape_interp_n_vars (dup, i), ==, TEST_SHAPE_INTERP_N_VARS (i));
  }

  ref = nc_galaxy_wl_obs_shape_interp_ref (dup);
  nc_galaxy_wl_obs_shape_interp_free (dup);
  nc_galaxy_wl_obs_shape_interp_clear (&ref);
  g_assert_null (ref);

  ncm_serialize_free (ser);
}

/*
 * An object in memory is complete only when every entry is set: the reason names the first
 * empty row and the count; an empty entry reads as NULL; a row that is not below the number
 * of entries fails with STATE; setting a row twice keeps the count. An object constructed
 * from an array alone has the length of the array.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_incomplete (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new (3);
  NcGalaxyShapeInterp *gsi     = _test_nc_galaxy_wl_obs_shape_interp_gsi_new (2);
  NcmObjArray *oa              = ncm_obj_array_new ();
  NcGalaxyWLObsShapeInterp *from_array;
  GError *error = NULL;
  gchar *reason = NULL;

  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (si), ==, 3);
  g_assert_false (nc_galaxy_wl_obs_shape_interp_is_complete (si, &reason));
  g_assert_cmpstr (reason, ==, "row 0 has no interpolant (0 of 3 rows have one)");
  g_clear_pointer (&reason, g_free);

  nc_galaxy_wl_obs_shape_interp_set_interp (si, 0, gsi, NULL);
  nc_galaxy_wl_obs_shape_interp_set_interp (si, 2, gsi, NULL);
  g_assert_false (nc_galaxy_wl_obs_shape_interp_is_complete (si, NULL));
  g_assert_false (nc_galaxy_wl_obs_shape_interp_is_complete (si, &reason));
  g_assert_cmpstr (reason, ==, "row 1 has no interpolant (2 of 3 rows have one)");
  g_clear_pointer (&reason, g_free);
  g_assert_true (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 2, NULL) == gsi);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 1, NULL));

  nc_galaxy_wl_obs_shape_interp_set_interp (si, 3, gsi, &error);
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE);
  g_assert_true (g_strstr_len (error->message, -1, "the row 3 is not below the number of entries, 3") != NULL);
  g_clear_error (&error);

  nc_galaxy_wl_obs_shape_interp_set_interp (si, 1, gsi, NULL);
  nc_galaxy_wl_obs_shape_interp_set_interp (si, 1, gsi, NULL);
  g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (si, &reason));
  g_assert_null (reason);

  ncm_obj_array_add (oa, G_OBJECT (gsi));
  ncm_obj_array_add (oa, G_OBJECT (gsi));
  from_array = g_object_new (NC_TYPE_GALAXY_WL_OBS_SHAPE_INTERP, "interp", oa, NULL);
  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (from_array), ==, 2);
  g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (from_array, NULL));
  g_assert_true (nc_galaxy_wl_obs_shape_interp_peek_interp (from_array, 1, NULL) == gsi);

  nc_galaxy_wl_obs_shape_interp_free (from_array);
  ncm_obj_array_unref (oa);
  nc_galaxy_wl_obs_shape_interp_free (si);
  NCM_TEST_FREE (nc_galaxy_shape_interp_free, gsi);
}

/*
 * Backed by the file of the fixture: the name is absolute; the number of entries is known
 * and the interpolants are read at the first use; written into a file of the same directory
 * the object carries the bare name and the number of entries, and reads back from there;
 * written without a file it carries the absolute name; a relative name given outside a file
 * function resolves against the base directory; a change of the data hash reads the file
 * and keeps the interpolants in memory.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_file (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser             = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObsShapeInterp *si  = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_LEN, TEST_SHAPE_INTERP_HASH, test->source);
  gchar *ref_name               = g_build_filename (test->dir, "ref.gvar", NULL);
  gchar *base_name              = g_build_filename (ncm_serialize_context_peek_dir (ncm_serialize_context_peek_current ()), "tables.gvar", NULL);
  NcGalaxyWLObsShapeInterp *dup = NULL;
  NcGalaxyWLObsShapeInterp *rel;
  GVariant *var, *props, *name, *len;
  gchar *written;

  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si), ==, test->filename);
  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (si), ==, TEST_SHAPE_INTERP_LEN);
  g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (si, NULL));
  g_assert_cmpuint (_test_nc_galaxy_wl_obs_shape_interp_n_vars (si, 0), ==, 2);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, TEST_SHAPE_INTERP_LEN, NULL));

  /* Same directory: the bare name, and the copy reads from there */
  ncm_serialize_to_binfile (ser, G_OBJECT (si), ref_name);
  ncm_serialize_reset (ser, TRUE);
  dup = NC_GALAXY_WL_OBS_SHAPE_INTERP (ncm_serialize_from_binfile (ser, ref_name));
  ncm_serialize_reset (ser, TRUE);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (dup), ==, test->filename);
  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (dup), ==, TEST_SHAPE_INTERP_LEN);
  g_assert_cmpuint (_test_nc_galaxy_wl_obs_shape_interp_n_vars (dup, 3), ==, 3);
  nc_galaxy_wl_obs_shape_interp_clear (&dup);

  {
    gchar *data;
    gsize size;

    g_assert_true (g_file_get_contents (ref_name, &data, &size, NULL));
    var   = g_variant_ref_sink (g_variant_new_from_data (G_VARIANT_TYPE (NCM_SERIALIZE_OBJECT_TYPE), data, size, TRUE, g_free, data));
    props = g_variant_get_child_value (var, 1);
    name  = g_variant_lookup_value (props, "filename", G_VARIANT_TYPE_STRING);
    len   = g_variant_lookup_value (props, "len", G_VARIANT_TYPE_UINT32);
    g_assert_cmpstr (g_variant_get_string (name, NULL), ==, "tables.gvar");
    g_assert_cmpuint (g_variant_get_uint32 (len), ==, TEST_SHAPE_INTERP_LEN);
    g_assert_null (g_variant_lookup_value (props, "interp", NULL));
    g_variant_unref (len);
    g_variant_unref (name);
    g_variant_unref (props);
    g_variant_unref (var);
  }

  /* Without a file: the absolute name */
  g_object_get (si, "filename", &written, NULL);
  g_assert_cmpstr (written, ==, test->filename);
  g_free (written);

  /* A relative name outside a file function: the base directory */
  rel = nc_galaxy_wl_obs_shape_interp_new_from_file ("tables.gvar", TEST_SHAPE_INTERP_LEN, TEST_SHAPE_INTERP_HASH, test->source);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (rel), ==, base_name);
  nc_galaxy_wl_obs_shape_interp_free (rel);

  /* A change reads the file and keeps the interpolants in memory */
  nc_galaxy_wl_obs_shape_interp_set_data_hash (si, "ffff", NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_filename (si));
  g_assert_cmpuint (_test_nc_galaxy_wl_obs_shape_interp_n_vars (si, 3), ==, 3);
  g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (si, NULL));
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (si), ==, "ffff");

  g_assert_cmpint (g_remove (ref_name), ==, 0);

  nc_galaxy_wl_obs_shape_interp_free (si);
  ncm_serialize_free (ser);
  g_free (base_name);
  g_free (ref_name);
}

/*
 * An object backed by a file that does not exist: its record, data hash, number of entries
 * and name are read and it is serialized without reading the file.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_lazy (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser            = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  gchar *missing               = g_build_filename (test->dir, "missing.gvar", NULL);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new_from_file (missing, TEST_SHAPE_INTERP_LEN, TEST_SHAPE_INTERP_HASH, test->source);
  NcGalaxyWLObsShapeInterp *dup;

  g_assert_true (nc_galaxy_wl_obs_shape_interp_peek_source (si) == test->source);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (si), ==, TEST_SHAPE_INTERP_HASH);
  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (si), ==, TEST_SHAPE_INTERP_LEN);
  g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (si, NULL));

  dup = NC_GALAXY_WL_OBS_SHAPE_INTERP (ncm_serialize_dup_obj (ser, G_OBJECT (si)));
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (dup), ==, missing);
  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (dup), ==, TEST_SHAPE_INTERP_LEN);

  nc_galaxy_wl_obs_shape_interp_free (dup);
  nc_galaxy_wl_obs_shape_interp_free (si);
  ncm_serialize_free (ser);
  g_free (missing);
}

/*
 * Written through create_empty: the records file exists until close and the object is not
 * complete; the last interpolant of a row set twice is written; after close the records
 * file is gone and the object is backed by the file, which another object reads with the
 * same interpolants, record and data hash. An object freed before close removes its records
 * file and writes nothing.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_write (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  gchar *written_name          = g_build_filename (test->dir, "written.gvar", NULL);
  gchar *records_name          = g_strconcat (written_name, ".records", NULL);
  gchar *unclosed_name         = g_build_filename (test->dir, "unclosed.gvar", NULL);
  gchar *unclosed_records      = g_strconcat (unclosed_name, ".records", NULL);
  NcGalaxyShapeInterp *gsi_4   = _test_nc_galaxy_wl_obs_shape_interp_gsi_new (4);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_create_empty (written_name, TEST_SHAPE_INTERP_LEN, NULL);
  NcGalaxyWLObsShapeInterp *reader;
  gchar *reason = NULL;
  guint i;

  g_assert_true (g_file_test (records_name, G_FILE_TEST_EXISTS));
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si), ==, written_name);
  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (si), ==, TEST_SHAPE_INTERP_LEN);
  g_assert_false (nc_galaxy_wl_obs_shape_interp_is_complete (si, &reason));
  g_assert_true (g_str_has_suffix (reason, "written.gvar is being written"));
  g_free (reason);

  /* Row 3 first with another interpolant: the one set last is written */
  nc_galaxy_wl_obs_shape_interp_set_interp (si, 3, gsi_4, NULL);
  _test_nc_galaxy_wl_obs_shape_interp_fill (si);
  nc_galaxy_wl_obs_shape_interp_set_source (si, test->source, NULL);
  nc_galaxy_wl_obs_shape_interp_set_data_hash (si, TEST_SHAPE_INTERP_HASH, NULL);
  nc_galaxy_wl_obs_shape_interp_close (si, NULL);

  g_assert_false (g_file_test (records_name, G_FILE_TEST_EXISTS));
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si), ==, written_name);
  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (si), ==, TEST_SHAPE_INTERP_LEN);
  g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (si, NULL));

  reader = nc_galaxy_wl_obs_shape_interp_new_from_file (written_name, TEST_SHAPE_INTERP_LEN, TEST_SHAPE_INTERP_HASH, NULL);

  for (i = 0; i < TEST_SHAPE_INTERP_LEN; i++)
  {
    g_assert_cmpuint (_test_nc_galaxy_wl_obs_shape_interp_n_vars (si, i), ==, TEST_SHAPE_INTERP_N_VARS (i));
    g_assert_cmpuint (_test_nc_galaxy_wl_obs_shape_interp_n_vars (reader, i), ==, TEST_SHAPE_INTERP_N_VARS (i));
  }

  nc_galaxy_wl_obs_shape_interp_free (reader);

  {
    NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
    GObject *obj      = ncm_serialize_from_binfile (ser, written_name);

    g_assert_true (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (obj));
    g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (NC_GALAXY_WL_OBS_SHAPE_INTERP (obj)), ==, TEST_SHAPE_INTERP_LEN);
    g_assert_true (nc_galaxy_wl_obs_shape_interp_is_complete (NC_GALAXY_WL_OBS_SHAPE_INTERP (obj), NULL));
    g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (NC_GALAXY_WL_OBS_SHAPE_INTERP (obj)), ==, TEST_SHAPE_INTERP_HASH);
    g_assert_true (NC_IS_GALAXY_SHAPE_POP_GAUSS (ncm_obj_dict_str_peek (nc_galaxy_wl_obs_shape_interp_peek_source (NC_GALAXY_WL_OBS_SHAPE_INTERP (obj)), "shape-pop")));
    g_object_unref (obj);
    ncm_serialize_free (ser);
  }

  /* Freed before close: nothing written */
  {
    NcGalaxyWLObsShapeInterp *unclosed = nc_galaxy_wl_obs_shape_interp_create_empty (unclosed_name, TEST_SHAPE_INTERP_LEN, NULL);

    nc_galaxy_wl_obs_shape_interp_set_interp (unclosed, 0, gsi_4, NULL);
    g_assert_true (g_file_test (unclosed_records, G_FILE_TEST_EXISTS));
    nc_galaxy_wl_obs_shape_interp_free (unclosed);
    g_assert_false (g_file_test (unclosed_records, G_FILE_TEST_EXISTS));
    g_assert_false (g_file_test (unclosed_name, G_FILE_TEST_EXISTS));
  }

  g_assert_cmpint (g_remove (written_name), ==, 0);

  nc_galaxy_wl_obs_shape_interp_free (si);
  nc_galaxy_shape_interp_free (gsi_4);
  g_free (unclosed_records);
  g_free (unclosed_name);
  g_free (records_name);
  g_free (written_name);
}

/*
 * Reading fails with an error that names the cause, and the next read tries again: a file of
 * another data hash (DATA_HASH, twice); a file that does not exist (FILE), also through
 * set_data_hash, after which the object is still backed by that file; an empty file, a file
 * of another type of object, a file that refers to another file and a file with another
 * number of entries (FORMAT).
 */
static void
test_nc_galaxy_wl_obs_shape_interp_read_errors (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser   = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  gchar *missing_name = g_build_filename (test->dir, "missing.gvar", NULL);
  gchar *empty_name   = g_build_filename (test->dir, "empty.gvar", NULL);
  gchar *vec_name     = g_build_filename (test->dir, "vector.gvar", NULL);
  gchar *ref_name     = g_build_filename (test->dir, "ref.gvar", NULL);
  NcmVector *v        = ncm_vector_new (1);
  GError *error       = NULL;
  NcGalaxyWLObsShapeInterp *si;

  si = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_LEN, "ffff", NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_DATA_HASH);
  g_assert_true (g_strstr_len (error->message, -1, "holds the interpolants of the data hash " TEST_SHAPE_INTERP_HASH ", not ffff") != NULL);
  g_clear_error (&error);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_DATA_HASH);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_free (si);

  si = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_LEN + 1, TEST_SHAPE_INTERP_HASH, NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT);
  g_assert_true (g_strstr_len (error->message, -1, "tables.gvar holds 4 interpolants in 4 entries, not the interpolants of 5 rows") != NULL);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_free (si);

  si = nc_galaxy_wl_obs_shape_interp_new_from_file (missing_name, TEST_SHAPE_INTERP_LEN, TEST_SHAPE_INTERP_HASH, NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_set_data_hash (si, "ffff", &error);
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE);
  g_assert_true (g_str_has_prefix (error->message, "nc_galaxy_wl_obs_shape_interp_set_data_hash: cannot read "));
  g_clear_error (&error);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si), ==, missing_name);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (si), ==, TEST_SHAPE_INTERP_HASH);
  nc_galaxy_wl_obs_shape_interp_free (si);

  g_assert_true (g_file_set_contents (empty_name, "", 0, NULL));
  si = nc_galaxy_wl_obs_shape_interp_new_from_file (empty_name, TEST_SHAPE_INTERP_LEN, TEST_SHAPE_INTERP_HASH, NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT);
  g_assert_true (g_strstr_len (error->message, -1, "empty.gvar is empty") != NULL);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_free (si);

  ncm_vector_set (v, 0, 1.0);
  ncm_serialize_to_binfile (ser, G_OBJECT (v), vec_name);
  si = nc_galaxy_wl_obs_shape_interp_new_from_file (vec_name, TEST_SHAPE_INTERP_LEN, TEST_SHAPE_INTERP_HASH, NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT);
  g_assert_true (g_strstr_len (error->message, -1, "vector.gvar holds a NcmVector, not a NcGalaxyWLObsShapeInterp") != NULL);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_free (si);

  si = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_LEN, TEST_SHAPE_INTERP_HASH, test->source);
  ncm_serialize_to_binfile (ser, G_OBJECT (si), ref_name);
  nc_galaxy_wl_obs_shape_interp_free (si);
  si = nc_galaxy_wl_obs_shape_interp_new_from_file (ref_name, TEST_SHAPE_INTERP_LEN, TEST_SHAPE_INTERP_HASH, NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT);
  g_assert_true (g_strstr_len (error->message, -1, "ref.gvar refers to the file") != NULL);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_free (si);

  g_assert_cmpint (g_remove (empty_name), ==, 0);
  g_assert_cmpint (g_remove (vec_name), ==, 0);
  g_assert_cmpint (g_remove (ref_name), ==, 0);

  ncm_vector_free (v);
  ncm_serialize_free (ser);
  g_free (ref_name);
  g_free (vec_name);
  g_free (empty_name);
  g_free (missing_name);
}

/*
 * Writing fails with an error that names the cause: an empty file name or a records file
 * that cannot be created (FILE, no object); reading an interpolant while writing, a row
 * that is not below the number of entries, closing without a data hash, after which the
 * object is still being written, and closing an object that is not being written (STATE);
 * records that lack a row (INCOMPLETE) and a records file that ends inside a record
 * (FORMAT), after each of which the object is in memory with every entry empty, and neither
 * its file nor the records file exists.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_write_errors (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  gchar *writing_name      = g_build_filename (test->dir, "writing.gvar", NULL);
  gchar *records_name      = g_strconcat (writing_name, ".records", NULL);
  gchar *no_dir_name       = g_build_filename (test->dir, "no_dir", "writing.gvar", NULL);
  NcGalaxyShapeInterp *gsi = _test_nc_galaxy_wl_obs_shape_interp_gsi_new (2);
  GError *error            = NULL;
  gchar *reason            = NULL;
  NcGalaxyWLObsShapeInterp *si;

  g_assert_null (nc_galaxy_wl_obs_shape_interp_create_empty ("", TEST_SHAPE_INTERP_LEN, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE);
  g_clear_error (&error);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_create_empty (no_dir_name, TEST_SHAPE_INTERP_LEN, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE);
  g_clear_error (&error);

  si = nc_galaxy_wl_obs_shape_interp_create_empty (writing_name, TEST_SHAPE_INTERP_LEN, NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE);
  g_assert_true (g_strstr_len (error->message, -1, "writing.gvar is being written") != NULL);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_set_interp (si, TEST_SHAPE_INTERP_LEN, gsi, &error);
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE);
  g_assert_true (g_strstr_len (error->message, -1, "the row 4 is not below the number of entries, 4") != NULL);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_close (si, &error);
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE);
  g_assert_true (g_strstr_len (error->message, -1, "has no data hash") != NULL);
  g_clear_error (&error);
  g_assert_true (g_file_test (records_name, G_FILE_TEST_EXISTS));

  /* Rows 0, 1 and 3 written, row 0 twice: the close names row 2 */
  nc_galaxy_wl_obs_shape_interp_set_interp (si, 3, gsi, NULL);
  nc_galaxy_wl_obs_shape_interp_set_interp (si, 0, gsi, NULL);
  nc_galaxy_wl_obs_shape_interp_set_interp (si, 1, gsi, NULL);
  nc_galaxy_wl_obs_shape_interp_set_interp (si, 0, gsi, NULL);
  nc_galaxy_wl_obs_shape_interp_set_data_hash (si, TEST_SHAPE_INTERP_HASH, NULL);
  nc_galaxy_wl_obs_shape_interp_close (si, &error);
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_INCOMPLETE);
  g_assert_true (g_strstr_len (error->message, -1, "has no interpolant of row 2, of 4 rows") != NULL);
  g_clear_error (&error);
  g_assert_false (g_file_test (records_name, G_FILE_TEST_EXISTS));
  g_assert_false (g_file_test (writing_name, G_FILE_TEST_EXISTS));
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_filename (si));
  g_assert_cmpuint (nc_galaxy_wl_obs_shape_interp_len (si), ==, TEST_SHAPE_INTERP_LEN);
  g_assert_false (nc_galaxy_wl_obs_shape_interp_is_complete (si, &reason));
  g_assert_cmpstr (reason, ==, "row 0 has no interpolant (0 of 4 rows have one)");
  g_clear_pointer (&reason, g_free);
  nc_galaxy_wl_obs_shape_interp_free (si);

  /* No record at all is incomplete at row 0 */
  si = nc_galaxy_wl_obs_shape_interp_create_empty (writing_name, TEST_SHAPE_INTERP_LEN, NULL);
  nc_galaxy_wl_obs_shape_interp_set_data_hash (si, TEST_SHAPE_INTERP_HASH, NULL);
  nc_galaxy_wl_obs_shape_interp_close (si, &error);
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_INCOMPLETE);
  g_assert_true (g_strstr_len (error->message, -1, "has no interpolant of row 0, of 4 rows") != NULL);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_free (si);

  /* The records file replaced by one that ends inside a record */
  si = nc_galaxy_wl_obs_shape_interp_create_empty (writing_name, TEST_SHAPE_INTERP_LEN, NULL);
  g_assert_true (g_file_set_contents (records_name, "12345", 5, NULL));
  nc_galaxy_wl_obs_shape_interp_set_data_hash (si, TEST_SHAPE_INTERP_HASH, NULL);
  nc_galaxy_wl_obs_shape_interp_close (si, &error);
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT);
  g_assert_true (g_strstr_len (error->message, -1, "ends inside a record") != NULL);
  g_clear_error (&error);
  g_assert_false (g_file_test (records_name, G_FILE_TEST_EXISTS));
  g_assert_false (g_file_test (writing_name, G_FILE_TEST_EXISTS));
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_filename (si));
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, NULL));

  nc_galaxy_wl_obs_shape_interp_close (si, &error);
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE);
  g_assert_true (g_strstr_len (error->message, -1, "the object is not being written") != NULL);
  g_clear_error (&error);

  nc_galaxy_wl_obs_shape_interp_free (si);
  nc_galaxy_shape_interp_free (gsi);
  g_free (no_dir_name);
  g_free (records_name);
  g_free (writing_name);
}

/*
 * Each of these aborts with a message that names the cause, since GObject gives
 * get_property and constructed no error: writing an object backed by a file into a file of
 * another directory; serializing an object being written or an object in memory with an
 * empty entry; constructing an object with both a file and interpolants, with a file and no
 * data hash, or with a number of entries other than the length of its array. The parent
 * removes the records file the subprocess leaves.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_traps (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  GError *error       = NULL;
  gchar *other_dir    = g_dir_make_tmp ("nc_wl_obs_shape_interp_XXXXXX", &error);
  gchar *out          = g_build_filename (other_dir, "ref.gvar", NULL);
  gchar *writing_name = g_build_filename (test->dir, "writing.gvar", NULL);
  gchar *records_name = g_strconcat (writing_name, ".records", NULL);

  g_assert_no_error (error);

  _test_nc_galaxy_wl_obs_shape_interp_trap (test->filename, out, "/nc/galaxy_wl_obs_shape_interp/other_dir/subprocess",
                                            "*the interpolants are in *tables.gvar, which is not in *");
  _test_nc_galaxy_wl_obs_shape_interp_trap (writing_name, NULL, "/nc/galaxy_wl_obs_shape_interp/writing_serialize/subprocess",
                                            "*the file *writing.gvar is being written*");
  g_assert_cmpint (g_remove (records_name), ==, 0);
  _test_nc_galaxy_wl_obs_shape_interp_trap (test->filename, NULL, "/nc/galaxy_wl_obs_shape_interp/incomplete_serialize/subprocess",
                                            "*the interpolants are not complete, row 1 has no interpolant (1 of 2 rows have one); "
                                            "only a complete object is serialized*");
  _test_nc_galaxy_wl_obs_shape_interp_trap (test->filename, NULL, "/nc/galaxy_wl_obs_shape_interp/both/subprocess",
                                            "*an object backed by the file *tables.gvar also holds interpolants*");
  _test_nc_galaxy_wl_obs_shape_interp_trap (test->filename, NULL, "/nc/galaxy_wl_obs_shape_interp/no_hash/subprocess",
                                            "*an object backed by the file *tables.gvar has no data hash*");
  _test_nc_galaxy_wl_obs_shape_interp_trap (test->filename, NULL, "/nc/galaxy_wl_obs_shape_interp/len/subprocess",
                                            "*the object has 3 entries (NcGalaxyWLObsShapeInterp:len) and an array of 1 interpolants*");

  g_assert_cmpint (g_rmdir (other_dir), ==, 0);

  g_free (records_name);
  g_free (writing_name);
  g_free (out);
  g_free (other_dir);
}

static void
test_nc_galaxy_wl_obs_shape_interp_other_dir_subprocess (void)
{
  NcmSerialize *ser            = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new_from_file (g_getenv (TEST_SHAPE_INTERP_FILE_ENV), TEST_SHAPE_INTERP_LEN, TEST_SHAPE_INTERP_HASH, NULL);

  ncm_serialize_to_binfile (ser, G_OBJECT (si), g_getenv (TEST_SHAPE_INTERP_OUT_ENV));
}

static void
test_nc_galaxy_wl_obs_shape_interp_writing_serialize_subprocess (void)
{
  NcmSerialize *ser            = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_create_empty (g_getenv (TEST_SHAPE_INTERP_FILE_ENV), TEST_SHAPE_INTERP_LEN, NULL);

  nc_galaxy_wl_obs_shape_interp_set_data_hash (si, TEST_SHAPE_INTERP_HASH, NULL);
  ncm_serialize_to_variant (ser, G_OBJECT (si));
}

static void
test_nc_galaxy_wl_obs_shape_interp_incomplete_serialize_subprocess (void)
{
  NcmSerialize *ser            = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new (2);

  nc_galaxy_wl_obs_shape_interp_set_interp (si, 0, _test_nc_galaxy_wl_obs_shape_interp_gsi_new (2), NULL);
  ncm_serialize_to_variant (ser, G_OBJECT (si));
}

static void
test_nc_galaxy_wl_obs_shape_interp_both_subprocess (void)
{
  NcmObjArray *interp = ncm_obj_array_new ();

  g_object_new (NC_TYPE_GALAXY_WL_OBS_SHAPE_INTERP,
                "filename", g_getenv (TEST_SHAPE_INTERP_FILE_ENV),
                "data-hash", TEST_SHAPE_INTERP_HASH,
                "interp", interp,
                NULL);
}

static void
test_nc_galaxy_wl_obs_shape_interp_no_hash_subprocess (void)
{
  g_object_new (NC_TYPE_GALAXY_WL_OBS_SHAPE_INTERP, "filename", g_getenv (TEST_SHAPE_INTERP_FILE_ENV), NULL);
}

static void
test_nc_galaxy_wl_obs_shape_interp_len_subprocess (void)
{
  NcmObjArray *interp = ncm_obj_array_new ();

  ncm_obj_array_add (interp, G_OBJECT (_test_nc_galaxy_wl_obs_shape_interp_gsi_new (2)));
  g_object_new (NC_TYPE_GALAXY_WL_OBS_SHAPE_INTERP,
                "len", 3,
                "interp", interp,
                NULL);
}

