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

typedef struct _TestNcGalaxyWLObsShapeInterp
{
  NcGalaxyWLObsShapeInterp *si;
  NcmObjDictStr *source;
  gchar *dir;
  gchar *filename;
} TestNcGalaxyWLObsShapeInterp;

static void _test_nc_galaxy_wl_obs_shape_interp_trap (const gchar *filename, const gchar *out, const gchar *subprocess, const gchar *pattern);

static void test_nc_galaxy_wl_obs_shape_interp_new (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_free (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);

static void test_nc_galaxy_wl_obs_shape_interp_memory (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_file (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_lazy (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_write (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_read_errors (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_write_errors (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_traps (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_add_outer (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_add_outer_guards (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata);
static void test_nc_galaxy_wl_obs_shape_interp_other_dir_subprocess (void);
static void test_nc_galaxy_wl_obs_shape_interp_both_subprocess (void);
static void test_nc_galaxy_wl_obs_shape_interp_no_hash_subprocess (void);
static void test_nc_galaxy_wl_obs_shape_interp_writing_serialize_subprocess (void);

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
  g_test_add ("/nc/galaxy_wl_obs_shape_interp/add_outer", TestNcGalaxyWLObsShapeInterp, NULL,
              &test_nc_galaxy_wl_obs_shape_interp_new,
              &test_nc_galaxy_wl_obs_shape_interp_add_outer,
              &test_nc_galaxy_wl_obs_shape_interp_free);
  g_test_add ("/nc/galaxy_wl_obs_shape_interp/add_outer/guards", TestNcGalaxyWLObsShapeInterp, NULL,
              &test_nc_galaxy_wl_obs_shape_interp_new,
              &test_nc_galaxy_wl_obs_shape_interp_add_outer_guards,
              &test_nc_galaxy_wl_obs_shape_interp_free);
  g_test_add_func ("/nc/galaxy_wl_obs_shape_interp/other_dir/subprocess", &test_nc_galaxy_wl_obs_shape_interp_other_dir_subprocess);
  g_test_add_func ("/nc/galaxy_wl_obs_shape_interp/both/subprocess", &test_nc_galaxy_wl_obs_shape_interp_both_subprocess);
  g_test_add_func ("/nc/galaxy_wl_obs_shape_interp/no_hash/subprocess", &test_nc_galaxy_wl_obs_shape_interp_no_hash_subprocess);
  g_test_add_func ("/nc/galaxy_wl_obs_shape_interp/writing_serialize/subprocess", &test_nc_galaxy_wl_obs_shape_interp_writing_serialize_subprocess);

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

/*
 * An object in memory with interpolants of rows 0 and 3, a record and the data hash
 * TEST_SHAPE_INTERP_HASH, written to test->filename in a new directory.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_new (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser          = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyShapePopGauss *pop = nc_galaxy_shape_pop_gauss_new ();
  NcmSpectralTensor *spp_0   = ncm_spectral_tensor_new (2);
  NcmSpectralTensor *spp_3   = ncm_spectral_tensor_new (3);
  GError *error              = NULL;

  test->dir = g_dir_make_tmp ("nc_wl_obs_shape_interp_XXXXXX", &error);
  g_assert_no_error (error);
  test->filename = g_build_filename (test->dir, "tables.gvar", NULL);

  test->source = ncm_obj_dict_str_new ();
  ncm_obj_dict_str_add (test->source, "shape-pop", G_OBJECT (pop));

  test->si = nc_galaxy_wl_obs_shape_interp_new ();
  nc_galaxy_wl_obs_shape_interp_set_interp (test->si, 0, spp_0, NULL);
  nc_galaxy_wl_obs_shape_interp_set_interp (test->si, 3, spp_3, NULL);
  nc_galaxy_wl_obs_shape_interp_set_source (test->si, test->source, NULL);
  nc_galaxy_wl_obs_shape_interp_set_data_hash (test->si, TEST_SHAPE_INTERP_HASH, NULL);

  ncm_serialize_to_binfile (ser, G_OBJECT (test->si), test->filename);

  nc_galaxy_shape_pop_gauss_free (pop);
  ncm_spectral_tensor_free (spp_0);
  ncm_spectral_tensor_free (spp_3);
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
 * In memory: the interpolants, the record and the data hash; no file; a copy made through
 * a variant holds the same; nc_galaxy_wl_obs_shape_interp_ref() and
 * nc_galaxy_wl_obs_shape_interp_clear() manage the reference count.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_memory (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObsShapeInterp *dup, *ref;

  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_filename (test->si));
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (test->si, 3, NULL)), ==, 3);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (test->si, 1, NULL));
  g_assert_true (nc_galaxy_wl_obs_shape_interp_peek_source (test->si) == test->source);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (test->si), ==, TEST_SHAPE_INTERP_HASH);

  dup = NC_GALAXY_WL_OBS_SHAPE_INTERP (ncm_serialize_dup_obj (ser, G_OBJECT (test->si)));
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_filename (dup));
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (dup, 3, NULL)), ==, 3);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (dup), ==, TEST_SHAPE_INTERP_HASH);
  g_assert_true (NC_IS_GALAXY_SHAPE_POP_GAUSS (ncm_obj_dict_str_peek (nc_galaxy_wl_obs_shape_interp_peek_source (dup), "shape-pop")));

  ref = nc_galaxy_wl_obs_shape_interp_ref (dup);
  nc_galaxy_wl_obs_shape_interp_free (dup);
  nc_galaxy_wl_obs_shape_interp_clear (&ref);
  g_assert_null (ref);

  ncm_serialize_free (ser);
}

/*
 * Backed by the file of the fixture: the name is absolute; the interpolants are read at the
 * first use; written into a file of the same directory the object carries the bare name and
 * reads back from there; written without a file it carries the absolute name; a relative
 * name given outside a file function resolves against the base directory; a change of the
 * data hash reads the file and keeps the interpolants in memory.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_file (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser             = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObsShapeInterp *si  = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_HASH, test->source);
  gchar *ref_name               = g_build_filename (test->dir, "ref.gvar", NULL);
  gchar *base_name              = g_build_filename (ncm_serialize_context_peek_dir (ncm_serialize_context_peek_current ()), "tables.gvar", NULL);
  NcGalaxyWLObsShapeInterp *dup = NULL;
  NcGalaxyWLObsShapeInterp *rel;
  GVariant *var, *props, *name;
  gchar *written;

  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si), ==, test->filename);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, NULL)), ==, 2);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 1, NULL));

  /* Same directory: the bare name, and the copy reads from there */
  ncm_serialize_to_binfile (ser, G_OBJECT (si), ref_name);
  ncm_serialize_reset (ser, TRUE);
  dup = NC_GALAXY_WL_OBS_SHAPE_INTERP (ncm_serialize_from_binfile (ser, ref_name));
  ncm_serialize_reset (ser, TRUE);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (dup), ==, test->filename);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (dup, 3, NULL)), ==, 3);
  nc_galaxy_wl_obs_shape_interp_clear (&dup);

  {
    gchar *data;
    gsize len;

    g_assert_true (g_file_get_contents (ref_name, &data, &len, NULL));
    var   = g_variant_ref_sink (g_variant_new_from_data (G_VARIANT_TYPE (NCM_SERIALIZE_OBJECT_TYPE), data, len, TRUE, g_free, data));
    props = g_variant_get_child_value (var, 1);
    name  = g_variant_lookup_value (props, "filename", G_VARIANT_TYPE_STRING);
    g_assert_cmpstr (g_variant_get_string (name, NULL), ==, "tables.gvar");
    g_assert_null (g_variant_lookup_value (props, "interp", NULL));
    g_variant_unref (name);
    g_variant_unref (props);
    g_variant_unref (var);
  }

  /* Without a file: the absolute name */
  g_object_get (si, "filename", &written, NULL);
  g_assert_cmpstr (written, ==, test->filename);
  g_free (written);

  /* A relative name outside a file function: the base directory */
  rel = nc_galaxy_wl_obs_shape_interp_new_from_file ("tables.gvar", TEST_SHAPE_INTERP_HASH, test->source);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (rel), ==, base_name);
  nc_galaxy_wl_obs_shape_interp_free (rel);

  /* A change reads the file and keeps the interpolants in memory */
  nc_galaxy_wl_obs_shape_interp_set_data_hash (si, "ffff", NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_filename (si));
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 3, NULL)), ==, 3);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (si), ==, "ffff");

  g_assert_cmpint (g_remove (ref_name), ==, 0);

  nc_galaxy_wl_obs_shape_interp_free (si);
  ncm_serialize_free (ser);
  g_free (base_name);
  g_free (ref_name);
}

/*
 * An object backed by a file that does not exist: its record, data hash and name are read
 * and it is serialized without reading the file.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_lazy (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser            = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  gchar *missing               = g_build_filename (test->dir, "missing.gvar", NULL);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new_from_file (missing, TEST_SHAPE_INTERP_HASH, test->source);
  NcGalaxyWLObsShapeInterp *dup;

  g_assert_true (nc_galaxy_wl_obs_shape_interp_peek_source (si) == test->source);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (si), ==, TEST_SHAPE_INTERP_HASH);

  dup = NC_GALAXY_WL_OBS_SHAPE_INTERP (ncm_serialize_dup_obj (ser, G_OBJECT (si)));
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (dup), ==, missing);

  nc_galaxy_wl_obs_shape_interp_free (dup);
  nc_galaxy_wl_obs_shape_interp_free (si);
  ncm_serialize_free (ser);
  g_free (missing);
}

/*
 * Written through create_empty: the records file exists until close; the last interpolant
 * of a row set twice is written; after close the records file is gone and the object is
 * backed by the file, which another object reads with the same interpolants, record and
 * data hash. An object freed before close removes its records file and writes nothing.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_write (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  gchar *written_name          = g_build_filename (test->dir, "written.gvar", NULL);
  gchar *records_name          = g_strconcat (written_name, ".records", NULL);
  gchar *unclosed_name         = g_build_filename (test->dir, "unclosed.gvar", NULL);
  gchar *unclosed_records      = g_strconcat (unclosed_name, ".records", NULL);
  NcmSpectralTensor *spp_1     = ncm_spectral_tensor_new (1);
  NcmSpectralTensor *spp_2     = ncm_spectral_tensor_new (2);
  NcmSpectralTensor *spp_3     = ncm_spectral_tensor_new (3);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_create_empty (written_name, NULL);
  NcGalaxyWLObsShapeInterp *reader;

  g_assert_true (g_file_test (records_name, G_FILE_TEST_EXISTS));
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si), ==, written_name);

  nc_galaxy_wl_obs_shape_interp_set_interp (si, 3, spp_1, NULL);
  nc_galaxy_wl_obs_shape_interp_set_interp (si, 0, spp_2, NULL);
  nc_galaxy_wl_obs_shape_interp_set_interp (si, 3, spp_3, NULL);
  nc_galaxy_wl_obs_shape_interp_set_source (si, test->source, NULL);
  nc_galaxy_wl_obs_shape_interp_set_data_hash (si, TEST_SHAPE_INTERP_HASH, NULL);
  nc_galaxy_wl_obs_shape_interp_close (si, NULL);

  g_assert_false (g_file_test (records_name, G_FILE_TEST_EXISTS));
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si), ==, written_name);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 3, NULL)), ==, 3);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, NULL)), ==, 2);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 1, NULL));

  reader = nc_galaxy_wl_obs_shape_interp_new_from_file (written_name, TEST_SHAPE_INTERP_HASH, NULL);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (reader, 3, NULL)), ==, 3);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (reader, 0, NULL)), ==, 2);
  nc_galaxy_wl_obs_shape_interp_free (reader);

  {
    NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
    GObject *obj      = ncm_serialize_from_binfile (ser, written_name);

    g_assert_true (NC_IS_GALAXY_WL_OBS_SHAPE_INTERP (obj));
    g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_data_hash (NC_GALAXY_WL_OBS_SHAPE_INTERP (obj)), ==, TEST_SHAPE_INTERP_HASH);
    g_assert_true (NC_IS_GALAXY_SHAPE_POP_GAUSS (ncm_obj_dict_str_peek (nc_galaxy_wl_obs_shape_interp_peek_source (NC_GALAXY_WL_OBS_SHAPE_INTERP (obj)), "shape-pop")));
    g_object_unref (obj);
    ncm_serialize_free (ser);
  }

  /* Freed before close: nothing written */
  {
    NcGalaxyWLObsShapeInterp *unclosed = nc_galaxy_wl_obs_shape_interp_create_empty (unclosed_name, NULL);

    nc_galaxy_wl_obs_shape_interp_set_interp (unclosed, 0, spp_1, NULL);
    g_assert_true (g_file_test (unclosed_records, G_FILE_TEST_EXISTS));
    nc_galaxy_wl_obs_shape_interp_free (unclosed);
    g_assert_false (g_file_test (unclosed_records, G_FILE_TEST_EXISTS));
    g_assert_false (g_file_test (unclosed_name, G_FILE_TEST_EXISTS));
  }

  g_assert_cmpint (g_remove (written_name), ==, 0);

  nc_galaxy_wl_obs_shape_interp_free (si);
  ncm_spectral_tensor_free (spp_1);
  ncm_spectral_tensor_free (spp_2);
  ncm_spectral_tensor_free (spp_3);
  g_free (unclosed_records);
  g_free (unclosed_name);
  g_free (records_name);
  g_free (written_name);
}

/*
 * Reading fails with an error that names the cause, and the next read tries again: a file of
 * another data hash (DATA_HASH, twice); a file that does not exist (FILE), also through
 * set_data_hash, after which the object is still backed by that file; an empty file, a file
 * of another type of object and a file that refers to another file (FORMAT).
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

  si = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, "ffff", NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_DATA_HASH);
  g_assert_true (g_strstr_len (error->message, -1, "holds the interpolants of the data hash " TEST_SHAPE_INTERP_HASH ", not ffff") != NULL);
  g_clear_error (&error);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_DATA_HASH);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_free (si);

  si = nc_galaxy_wl_obs_shape_interp_new_from_file (missing_name, TEST_SHAPE_INTERP_HASH, NULL);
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
  si = nc_galaxy_wl_obs_shape_interp_new_from_file (empty_name, TEST_SHAPE_INTERP_HASH, NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT);
  g_assert_true (g_strstr_len (error->message, -1, "empty.gvar is empty") != NULL);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_free (si);

  ncm_vector_set (v, 0, 1.0);
  ncm_serialize_to_binfile (ser, G_OBJECT (v), vec_name);
  si = nc_galaxy_wl_obs_shape_interp_new_from_file (vec_name, TEST_SHAPE_INTERP_HASH, NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FORMAT);
  g_assert_true (g_strstr_len (error->message, -1, "vector.gvar holds a NcmVector, not a NcGalaxyWLObsShapeInterp") != NULL);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_free (si);

  si = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_HASH, test->source);
  ncm_serialize_to_binfile (ser, G_OBJECT (si), ref_name);
  nc_galaxy_wl_obs_shape_interp_free (si);
  si = nc_galaxy_wl_obs_shape_interp_new_from_file (ref_name, TEST_SHAPE_INTERP_HASH, NULL);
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
 * that cannot be created (FILE, no object); reading an interpolant while writing, closing
 * without a data hash, after which the object is still being written, and closing an object
 * that is not being written (STATE); a records file that ends inside a record (FORMAT),
 * after which the object holds no interpolants and no file, and the records file is gone.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_write_errors (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  gchar *writing_name = g_build_filename (test->dir, "writing.gvar", NULL);
  gchar *records_name = g_strconcat (writing_name, ".records", NULL);
  gchar *no_dir_name  = g_build_filename (test->dir, "no_dir", "writing.gvar", NULL);
  GError *error       = NULL;
  NcGalaxyWLObsShapeInterp *si;

  g_assert_null (nc_galaxy_wl_obs_shape_interp_create_empty ("", &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE);
  g_clear_error (&error);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_create_empty (no_dir_name, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_FILE);
  g_clear_error (&error);

  si = nc_galaxy_wl_obs_shape_interp_create_empty (writing_name, NULL);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp (si, 0, &error));
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE);
  g_assert_true (g_strstr_len (error->message, -1, "writing.gvar is being written") != NULL);
  g_clear_error (&error);
  nc_galaxy_wl_obs_shape_interp_close (si, &error);
  g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_STATE);
  g_assert_true (g_strstr_len (error->message, -1, "has no data hash") != NULL);
  g_clear_error (&error);
  g_assert_true (g_file_test (records_name, G_FILE_TEST_EXISTS));

  /* The records file replaced by one that ends inside a record */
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
  g_free (no_dir_name);
  g_free (records_name);
  g_free (writing_name);
}

/*
 * Each of these aborts with a message that names the cause, since GObject gives
 * get_property and constructed no error: writing an object backed by a file into a file of
 * another directory; serializing an object being written; constructing an object with both
 * a file and interpolants, or with a file and no data hash. The parent removes the records
 * file the subprocess leaves.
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
  _test_nc_galaxy_wl_obs_shape_interp_trap (test->filename, NULL, "/nc/galaxy_wl_obs_shape_interp/both/subprocess",
                                            "*an object backed by the file *tables.gvar also holds interpolants*");
  _test_nc_galaxy_wl_obs_shape_interp_trap (test->filename, NULL, "/nc/galaxy_wl_obs_shape_interp/no_hash/subprocess",
                                            "*an object backed by the file *tables.gvar has no data hash*");

  g_assert_cmpint (g_rmdir (other_dir), ==, 0);

  g_free (records_name);
  g_free (writing_name);
  g_free (out);
  g_free (other_dir);
}

typedef struct _TestAddOuter
{
  NcGalaxyWLObsShapeInterp *si;
  guint row;
  NcmSpectralTensor *st;
} TestAddOuter;

static gpointer
_test_add_outer_thread (gpointer user_data)
{
  TestAddOuter *a = user_data;
  GArray *rows    = g_array_new (FALSE, FALSE, sizeof (guint));
  GPtrArray *sts  = g_ptr_array_new ();
  GError *error   = NULL;

  g_array_append_val (rows, a->row);
  g_ptr_array_add (sts, a->st);
  nc_galaxy_wl_obs_shape_interp_add_interp_outer (a->si, rows, sts, &error);
  g_assert_no_error (error);

  g_array_unref (rows);
  g_ptr_array_unref (sts);

  return NULL;
}

/*
 * nc_galaxy_wl_obs_shape_interp_add_interp_outer(): two objects backed by the file of the
 * fixture, neither of which read it, add the outer interpolant of row 0 and of row 3 at the
 * same time, from two threads; the file then holds both and the interpolants, the objects
 * stay backed by it and no temporary file is left. An object that read the file gets the
 * new outer interpolant in memory too, and an object in memory just holds it.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_add_outer (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSpectralTensor *st_a        = ncm_spectral_tensor_new (2);
  NcmSpectralTensor *st_b        = ncm_spectral_tensor_new (3);
  NcmSpectralTensor *st_c        = ncm_spectral_tensor_new (1);
  NcGalaxyWLObsShapeInterp *si_a = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_HASH, test->source);
  NcGalaxyWLObsShapeInterp *si_b = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_HASH, test->source);
  NcGalaxyWLObsShapeInterp *si_c;
  TestAddOuter a = {si_a, 0, st_a};
  TestAddOuter b = {si_b, 3, st_b};
  GThread *th_a  = g_thread_new ("add_outer_a", &_test_add_outer_thread, &a);
  GThread *th_b  = g_thread_new ("add_outer_b", &_test_add_outer_thread, &b);
  GError *error  = NULL;
  GDir *dir;
  const gchar *entry;
  guint n_entries = 0;

  g_thread_join (th_a);
  g_thread_join (th_b);

  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si_a), ==, test->filename);
  g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si_b), ==, test->filename);

  si_c = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_HASH, test->source);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp_outer (si_c, 0, NULL)), ==, 2);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp_outer (si_c, 3, NULL)), ==, 3);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (si_c, 0, NULL)), ==, 2);
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (si_c, 3, NULL)), ==, 3);
  g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_interp_outer (si_c, 1, NULL));

  /* si_c read the file: a new outer interpolant of row 0 replaces the one in memory */
  {
    GArray *rows   = g_array_new (FALSE, FALSE, sizeof (guint));
    GPtrArray *sts = g_ptr_array_new ();
    const guint r0 = 0;

    g_array_append_val (rows, r0);
    g_ptr_array_add (sts, st_c);
    nc_galaxy_wl_obs_shape_interp_add_interp_outer (si_c, rows, sts, &error);
    g_assert_no_error (error);
    g_assert_true (nc_galaxy_wl_obs_shape_interp_peek_interp_outer (si_c, 0, NULL) == st_c);
    g_assert_cmpstr (nc_galaxy_wl_obs_shape_interp_peek_filename (si_c), ==, test->filename);

    /* In memory */
    nc_galaxy_wl_obs_shape_interp_add_interp_outer (test->si, rows, sts, &error);
    g_assert_no_error (error);
    g_assert_true (nc_galaxy_wl_obs_shape_interp_peek_interp_outer (test->si, 0, NULL) == st_c);
    g_assert_null (nc_galaxy_wl_obs_shape_interp_peek_filename (test->si));

    g_array_unref (rows);
    g_ptr_array_unref (sts);
  }

  /* Only the file of the fixture in the directory */
  dir = g_dir_open (test->dir, 0, &error);
  g_assert_no_error (error);

  while ((entry = g_dir_read_name (dir)) != NULL)
  {
    g_assert_cmpstr (entry, ==, "tables.gvar");
    n_entries++;
  }

  g_assert_cmpuint (n_entries, ==, 1);
  g_dir_close (dir);

  nc_galaxy_wl_obs_shape_interp_free (si_a);
  nc_galaxy_wl_obs_shape_interp_free (si_b);
  nc_galaxy_wl_obs_shape_interp_free (si_c);
  ncm_spectral_tensor_free (st_a);
  ncm_spectral_tensor_free (st_b);
  ncm_spectral_tensor_free (st_c);
}

/* A tensor of two variables whose first one spans [v_lo, 0] */
static NcmSpectralTensor *
_test_outer_tensor (const gdouble v_lo)
{
  NcmSpectralTensor *st = ncm_spectral_tensor_new (2);
  const gdouble lower[] = {v_lo, 0.0};
  const gdouble upper[] = {0.0, M_PI};

  ncm_spectral_tensor_set_domain (st, 2, lower, 2, upper);

  return st;
}

/* Adds the outer interpolant st of row to si */
static void
_test_add_one (NcGalaxyWLObsShapeInterp *si, const guint row, NcmSpectralTensor *st, GError **error)
{
  GArray *rows   = g_array_new (FALSE, FALSE, sizeof (guint));
  GPtrArray *sts = g_ptr_array_new ();

  g_array_append_val (rows, row);
  g_ptr_array_add (sts, st);
  nc_galaxy_wl_obs_shape_interp_add_interp_outer (si, rows, sts, error);
  g_array_unref (rows);
  g_ptr_array_unref (sts);
}

/*
 * The guards of nc_galaxy_wl_obs_shape_interp_add_interp_outer() on a file: a narrower outer
 * interpolant of a row never replaces a wider one in the file, a wider one does; and an object
 * that read the file before it was written again by another build (another record, the same
 * rows) fails with NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_SOURCE and leaves the file as it is.
 */
static void
test_nc_galaxy_wl_obs_shape_interp_add_outer_guards (TestNcGalaxyWLObsShapeInterp *test, gconstpointer pdata)
{
  NcmSerialize *ser              = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcmSpectralTensor *st_wide     = _test_outer_tensor (-5.0);
  NcmSpectralTensor *st_narrow   = _test_outer_tensor (-2.0);
  NcmSpectralTensor *st_wider    = _test_outer_tensor (-8.0);
  NcGalaxyWLObsShapeInterp *si_a = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_HASH, test->source);
  NcGalaxyWLObsShapeInterp *si_b = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_HASH, test->source);
  NcGalaxyWLObsShapeInterp *si_c;
  GError *error = NULL;
  gdouble lo, hi;

  /* Wide then narrow: the file keeps the wide one, and so does si_b, which had read the file */
  g_assert_cmpuint (ncm_spectral_tensor_get_n_vars (nc_galaxy_wl_obs_shape_interp_peek_interp (si_b, 0, NULL)), ==, 2);
  _test_add_one (si_a, 0, st_wide, &error);
  g_assert_no_error (error);
  _test_add_one (si_b, 0, st_narrow, &error);
  g_assert_no_error (error);
  ncm_spectral_tensor_get_range (nc_galaxy_wl_obs_shape_interp_peek_interp_outer (si_b, 0, NULL), 0, &lo, &hi);
  g_assert_cmpfloat (lo, ==, -5.0);

  si_c = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_HASH, test->source);
  ncm_spectral_tensor_get_range (nc_galaxy_wl_obs_shape_interp_peek_interp_outer (si_c, 0, NULL), 0, &lo, &hi);
  g_assert_cmpfloat (lo, ==, -5.0);
  nc_galaxy_wl_obs_shape_interp_free (si_c);

  /* A wider one replaces it */
  _test_add_one (si_b, 0, st_wider, &error);
  g_assert_no_error (error);
  si_c = nc_galaxy_wl_obs_shape_interp_new_from_file (test->filename, TEST_SHAPE_INTERP_HASH, test->source);
  ncm_spectral_tensor_get_range (nc_galaxy_wl_obs_shape_interp_peek_interp_outer (si_c, 0, NULL), 0, &lo, &hi);
  g_assert_cmpfloat (lo, ==, -8.0);
  nc_galaxy_wl_obs_shape_interp_free (si_c);

  /* The file written again by another build: the same rows and data hash, another record */
  {
    NcmObjDictStr *other_source = ncm_obj_dict_str_new ();
    NcGalaxyShapePopGauss *pop  = nc_galaxy_shape_pop_gauss_new ();
    NcGalaxyWLObsShapeInterp *rebuilt;
    gchar *before, *after;
    gsize len_before, len_after;

    ncm_model_param_set (NCM_MODEL (pop), NC_GALAXY_SHAPE_POP_GAUSS_SIGMA, 0.123);
    ncm_obj_dict_str_add (other_source, "shape-pop", G_OBJECT (pop));

    rebuilt = nc_galaxy_wl_obs_shape_interp_new ();
    nc_galaxy_wl_obs_shape_interp_set_interp (rebuilt, 0, nc_galaxy_wl_obs_shape_interp_peek_interp (si_b, 0, NULL), NULL);
    nc_galaxy_wl_obs_shape_interp_set_source (rebuilt, other_source, NULL);
    nc_galaxy_wl_obs_shape_interp_set_data_hash (rebuilt, TEST_SHAPE_INTERP_HASH, NULL);
    ncm_serialize_to_binfile (ser, G_OBJECT (rebuilt), test->filename);
    ncm_serialize_reset (ser, TRUE);

    g_assert_true (g_file_get_contents (test->filename, &before, &len_before, NULL));
    _test_add_one (si_a, 3, st_wide, &error);
    g_assert_error (error, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR, NC_GALAXY_WL_OBS_SHAPE_INTERP_ERROR_SOURCE);
    g_clear_error (&error);
    g_assert_true (g_file_get_contents (test->filename, &after, &len_after, NULL));
    g_assert_cmpuint (len_before, ==, len_after);
    g_assert_cmpint (memcmp (before, after, len_before), ==, 0);

    g_free (before);
    g_free (after);
    nc_galaxy_wl_obs_shape_interp_free (rebuilt);
    nc_galaxy_shape_pop_gauss_free (pop);
    ncm_obj_dict_str_unref (other_source);
  }

  nc_galaxy_wl_obs_shape_interp_free (si_a);
  nc_galaxy_wl_obs_shape_interp_free (si_b);
  ncm_spectral_tensor_free (st_wide);
  ncm_spectral_tensor_free (st_narrow);
  ncm_spectral_tensor_free (st_wider);
  ncm_serialize_free (ser);
}

static void
test_nc_galaxy_wl_obs_shape_interp_other_dir_subprocess (void)
{
  NcmSerialize *ser            = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_new_from_file (g_getenv (TEST_SHAPE_INTERP_FILE_ENV), TEST_SHAPE_INTERP_HASH, NULL);

  ncm_serialize_to_binfile (ser, G_OBJECT (si), g_getenv (TEST_SHAPE_INTERP_OUT_ENV));
}

static void
test_nc_galaxy_wl_obs_shape_interp_writing_serialize_subprocess (void)
{
  NcmSerialize *ser            = ncm_serialize_new (NCM_SERIALIZE_OPT_NONE);
  NcGalaxyWLObsShapeInterp *si = nc_galaxy_wl_obs_shape_interp_create_empty (g_getenv (TEST_SHAPE_INTERP_FILE_ENV), NULL);

  nc_galaxy_wl_obs_shape_interp_set_data_hash (si, TEST_SHAPE_INTERP_HASH, NULL);
  ncm_serialize_to_variant (ser, G_OBJECT (si));
}

static void
test_nc_galaxy_wl_obs_shape_interp_both_subprocess (void)
{
  NcmObjDictInt *interp = ncm_obj_dict_int_new ();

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

