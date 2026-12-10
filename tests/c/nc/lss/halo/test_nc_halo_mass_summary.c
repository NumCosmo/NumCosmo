/***************************************************************************
 *            test_nc_halo_mass_summary.c
 *
 *  Wed December 09 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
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

typedef struct _TestNcHaloMassSummary
{
  NcHICosmo *cosmo;
  NcHaloMassFunction *mfp;
  NcGrowthFunc *gf;
  GPtrArray *hms_array;
  gint ntests;
} TestNcHaloMassSummary;

void test_nc_halo_mass_summary_new (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_free (TestNcHaloMassSummary *test, gconstpointer pdata);

void test_nc_halo_mass_summary_concentration_at_own_mass (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_concentration_at_mass_ignores_param (TestNcHaloMassSummary *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add ("/nc/halo_mass_summary/concentration_at_mass/own_mass", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_concentration_at_own_mass,
              &test_nc_halo_mass_summary_free);
  g_test_add ("/nc/halo_mass_summary/concentration_at_mass/ignores_param", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_concentration_at_mass_ignores_param,
              &test_nc_halo_mass_summary_free);

  g_test_run ();
}

void
test_nc_halo_mass_summary_new (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  NcHIReion *reion                    = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim *prim                      = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo                    = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, prim, NULL));
  NcDistance *dist                    = nc_distance_new (3.0);
  NcTransferFunc *tf                  = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml                  = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));
  NcmPowspecFilter *psf               = ncm_powspec_filter_new (NCM_POWSPEC (ps_ml), NCM_POWSPEC_FILTER_TYPE_TOPHAT);
  NcMultiplicityFunc *mulf            = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_CRITICAL, 200.0));
  const NcHaloMassSummaryMassDef mdef = NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL;

  test->cosmo     = cosmo;
  test->mfp       = nc_halo_mass_function_new (dist, psf, mulf);
  test->gf        = nc_growth_func_new ();
  test->hms_array = g_ptr_array_new_with_free_func ((GDestroyNotify) nc_halo_mass_summary_free);
  test->ntests    = 100;

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "Omegak", 0.0, NULL);

  g_ptr_array_add (test->hms_array, nc_halo_cm_param_new (mdef, 200.0));
  g_ptr_array_add (test->hms_array, nc_halo_cm_klypin11_new (mdef, 200.0));
  g_ptr_array_add (test->hms_array, nc_halo_cm_dutton14_new (mdef, 200.0));
  g_ptr_array_add (test->hms_array, nc_halo_cm_duffy08_new (mdef, 200.0));
  g_ptr_array_add (test->hms_array, nc_halo_cm_prada12_new (mdef, 200.0, test->mfp));
  g_ptr_array_add (test->hms_array, nc_halo_cm_bhattacharya13_new (mdef, 200.0, test->mfp, test->gf));
  g_ptr_array_add (test->hms_array, nc_halo_cm_diemer15_new (mdef, 200.0, test->mfp));

  ncm_model_free (NCM_MODEL (reion));
  ncm_model_free (NCM_MODEL (prim));
  nc_distance_free (dist);
  nc_transfer_func_free (tf);
  nc_powspec_ml_free (ps_ml);
  ncm_powspec_filter_free (psf);
  nc_multiplicity_func_free (mulf);
}

void
test_nc_halo_mass_summary_free (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  g_ptr_array_unref (test->hms_array);
  NCM_TEST_FREE (nc_growth_func_free, test->gf);
  NCM_TEST_FREE (nc_halo_mass_function_free, test->mfp);
  NCM_TEST_FREE (nc_hicosmo_free, test->cosmo);
}

void
test_nc_halo_mass_summary_concentration_at_own_mass (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  guint j;

  for (j = 0; j < test->hms_array->len; j++)
  {
    NcHaloMassSummary *hms = g_ptr_array_index (test->hms_array, j);
    gint i;

    for (i = 0; i < test->ntests; i++)
    {
      const gdouble log10M = g_test_rand_double_range (12.0, 15.5);
      const gdouble z      = g_test_rand_double_range (0.0, 2.0);
      gdouble c, c_at_M;

      ncm_model_param_set_by_name (NCM_MODEL (hms), "log10MDelta", log10M, NULL);

      c      = nc_halo_mass_summary_concentration (hms, test->cosmo, z);
      c_at_M = nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, nc_halo_mass_summary_mass (hms), z);

      g_assert_true (gsl_finite (c));
      g_assert_cmpfloat (c, >, 0.0);
      g_assert_cmpfloat (c, ==, c_at_M);
    }
  }
}

void
test_nc_halo_mass_summary_concentration_at_mass_ignores_param (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  guint j;

  for (j = 0; j < test->hms_array->len; j++)
  {
    NcHaloMassSummary *hms = g_ptr_array_index (test->hms_array, j);
    gint i;

    for (i = 0; i < test->ntests; i++)
    {
      const gdouble M = exp10 (g_test_rand_double_range (12.0, 15.5));
      const gdouble z = g_test_rand_double_range (0.0, 2.0);
      gdouble c1, c2;

      ncm_model_param_set_by_name (NCM_MODEL (hms), "log10MDelta", 13.0, NULL);
      c1 = nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, M, z);

      ncm_model_param_set_by_name (NCM_MODEL (hms), "log10MDelta", 14.5, NULL);
      c2 = nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, M, z);

      g_assert_cmpfloat (c1, ==, c2);
    }
  }
}

