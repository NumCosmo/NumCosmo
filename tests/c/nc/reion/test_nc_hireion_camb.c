/***************************************************************************
 *            test_nc_hireion_camb.c
 *
 *  Tue December 08 21:00:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_nc_hireion_camb.c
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
#include <gsl/gsl_integration.h>

typedef struct _TestNcHIReionCamb
{
  NcHIReion *reion;
  NcHICosmo *cosmo;
} TestNcHIReionCamb;

void test_nc_hireion_camb_new (TestNcHIReionCamb *test, gconstpointer pdata);
void test_nc_hireion_camb_free (TestNcHIReionCamb *test, gconstpointer pdata);

void test_nc_hireion_camb_tau (TestNcHIReionCamb *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_add ("/nc/hireion/camb/tau", TestNcHIReionCamb, NULL,
              &test_nc_hireion_camb_new,
              &test_nc_hireion_camb_tau,
              &test_nc_hireion_camb_free);

  g_test_run ();
}

/* Integrand of the reionization optical depth in lambda, without the recombination X_e. */
static gdouble
_test_nc_hireion_camb_dtau_dlambda (gdouble lambda, gpointer data)
{
  TestNcHIReionCamb *test = (TestNcHIReionCamb *) data;

  return nc_hireion_get_Xe (test->reion, test->cosmo, lambda, 0.0) * nc_recomb_dtau_dlambda_Xe (test->cosmo, lambda);
}

void
test_nc_hireion_camb_new (TestNcHIReionCamb *test, gconstpointer pdata)
{
  NcHIReion *reion = NC_HIREION (nc_hireion_camb_new ());
  NcHIPrim *prim   = NC_HIPRIM (nc_hiprim_power_law_new ());
  NcHICosmo *cosmo = NC_HICOSMO (nc_hicosmo_de_xcdm_new_full (reion, prim, NULL));

  g_assert_true (NC_IS_HIREION_CAMB (reion));

  test->reion = reion;
  test->cosmo = cosmo;

  nc_hiprim_free (prim);
}

void
test_nc_hireion_camb_free (TestNcHIReionCamb *test, gconstpointer pdata)
{
  nc_hireion_free (test->reion);
  NCM_TEST_FREE (nc_hicosmo_free, test->cosmo);
}

void
test_nc_hireion_camb_tau (TestNcHIReionCamb *test, gconstpointer pdata)
{
  gsl_integration_workspace *ws = gsl_integration_workspace_alloc (1000);
  const gdouble z_re_a[]        = {13.0, 7.67, 7.67};
  const gdouble delta_a[]       = {0.5, 0.5, 0.05};
  gsl_function F;
  guint i;

  F.function = &_test_nc_hireion_camb_dtau_dlambda;
  F.params   = test;

  /*
   * nc_hireion_get_tau against the same integrand integrated to a relative error
   * 1e-11. NcHIReion:prec is 1e-7. With a single 61-point rule over the whole range
   * the three cases are off by 6.1e-5, 1.7e-4 and 4.1e-3.
   */
  for (i = 0; i < G_N_ELEMENTS (z_re_a); i++)
  {
    gdouble lambda_i, tau, err;

    ncm_model_orig_param_set (NCM_MODEL (test->reion), NC_HIREION_CAMB_HII_HEII_Z, z_re_a[i]);
    g_object_set (test->reion, "HII-HeII-reion-delta", delta_a[i], NULL);

    lambda_i = -log (nc_hireion_get_init_x (test->reion, test->cosmo));

    gsl_integration_qag (&F, lambda_i, 0.0, 0.0, 1.0e-11, 1000, GSL_INTEG_GAUSS61, ws, &tau, &err);

    g_assert_cmpfloat (nc_hireion_get_tau (test->reion, test->cosmo), >, 0.0);
    ncm_assert_cmpdouble_e (nc_hireion_get_tau (test->reion, test->cosmo), ==, -tau, 1.0e-7, 0.0);
  }

  gsl_integration_workspace_free (ws);
}

