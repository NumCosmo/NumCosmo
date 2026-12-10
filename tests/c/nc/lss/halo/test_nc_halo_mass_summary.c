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

typedef enum _TestNcHaloMassSummaryCM
{
  TEST_NC_HALO_MASS_SUMMARY_CM_PARAM = 0,
  TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11,
  TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14,
  TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08,
  TEST_NC_HALO_MASS_SUMMARY_CM_PRADA12,
  TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13,
  TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15,
  TEST_NC_HALO_MASS_SUMMARY_CM_LUDLOW16,
  TEST_NC_HALO_MASS_SUMMARY_CM_LEN,
} TestNcHaloMassSummaryCM;

typedef enum _TestNcHaloMassSummaryProfile
{
  TEST_NC_HALO_MASS_SUMMARY_PROFILE_NFW = 0,
  TEST_NC_HALO_MASS_SUMMARY_PROFILE_HERNQUIST,
  TEST_NC_HALO_MASS_SUMMARY_PROFILE_EINASTO,
  TEST_NC_HALO_MASS_SUMMARY_PROFILE_LEN,
} TestNcHaloMassSummaryProfile;

typedef struct _TestNcHaloMassSummary
{
  NcHICosmo *cosmo;
  NcHaloMassFunction *mfp;
  NcGrowthFunc *gf;
  GPtrArray *hms_array;
  gint ntests;
  gint nconvert;
} TestNcHaloMassSummary;

/* A relation at a mass definition that is not native, and the native one it converts from */
typedef struct _TestNcHaloMassSummaryConvertCase
{
  const gchar *name;
  TestNcHaloMassSummaryCM cm;
  NcHaloMassSummaryMassDef mdef;
  gdouble Delta;
  NcHaloMassSummaryMassDef mdef_native;
  gdouble Delta_native;
} TestNcHaloMassSummaryConvertCase;

/* The concentration c of a relation at a native definition with Delta = 200 */
typedef struct _TestNcHaloMassSummaryNativePoint
{
  TestNcHaloMassSummaryCM cm;
  NcHaloMassSummaryMassDef mdef;
  gdouble log10M;
  gdouble z;
  gdouble c;
} TestNcHaloMassSummaryNativePoint;

/*
 * Concentrations at the native definitions of each relation, with the cosmology and the
 * mass function of the fixture. Printed by tests/tools/make_halo_cm_native_cases.py.
 */
/* BEGIN make_halo_cm_native_cases.py */
static const TestNcHaloMassSummaryNativePoint test_native_points[] = {
  { TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 12.0, 0.0, 9.88874270531283450e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 13.5, 0.0, 7.63204771976362739e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 15.0, 0.0, 5.89034967665350884e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 12.0, 1.0, 9.88874270531283450e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 13.5, 1.0, 7.63204771976362739e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 15.0, 1.0, 5.89034967665350884e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 0.0, 8.36240871650792172e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 0.0, 5.89971985742774141e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 0.0, 4.16228093795709864e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 1.0, 5.50301518665373202e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 1.0, 4.24718043119482314e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 1.0, 3.27793782195485850e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 12.0, 0.0, 1.10063925562258742e+01 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 13.5, 0.0, 7.87308605427479513e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 15.0, 0.0, 5.63177114584683469e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 12.0, 1.0, 6.13108440193720927e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 13.5, 1.0, 4.76471901775684170e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 15.0, 1.0, 3.70286002114087864e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 12.0, 0.0, 1.10744155650511260e+01 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 13.5, 0.0, 8.37183800760546859e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 15.0, 0.0, 6.32879190905312150e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 12.0, 1.0, 5.49895949450168775e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 13.5, 1.0, 4.15700474918376894e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 15.0, 1.0, 3.14253787503164350e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 0.0, 6.25657785674906464e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 0.0, 4.68098072999309700e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 0.0, 3.50216701466127356e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 1.0, 4.51702771570977024e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 1.0, 3.37950236985761965e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 1.0, 2.52844060003263760e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 12.0, 0.0, 8.57338877570525959e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 13.5, 0.0, 6.48115664296873017e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 15.0, 0.0, 4.89950852919792901e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 12.0, 1.0, 5.24108521674517114e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 13.5, 1.0, 3.96206157886254173e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 15.0, 1.0, 2.99516823434660751e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_PRADA12, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 0.0, 8.64650035100416758e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_PRADA12, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 0.0, 6.25304019741722339e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_PRADA12, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 0.0, 5.00674372920590116e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_PRADA12, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 1.0, 6.04760527448330532e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_PRADA12, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 1.0, 4.96578064002159536e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_PRADA12, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 1.0, 5.57868724049690545e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 12.0, 0.0, 1.00289912417612985e+01 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 13.5, 0.0, 8.50817475558063308e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 15.0, 0.0, 6.81885323932736753e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 12.0, 1.0, 4.94349768879264317e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 13.5, 1.0, 4.19385571550964364e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 15.0, 1.0, 3.36115411971494327e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 0.0, 6.72347729130159166e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 0.0, 5.51310627373460971e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 0.0, 4.22068910090751270e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 1.0, 4.34223288416425302e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 1.0, 3.56053725156083800e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 1.0, 2.72585363402726788e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 12.0, 0.0, 8.58035917350689026e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 13.5, 0.0, 7.27921617977454272e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 15.0, 0.0, 5.83390777142452599e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 12.0, 1.0, 4.78211331858182742e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 13.5, 1.0, 4.05694399712511355e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 15.0, 1.0, 3.25142659986165361e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 0.0, 9.34452420593800603e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 0.0, 5.97214503456170487e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 0.0, 3.93824679474306372e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 1.0, 5.68278011399091376e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 1.0, 3.98720917353120985e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 1.0, 3.98660109680765640e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_LUDLOW16, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 0.0, 9.51057006508763969e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_LUDLOW16, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 0.0, 6.53444206705010711e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_LUDLOW16, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 0.0, 4.14254925672217933e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_LUDLOW16, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 12.0, 1.0, 6.78909187973097161e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_LUDLOW16, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 13.5, 1.0, 4.89501728045196671e+00 },
  { TEST_NC_HALO_MASS_SUMMARY_CM_LUDLOW16, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 15.0, 1.0, 3.41437793699515835e+00 },
};

/* END make_halo_cm_native_cases.py */

/* Largest relative difference from the table measured: 2.4e-15 */
#define TEST_NC_HALO_MASS_SUMMARY_NATIVE_RELTOL (1.0e-12)

/*
 * 1000 times the tolerance 1e-13 of the root search of the conversion; largest relative
 * difference measured in the conversion tests over 25 seeds: 5.0e-12 for NcHaloCMLudlow16,
 * whose native concentration is a root found to 1e-12, and 5.8e-13 for the other relations.
 */
#define TEST_NC_HALO_MASS_SUMMARY_CONVERT_RELTOL (1.0e-10)

static const TestNcHaloMassSummaryConvertCase test_convert_cases[] = {
  { "duffy08/mean_500", TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 500.0, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0 },
  { "duffy08/critical_500", TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 500.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "duffy08/critical_2500", TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 2500.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "duffy08/mean_100", TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 100.0, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0 },
  { "bhattacharya13/mean_500", TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 500.0, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0 },
  { "bhattacharya13/critical_500", TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 500.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "dutton14/mean_200", TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "dutton14/critical_500", TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 500.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "prada12/mean_200", TEST_NC_HALO_MASS_SUMMARY_CM_PRADA12, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "prada12/virial", TEST_NC_HALO_MASS_SUMMARY_CM_PRADA12, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 200.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "diemer15/mean_200", TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "diemer15/critical_500", TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 500.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "ludlow16/mean_200", TEST_NC_HALO_MASS_SUMMARY_CM_LUDLOW16, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "ludlow16/virial", TEST_NC_HALO_MASS_SUMMARY_CM_LUDLOW16, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 200.0, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0 },
  { "klypin11/critical_200", TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 200.0 },
  { "klypin11/mean_200", TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0, NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL, 200.0 },
};

void test_nc_halo_mass_summary_new (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_free (TestNcHaloMassSummary *test, gconstpointer pdata);

void test_nc_halo_mass_summary_concentration_at_own_mass (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_concentration_at_mass_ignores_param (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_native_table (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_convert_same_halo (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_convert_no_host (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_convert_no_host_subprocess (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_convert_limit (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_convert_limit_subprocess (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_native_invalid (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_native_invalid_subprocess (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_convert_invalid (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_convert_invalid_subprocess (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_diemer15_slope (TestNcHaloMassSummary *test, gconstpointer pdata);
void test_nc_halo_mass_summary_diemer15_slope_subprocess (TestNcHaloMassSummary *test, gconstpointer pdata);

gint
main (gint argc, gchar *argv[])
{
  guint i;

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
  g_test_add ("/nc/halo_mass_summary/native/table", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_native_table,
              &test_nc_halo_mass_summary_free);

  for (i = 0; i < G_N_ELEMENTS (test_convert_cases); i++)
  {
    gchar *path = g_strdup_printf ("/nc/halo_mass_summary/convert/same_halo/%s", test_convert_cases[i].name);

    g_test_add (path, TestNcHaloMassSummary, &test_convert_cases[i],
                &test_nc_halo_mass_summary_new,
                &test_nc_halo_mass_summary_convert_same_halo,
                &test_nc_halo_mass_summary_free);
    g_free (path);
  }

  g_test_add ("/nc/halo_mass_summary/convert/no_host", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_convert_no_host,
              &test_nc_halo_mass_summary_free);
  g_test_add ("/nc/halo_mass_summary/convert/no_host/subprocess", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_convert_no_host_subprocess,
              &test_nc_halo_mass_summary_free);
  g_test_add ("/nc/halo_mass_summary/convert/limit", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_convert_limit,
              &test_nc_halo_mass_summary_free);
  g_test_add ("/nc/halo_mass_summary/convert/limit/subprocess", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_convert_limit_subprocess,
              &test_nc_halo_mass_summary_free);
  g_test_add ("/nc/halo_mass_summary/native/invalid", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_native_invalid,
              &test_nc_halo_mass_summary_free);
  g_test_add ("/nc/halo_mass_summary/native/invalid/subprocess", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_native_invalid_subprocess,
              &test_nc_halo_mass_summary_free);
  g_test_add ("/nc/halo_mass_summary/convert/invalid", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_convert_invalid,
              &test_nc_halo_mass_summary_free);
  g_test_add ("/nc/halo_mass_summary/convert/invalid/subprocess", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_convert_invalid_subprocess,
              &test_nc_halo_mass_summary_free);
  g_test_add ("/nc/halo_mass_summary/diemer15/slope", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_diemer15_slope,
              &test_nc_halo_mass_summary_free);
  g_test_add ("/nc/halo_mass_summary/diemer15/slope/subprocess", TestNcHaloMassSummary, NULL,
              &test_nc_halo_mass_summary_new,
              &test_nc_halo_mass_summary_diemer15_slope_subprocess,
              &test_nc_halo_mass_summary_free);

  g_test_run ();
}

/* A new summary of the relation cm at the mass definition (mdef, Delta) */
static NcHaloMassSummary *
_test_nc_halo_mass_summary_cm_new (TestNcHaloMassSummary *test, const TestNcHaloMassSummaryCM cm, const NcHaloMassSummaryMassDef mdef, const gdouble Delta)
{
  switch (cm)
  {
    case TEST_NC_HALO_MASS_SUMMARY_CM_PARAM:

      return NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (mdef, Delta));

    case TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11:

      return NC_HALO_MASS_SUMMARY (nc_halo_cm_klypin11_new (mdef, Delta));

    case TEST_NC_HALO_MASS_SUMMARY_CM_DUTTON14:

      return NC_HALO_MASS_SUMMARY (nc_halo_cm_dutton14_new (mdef, Delta));

    case TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08:

      return NC_HALO_MASS_SUMMARY (nc_halo_cm_duffy08_new (mdef, Delta));

    case TEST_NC_HALO_MASS_SUMMARY_CM_PRADA12:

      return NC_HALO_MASS_SUMMARY (nc_halo_cm_prada12_new (mdef, Delta, test->mfp));

    case TEST_NC_HALO_MASS_SUMMARY_CM_BHATTACHARYA13:

      return NC_HALO_MASS_SUMMARY (nc_halo_cm_bhattacharya13_new (mdef, Delta, test->mfp, test->gf));

    case TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15:

      return NC_HALO_MASS_SUMMARY (nc_halo_cm_diemer15_new (mdef, Delta, test->mfp));

    case TEST_NC_HALO_MASS_SUMMARY_CM_LUDLOW16:

      return NC_HALO_MASS_SUMMARY (nc_halo_cm_ludlow16_new (mdef, Delta, test->mfp, test->gf));

    default:
      g_assert_not_reached ();

      return NULL;
  }
}

/* A new profile with the summary hms */
static NcHaloDensityProfile *
_test_nc_halo_mass_summary_profile_new (const TestNcHaloMassSummaryProfile profile, NcHaloMassSummary *hms)
{
  switch (profile)
  {
    case TEST_NC_HALO_MASS_SUMMARY_PROFILE_NFW:

      return NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_nfw_new (hms));

    case TEST_NC_HALO_MASS_SUMMARY_PROFILE_HERNQUIST:

      return NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_hernquist_new (hms));

    case TEST_NC_HALO_MASS_SUMMARY_PROFILE_EINASTO:

      return NC_HALO_DENSITY_PROFILE (nc_halo_density_profile_einasto_new (hms));

    default:
      g_assert_not_reached ();

      return NULL;
  }
}

/*
 * The density threshold of a mass definition in solar masses per Mpc^3: Delta rho_m (z)
 * for mean, Delta rho_crit (z) for critical, and Delta_vir (z) rho_crit (z) for virial
 * with the fit of Bryan and Norman (1998).
 */
static gdouble
_test_nc_halo_mass_summary_threshold (NcHICosmo *cosmo, const NcHaloMassSummaryMassDef mdef, const gdouble Delta, const gdouble z)
{
  const gdouble E2       = nc_hicosmo_E2 (cosmo, z);
  const gdouble Omega_m  = nc_hicosmo_E2Omega_m (cosmo, z) / E2;
  const gdouble rho_crit = ncm_c_crit_mass_density_h2_solar_mass_Mpc3 () * nc_hicosmo_h2 (cosmo) * E2;

  switch (mdef)
  {
    case NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN:

      return Delta * Omega_m * rho_crit;

    case NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL:

      return Delta * rho_crit;

    case NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL:
    {
      const gdouble x = Omega_m - 1.0;

      return (18.0 * M_PI * M_PI + 82.0 * x - 39.0 * x * x) * rho_crit;
    }
    default:
      g_assert_not_reached ();

      return 0.0;
  }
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
  guint cm;

  test->cosmo     = cosmo;
  test->mfp       = nc_halo_mass_function_new (dist, psf, mulf);
  test->gf        = nc_growth_func_new ();
  test->hms_array = g_ptr_array_new_with_free_func ((GDestroyNotify) nc_halo_mass_summary_free);
  test->ntests    = 100;
  test->nconvert  = 20;

  nc_hicosmo_de_omega_x2omega_k (NC_HICOSMO_DE (cosmo), NULL);
  ncm_model_param_set_by_name (NCM_MODEL (cosmo), "Omegak", 0.0, NULL);

  /* Each relation at a native definition: 200 critical, and virial for Klypin11 */
  for (cm = 0; cm < TEST_NC_HALO_MASS_SUMMARY_CM_LEN; cm++)
  {
    const NcHaloMassSummaryMassDef mdef_cm = (cm == TEST_NC_HALO_MASS_SUMMARY_CM_KLYPIN11) ? NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL : mdef;

    g_ptr_array_add (test->hms_array, _test_nc_halo_mass_summary_cm_new (test, cm, mdef_cm, 200.0));
  }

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

/* A relation at a native definition returns the tabulated value, attached to no profile. */
void
test_nc_halo_mass_summary_native_table (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  guint i;

  for (i = 0; i < G_N_ELEMENTS (test_native_points); i++)
  {
    const TestNcHaloMassSummaryNativePoint *pt = &test_native_points[i];
    NcHaloMassSummary *hms                     = _test_nc_halo_mass_summary_cm_new (test, pt->cm, pt->mdef, 200.0);
    const gdouble c                            = nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, exp10 (pt->log10M), pt->z);

    ncm_assert_cmpdouble_e (c, ==, pt->c, TEST_NC_HALO_MASS_SUMMARY_NATIVE_RELTOL, 0.0);

    nc_halo_mass_summary_free (hms);
  }
}

/*
 * A summary at a definition that is not native returns the concentration c of a halo of
 * mass M. With the mass function m of the host profile, c converts to the native
 * concentration c_n and M to the native mass M_n = M m (c_n) / m (c). Three statements
 * are asserted: the relation at its native definition gives c_n at M_n; the pairs (M, c)
 * and (M_n, c_n) give the same scale radius and scale density; and the mean density of
 * that profile inside the radius c_n r_s is the native threshold. Inside c r_s the mean
 * density is the threshold of the summary by the definition of r_s, for any c: that
 * assertion checks the thresholds computed here, not the conversion. The cases with
 * Delta = 2500 and Delta = 100 have a native mass more than a factor 2 from M, which
 * moves the bracket of the search by more than one step.
 */
void
test_nc_halo_mass_summary_convert_same_halo (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  const TestNcHaloMassSummaryConvertCase *cc = (const TestNcHaloMassSummaryConvertCase *) pdata;
  guint p;

  for (p = 0; p < TEST_NC_HALO_MASS_SUMMARY_PROFILE_LEN; p++)
  {
    NcHaloMassSummary *hms     = _test_nc_halo_mass_summary_cm_new (test, cc->cm, cc->mdef, cc->Delta);
    NcHaloMassSummary *hms_n   = _test_nc_halo_mass_summary_cm_new (test, cc->cm, cc->mdef_native, cc->Delta_native);
    NcHaloDensityProfile *dp   = _test_nc_halo_mass_summary_profile_new (p, hms);
    NcHaloDensityProfile *dp_n = _test_nc_halo_mass_summary_profile_new (p, hms_n);
    gint i;

    for (i = 0; i < test->nconvert; i++)
    {
      const gdouble log10M = g_test_rand_double_range (12.0, 15.0);
      const gdouble z      = g_test_rand_double_range (0.0, 1.5);
      const gdouble thr    = _test_nc_halo_mass_summary_threshold (test->cosmo, cc->mdef, cc->Delta, z);
      const gdouble thr_n  = _test_nc_halo_mass_summary_threshold (test->cosmo, cc->mdef_native, cc->Delta_native, z);
      gdouble c, c_n, M_n, r_s, rho_s, r_s_n, rho_s_n, r, r_n;

      ncm_model_param_set_by_name (NCM_MODEL (hms), "log10MDelta", log10M, NULL);

      c   = nc_halo_mass_summary_concentration (hms, test->cosmo, z);
      c_n = nc_halo_density_profile_convert_concentration (dp, c, thr_n / thr);
      M_n = exp10 (log10M) * nc_halo_density_profile_eval_dl_spher_mass (dp, c_n) / nc_halo_density_profile_eval_dl_spher_mass (dp, c);

      ncm_model_param_set_by_name (NCM_MODEL (hms_n), "log10MDelta", log10 (M_n), NULL);

      ncm_assert_cmpdouble_e (nc_halo_mass_summary_concentration (hms_n, test->cosmo, z), ==, c_n, TEST_NC_HALO_MASS_SUMMARY_CONVERT_RELTOL, 0.0);

      nc_halo_density_profile_r_s_rho_s (dp, test->cosmo, z, &r_s, &rho_s);
      nc_halo_density_profile_r_s_rho_s (dp_n, test->cosmo, z, &r_s_n, &rho_s_n);

      ncm_assert_cmpdouble_e (r_s_n, ==, r_s, TEST_NC_HALO_MASS_SUMMARY_CONVERT_RELTOL, 0.0);
      ncm_assert_cmpdouble_e (rho_s_n, ==, rho_s, TEST_NC_HALO_MASS_SUMMARY_CONVERT_RELTOL, 0.0);

      r   = c * r_s;
      r_n = c_n * r_s;

      ncm_assert_cmpdouble_e (nc_halo_density_profile_eval_spher_mass (dp, test->cosmo, r, z) / (4.0 * M_PI / 3.0 * gsl_pow_3 (r)), ==, thr, TEST_NC_HALO_MASS_SUMMARY_CONVERT_RELTOL, 0.0);
      ncm_assert_cmpdouble_e (nc_halo_density_profile_eval_spher_mass (dp, test->cosmo, r_n, z) / (4.0 * M_PI / 3.0 * gsl_pow_3 (r_n)), ==, thr_n, TEST_NC_HALO_MASS_SUMMARY_CONVERT_RELTOL, 0.0);
    }

    NCM_TEST_FREE (nc_halo_density_profile_free, dp);
    NCM_TEST_FREE (nc_halo_density_profile_free, dp_n);
    NCM_TEST_FREE (nc_halo_mass_summary_free, hms);
    NCM_TEST_FREE (nc_halo_mass_summary_free, hms_n);
  }
}

void
test_nc_halo_mass_summary_convert_no_host (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/halo_mass_summary/convert/no_host/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*is attached to no density profile*");
}

void
test_nc_halo_mass_summary_convert_no_host_subprocess (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  NcHaloMassSummary *hms = _test_nc_halo_mass_summary_cm_new (test, TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 200.0);

  nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, 1.0e14, 0.5);
}

void
test_nc_halo_mass_summary_convert_limit (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/halo_mass_summary/convert/limit/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*no native mass within a factor*");
}

/*
 * An Einasto profile with alpha = 0.35, Duffy08 at 3200 times the mean density, a mass of
 * 10^16 solar masses at z = 4: the mass at the native definition, Delta = 200, is more than
 * 1024 times larger.
 */
void
test_nc_halo_mass_summary_convert_limit_subprocess (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  NcHaloMassSummary *hms   = _test_nc_halo_mass_summary_cm_new (test, TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN, 3200.0);
  NcHaloDensityProfile *dp = _test_nc_halo_mass_summary_profile_new (TEST_NC_HALO_MASS_SUMMARY_PROFILE_EINASTO, hms);

  ncm_model_param_set_by_name (NCM_MODEL (dp), "alpha", 0.35, NULL);

  nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, 1.0e16, 4.0);
}

void
test_nc_halo_mass_summary_native_invalid (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/halo_mass_summary/native/invalid/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*`NcHaloCMDuffy08' gives the concentration c = inf*it must be finite and positive*");
}

/* Duffy08 at its native definition, 200 critical, at M = 0, where c (M) diverges */
void
test_nc_halo_mass_summary_native_invalid_subprocess (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  NcHaloMassSummary *hms = g_ptr_array_index (test->hms_array, TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08);

  nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, 0.0, 0.5);
}

void
test_nc_halo_mass_summary_convert_invalid (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/halo_mass_summary/convert/invalid/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*`NcHaloCMDuffy08' gives the concentration c = inf*it must be finite and positive*");
}

/*
 * Duffy08 at 500 times the critical density with an NFW profile, at M = 0: the conversion
 * evaluates the native relation at M = 0 first.
 */
void
test_nc_halo_mass_summary_convert_invalid_subprocess (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  NcHaloMassSummary *hms   = _test_nc_halo_mass_summary_cm_new (test, TEST_NC_HALO_MASS_SUMMARY_CM_DUFFY08, NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 500.0);
  NcHaloDensityProfile *dp = _test_nc_halo_mass_summary_profile_new (TEST_NC_HALO_MASS_SUMMARY_PROFILE_NFW, hms);

  nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, 0.0, 0.5);
  nc_halo_density_profile_free (dp);
}

void
test_nc_halo_mass_summary_diemer15_slope (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  g_test_trap_subprocess ("/nc/halo_mass_summary/diemer15/slope/subprocess", 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*nc_halo_cm_diemer15: the slope n = *gives nu_min = *the relation needs n > -4.67*");
}

/* Diemer15 with n_s = -1.5: the slope of P (k) at k_R is below -4.67 at M = 10^12 */
void
test_nc_halo_mass_summary_diemer15_slope_subprocess (TestNcHaloMassSummary *test, gconstpointer pdata)
{
  NcHaloMassSummary *hms = g_ptr_array_index (test->hms_array, TEST_NC_HALO_MASS_SUMMARY_CM_DIEMER15);

  ncm_model_param_set_by_name (NCM_MODEL (nc_hicosmo_peek_prim (test->cosmo)), "n_SA", -1.5, NULL);
  nc_halo_mass_summary_concentration_at_mass (hms, test->cosmo, 1.0e12, 0.0);
}

