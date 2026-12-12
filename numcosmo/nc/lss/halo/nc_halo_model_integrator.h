/***************************************************************************
 *            nc_halo_model_integrator.h
 *
 *  Thu Dec 10 12:10:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_halo_model_integrator.h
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
 * with this program. If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef _NC_HALO_MODEL_INTEGRATOR_H_
#define _NC_HALO_MODEL_INTEGRATOR_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/nc/background/nc_hicosmo.h>
#include <numcosmo/ncm/powspec/ncm_powspec.h>
#include <numcosmo/nc/lss/halo/nc_halo_bias.h>
#include <numcosmo/nc/lss/halo/nc_halo_mass_function.h>
#include <numcosmo/nc/lss/halo/nc_halo_density_profile.h>

G_BEGIN_DECLS

#define NC_TYPE_HALO_MODEL_INTEGRATOR (nc_halo_model_integrator_get_type ())
#define NC_HALO_MODEL_INTEGRATOR_ERROR (nc_halo_model_integrator_error_quark ())

G_DECLARE_FINAL_TYPE (NcHaloModelIntegrator, nc_halo_model_integrator, NC, HALO_MODEL_INTEGRATOR, GObject)

/**
 * NcHaloModelIntegratorError:
 * @NC_HALO_MODEL_INTEGRATOR_ERROR_RANGE: the ranges of the tables do not satisfy zi < zf and 0 < kmin < kmax
 * @NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF: the mass function and the mass summary use different mass definitions, or the mass function uses the friends-of-friends one
 * @NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_LIMIT: a mass limit reached the range of the variance before the tolerance
 * @NC_HALO_MODEL_INTEGRATOR_ERROR_WEIGHT: the mass function is not positive and finite at the edge of a block, or the mass function or the bias is negative in the mass range
 * @NC_HALO_MODEL_INTEGRATOR_ERROR_FRACTION: the halos above the lower mass limit hold more than the total mass or bias-weighted mass
 * @NC_HALO_MODEL_INTEGRATOR_ERROR_NOT_FINITE: an integral is not finite, or $I_2^0$ is not positive at a point of its table
 *
 * Errors of nc_halo_model_integrator_eval(), nc_halo_model_integrator_prepare() and
 * nc_halo_model_integrator_prepare_if_needed().
 */
typedef enum _NcHaloModelIntegratorError /*< prefix=NC_HALO_MODEL_INTEGRATOR_ERROR >*/
{
  NC_HALO_MODEL_INTEGRATOR_ERROR_RANGE,
  NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_DEF,
  NC_HALO_MODEL_INTEGRATOR_ERROR_MASS_LIMIT,
  NC_HALO_MODEL_INTEGRATOR_ERROR_WEIGHT,
  NC_HALO_MODEL_INTEGRATOR_ERROR_FRACTION,
  NC_HALO_MODEL_INTEGRATOR_ERROR_NOT_FINITE,
} NcHaloModelIntegratorError;

GQuark nc_halo_model_integrator_error_quark (void);

NcHaloModelIntegrator *nc_halo_model_integrator_new (NcmPowspec *ps_lin, NcHaloMassFunction *mfp, NcHaloBias *bias);
NcHaloModelIntegrator *nc_halo_model_integrator_ref (NcHaloModelIntegrator *hmi);

void nc_halo_model_integrator_free (NcHaloModelIntegrator *hmi);
void nc_halo_model_integrator_clear (NcHaloModelIntegrator **hmi);

void nc_halo_model_integrator_set_reltol (NcHaloModelIntegrator *hmi, const gdouble reltol);
gdouble nc_halo_model_integrator_get_reltol (NcHaloModelIntegrator *hmi);

void nc_halo_model_integrator_set_zi (NcHaloModelIntegrator *hmi, const gdouble zi);
void nc_halo_model_integrator_set_zf (NcHaloModelIntegrator *hmi, const gdouble zf);
void nc_halo_model_integrator_set_kmin (NcHaloModelIntegrator *hmi, const gdouble kmin);
void nc_halo_model_integrator_set_kmax (NcHaloModelIntegrator *hmi, const gdouble kmax);
gdouble nc_halo_model_integrator_get_zi (NcHaloModelIntegrator *hmi);
gdouble nc_halo_model_integrator_get_zf (NcHaloModelIntegrator *hmi);
gdouble nc_halo_model_integrator_get_kmin (NcHaloModelIntegrator *hmi);
gdouble nc_halo_model_integrator_get_kmax (NcHaloModelIntegrator *hmi);

NcmPowspec *nc_halo_model_integrator_peek_powspec (NcHaloModelIntegrator *hmi);
NcHaloMassFunction *nc_halo_model_integrator_peek_mass_function (NcHaloModelIntegrator *hmi);
NcHaloBias *nc_halo_model_integrator_peek_bias (NcHaloModelIntegrator *hmi);

void nc_halo_model_integrator_eval (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, NcHaloDensityProfile *dp, const gdouble z, GArray *k, GArray **I_1_1, GArray **I_2_0, gdouble *M_min, gdouble *F_m, gdouble *F_b, GError **error);

void nc_halo_model_integrator_prepare (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, NcHaloDensityProfile *dp, GError **error);
void nc_halo_model_integrator_prepare_if_needed (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, NcHaloDensityProfile *dp, GError **error);

gdouble nc_halo_model_integrator_eval_I_1_1 (NcHaloModelIntegrator *hmi, const gdouble z, const gdouble k);
gdouble nc_halo_model_integrator_eval_I_2_0 (NcHaloModelIntegrator *hmi, const gdouble z, const gdouble k);
void nc_halo_model_integrator_eval_array (NcHaloModelIntegrator *hmi, const gdouble z, GArray *k, GArray **I_1_1, GArray **I_2_0);

gdouble nc_halo_model_integrator_eval_pk (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, const gdouble z, const gdouble k);
void nc_halo_model_integrator_eval_pk_array (NcHaloModelIntegrator *hmi, NcHICosmo *cosmo, const gdouble z, GArray *k, GArray **pk);

#define NC_HALO_MODEL_INTEGRATOR_DEFAULT_RELTOL (1.0e-8)
#define NC_HALO_MODEL_INTEGRATOR_DEFAULT_ZI (0.0)
#define NC_HALO_MODEL_INTEGRATOR_DEFAULT_ZF (1.0)
#define NC_HALO_MODEL_INTEGRATOR_DEFAULT_KMIN (1.0e-5)
#define NC_HALO_MODEL_INTEGRATOR_DEFAULT_KMAX (1.0)

G_END_DECLS

#endif /* _NC_HALO_MODEL_INTEGRATOR_H_ */

