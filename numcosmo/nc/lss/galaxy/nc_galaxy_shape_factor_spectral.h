/***************************************************************************
 *            nc_galaxy_shape_factor_spectral.h
 *
 *  Wed Nov 11 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_galaxy_shape_factor_spectral.h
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
#ifndef _NC_GALAXY_SHAPE_FACTOR_SPECTRAL_H_
#define _NC_GALAXY_SHAPE_FACTOR_SPECTRAL_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_shape_factor_intrinsic.h>
#include <numcosmo/ncm/algebra/ncm_matrix.h>

G_BEGIN_DECLS

#define NC_TYPE_GALAXY_SHAPE_FACTOR_SPECTRAL (nc_galaxy_shape_factor_spectral_get_type ())

G_DECLARE_FINAL_TYPE (NcGalaxyShapeFactorSpectral, nc_galaxy_shape_factor_spectral, NC, GALAXY_SHAPE_FACTOR_SPECTRAL, NcGalaxyShapeFactorIntrinsic)

NcGalaxyShapeFactorSpectral *nc_galaxy_shape_factor_spectral_new (NcGalaxyWLObsEllipConv ellip_conv);
NcGalaxyShapeFactorSpectral *nc_galaxy_shape_factor_spectral_ref (NcGalaxyShapeFactorSpectral *gsfs);

void nc_galaxy_shape_factor_spectral_free (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_clear (NcGalaxyShapeFactorSpectral **gsfs);

void nc_galaxy_shape_factor_spectral_set_reltol (NcGalaxyShapeFactorSpectral *gsfs, const gdouble reltol);
gdouble nc_galaxy_shape_factor_spectral_get_reltol (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_obs_source (NcGalaxyShapeFactorSpectral *gsfs, NcGalaxyShapePop *pop, NcGalaxyWLObs *obs);

void nc_galaxy_shape_factor_spectral_build_interp (NcGalaxyShapeFactorSpectral *gsfs, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gdouble z_max);
NcmSpectralTensor *nc_galaxy_shape_factor_spectral_data_take_interp (NcGalaxyShapeFactorData *data);
gboolean nc_galaxy_shape_factor_spectral_build_interp_outer (NcGalaxyShapeFactorSpectral *gsfs, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gdouble t_max);
gboolean nc_galaxy_shape_factor_spectral_build_interp_outer_to (NcGalaxyShapeFactorSpectral *gsfs, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gdouble t_end, const gdouble t_max);
gdouble nc_galaxy_shape_factor_spectral_data_outer_reach (NcGalaxyShapeFactorSpectral *gsfs, NcGalaxyShapeFactorData *data, const gdouble z_max, const gdouble t_max);
guint nc_galaxy_shape_factor_spectral_data_get_direct (NcGalaxyShapeFactorData *data, gdouble *t_direct);
void nc_galaxy_shape_factor_spectral_data_reset_direct (NcGalaxyShapeFactorData *data);
NcmSpectralTensor *nc_galaxy_shape_factor_spectral_data_peek_interp (NcGalaxyShapeFactorData *data);
NcmSpectralTensor *nc_galaxy_shape_factor_spectral_data_peek_interp_outer (NcGalaxyShapeFactorData *data);
void nc_galaxy_shape_factor_spectral_set_interp_g_max (NcGalaxyShapeFactorSpectral *gsfs, const gdouble g_max);
gdouble nc_galaxy_shape_factor_spectral_get_interp_g_max (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_interp_abstol (NcGalaxyShapeFactorSpectral *gsfs, const gdouble abstol);
gdouble nc_galaxy_shape_factor_spectral_get_interp_abstol (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_interp_outer_abstol (NcGalaxyShapeFactorSpectral *gsfs, const gdouble abstol);
gdouble nc_galaxy_shape_factor_spectral_get_interp_outer_abstol (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_interp_min_radial_panels (NcGalaxyShapeFactorSpectral *gsfs, const guint n);
guint nc_galaxy_shape_factor_spectral_get_interp_min_radial_panels (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_interp_trim_frac (NcGalaxyShapeFactorSpectral *gsfs, const gdouble f);
gdouble nc_galaxy_shape_factor_spectral_get_interp_trim_frac (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_interp_compress_frac (NcGalaxyShapeFactorSpectral *gsfs, const gdouble f);
gdouble nc_galaxy_shape_factor_spectral_get_interp_compress_frac (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_interp_fixed_tol (NcGalaxyShapeFactorSpectral *gsfs, const gdouble tol);
gdouble nc_galaxy_shape_factor_spectral_get_interp_fixed_tol (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_interp_pop_level_min (NcGalaxyShapeFactorSpectral *gsfs, const guint level_min);
guint nc_galaxy_shape_factor_spectral_get_interp_pop_level_min (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_interp_pop_level_cap (NcGalaxyShapeFactorSpectral *gsfs, const guint level_cap);
guint nc_galaxy_shape_factor_spectral_get_interp_pop_level_cap (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_interp_pop_one_integral (NcGalaxyShapeFactorSpectral *gsfs, const gboolean one_integral);
gboolean nc_galaxy_shape_factor_spectral_get_interp_pop_one_integral (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_restrict_range (NcGalaxyShapeFactorSpectral *gsfs, const gboolean restrict_range);
gboolean nc_galaxy_shape_factor_spectral_get_restrict_range (NcGalaxyShapeFactorSpectral *gsfs);
void nc_galaxy_shape_factor_spectral_set_line_abstol (NcGalaxyShapeFactorSpectral *gsfs, const gdouble abstol);
gdouble nc_galaxy_shape_factor_spectral_get_line_abstol (NcGalaxyShapeFactorSpectral *gsfs);

gdouble nc_galaxy_shape_factor_spectral_eval_ln_direct (NcGalaxyShapeFactorSpectral *gsfs, NcGalaxyShapePop *pop, NcGalaxyShapePopData *pop_data, const gdouble g_1, const gdouble g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2, const gdouble std_noise);
NcmMatrix *nc_galaxy_shape_factor_spectral_eval_panels (NcGalaxyShapeFactorSpectral *gsfs, NcGalaxyShapePop *pop, NcGalaxyShapePopData *pop_data, const gdouble g_1, const gdouble g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2, const gdouble std_noise, gdouble *ln_marginal);

G_END_DECLS

#endif /* _NC_GALAXY_SHAPE_FACTOR_SPECTRAL_H_ */

