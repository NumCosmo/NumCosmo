/***************************************************************************
 *            nc_galaxy_shape_factor_intrinsic.h
 *
 *  Sun November 29 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_galaxy_shape_factor_intrinsic.h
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

#ifndef _NC_GALAXY_SHAPE_FACTOR_INTRINSIC_H_
#define _NC_GALAXY_SHAPE_FACTOR_INTRINSIC_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/ncm/model/ncm_mset.h>
#include <numcosmo/ncm/algebra/ncm_vector.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_shape_factor.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_shape_pop.h>

G_BEGIN_DECLS

#define NC_TYPE_GALAXY_SHAPE_FACTOR_INTRINSIC (nc_galaxy_shape_factor_intrinsic_get_type ())

G_DECLARE_DERIVABLE_TYPE (NcGalaxyShapeFactorIntrinsic, nc_galaxy_shape_factor_intrinsic, NC, GALAXY_SHAPE_FACTOR_INTRINSIC, NcGalaxyShapeFactor)

/*
 * The shape factors that marginalize over the intrinsic ellipticity chi_I drawn from a
 * #NcGalaxyShapePop,
 *
 *   P(e_obs | g) = \int_{|chi_I|<1} d^2chi_I P_pop(chi_I) N_2(e_obs - f_g(chi_I); std_noise^2).
 *
 * Subclasses supply the evaluation strategy (variance-add approximation, 2D quadrature,
 * moment series, spectral approximation) through eval_marginal and eval_ln_marginal, and
 * optionally eval_nodes and eval_line. The hooks receive the reduced shear g, with the
 * calibration bias (1+m) g + c applied by the caller, and the observed ellipticity in the
 * frame of @data; the population comes via @pop and its per-galaxy fragment is
 * NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP (@data).
 */
struct _NcGalaxyShapeFactorIntrinsicClass
{
  /*< private >*/
  NcGalaxyShapeFactorClass parent_class;

  gdouble (*eval_marginal) (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2);
  gdouble (*eval_ln_marginal) (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2);

  /*
   * The values of eval_marginal (want_log FALSE) or eval_ln_marginal (want_log TRUE) of one
   * galaxy at the n shears (g_1[j], g_2[j]), written to out[j]. The default calls them at
   * each shear; a subclass overrides it to evaluate the shears together. Used by
   * nc_galaxy_shape_factor_intrinsic_eval_shear_nodes(). @workspace comes from
   * workspace_get, or is NULL, and then the subclass takes its own for the call.
   */
  void (*eval_nodes) (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *g_1, const gdouble *g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2, const gboolean want_log, gdouble *out);

  /*
   * The values of eval_nodes at the n shears b + t[j] u of one line, written to out[j] (out
   * may be t), when the subclass computes them along the line; FALSE, with out unchanged
   * when out is not t, when it does not. The default returns FALSE. @workspace as in
   * eval_nodes.
   */
  gboolean (*eval_line) (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *t, const gdouble u_1, const gdouble u_2, const gdouble b_1, const gdouble b_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2, const gboolean want_log, gdouble *out);

  /* Padding to allow 18 virtual functions without breaking ABI. */
  gpointer padding[14];
};

/* The population fragment of a galaxy, the pdata of its #NcGalaxyShapeFactorData */
#define NC_GALAXY_SHAPE_FACTOR_INTRINSIC_DATA_POP(data) ((NcGalaxyShapePopData *) (data)->pdata)

NcGalaxyShapeFactorIntrinsic *nc_galaxy_shape_factor_intrinsic_ref (NcGalaxyShapeFactorIntrinsic *gsfi);
void nc_galaxy_shape_factor_intrinsic_free (NcGalaxyShapeFactorIntrinsic *gsfi);
void nc_galaxy_shape_factor_intrinsic_clear (NcGalaxyShapeFactorIntrinsic **gsfi);

NcGalaxyShapePopData *nc_galaxy_shape_factor_intrinsic_data_peek_pop_data (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapeFactorData *data);

gdouble nc_galaxy_shape_factor_intrinsic_eval_shear (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gboolean want_log);
void nc_galaxy_shape_factor_intrinsic_eval_shear_nodes (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *g_1, const gdouble *g_2, const gboolean want_log, gdouble *out);
gboolean nc_galaxy_shape_factor_intrinsic_eval_shear_line (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *t, const gdouble u_1, const gdouble u_2, const gdouble b_1, const gdouble b_2, const gboolean want_log, gdouble *out);
void nc_galaxy_shape_factor_intrinsic_direct_estimate (NcGalaxyShapeFactorIntrinsic *gsfi, NcmMSet *mset, GPtrArray *data_array, GArray *rotations, gdouble *gt, gdouble *gx, gdouble *sigma_t, gdouble *sigma_x, gdouble *rho);

gdouble nc_galaxy_shape_factor_intrinsic_eval_marginal (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2);
gdouble nc_galaxy_shape_factor_intrinsic_eval_ln_marginal (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2);
void nc_galaxy_shape_factor_intrinsic_eval_ln_marginal_array (NcGalaxyShapeFactorIntrinsic *gsfi, NcGalaxyShapePop *pop, NcGalaxyShapeFactorData *data, const NcmVector *g_1, const NcmVector *g_2, const NcmVector *epsilon_obs_1, const NcmVector *epsilon_obs_2, NcmVector *out);

G_END_DECLS

#endif /* _NC_GALAXY_SHAPE_FACTOR_INTRINSIC_H_ */

