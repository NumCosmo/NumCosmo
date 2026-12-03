/***************************************************************************
 *            nc_data_cluster_wl_factor.h
 *
 *  Sun Jul 5 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * nc_data_cluster_wl_factor.h
 * Copyright (C) 2026 Sandro Dias Pinto Vitenti <vitenti@uel.br>
 * Copyright (C) 2026 Caio Lima de Oliveira <caiolimadeoliveira@pm.me>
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

#ifndef _NC_DATA_CLUSTER_WL_FACTOR_H_
#define _NC_DATA_CLUSTER_WL_FACTOR_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/ncm/algebra/ncm_vector.h>
#include <numcosmo/ncm/data/ncm_data.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_wl_obs.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_position_factor.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_redshift_factor.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_shape_factor.h>

G_BEGIN_DECLS

#define NC_TYPE_DATA_CLUSTER_WL_FACTOR (nc_data_cluster_wl_factor_get_type ())

G_DECLARE_FINAL_TYPE (NcDataClusterWLFactor, nc_data_cluster_wl_factor, NC, DATA_CLUSTER_WL_FACTOR, NcmData)

typedef enum _NcDataClusterWLResampleFlag /*< flags,underscore_name=NC_DATA_CLUSTER_WL_RESAMPLE_FLAG,prefix=NC_DATA_CLUSTER_WL_RESAMPLE_FLAG >*/
{
  NC_DATA_CLUSTER_WL_RESAMPLE_FLAG_POSITION = 1 << 0,
  NC_DATA_CLUSTER_WL_RESAMPLE_FLAG_REDSHIFT = 1 << 1,
  NC_DATA_CLUSTER_WL_RESAMPLE_FLAG_SHAPE    = 1 << 2,
  NC_DATA_CLUSTER_WL_RESAMPLE_FLAG_ALL      = (1 << 3) - 1,
} NcDataClusterWLResampleFlag;

typedef enum _NcDataClusterWLIntegMethod /*< enum,underscore_name=NC_DATA_CLUSTER_WL_INTEG_METHOD,prefix=NC_DATA_CLUSTER_WL_INTEG_METHOD >*/
{
  NC_DATA_CLUSTER_WL_INTEG_METHOD_CUBATURE     = 0,
  NC_DATA_CLUSTER_WL_INTEG_METHOD_LNINT        = 1,
  NC_DATA_CLUSTER_WL_INTEG_METHOD_CHEB_WEIGHTS = 3,
} NcDataClusterWLIntegMethod;

typedef enum _NcDataClusterWLOuterMode /*< enum,underscore_name=NC_DATA_CLUSTER_WL_OUTER_MODE,prefix=NC_DATA_CLUSTER_WL_OUTER_MODE >*/
{
  NC_DATA_CLUSTER_WL_OUTER_MODE_NONE = 0,
  NC_DATA_CLUSTER_WL_OUTER_MODE_BOX  = 1,
} NcDataClusterWLOuterMode;

NcDataClusterWLFactor *nc_data_cluster_wl_factor_new (NcGalaxyPositionFactor *position_factor, NcGalaxyRedshiftFactor *redshift_factor, NcGalaxyShapeFactor *shape_factor);
NcDataClusterWLFactor *nc_data_cluster_wl_factor_ref (NcDataClusterWLFactor *dcwlf);

void nc_data_cluster_wl_factor_free (NcDataClusterWLFactor *dcwlf);
void nc_data_cluster_wl_factor_clear (NcDataClusterWLFactor **dcwlf);

void nc_data_cluster_wl_factor_set_prec (NcDataClusterWLFactor *dcwlf, gdouble prec);
void nc_data_cluster_wl_factor_set_obs (NcDataClusterWLFactor *dcwlf, NcGalaxyWLObs *obs);
void nc_data_cluster_wl_factor_set_cut (NcDataClusterWLFactor *dcwlf, const gdouble r_min, const gdouble r_max);

void nc_data_cluster_wl_factor_set_integ_method (NcDataClusterWLFactor *dcwlf, NcDataClusterWLIntegMethod integ_method);
NcDataClusterWLIntegMethod nc_data_cluster_wl_factor_get_integ_method (NcDataClusterWLFactor *dcwlf);

guint nc_data_cluster_wl_factor_get_low_prob_count (NcDataClusterWLFactor *dcwlf);

void nc_data_cluster_wl_factor_data_prepare (NcDataClusterWLFactor *dcwlf, NcmMSet *mset);
void nc_data_cluster_wl_factor_write_shape_interp (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcGalaxyWLObs *obs);
guint nc_data_cluster_wl_factor_build_shape_interp_outer (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, const gdouble t_max, const gboolean update_file);
guint nc_data_cluster_wl_factor_build_shape_interp_outer_box (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, const gboolean update_file);
void nc_data_cluster_wl_factor_write_shape_interp_file (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcGalaxyWLObs *obs, const gchar *filename);
void nc_data_cluster_wl_factor_set_outer_mode (NcDataClusterWLFactor *dcwlf, NcDataClusterWLOuterMode outer_mode);
NcDataClusterWLOuterMode nc_data_cluster_wl_factor_get_outer_mode (NcDataClusterWLFactor *dcwlf);
void nc_data_cluster_wl_factor_set_outer_t_max (NcDataClusterWLFactor *dcwlf, const gdouble t_max);
gdouble nc_data_cluster_wl_factor_get_outer_t_max (NcDataClusterWLFactor *dcwlf);
void nc_data_cluster_wl_factor_outer_box_set_desc (NcDataClusterWLFactor *dcwlf, const gchar *param, GHashTable *desc, GError **error);
GHashTable *nc_data_cluster_wl_factor_outer_box_get_desc (NcDataClusterWLFactor *dcwlf, const gchar *param, GError **error);
void nc_data_cluster_wl_factor_outer_box_clear (NcDataClusterWLFactor *dcwlf);
GStrv nc_data_cluster_wl_factor_outer_box_list (NcDataClusterWLFactor *dcwlf);
guint nc_data_cluster_wl_factor_get_outer_built (NcDataClusterWLFactor *dcwlf);
void nc_data_cluster_wl_factor_write_cheb_grid (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcGalaxyWLObs *obs);
gboolean nc_data_cluster_wl_factor_is_data_prepared (NcDataClusterWLFactor *dcwlf);

void nc_data_cluster_wl_factor_set_cheb_tol (NcDataClusterWLFactor *dcwlf, const gdouble cheb_tol);
gdouble nc_data_cluster_wl_factor_get_cheb_tol (NcDataClusterWLFactor *dcwlf);
void nc_data_cluster_wl_factor_set_cheb_level_min (NcDataClusterWLFactor *dcwlf, const guint cheb_level_min);
guint nc_data_cluster_wl_factor_get_cheb_level_min (NcDataClusterWLFactor *dcwlf);
guint nc_data_cluster_wl_factor_get_cheb_unconverged_count (NcDataClusterWLFactor *dcwlf);
guint nc_data_cluster_wl_factor_get_cheb_fallback_count (NcDataClusterWLFactor *dcwlf);
gdouble nc_data_cluster_wl_factor_get_cheb_worst_relerr (NcDataClusterWLFactor *dcwlf);

NcGalaxyWLObs *nc_data_cluster_wl_factor_peek_obs (NcDataClusterWLFactor *dcwlf);
void nc_data_cluster_wl_factor_set_mask (NcDataClusterWLFactor *dcwlf, GArray *keep);
GArray *nc_data_cluster_wl_factor_get_mask (NcDataClusterWLFactor *dcwlf);

void nc_data_cluster_wl_factor_set_resample_flag (NcDataClusterWLFactor *dcwlf, NcDataClusterWLResampleFlag resample_flag);
NcDataClusterWLResampleFlag nc_data_cluster_wl_factor_get_resample_flag (NcDataClusterWLFactor *dcwlf);

GList *nc_data_cluster_wl_factor_required_columns (NcDataClusterWLFactor *dcwlf, NcmMSet *mset);

void nc_data_cluster_wl_factor_eval_m2lnP_gal (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcmVector *m2lnP_gal);

G_END_DECLS

#endif /* _NC_DATA_CLUSTER_WL_FACTOR_H_ */

