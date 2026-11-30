/***************************************************************************
 *            nc_cluster_redshift.h
 *
 *  Tue Apr 20 10:59:01 2010
 *  Copyright  2010  Mariana Penna Lima & Sandro Dias Pinto Vitenti
 *  <pennalima@gmail.com> & <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Mariana Penna Lima 2012 <pennalima@gmail.com>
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

#ifndef _NC_CLUSTER_REDSHIFT_H_
#define _NC_CLUSTER_REDSHIFT_H_

#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/ncm/model/ncm_model.h>
#include <numcosmo/ncm/core/ncm_rng.h>
#include <numcosmo/ncm/model/ncm_mset.h>
#include <numcosmo/nc/background/nc_hicosmo.h>

G_BEGIN_DECLS

#define NC_TYPE_CLUSTER_REDSHIFT             (nc_cluster_redshift_get_type ())

G_DECLARE_DERIVABLE_TYPE (NcClusterRedshift, nc_cluster_redshift, NC, CLUSTER_REDSHIFT, NcmModel)

struct _NcClusterRedshiftClass
{
  /*< private >*/
  NcmModelClass parent_class;

  gdouble (*P) (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble lnM, const gdouble z, const gdouble *z_obs, const gdouble *z_obs_params);
  gdouble (*intP) (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble lnM, const gdouble z);
  gdouble (*intP_bin) (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble lnM, const gdouble z, const gdouble *z_obs_lower, const gdouble *z_obs_upper, const gdouble *z_obs_params);
  gboolean (*resample) (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble lnM, const gdouble z, gdouble *z_obs, const gdouble *z_obs_params, NcmRNG *rng);
  void (*P_limits) (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble *z_obs, const gdouble *z_obs_params, gdouble *z_lower, gdouble *z_upper);
  void (*P_bin_limits) (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble *z_obs_lower, const gdouble *z_obs_upper, const gdouble *z_obs_params, gdouble *z_lower, gdouble *z_upper);
  void (*N_limits) (NcClusterRedshift *clusterz, NcHICosmo *cosmo, gdouble *z_lower, gdouble *z_upper);
  gdouble (*volume) (NcClusterRedshift *clusterz);

  guint _obs_len;
  guint _obs_params_len;

  /* Padding to allow adding up to 10 more virtual functions without breaking ABI. */
  gpointer padding[10];
};


/**
 * NcClusterRedshiftImpl:
 * @NC_CLUSTER_REDSHIFT_P: probability density function of the true-measured cluster redshifts
 * @NC_CLUSTER_REDSHIFT_INTP: probability distribution (integration over the measured redshift)
 * @NC_CLUSTER_REDSHIFT_RESAMPLE: resample function to generate the cluster redshifts following
 * the underlying cluster redshift distribution.
 * @NC_CLUSTER_REDSHIFT_P_LIMITS: function to set the lower and upper limits of the to compute
 * the integral of the cluster redshift distribution.
 * @NC_CLUSTER_REDSHIFT_N_LIMTS: function to set the lower and upper thresholds of
 * the observable cluster redshift to compute the normalization of the cluster redshift distribution.
 *
 */
typedef enum _NcClusterRedshiftImpl /*< prefix=NC_CLUSTER_REDSHIFT >*/
{
  NC_CLUSTER_REDSHIFT_P = 0,
  NC_CLUSTER_REDSHIFT_INTP,
  NC_CLUSTER_REDSHIFT_RESAMPLE,
  NC_CLUSTER_REDSHIFT_P_LIMITS,
  NC_CLUSTER_REDSHIFT_N_LIMTS,
} NcClusterRedshiftImpl;

#define NC_CLUSTER_REDSHIFT_IMPL_ALL NCM_MODEL_CLASS_IMPL_ALL


NCM_MSET_MODEL_DECLARE_ID (nc_cluster_redshift);

guint nc_cluster_redshift_class_obs_len (NcClusterRedshiftClass *clusterz_class);
guint nc_cluster_redshift_class_obs_params_len (NcClusterRedshiftClass *clusterz_class);

NcClusterRedshift *nc_cluster_redshift_ref (NcClusterRedshift *clusterz);
void nc_cluster_redshift_free (NcClusterRedshift *clusterz);
void nc_cluster_redshift_clear (NcClusterRedshift **clusterz);

gdouble nc_cluster_redshift_p (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble lnM, const gdouble z, const gdouble *z_obs, const gdouble *z_obs_params);
gdouble nc_cluster_redshift_intp (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble lnM, const gdouble z);
gdouble nc_cluster_redshift_intp_bin (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble lnM, const gdouble z, const gdouble *z_obs_lower, const gdouble *z_obs_upper, const gdouble *z_obs_params);
gboolean nc_cluster_redshift_resample (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble lnM, const gdouble z, gdouble *z_obs, const gdouble *z_obs_params, NcmRNG *rng);
void nc_cluster_redshift_p_limits (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble *z_obs, const gdouble *z_obs_params, gdouble *z_lower, gdouble *z_upper);
void nc_cluster_redshift_p_bin_limits (NcClusterRedshift *clusterz, NcHICosmo *cosmo, const gdouble *z_obs_lower, const gdouble *z_obs_upper, const gdouble *z_obs_params, gdouble *z_lower, gdouble *z_upper);
void nc_cluster_redshift_n_limits (NcClusterRedshift *clusterz, NcHICosmo *cosmo, gdouble *z_lower, gdouble *z_upper);
gdouble nc_cluster_redshift_volume (NcClusterRedshift *clusterz);

void nc_cluster_redshift_log_all_models (void);

G_END_DECLS

#endif /* _NC_CLUSTER_REDSHIFT_H_ */

