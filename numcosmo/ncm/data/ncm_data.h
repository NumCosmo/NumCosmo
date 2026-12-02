/***************************************************************************
 *            ncm_data.h
 *
 *  Sat Mar 29 15:51:59 2008
 *  Copyright  2008  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) 2012 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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

#ifndef _NCM_DATA_H_
#define _NCM_DATA_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/ncm/algebra/ncm_vector.h>
#include <numcosmo/ncm/algebra/ncm_matrix.h>
#include <numcosmo/ncm/integration/ncm_diff.h>
#include <numcosmo/ncm/model/ncm_mset.h>
#include <numcosmo/ncm/core/ncm_rng.h>
#include <numcosmo/ncm/stats/ncm_bootstrap.h>

G_BEGIN_DECLS

#define NCM_TYPE_DATA (ncm_data_get_type ())

G_DECLARE_DERIVABLE_TYPE (NcmData, ncm_data, NCM, DATA, GObject)

/**
 * NcmDataFisherMatrix:
 * @data: a #NcmData
 * @mset: a #NcmMSet
 * @IM: (inout) (allow-none) (transfer full): the Fisher matrix
 *
 * The fisher_matrix virtual method of #NcmData, see ncm_data_fisher_matrix().
 *
 */
typedef void (*NcmDataFisherMatrix) (NcmData *data, NcmMSet *mset, NcmMatrix **IM);

struct _NcmDataClass
{
  /*< private >*/
  GObjectClass parent_class;
  gchar *name;
  gboolean bootstrap;

  guint (*get_length) (NcmData *data);
  guint (*get_dof) (NcmData *data);
  void (*begin) (NcmData *data);
  void (*prepare) (NcmData *data, NcmMSet *mset);
  void (*resample) (NcmData *data, NcmMSet *mset, NcmRNG *rng);
  void (*leastsquares_f) (NcmData *data, NcmMSet *mset, NcmVector *f);
  void (*m2lnL_val) (NcmData *data, NcmMSet *mset, gdouble *m2lnL);
  void (*mean_vector) (NcmData *data, NcmMSet *mset, NcmVector *mu);
  void (*inv_cov_UH) (NcmData *data, NcmMSet *mset, NcmMatrix *H);
  void (*inv_cov_Uf) (NcmData *data, NcmMSet *mset, NcmVector *f);

  NcmDataFisherMatrix fisher_matrix;
  void (*fisher_matrix_bias) (NcmData *data, NcmMSet *mset, NcmVector *f_true, NcmMatrix **IM, NcmVector **delta_theta);
  void (*register_shared) (NcmData *data, NcmSerialize *ser);
  void (*notify_shared_duplicate) (NcmData *data);
  /* Padding to allow 18 virtual functions without breaking ABI. */
  gpointer padding[4];
};

NcmData *ncm_data_ref (NcmData *data);
void ncm_data_free (NcmData *data);
void ncm_data_clear (NcmData **data);

NcmData *ncm_data_dup (NcmData *data, NcmSerialize *ser_obj);

guint ncm_data_get_length (NcmData *data);
guint ncm_data_get_dof (NcmData *data);
void ncm_data_set_init (NcmData *data, gboolean state);
gboolean ncm_data_is_init (NcmData *data);

void ncm_data_set_desc (NcmData *data, const gchar *desc);
void ncm_data_take_desc (NcmData *data, gchar *desc);
const gchar *ncm_data_peek_desc (NcmData *data);
gchar *ncm_data_get_desc (NcmData *data);

void ncm_data_prepare (NcmData *data, NcmMSet *mset);
void ncm_data_resample (NcmData *data, NcmMSet *mset, NcmRNG *rng);
gboolean ncm_data_is_resampling (NcmData *data);

void ncm_data_register_shared (NcmData *data, NcmSerialize *ser);
void ncm_data_notify_shared_duplicate (NcmData *data);

void ncm_data_bootstrap_create (NcmData *data);
void ncm_data_bootstrap_remove (NcmData *data);
void ncm_data_bootstrap_set (NcmData *data, NcmBootstrap *bstrap);
void ncm_data_bootstrap_resample (NcmData *data, NcmRNG *rng);
gboolean ncm_data_bootstrap_enabled (NcmData *data);
NcmBootstrap *ncm_data_peek_bootstrap (NcmData *data);

void ncm_data_leastsquares_f (NcmData *data, NcmMSet *mset, NcmVector *f);
void ncm_data_m2lnL_val (NcmData *data, NcmMSet *mset, gdouble *m2lnL);

gboolean ncm_data_has_mean_vector (NcmData *data);

void ncm_data_mean_vector (NcmData *data, NcmMSet *mset, NcmVector *mu);
void ncm_data_inv_cov_UH (NcmData *data, NcmMSet *mset, NcmMatrix *H);
void ncm_data_inv_cov_Uf (NcmData *data, NcmMSet *mset, NcmVector *f);

void ncm_data_fisher_matrix (NcmData *data, NcmMSet *mset, NcmMatrix **IM);
void ncm_data_fisher_matrix_full (NcmData *data, NcmMSet *mset, NcmDiff *diff, NcmDiffMethod method, NcmMatrix **IM);
void ncm_data_fisher_matrix_bias (NcmData *data, NcmMSet *mset, NcmVector *f_true, NcmMatrix **IM, NcmVector **delta_theta);
void ncm_data_fisher_matrix_bias_full (NcmData *data, NcmMSet *mset, NcmVector *f_true, NcmDiff *diff, NcmDiffMethod method, NcmMatrix **IM, NcmVector **delta_theta);

#define NCM_DATA_RESAMPLE_RNG_NAME "data_resample"

G_END_DECLS

#endif /* _NCM_DATA_H_ */

