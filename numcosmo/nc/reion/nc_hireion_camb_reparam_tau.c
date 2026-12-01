/***************************************************************************
 *            nc_hireion_camb_reparam_tau.c
 *
 *  Tue December 15 04:31:34 2015
 *  Copyright  2015  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_hireion_camb_reparam_tau.c
 * Copyright (C) 2015 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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

/**
 * NcHIReionCambReparamTau:
 *
 * CAMB reionization reparametrization $z_\mathrm{reion} \to \tau_\mathrm{reion}$.
 *
 * Object implementing a reparametrization for CAMB reionization. It changes
 * $z_\mathrm{reion} \to \tau_\mathrm{reion}$.
 *
 */

#include "nc/reion/nc_hireion_camb_reparam_tau.h"
#include "nc/bbn/nc_bbn.h"
#include "nc/reion/nc_hireion_camb.h"

G_DEFINE_TYPE (NcHIReionCambReparamTau, nc_hireion_camb_reparam_tau, NCM_TYPE_REPARAM)

static void
nc_hireion_camb_reparam_tau_init (NcHIReionCambReparamTau *reparam_tau)
{
}

static void
nc_hireion_camb_reparam_tau_constructed (GObject *object)
{
  /* Chain up : start */
  G_OBJECT_CLASS (nc_hireion_camb_reparam_tau_parent_class)->constructed (object);
  {
    NcHIReionCambReparamTau *reparam_tau = NC_HIREION_CAMB_REPARAM_TAU (object);

    ncm_reparam_set_param_desc_full (NCM_REPARAM (reparam_tau), NC_HIREION_CAMB_HII_HEII_Z,
                                     "tau_reion", "\\tau_\\mathrm{reion}", 0.0, 1.0, 1.0e-2,
                                     NC_HICOSMO_DEFAULT_PARAMS_ABSTOL, 0.0, NCM_PARAM_TYPE_FIXED);

    ncm_reparam_set_compat_type (NCM_REPARAM (reparam_tau), NC_TYPE_HIREION_CAMB);

    /* The optical depth reads the cosmology and, through it, the helium fraction of NcBBN. */
    ncm_reparam_add_input_model (NCM_REPARAM (reparam_tau), nc_hicosmo_id ());
    ncm_reparam_add_input_model (NCM_REPARAM (reparam_tau), nc_bbn_id ());
  }
}

static void
nc_hireion_camb_reparam_tau_dispose (GObject *object)
{
  /* Chain up : end */
  G_OBJECT_CLASS (nc_hireion_camb_reparam_tau_parent_class)->dispose (object);
}

static void
nc_hireion_camb_reparam_tau_finalize (GObject *object)
{
  /* Chain up : end */
  G_OBJECT_CLASS (nc_hireion_camb_reparam_tau_parent_class)->finalize (object);
}

static gboolean _nc_hireion_camb_reparam_tau_old2new (NcmReparam *reparam, NcmModel *model);
static gboolean _nc_hireion_camb_reparam_tau_new2old (NcmReparam *reparam, NcmModel *model);

static void
nc_hireion_camb_reparam_tau_class_init (NcHIReionCambReparamTauClass *klass)
{
  GObjectClass *object_class     = G_OBJECT_CLASS (klass);
  NcmReparamClass *reparam_class = NCM_REPARAM_CLASS (klass);

  object_class->constructed = &nc_hireion_camb_reparam_tau_constructed;
  object_class->dispose     = &nc_hireion_camb_reparam_tau_dispose;
  object_class->finalize    = &nc_hireion_camb_reparam_tau_finalize;

  reparam_class->old2new       = &_nc_hireion_camb_reparam_tau_old2new;
  reparam_class->new2old       = &_nc_hireion_camb_reparam_tau_new2old;
  reparam_class->requires_host = TRUE;
}

static gboolean
_nc_hireion_camb_reparam_tau_old2new (NcmReparam *reparam, NcmModel *model)
{
  NcHICosmo *cosmo      = NC_HICOSMO (ncm_model_peek_host (model));
  NcmVector *params     = ncm_model_orig_params_peek_vector (model);
  NcmVector *new_params = ncm_reparam_peek_params (reparam);

  if (cosmo == NULL)
    g_error ("_nc_hireion_camb_reparam_tau_old2new: `%s' is not attached to a host cosmology.",
             G_OBJECT_TYPE_NAME (model));

  ncm_vector_memcpy (new_params, params);
  {
    const gdouble tau = nc_hireion_get_tau (NC_HIREION (model), cosmo);

    ncm_vector_set (new_params, NC_HIREION_CAMB_HII_HEII_Z, tau);
  }

  return TRUE;
}

static gboolean
_nc_hireion_camb_reparam_tau_new2old (NcmReparam *reparam, NcmModel *model)
{
  NcHICosmo *cosmo      = NC_HICOSMO (ncm_model_peek_host (model));
  NcmVector *params     = ncm_model_orig_params_peek_vector (model);
  NcmVector *new_params = ncm_reparam_peek_params (reparam);

  if (cosmo == NULL)
    g_error ("_nc_hireion_camb_reparam_tau_new2old: `%s' is not attached to a host cosmology.",
             G_OBJECT_TYPE_NAME (model));

  ncm_vector_memcpy (params, new_params);

  {
    const gdouble tau     = ncm_vector_get (new_params, NC_HIREION_CAMB_HII_HEII_Z);
    const gdouble z_reion = nc_hireion_camb_calc_z_from_tau (NC_HIREION_CAMB (model), cosmo, tau);

    ncm_vector_set (params, NC_HIREION_CAMB_HII_HEII_Z, z_reion);
  }

  return TRUE;
}

/**
 * nc_hireion_camb_reparam_tau_new: (constructor)
 * @length: number of parameters
 *
 * Creates a new #NcHIReionCambReparamTau object.
 *
 * Returns: (transfer full): a new #NcHIReionCambReparamTau
 */
NcHIReionCambReparamTau *
nc_hireion_camb_reparam_tau_new (guint length)
{
  NcHIReionCambReparamTau *reparam_tau = g_object_new (NC_TYPE_HIREION_CAMB_REPARAM_TAU,
                                                       "length", length,
                                                       NULL);

  return reparam_tau;
}

