/***************************************************************************
 *            nc_hicosmo.c
 *
 *  Tue May 29 19:23:52 2007
 *  Copyright  2007  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Sandro Dias Pinto Vitenti 2012 <vitenti@uel.br>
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
/*
 * Contributions:
 * Lucca Dias-Santos <luccalopes37@gmail.com> (2026)
 * - nc_hicosmo_d3E2_dz3 and nc_hicosmo_snap: the third redshift derivative of E2 and the
 *   snap function.
 */

/**
 * NcHICosmo:
 *
 * Abstract interface for homogeneous and isotropic cosmological models.
 *
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/background/nc_hicosmo.h"
#include "nc/bbn/nc_bbn.h"
#include "nc/bbn/nc_bbn_parthenope.h"
#include "nc/bbn/nc_bbn_parametrized.h"
#include "nc/primordial/nc_hiprim.h"
#include "nc/reion/nc_hireion.h"
#include "ncm/core/ncm_serialize.h"
#include "ncm/core/ncm_cfg.h"
#include "ncm/model/ncm_mset_func_list.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>
#endif /* NUMCOSMO_GIR_SCAN */

G_DEFINE_ABSTRACT_TYPE (NcHICosmo, nc_hicosmo, NCM_TYPE_MODEL)

static void
nc_hicosmo_init (NcHICosmo *cosmo)
{
  cosmo->prim  = NULL;
  cosmo->reion = NULL;
  cosmo->bbn   = NULL;

  cosmo->T    = gsl_root_fsolver_brent;
  cosmo->s    = gsl_root_fsolver_alloc (cosmo->T);
  cosmo->Tmin = gsl_min_fminimizer_brent;
  cosmo->smin = gsl_min_fminimizer_alloc (cosmo->Tmin);
}

enum
{
  PROP_0,
  PROP_YP,
  PROP_YP_FIT,
  PROP_SIZE,
};

/*
 * Yp used to be a parameter of NcHICosmoDE and NcHICosmoLCDM, with its fit type
 * doubling as the switch between "predict Yp from BBN" and "sample Yp". Both
 * jobs belong to the NcBBN submodel now. The two properties below are inert
 * sinks kept only so files written before the move still deserialize: the old
 * fixed-Yp mode is physically identical to the default #NcBBNParthenope, so
 * the value is ignored; the old sampled-Yp mode was removed, so requesting it
 * is a fatal, actionable error. Both properties are dropped in 1.0.
 *
 * Deliberately not flagged G_PARAM_DEPRECATED. Under G_ENABLE_DIAGNOSTIC that
 * flag makes every load of an old file emit a GLib warning, PyGObject turns it
 * into a Python warning, and pytest-xdist cannot unserialize that warning
 * across workers -- it kills the worker and takes the run down with it.
 */

static void
_nc_hicosmo_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  g_return_if_fail (NC_IS_HICOSMO (object));

  switch (prop_id)
  {
    case PROP_YP:
      /* Inert: the old fixed-Yp mode is the default NcBBNParthenope. */
      break;
    case PROP_YP_FIT:

      if (g_value_get_boolean (value))
        g_error ("NcHICosmo:Yp-fit: this file requests the removed sampled-Yp "
                 "compatibility mode; attach an NcBBNParametrized with a free "
                 "Yp to the cosmology's `bbn' slot explicitly.");

      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

/*
 * Both properties are write-only, so GObject never routes a read here; NcmModel
 * requires the handler to exist whenever a class has non-parameter properties.
 */
static void
_nc_hicosmo_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  g_return_if_fail (NC_IS_HICOSMO (object));

  switch (prop_id)
  {
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
nc_hicosmo_constructed (GObject *object)
{
  {
    NcmModel *model = NCM_MODEL (object);

    /*
     * Give every cosmology a nucleosynthesis model, so that Yp has an answer
     * without the caller having to know it needs one. Guarded: construct
     * properties (the "bbn" typed slot and a deserialized submodel-array)
     * are applied before constructed() runs, so a
     * caller-provided NcBBN is already attached here and must not be
     * overwritten. This block must stay before the chain-up: NcmModel's
     * constructed() marks the model constructed, and "bbn" is a typed slot,
     * fixed at construction from then on.
     */
    if (ncm_model_peek_submodel_by_mid (model, nc_bbn_id ()) == NULL)
    {
      NcBBNParthenope *bbn_pn = nc_bbn_parthenope_new ();

      ncm_model_add_submodel (model, NCM_MODEL (bbn_pn));
      nc_bbn_parthenope_free (bbn_pn);
    }
  }
  /* Chain up : end */
  G_OBJECT_CLASS (nc_hicosmo_parent_class)->constructed (object);
}

static void
nc_hicosmo_dispose (GObject *object)
{
  NcHICosmo *cosmo = NC_HICOSMO (object);

  nc_hiprim_clear (&cosmo->prim);
  nc_hireion_clear (&cosmo->reion);
  nc_bbn_clear (&cosmo->bbn);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_hicosmo_parent_class)->dispose (object);
}

static void
nc_hicosmo_finalize (GObject *object)
{
  NcHICosmo *cosmo = NC_HICOSMO (object);

  gsl_root_fsolver_free (cosmo->s);
  gsl_min_fminimizer_free (cosmo->smin);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_hicosmo_parent_class)->finalize (object);
}

static gboolean _nc_hicosmo_valid (NcmModel *model);

NCM_MSET_MODEL_REGISTER_ID (nc_hicosmo, NC_TYPE_HICOSMO);
static void _nc_hicosmo_add_submodel (NcmModel *model, NcmModel *submodel);

/* Methods without default implementation */

static gdouble _nc_hicosmo_H0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Omega_b0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Omega_c0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Omega_g0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Omega_nu0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Omega_mnu0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Press_mnu0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Omega_mnu0_n (NcHICosmo *cosmo, const guint n);
static gdouble _nc_hicosmo_Press_mnu0_n (NcHICosmo *cosmo, const guint n);
static gdouble _nc_hicosmo_Omega_m0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Omega_r0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Omega_t0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_T_gamma0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Yp_4He (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_z_lss (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_as_drag (NcHICosmo *cosmo);
static gboolean _nc_hicosmo_as_drag_is_free (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_xb (NcHICosmo *cosmo);

static gdouble _nc_hicosmo_E2Omega_mnu (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_E2Press_mnu (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_E2Omega_mnu_n (NcHICosmo *cosmo, const guint n, const gdouble z);
static gdouble _nc_hicosmo_E2Press_mnu_n (NcHICosmo *cosmo, const guint n, const gdouble z);
static gdouble _nc_hicosmo_E2 (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_dE2_dz (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_d2E2_dz2 (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_d3E2_dz3 (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_bgp_cs2 (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_Dc (NcHICosmo *cosmo, const gdouble z);

static guint _nc_hicosmo_NMassNu (NcHICosmo *cosmo);
static void _nc_hicosmo_MassNuInfo (NcHICosmo *cosmo, const guint nu_i, gdouble *mass_eV, gdouble *T_0, gdouble *xi, gdouble *g);

static void _nc_hicosmo_get_bg_var (NcHICosmo *cosmo, const gdouble t, NcHIPertBGVar *bg_var);

/* Default implemented */

static gdouble _nc_hicosmo_Omega_m0 (NcHICosmo *cosmo);
static gdouble _nc_hicosmo_Omega_r0 (NcHICosmo *cosmo);

static gdouble _nc_hicosmo_E2Omega_b (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_E2Omega_c (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_E2Omega_g (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_E2Omega_nu (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_E2Omega_m (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_E2Omega_r (NcHICosmo *cosmo, const gdouble z);
static gdouble _nc_hicosmo_E2Omega_t (NcHICosmo *cosmo, const gdouble z);

/* End methods */

static void
nc_hicosmo_class_init (NcHICosmoClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);
  NcmModelClass *model_class = NCM_MODEL_CLASS (klass);

  model_class->set_property = &_nc_hicosmo_set_property;
  model_class->get_property = &_nc_hicosmo_get_property;
  object_class->constructed = &nc_hicosmo_constructed;
  object_class->dispose     = &nc_hicosmo_dispose;
  object_class->finalize    = &nc_hicosmo_finalize;

  ncm_model_class_set_name_nick (model_class, "Abstract class for HI cosmological models.", "NcHICosmo");
  ncm_model_class_add_params (model_class, 0, 0, PROP_SIZE);

  g_object_class_install_property (object_class,
                                   PROP_YP,
                                   g_param_spec_double ("Yp",
                                                        NULL,
                                                        "Removed: ignored, Yp now comes from the bbn submodel",
                                                        0.0, 1.0, NC_BBN_PARAMETRIZED_DEFAULT_YP_4HE,
                                                        G_PARAM_WRITABLE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  g_object_class_install_property (object_class,
                                   PROP_YP_FIT,
                                   g_param_spec_boolean ("Yp-fit",
                                                         NULL,
                                                         "Removed: the sampled-Yp compat mode is gone; TRUE is a fatal error",
                                                         FALSE,
                                                         G_PARAM_WRITABLE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  ncm_model_class_add_submodels (model_class, 3);
  ncm_model_class_set_submodel (model_class, 0, "reion", "reion", NC_TYPE_HIREION);
  ncm_model_class_set_submodel (model_class, 1, "prim", "prim", NC_TYPE_HIPRIM);
  ncm_model_class_set_submodel (model_class, 2, "bbn", "bbn", NC_TYPE_BBN);

  ncm_mset_model_register_id (model_class,
                              "NcHICosmo",
                              "Homogeneous and isotropic cosmological models.",
                              NULL,
                              FALSE,
                              NCM_MSET_MODEL_MAIN);

  ncm_model_class_check_params_info (model_class);

  model_class->valid        = &_nc_hicosmo_valid;
  model_class->add_submodel = &_nc_hicosmo_add_submodel;

  klass->H0              = &_nc_hicosmo_H0;
  klass->Omega_b0        = &_nc_hicosmo_Omega_b0;
  klass->Omega_g0        = &_nc_hicosmo_Omega_g0;
  klass->Omega_nu0       = &_nc_hicosmo_Omega_nu0;
  klass->Omega_mnu0      = &_nc_hicosmo_Omega_mnu0;
  klass->Press_mnu0      = &_nc_hicosmo_Press_mnu0;
  klass->Omega_mnu0_n    = &_nc_hicosmo_Omega_mnu0_n;
  klass->Press_mnu0_n    = &_nc_hicosmo_Press_mnu0_n;
  klass->Omega_r0        = &_nc_hicosmo_Omega_r0;
  klass->Omega_c0        = &_nc_hicosmo_Omega_c0;
  klass->Omega_t0        = &_nc_hicosmo_Omega_t0;
  klass->T_gamma0        = &_nc_hicosmo_T_gamma0;
  klass->Yp_4He          = &_nc_hicosmo_Yp_4He;
  klass->z_lss           = &_nc_hicosmo_z_lss;
  klass->as_drag         = &_nc_hicosmo_as_drag;
  klass->as_drag_is_free = &_nc_hicosmo_as_drag_is_free;
  klass->xb              = &_nc_hicosmo_xb;

  klass->E2Omega_mnu   = &_nc_hicosmo_E2Omega_mnu;
  klass->E2Press_mnu   = &_nc_hicosmo_E2Press_mnu;
  klass->E2Omega_mnu_n = &_nc_hicosmo_E2Omega_mnu_n;
  klass->E2Press_mnu_n = &_nc_hicosmo_E2Press_mnu_n;

  klass->E2         = &_nc_hicosmo_E2;
  klass->dE2_dz     = &_nc_hicosmo_dE2_dz;
  klass->d2E2_dz2   = &_nc_hicosmo_d2E2_dz2;
  klass->d3E2_dz3   = &_nc_hicosmo_d3E2_dz3;
  klass->bgp_cs2    = &_nc_hicosmo_bgp_cs2;
  klass->Dc         = &_nc_hicosmo_Dc;
  klass->NMassNu    = &_nc_hicosmo_NMassNu;
  klass->MassNuInfo = &_nc_hicosmo_MassNuInfo;

  klass->get_bg_var = &_nc_hicosmo_get_bg_var;

  nc_hicosmo_set_Omega_m0_impl (klass, &_nc_hicosmo_Omega_m0);
  nc_hicosmo_set_Omega_r0_impl (klass, &_nc_hicosmo_Omega_r0);

  nc_hicosmo_set_E2Omega_b_impl   (klass, &_nc_hicosmo_E2Omega_b);
  nc_hicosmo_set_E2Omega_c_impl   (klass, &_nc_hicosmo_E2Omega_c);
  nc_hicosmo_set_E2Omega_g_impl   (klass, &_nc_hicosmo_E2Omega_g);
  nc_hicosmo_set_E2Omega_nu_impl  (klass, &_nc_hicosmo_E2Omega_nu);
  nc_hicosmo_set_E2Omega_m_impl   (klass, &_nc_hicosmo_E2Omega_m);
  nc_hicosmo_set_E2Omega_r_impl   (klass, &_nc_hicosmo_E2Omega_r);
  nc_hicosmo_set_E2Omega_t_impl   (klass, &_nc_hicosmo_E2Omega_t);
}

static gdouble
_nc_hicosmo_H0 (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_H0: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Omega_b0 (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_Omega_b0: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Omega_c0 (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_Omega_c0: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Omega_g0 (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_Omega_g0: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Omega_nu0 (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_Omega_nu0: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Omega_mnu0 (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_Omega_mnu0: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Press_mnu0 (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_Press_mnu0: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Omega_t0 (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_Omega_t0: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_T_gamma0 (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_T_gamma0: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Yp_4He (NcHICosmo *cosmo)
{
  /*
   * Every cosmology carries a nucleosynthesis submodel, created by default in
   * nc_hicosmo_constructed(), so Yp is answered here once for all of them
   * rather than reimplemented per background model.
   */
  NcBBN *bbn = nc_hicosmo_peek_bbn (cosmo);

  g_assert (bbn != NULL);

  return nc_bbn_Yp_4He (bbn, cosmo);
}

static gdouble
_nc_hicosmo_z_lss (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_z_lss: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_as_drag (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_as_drag: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gboolean
_nc_hicosmo_as_drag_is_free (NcHICosmo *cosmo)
{
  return ncm_model_check_impl_opt (NCM_MODEL (cosmo), NC_HICOSMO_IMPL_as_drag);
}

static gdouble
_nc_hicosmo_xb (NcHICosmo *cosmo)
{
  g_error ("nc_hicosmo_xb: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Omega_mnu0_n (NcHICosmo *cosmo, const guint n)
{
  g_error ("nc_hicosmo_Omega_mnu0_n: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Press_mnu0_n (NcHICosmo *cosmo, const guint n)
{
  g_error ("nc_hicosmo_Press_mnu0_n: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_E2Omega_mnu (NcHICosmo *cosmo, const gdouble z)
{
  g_error ("nc_hicosmo_E2Omega_mnu: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_E2Press_mnu (NcHICosmo *cosmo, const gdouble z)
{
  g_error ("nc_hicosmo_E2Press_mnu: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_E2 (NcHICosmo *cosmo, const gdouble z)
{
  g_error ("nc_hicosmo_E2: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_dE2_dz (NcHICosmo *cosmo, const gdouble z)
{
  g_error ("nc_hicosmo_dE2_dz: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_d2E2_dz2 (NcHICosmo *cosmo, const gdouble z)
{
  g_error ("nc_hicosmo_d2E2_dz2: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_d3E2_dz3 (NcHICosmo *cosmo, const gdouble z)
{
  g_error ("nc_hicosmo_d3E2_dz3: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_bgp_cs2 (NcHICosmo *cosmo, const gdouble z)
{
  g_error ("nc_hicosmo_bgp_cs2: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_Dc (NcHICosmo *cosmo, const gdouble z)
{
  g_error ("nc_hicosmo_Dc: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_E2Omega_mnu_n (NcHICosmo *cosmo, const guint n, const gdouble z)
{
  g_error ("nc_hicosmo_E2Omega_mnu_n: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static gdouble
_nc_hicosmo_E2Press_mnu_n (NcHICosmo *cosmo, const guint n, const gdouble z)
{
  g_error ("nc_hicosmo_E2Press_mnu_n: model `%s' does not implement this function.", G_OBJECT_TYPE_NAME (cosmo));

  return 0.0;
}

static guint
_nc_hicosmo_NMassNu (NcHICosmo *cosmo)
{
  return 0;
}

static void
_nc_hicosmo_MassNuInfo (NcHICosmo *cosmo, const guint nu_i, gdouble *mass_eV, gdouble *T_0, gdouble *xi, gdouble *g)
{
  g_error ("nc_hicosmo_NuMass: model `%s' does not implement massive neutrinos.", G_OBJECT_TYPE_NAME (cosmo));
}

static void
_nc_hicosmo_get_bg_var (NcHICosmo *cosmo, const gdouble t, NcHIPertBGVar *bg_var)
{
  g_error ("_nc_hicosmo_get_bg_var: model `%s' does not implement perturbation background variables.", G_OBJECT_TYPE_NAME (cosmo));
}

static gdouble
_nc_hicosmo_Omega_m0 (NcHICosmo *cosmo)
{
  return (nc_hicosmo_Omega_b0 (cosmo) + nc_hicosmo_Omega_c0 (cosmo));
}

static gdouble
_nc_hicosmo_Omega_r0 (NcHICosmo *cosmo)
{
  return (nc_hicosmo_Omega_g0 (cosmo) + nc_hicosmo_Omega_nu0 (cosmo));
}

static gdouble
_nc_hicosmo_E2Omega_b (NcHICosmo *cosmo, const gdouble z)
{
  const gdouble Omega_b0 = nc_hicosmo_Omega_b0 (cosmo);
  const gdouble x3       = gsl_pow_3 (1.0 + z);

  return Omega_b0 * x3;
}

static gdouble
_nc_hicosmo_E2Omega_c (NcHICosmo *cosmo, const gdouble z)
{
  const gdouble Omega_c0 = nc_hicosmo_Omega_c0 (cosmo);
  const gdouble x3       = gsl_pow_3 (1.0 + z);

  return Omega_c0 * x3;
}

static gdouble
_nc_hicosmo_E2Omega_g (NcHICosmo *cosmo, const gdouble z)
{
  const gdouble Omega_g0 = nc_hicosmo_Omega_g0 (cosmo);
  const gdouble x4       = gsl_pow_4 (1.0 + z);

  return Omega_g0 * x4;
}

static gdouble
_nc_hicosmo_E2Omega_nu (NcHICosmo *cosmo, const gdouble z)
{
  const gdouble Omega_nu0 = nc_hicosmo_Omega_nu0 (cosmo);
  const gdouble x4        = gsl_pow_4 (1.0 + z);

  return Omega_nu0 * x4;
}

static gdouble
_nc_hicosmo_E2Omega_m (NcHICosmo *cosmo, const gdouble z)
{
  const gdouble Omega_m0 = nc_hicosmo_Omega_m0 (cosmo);
  const gdouble x3       = gsl_pow_3 (1.0 + z);

  return Omega_m0 * x3;
}

static gdouble
_nc_hicosmo_E2Omega_r (NcHICosmo *cosmo, const gdouble z)
{
  const gdouble Omega_r0 = nc_hicosmo_Omega_r0 (cosmo);
  const gdouble x4       = gsl_pow_4 (1.0 + z);

  return Omega_r0 * x4;
}

static gdouble
_nc_hicosmo_E2Omega_t (NcHICosmo *cosmo, const gdouble z)
{
  const gdouble Omega_k0 = nc_hicosmo_Omega_k0 (cosmo);
  const gdouble x2       = gsl_pow_2 (1.0 + z);

  return nc_hicosmo_E2 (cosmo, z) - Omega_k0 * x2;
}

static gboolean
_nc_hicosmo_valid (NcmModel *model)
{
  if (!NCM_MODEL_CLASS (nc_hicosmo_parent_class)->valid (model))
    return FALSE;

  /* Chain up : start */

  return (nc_hicosmo_E2 (NC_HICOSMO (model), 0.0) >= 0.0);
}

static void
_nc_hicosmo_add_submodel (NcmModel *model, NcmModel *submodel)
{
  /* Chain up : start */
  NCM_MODEL_CLASS (nc_hicosmo_parent_class)->add_submodel (model, submodel);
  {
    NcHICosmo *cosmo = NC_HICOSMO (model);

    if (ncm_model_id (submodel) == nc_hiprim_id ())
    {
      nc_hiprim_clear (&cosmo->prim);
      cosmo->prim = nc_hiprim_ref (NC_HIPRIM (submodel));
    }
    else if (ncm_model_id (submodel) == nc_hireion_id ())
    {
      nc_hireion_clear (&cosmo->reion);
      cosmo->reion = nc_hireion_ref (NC_HIREION (submodel));
    }
    else if (ncm_model_id (submodel) == nc_bbn_id ())
    {
      nc_bbn_clear (&cosmo->bbn);
      cosmo->bbn = nc_bbn_ref (NC_BBN (submodel));
    }
  }
}

/**
 * nc_hicosmo_set_H0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of H0.
 *
 * Sets the implementation of H0 to @f.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, H0)

/**
 * nc_hicosmo_set_Omega_b0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Omega_b0.
 *
 * Sets the implementation for computing the baryon density parameter.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, Omega_b0)

/**
 * nc_hicosmo_set_Omega_c0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Omega_c0.
 *
 * Sets the implementation for computing the cold dark matter density parameter.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, Omega_c0)

/**
 * nc_hicosmo_set_Omega_g0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Omega_g0.
 *
 * Sets the implementation for computing the photon density parameter.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, Omega_g0)

/**
 * nc_hicosmo_set_Omega_nu0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Omega_nu0.
 *
 * Sets the implementation for computing the ultra-relativistic neutrino density parameter.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, Omega_nu0)

/**
 * nc_hicosmo_set_Omega_mnu0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Omega_mnu0.
 *
 * Sets the implementation for computing the massive neutrino density parameter.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, Omega_mnu0)

/**
 * nc_hicosmo_set_Press_mnu0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Press_mnu0.
 *
 * Sets the implementation for computing the massive neutrino pressure.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, Press_mnu0)

/**
 * nc_hicosmo_set_Omega_mnu0_n_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Omega_mnu0_n.
 *
 * Sets the implementation for computing the n-th massive neutrino density parameter.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoVFunc0, Omega_mnu0_n)

/**
 * nc_hicosmo_set_Press_mnu0_n_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Press_mnu0_n.
 *
 * Sets the implementation for computing the n-th massive neutrino pressure.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoVFunc0, Press_mnu0_n)

/**
 * nc_hicosmo_set_Omega_m0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Omega_m0.
 *
 * Sets the implementation for computing the total matter density parameter.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, Omega_m0)

/**
 * nc_hicosmo_set_Omega_r0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Omega_r0.
 *
 * Sets the implementation for computing the total radiation density parameter.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, Omega_r0)

/**
 * nc_hicosmo_set_Omega_t0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Omega_t0.
 *
 * Sets the implementation for computing the total density parameter.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, Omega_t0)

/**
 * nc_hicosmo_set_T_gamma0_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of T_gamma0.
 *
 * Sets the implementation for computing the CMB temperature today.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, T_gamma0)

/**
 * nc_hicosmo_set_Yp_4He_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Yp_4He.
 *
 * Sets the implementation for computing the primordial Helium mass fraction.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, Yp_4He)

/**
 * nc_hicosmo_set_z_lss_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of z_lss.
 *
 * Sets the implementation for computing the last scattering surface redshift.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, z_lss)

/**
 * nc_hicosmo_set_as_drag_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of as_drag.
 *
 * Sets the implementation for computing the sound horizon at the drag epoch.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, as_drag)

/**
 * nc_hicosmo_set_as_drag_is_free_impl: (skip)
 * @model_class: a #NcHICosmoClass
 * @f: an implementation of as_drag_is_free
 *
 * Sets the implementation of nc_hicosmo_as_drag_is_free() for @model_class.
 */
void
nc_hicosmo_set_as_drag_is_free_impl (NcHICosmoClass *model_class, NcHICosmoFuncBool f)
{
  model_class->as_drag_is_free = f;
}

/**
 * nc_hicosmo_as_drag_is_free: (virtual as_drag_is_free)
 * @cosmo: a #NcHICosmo
 *
 * Whether the sound horizon at the drag epoch is the parameter returned by
 * nc_hicosmo_as_drag(). By default it is %TRUE when the model implements
 * nc_hicosmo_as_drag(); models where it is optional decide per instance. When it is
 * %FALSE, nc_distance_r_zd() computes the sound horizon from the model.
 *
 * Returns: whether the sound horizon at the drag epoch is a free parameter of @cosmo
 */
gboolean
nc_hicosmo_as_drag_is_free (NcHICosmo *cosmo)
{
  return NC_HICOSMO_GET_CLASS (cosmo)->as_drag_is_free (cosmo);
}

/**
 * nc_hicosmo_set_xb_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of xb.
 *
 * Sets the implementation for computing the baryon-photon momentum density ratio.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc0, xb)

/**
 * nc_hicosmo_set_E2Omega_b_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Omega_b.
 *
 * Sets the implementation for computing the baryonic density $E^2\Omega_{b} = \rho_b(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, E2Omega_b)

/**
 * nc_hicosmo_set_E2Omega_c_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Omega_c.
 *
 * Sets the implementation for computing the cold dark matter density $E^2\Omega_{c} = \rho_c(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, E2Omega_c)

/**
 * nc_hicosmo_set_E2Omega_g_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Omega_g.
 *
 * Sets the implementation for computing the photons density $E^2\Omega_{\gamma} = \rho_\gamma(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, E2Omega_g)

/**
 * nc_hicosmo_set_E2Omega_nu_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Omega_nu.
 *
 * Sets the implementation for computing the ultra-relativistic neutrinos density $E^2\Omega_{\nu} = \rho_\nu(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, E2Omega_nu)

/**
 * nc_hicosmo_set_E2Omega_mnu_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Omega_mnu.
 *
 * Sets the implementation for computing the massive neutrinos density $E^2\Omega_{m\nu} = \rho_{m\nu}(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, E2Omega_mnu)

/**
 * nc_hicosmo_set_E2Press_mnu_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Press_mnu.
 *
 * Sets the implementation for computing the massive neutrinos pressure $E^2P_{m\nu} = p_{m\nu}(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, E2Press_mnu)

/**
 * nc_hicosmo_set_E2Omega_mnu_n_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Omega_mnu_n.
 *
 * Sets the implementation for computing the n-th massive neutrinos density $E^2\Omega_{m\nu,n} = \rho_{m\nu,n}(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoVFunc1Z, E2Omega_mnu_n)

/**
 * nc_hicosmo_set_E2Press_mnu_n_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Press_mnu_n.
 *
 * Sets the implementation for computing the n-th massive neutrinos pressure $E^2P_{m\nu,n} = p_{m\nu,n}(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoVFunc1Z, E2Press_mnu_n)

/**
 * nc_hicosmo_set_E2Omega_m_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Omega_m.
 *
 * Sets the implementation for computing the total matter density $E^2\Omega_{m} = \rho_m(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, E2Omega_m)

/**
 * nc_hicosmo_set_E2Omega_r_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Omega_r.
 *
 * Sets the implementation for computing the total radiation density $\Omega_{r} = \rho_r(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, E2Omega_r)

/**
 * nc_hicosmo_set_E2Omega_t_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2Omega_t.
 *
 * Sets the implementation for computing the total density $E2\Omega_{t0} = \rho_t(z) / \rho_{\mathrm{crit}0}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, E2Omega_t)

/**
 * nc_hicosmo_set_E2_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of E2.
 *
 * Sets the implementation for computing the normalized Hubble function squared, $E^2(z)$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, E2)

/**
 * nc_hicosmo_set_dE2_dz_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of dE2_dz.
 *
 * Sets the implementation for computing the first derivative with respect to the redshift of the normalized Hubble function squared, $\frac{dE^2(z)}{dz}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, dE2_dz)

/**
 * nc_hicosmo_set_d2E2_dz2_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of d2E2_dz2.
 *
 * Sets the implementation for computing the second derivative with respect to the redshift of the normalized Hubble function squared, $\frac{d^2E^2(z)}{dz^2}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, d2E2_dz2)

/**
 * nc_hicosmo_set_d3E2_dz3_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of d3E2_dz3.
 *
 * Sets the implementation for computing the third derivative with respect to the redshift
 * of the normalized Hubble function squared, $\frac{d^3E^2(z)}{dz^3}$.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, d3E2_dz3)

/**
 * nc_hicosmo_set_bgp_cs2_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of bgp_cs2.
 *
 * Sets the implementation for computing the baryon-photon plasma sound speed squared.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, bgp_cs2)

/**
 * nc_hicosmo_set_Dc_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of Dc.
 *
 * Sets the implementation for computing the comoving distance.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFunc1Z, Dc)

/**
 * nc_hicosmo_set_NMassNu_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of NMassNu.
 *
 * Sets the implementation for computing the number of massive neutrino species.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFuncNMassNu, NMassNu)

/**
 * nc_hicosmo_set_MassNuInfo_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of MassNuInfo.
 *
 * Sets the implementation for retrieving massive neutrino information.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoFuncMassNuInfo, MassNuInfo)

/**
 * nc_hicosmo_set_get_bg_var_impl: (skip)
 * @model_class: a #NcmModelClass
 * @f: an implementation of get_bg_var.
 *
 * Sets the implementation for retrieving background perturbation variables.
 *
 */
NCM_MODEL_SET_IMPL_FUNC (NC_HICOSMO, NcHICosmo, nc_hicosmo, NcHICosmoGetBGVar, get_bg_var)


/**
 * nc_hicosmo_ref:
 * @cosmo: a #NcHICosmo
 *
 * Increases the reference count of @cosmo by one.
 *
 * Returns: (transfer full): @cosmo.
 */
NcHICosmo *
nc_hicosmo_ref (NcHICosmo * cosmo)
{
  return g_object_ref (cosmo);
}

/**
 * nc_hicosmo_free:
 * @cosmo: a #NcHICosmo
 *
 * Decreases the reference count of @cosmo by one.
 *
 */
void
nc_hicosmo_free (NcHICosmo *cosmo)
{
  g_object_unref (cosmo);
}

/**
 * nc_hicosmo_clear:
 * @cosmo: a #NcHICosmo
 *
 * The reference count of @cosmo is decreased and the pointer is set to NULL.
 *
 */
void
nc_hicosmo_clear (NcHICosmo **cosmo)
{
  g_clear_object (cosmo);
}

static void
_nc_hicosmo_log_all_models_go (GType model_type, guint n)
{
  guint nc, i, j;
  GType *models = g_type_children (model_type, &nc);

  for (i = 0; i < nc; i++)
  {
    guint ncc;
    GType *modelsc = g_type_children (models[i], &ncc);

    g_message ("#  ");

    for (j = 0; j < n; j++)
      g_message (" ");

    g_message ("%s\n", g_type_name (models[i]));

    if (ncc)
      _nc_hicosmo_log_all_models_go (models[i], n + 2);

    g_free (modelsc);
  }

  g_free (models);
}

/**
 * nc_hicosmo_log_all_models:
 * @parent: #GType of the parent model
 *
 * Logs all models descending from @parent.
 *
 */
void
nc_hicosmo_log_all_models (GType parent)
{
  g_message ("# Registered NcHICosmo:%s are:\n", g_type_name (parent));
  _nc_hicosmo_log_all_models_go (parent, 0);
}

typedef struct _zt_params
{
  NcHICosmo *cosmo;
} zt_params;

static gdouble
_nc_hicosmo_zt_func (gdouble z, void *params)
{
  zt_params *p = (zt_params *) params;

  return nc_hicosmo_q (p->cosmo, z);
}

/**
 * nc_hicosmo_zt:
 * @cosmo: a #NcHICosmo
 * @z_max: maximum redshift $z_\mathrm{max}$
 *
 * Computes the deceleration-acceleration transition redshift, $z_t$ (find
 * numerically the first root of $q(z)$ in the interval $[0,z_\mathrm{max}]$).
 * If $z_t$ is not found, i.e., $q(z) \neq 0$ in the entire redshift interval,
 * the function returns NAN.
 *
 * Redshift interval: $[0.0, @z_max]$.
 *
 * Returns: the transition redshift $z_t$ or NAN if not found.
 */
gdouble
nc_hicosmo_zt (NcHICosmo *cosmo, const gdouble z_max)
{
  gint status;
  gint iter = 0, max_iter = 10000;
  gdouble zt;
  gdouble z_hi         = 0.0;
  gdouble z_lo         = 0.0;
  const gdouble step   = (1.0e-1 > z_max) ? (z_max / 10.0) : 1.0e-1;
  const gdouble reltol = 1.0e-7;
  const gdouble q0     = nc_hicosmo_q (cosmo, z_lo);
  gsl_function F;
  zt_params params;

  params.cosmo = cosmo;

  F.function = &_nc_hicosmo_zt_func;
  F.params   = &params;

  do {
    z_hi += step;
  } while (q0 * nc_hicosmo_q (cosmo, z_hi) >= 0.0 && (z_hi < z_max));

  if (z_hi > z_max)
    return GSL_NAN;

  gsl_root_fsolver_set (cosmo->s, &F, z_lo, z_hi);

  /*
   *  printf ("using %s method\n",
   *       gsl_root_fsolver_name (cosmo->s));
   *
   *  printf ("%5s [%9s, %9s] %9s %10s %9s\n",
   *       "iter", "lower", "upper", "root",
   *       "err", "err(est)");
   *
   *  printf ("zmin = %.5g zmax = %.5g\n", z_lo, z_max);
   */

  do {
    iter++;
    status = gsl_root_fsolver_iterate (cosmo->s);

    zt     = gsl_root_fsolver_root (cosmo->s);
    z_lo   = gsl_root_fsolver_x_lower (cosmo->s);
    z_hi   = gsl_root_fsolver_x_upper (cosmo->s);
    status = gsl_root_test_interval (z_lo, z_hi, 0.0, reltol);

    /*
     *  if (status == GSL_SUCCESS)
     *  printf ("Converged:\n");
     *
     *  printf ("%5d [%.7f, %.7f] %.7f %.7f\n",
     *  iter, z_lo, z_max,
     *  zt, z_max - z_lo);
     */
  } while (status == GSL_CONTINUE && iter < max_iter);

  if (status != GSL_SUCCESS)
    return GSL_NAN;
  else
    return zt;
}

typedef struct _qE2_max_params
{
  NcHICosmo *cosmo;
} qE2_max_params;

static gdouble
_nc_hicosmo_qE2_max_func (gdouble z, void *params)
{
  qE2_max_params *p = (qE2_max_params *) params;

  return -nc_hicosmo_mqE2 (p->cosmo, z);
}

/**
 * nc_hicosmo_mqE2_max:
 * @cosmo: a #NcHICosmo
 * @z_max: maximum redshift $z_\mathrm{max}$
 * @zm: (out): redshift of the maximum $z_m$
 * @mqE2m: (out): the value of $-q(z_m)E^2(z_m)$
 *
 * Computes the maximum of $-qE^2$ in the redshift interval: $[0.0, @z_max]$.
 */
void
nc_hicosmo_mqE2_max (NcHICosmo *cosmo, const gdouble z_max, gdouble *zm, gdouble *mqE2m)
{
  gint status;
  gint iter = 0, max_iter = 10000;
  const gdouble step   = (1.0e-3 > z_max) ? (z_max * 1.0e-3) : 1.0e-3;
  const gdouble reltol = 1.0e-7;
  gdouble z_lo         = 0.0;
  gdouble z_hi         = step;
  gsl_function F;
  zt_params params;
  gdouble zm_0, qE2_0, zi;
  gint ret;

  params.cosmo = cosmo;

  F.function = &_nc_hicosmo_qE2_max_func;
  F.params   = &params;

  zm_0  = z_lo;
  qE2_0 = -nc_hicosmo_mqE2 (cosmo, zm_0);

  zi = z_lo;

  do {
    const gdouble zm_try  = zi = zi + step;
    const gdouble qE2_try = -nc_hicosmo_mqE2 (cosmo, zm_try);

    if (qE2_try < qE2_0)
    {
      zm_0  = zm_try;
      qE2_0 = qE2_try;

      z_lo = ((zm_try - step) < 0.0)   ? 0.0   : (zm_try - step);
      z_hi = ((zm_try + step) > z_max) ? z_max : (zm_try + step);
    }

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g\n", zm_try, qE2_try, zm_0, qE2_0);*/
  } while (zi < z_max);

  if ((zm_0 <= z_lo) || (zm_0 >= z_hi))
    zm_0 = 0.5 * (z_lo + z_hi);

  ret = gsl_min_fminimizer_set (cosmo->smin, &F, zm_0, z_lo, z_hi);
  NCM_TEST_GSL_RESULT ("nc_hicosmo_mqE2_max", ret);

  do {
    iter++;
    status = gsl_min_fminimizer_iterate (cosmo->smin);

    zm_0   = gsl_min_fminimizer_x_minimum (cosmo->smin);
    z_lo   = gsl_min_fminimizer_x_lower (cosmo->smin);
    z_hi   = gsl_min_fminimizer_x_upper (cosmo->smin);
    status = gsl_min_test_interval (z_lo, z_hi, 0.0, reltol);

    if (z_hi < 1.0e-10)
    {
      zm_0   = 0.0;
      status = GSL_SUCCESS;
    }

    /*printf ("%d % 22.15g % 22.15g % 22.15g %d\n", iter, zm_0, z_lo, z_hi, status);*/
  } while (status == GSL_CONTINUE && iter < max_iter);

  if (status != GSL_SUCCESS)
  {
    zm[0]    = GSL_NAN;
    mqE2m[0] = GSL_NAN;
  }
  else
  {
    zm[0]    = zm_0;
    mqE2m[0] = nc_hicosmo_mqE2 (cosmo, zm_0);
  }
}

typedef struct _dec_min_params
{
  NcHICosmo *cosmo;
} dec_min_params;

static gdouble
_nc_hicosmo_dec_min_func (gdouble z, void *params)
{
  dec_min_params *p = (dec_min_params *) params;

  return nc_hicosmo_dec (p->cosmo, z);
}

/**
 * nc_hicosmo_dec_min:
 * @cosmo: a #NcHICosmo
 * @z_max: maximum redshift $z_\mathrm{max}$
 * @zm: (out): redshift of the maximum $z_m$
 * @decm: (out): the value of nc_hicosmo_dec() calculated at $z_m$
 *
 * Computes the maximum of dec (nc_hicosmo_dec()) in the redshift interval: $[0.0, @z_max]$.
 */
void
nc_hicosmo_dec_min (NcHICosmo *cosmo, const gdouble z_max, gdouble *zm, gdouble *decm)
{
  gint status;
  gint iter = 0, max_iter = 10000;
  const gdouble step   = (1.0e-3 > z_max) ? (z_max * 1.0e-3) : 1.0e-3;
  const gdouble reltol = 1.0e-7;
  gdouble z_lo         = 0.0;
  gdouble z_hi         = step;
  gsl_function F;
  zt_params params;
  gdouble zm_0, dec_0, zi;
  gint ret;

  params.cosmo = cosmo;

  F.function = &_nc_hicosmo_dec_min_func;
  F.params   = &params;

  zm_0  = z_lo;
  dec_0 = nc_hicosmo_dec (cosmo, zm_0);

  zi = z_lo;

  do {
    const gdouble zm_try  = zi = zi + step;
    const gdouble dec_try = nc_hicosmo_dec (cosmo, zm_try);

    if (dec_try < dec_0)
    {
      zm_0  = zm_try;
      dec_0 = dec_try;

      z_lo = ((zm_try - step) < 0.0)   ? 0.0   : (zm_try - step);
      z_hi = ((zm_try + step) > z_max) ? z_max : (zm_try + step);
    }

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g\n", zm_try, dec_try, zm_0, dec_0);*/
  } while (zi < z_max);

  if ((zm_0 <= z_lo) || (zm_0 >= z_hi))
    zm_0 = 0.5 * (z_lo + z_hi);

  ret = gsl_min_fminimizer_set (cosmo->smin, &F, zm_0, z_lo, z_hi);
  NCM_TEST_GSL_RESULT ("nc_hicosmo_dec_min", ret);

  do {
    iter++;
    status = gsl_min_fminimizer_iterate (cosmo->smin);

    zm_0   = gsl_min_fminimizer_x_minimum (cosmo->smin);
    z_lo   = gsl_min_fminimizer_x_lower (cosmo->smin);
    z_hi   = gsl_min_fminimizer_x_upper (cosmo->smin);
    status = gsl_min_test_interval (z_lo, z_hi, 0.0, reltol);

    if (z_hi < 1.0e-10)
    {
      zm_0   = 0.0;
      status = GSL_SUCCESS;
    }

    /*printf ("%d % 22.15g % 22.15g % 22.15g %d\n", iter, zm_0, z_lo, z_hi, status);*/
  } while (status == GSL_CONTINUE && iter < max_iter);

  if (status != GSL_SUCCESS)
  {
    zm[0]   = GSL_NAN;
    decm[0] = GSL_NAN;
  }
  else
  {
    zm[0]   = zm_0;
    decm[0] = nc_hicosmo_dec (cosmo, zm_0);
  }
}

typedef struct _q_min_params
{
  NcHICosmo *cosmo;
} q_min_params;

static gdouble
_nc_hicosmo_q_min_func (gdouble z, void *params)
{
  q_min_params *p = (q_min_params *) params;

  return nc_hicosmo_q (p->cosmo, z);
}

/**
 * nc_hicosmo_q_min:
 * @cosmo: a #NcHICosmo
 * @z_max: maximum redshift $z_\mathrm{max}$
 * @zm: (out): redshift of the maximum $z_m$
 * @qm: (out): the value of $q(z_m)$
 *
 * Computes the maximum of $q(z)$ (nc_hicosmo_q()) in the redshift interval: $[0.0, @z_max]$.
 */
void
nc_hicosmo_q_min (NcHICosmo *cosmo, const gdouble z_max, gdouble *zm, gdouble *qm)
{
  gint status;
  gint iter = 0, max_iter = 10000;
  const gdouble step   = (1.0e-3 > z_max) ? (z_max * 1.0e-3) : 1.0e-3;
  const gdouble reltol = 1.0e-7;
  gdouble z_lo         = 0.0;
  gdouble z_hi         = step;
  gsl_function F;
  zt_params params;
  gdouble zm_0, q_0, zi;
  gint ret;

  params.cosmo = cosmo;

  F.function = &_nc_hicosmo_q_min_func;
  F.params   = &params;

  zm_0 = z_lo;
  q_0  = nc_hicosmo_q (cosmo, zm_0);

  zi = z_lo;

  do {
    const gdouble zm_try = zi = zi + step;
    const gdouble q_try  = nc_hicosmo_q (cosmo, zm_try);

    if (q_try < q_0)
    {
      zm_0 = zm_try;
      q_0  = q_try;

      z_lo = ((zm_try - step) < 0.0)   ? 0.0   : (zm_try - step);
      z_hi = ((zm_try + step) > z_max) ? z_max : (zm_try + step);
    }

    /*printf ("% 22.15g % 22.15g % 22.15g % 22.15g\n", zm_try, q_try, zm_0, q_0);*/
  } while (zi < z_max);

  if ((zm_0 <= z_lo) || (zm_0 >= z_hi))
    zm_0 = 0.5 * (z_lo + z_hi);

  ret = gsl_min_fminimizer_set (cosmo->smin, &F, zm_0, z_lo, z_hi);
  NCM_TEST_GSL_RESULT ("nc_hicosmo_q_min", ret);

  do {
    iter++;
    status = gsl_min_fminimizer_iterate (cosmo->smin);

    zm_0   = gsl_min_fminimizer_x_minimum (cosmo->smin);
    z_lo   = gsl_min_fminimizer_x_lower (cosmo->smin);
    z_hi   = gsl_min_fminimizer_x_upper (cosmo->smin);
    status = gsl_min_test_interval (z_lo, z_hi, 0.0, reltol);

    if (z_hi < 1.0e-10)
    {
      zm_0   = 0.0;
      status = GSL_SUCCESS;
    }

    /*printf ("%d % 22.15g % 22.15g % 22.15g %d\n", iter, zm_0, z_lo, z_hi, status);*/
  } while (status == GSL_CONTINUE && iter < max_iter);

  if (status != GSL_SUCCESS)
  {
    zm[0] = GSL_NAN;
    qm[0] = GSL_NAN;
  }
  else
  {
    zm[0] = zm_0;
    qm[0] = nc_hicosmo_q (cosmo, zm_0);
  }
}

/*
 * Inlined functions
 */
/**
 * nc_hicosmo_H0: (virtual H0)
 * @cosmo: a #NcHICosmo
 *
 * The value of the Hubble constant in unit of $\mathrm{m}\,\mathrm{s}^{-1}\,\mathrm{kpc}^{-1}$,
 * see ncm_c_kpc().
 *
 * Returns: $H_0 \left[\mathrm{m}\,\mathrm{s}^{-1}\,\mathrm{kpc}^{-1}\right]$
 */
/**
 * nc_hicosmo_RH_Mpc:
 * @cosmo: a #NcHICosmo
 *
 * Calculates the Hubble radius in unit of
 * Mpc, i.e., $R_H = (c / (H_0 \times 1\,\mathrm{Mpc}))$.
 *
 * Returns: $R_H \left[\mathrm{Mpc}\right]$.
 */
/**
 * nc_hicosmo_RH_planck:
 * @cosmo: a #NcHICosmo
 *
 * Calculates the Hubble radius in unit of
 * Mpc, i.e., $R_H = (c / (H_0 \times l_\mathrm{planck}))$.
 * See ncm_c_planck_length().
 *
 * Returns: $R_H \left[l_\mathrm{planck}\right]$.
 */
/**
 * nc_hicosmo_h:
 * @cosmo: a #NcHICosmo
 *
 * Reduced Hubble constant, $h \equiv H_0 / (1\times\mathrm{m}\mathrm{s}^{-1}\mathrm{kpc}^{-1})$.
 *
 * Returns: $h$.
 */
/**
 * nc_hicosmo_h2:
 * @cosmo: a #NcHICosmo
 *
 * Reduced Hubble constant [nc_hicosmo_h()] squared $h^2$.
 *
 * Returns: $h^2$.
 */
/**
 * nc_hicosmo_Omega_b0: (virtual Omega_b0)
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless baryon density today $\Omega_{b0} = \rho_{b0} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $\Omega_{b0}$
 */
/**
 * nc_hicosmo_Omega_c0: (virtual Omega_c0)
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless cold dark matter density today $\Omega_{c0} = \rho_{c0} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $\Omega_{c0}$
 */
/**
 * nc_hicosmo_Omega_g0: (virtual Omega_g0)
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless photon density today $\Omega_{\gamma0} = \rho_{\gamma0} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $\Omega_{\gamma0}$
 */
/**
 * nc_hicosmo_Omega_nu0: (virtual Omega_nu0)
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless relativistic neutrinos density today $\Omega_{\nu0} = \rho_{\nu0} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $\Omega_{\nu0}$
 */
/**
 * nc_hicosmo_Omega_mnu0: (virtual Omega_mnu0)
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless massive neutrinos density today $\Omega_{m\nu0} = \rho_{m\nu0} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $\Omega_{m\nu0}$
 */
/**
 * nc_hicosmo_Press_mnu0: (virtual Press_mnu0)
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless massive neutrinos pressure today $P_{m\nu0} = p_{m\nu0} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $P_{m\nu0}$
 */
/**
 * nc_hicosmo_Omega_mnu0_n: (virtual Omega_mnu0_n)
 * @cosmo: a #NcHICosmo
 * @n: massive neutrino index
 *
 * The n-th dimensionless massive neutrinos density today $\Omega_{m\nu0,n} = \rho_{m\nu0,n} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $\Omega_{m\nu0,n}$
 */
/**
 * nc_hicosmo_Press_mnu0_n: (virtual Press_mnu0_n)
 * @cosmo: a #NcHICosmo
 * @n: massive neutrino index
 *
 * The n-th dimensionless massive neutrinos pressure today $P_{m\nu0,n} = p_{m\nu0,n} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $P_{m\nu0,n}$
 */
/**
 * nc_hicosmo_Omega_m0:
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless total dust density today $\Omega_{m0} = \rho_{m0} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $\Omega_{m0}$.
 */
/**
 * nc_hicosmo_Omega_r0: (virtual Omega_r0)
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless total radiation density today $\Omega_{r0} = \rho_{r0} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $\Omega_{r0}$
 */
/**
 * nc_hicosmo_Omega_b0h2:
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless baryon density today [nc_hicosmo_Omega_b0()] times $h^2$.
 *
 * Returns: $\Omega_{b0}h^2$.
 */
/**
 * nc_hicosmo_Omega_c0h2:
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless cold dark matter density today [nc_hicosmo_Omega_c0()] times $h^2$.
 *
 * Returns: $\Omega_{c0}h^2$.
 */
/**
 * nc_hicosmo_Omega_g0h2:
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless photon density today [nc_hicosmo_Omega_g0()] times $h^2$.
 *
 * Returns: $\Omega_{\gamma0}h^2$.
 */
/**
 * nc_hicosmo_Omega_nu0h2:
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless relativistic neutrinos density today [nc_hicosmo_Omega_nu0()] times $h^2$.
 *
 * Returns: $\Omega_{\nu0}h^2$.
 */
/**
 * nc_hicosmo_Omega_mnu0h2:
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless massive neutrinos density today [nc_hicosmo_Omega_mnu0()] times $h^2$.
 *
 * Returns: $\Omega_{m\nu0}h^2$.
 */
/**
 * nc_hicosmo_Omega_m0h2:
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless total dust density today [nc_hicosmo_Omega_m0()] times $h^2$.
 *
 * Returns: $\Omega_{m0}h^2$.
 */
/**
 * nc_hicosmo_Omega_r0h2:
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless total radiation density today [nc_hicosmo_Omega_r0()] times $h^2$.
 *
 * Returns: $\Omega_{r0}h^2$.
 */
/**
 * nc_hicosmo_Omega_t0: (virtual Omega_t0)
 * @cosmo: a #NcHICosmo
 *
 * Dimensionless total matter density today $\Omega_{t0} = \rho_{t0} / \rho_{\mathrm{crit}0}$,
 * see nc_hicosmo_crit_density().
 *
 * Returns: $\Omega_{t0}$
 */
/**
 * nc_hicosmo_Omega_k0:
 * @cosmo: a #NcHICosmo
 *
 * The curvature parameter today, $\Omega_{k0}$.
 *
 * Returns: $\Omega_{k0}$.
 */

/**
 * nc_hicosmo_T_gamma0: (virtual T_gamma0)
 * @cosmo: a #NcHICosmo
 *
 * Gets the cosmic microwave background radiation temperature today.
 *
 * Returns: $T_{\gamma0} \left[\mathrm{K}\right]$.
 */
/**
 * nc_hicosmo_Yp_4He: (virtual Yp_4He)
 * @cosmo: a #NcHICosmo
 *
 * Gets the primordial Helium mass fraction, i.e.,
 * $$Y_p = \frac{m_\mathrm{He}n_\mathrm{He}}
 * {m_\mathrm{He}n_\mathrm{He} + m_\mathrm{H}n_\mathrm{H}},$$ where $m_\mathrm{He}$,
 * $n_\mathrm{He}$, $m_\mathrm{H}$ and $m_\mathrm{H}$ are respectively Helium-4 mass and
 * number density and Hydrogen-1 mass and number density.
 *
 * Returns: $Y_p$.
 */
/**
 * nc_hicosmo_Yp_1H:
 * @cosmo: a #NcHICosmo
 *
 * The primordial hydrogen mass fraction $$Y_{\text{1H}p} = 1 - Y_p,$$
 * where $Y_p$ is the helium mass fraction, see nc_hicosmo_Yp_4He().
 *
 * Returns: $Y_{\text{1H}p}$.
 */
/**
 * nc_hicosmo_XHe:
 * @cosmo: a #NcHICosmo
 *
 * The primordial Helium to Hydrogen ratio $$X_\text{He} =
 * \frac{n_\text{He}}{n_\text{H}} = \frac{m_\text{1H}}{m_\text{4He}}
 * \frac{Y_p}{Y_{\text{1H}p}},$$ see nc_hicosmo_Yp_1H() and nc_hicosmo_Yp_4He().
 *
 * Returns: The primordial Helium to Hydrogen ratio $X_\text{He}$.
 */
/**
 * nc_hicosmo_crit_density:
 * @cosmo: a #NcHICosmo
 *
 * Calculates the critical density $\rho_\mathrm{crit}$ using
 * ncm_c_crit_density_h2() $\times$ nc_hicosmo_h2().
 *
 * Returns: The critical density $\rho_{\mathrm{crit}0}$.
 */
/**
 * nc_hicosmo_baryon_density:
 * @cosmo: a #NcHICosmo
 *
 * Calculates the baryon density $\rho_{b0} = \rho_{\mathrm{crit}0} \Omega_{b0}$
 * using nc_hicosmo_crit_density() $\times$ nc_hicosmo_Omega_b0().
 *
 * Returns: The baryon density $\rho_{b0}$.
 */
/**
 * nc_hicosmo_He_number_density:
 * @cosmo: a #NcHICosmo
 *
 * Calculates the Helium-4 number density $n_\mathrm{4He} = Y_p n_{b0} / m_\mathrm{4He}$
 * using nc_hicosmo_Yp_4He() $\times$ nc_hicosmo_baryon_density() / ncm_c_rest_energy_4He().
 *
 * Returns: The baryon density $n_\mathrm{4He}$.
 */
/**
 * nc_hicosmo_H_number_density:
 * @cosmo: a #NcHICosmo
 *
 * Calculates the Hydrogen-1 number density $n_\mathrm{1H} = Y_{\mathrm{1H}p} n_{b0} / m_\mathrm{1H}$
 * using nc_hicosmo_Yp_1H() $\times$ nc_hicosmo_baryon_density() / ncm_c_rest_energy_1H().
 *
 * Returns: The baryon density $n_\mathrm{1H}$.
 */

/**
 * nc_hicosmo_z_lss: (virtual z_lss)
 * @cosmo: a #NcHICosmo
 *
 * Computes the redshift of the last scattering surface.
 *
 * Returns: the redshift of the last scattering surface $z_{\mathrm{lss}}$
 */
/**
 * nc_hicosmo_as_drag: (virtual as_drag)
 * @cosmo: a #NcHICosmo
 *
 * The sound horizon at the drag epoch as a model parameter, in units of the Hubble
 * distance. nc_distance_r_zd() uses it when nc_hicosmo_as_drag_is_free() is %TRUE.
 *
 * Returns: the sound horizon at the drag epoch $r_s(z_d) H_0 / c$
 */
/**
 * nc_hicosmo_xb: (virtual xb)
 * @cosmo: a #NcHICosmo
 *
 * Computes the baryon-photon momentum density ratio.
 *
 * Returns: the baryon-photon momentum density ratio $x_b$
 */

/**
 * nc_hicosmo_E2Omega_b: (virtual E2Omega_b)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Baryonic density $E^2\Omega_{b} = \rho_b(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_b$.
 */
/**
 * nc_hicosmo_E2Omega_c: (virtual E2Omega_c)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Cold dark matter density $E^2\Omega_{c} = \rho_c(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_c$.
 */
/**
 * nc_hicosmo_E2Omega_g: (virtual E2Omega_g)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Photons density $E^2\Omega_{\gamma} = \rho_\gamma(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_\gamma$.
 */
/**
 * nc_hicosmo_E2Omega_nu: (virtual E2Omega_nu)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Ultra-relativistic neutrinos density $E^2\Omega_{\nu} = \rho_\nu(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_\nu$.
 */
/**
 * nc_hicosmo_E2Omega_mnu: (virtual E2Omega_mnu)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Massive neutrinos density $E^2\Omega_{m\nu} = \rho_{m\nu}(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_{m\nu}$.
 */
/**
 * nc_hicosmo_E2Press_mnu: (virtual E2Press_mnu)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Massive neutrinos density $E^2P_{m\nu} = p_{m\nu}(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_{m\nu}$.
 */
/**
 * nc_hicosmo_E2Omega_mnu_n: (virtual E2Omega_mnu_n)
 * @cosmo: a #NcHICosmo
 * @n: massive neutrino index
 * @z: redshift $z$
 *
 * The n-th massive neutrinos density $E^2\Omega_{m\nu,n} = \rho_{m\nu,n}(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_{m\nu,n}$.
 */
/**
 * nc_hicosmo_E2Press_mnu_n: (virtual E2Press_mnu_n)
 * @cosmo: a #NcHICosmo
 * @n: massive neutrino index
 * @z: redshift $z$
 *
 * The n-th massive neutrinos pressure $E^2P_{m\nu,n} = p_{m\nu,n}(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_{m\nu,n}$.
 */
/**
 * nc_hicosmo_E2Omega_m: (virtual E2Omega_m)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Total matter density $E^2\Omega_{m} = \rho_m(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_{m}$.
 */
/**
 * nc_hicosmo_E2Omega_r: (virtual E2Omega_r)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Total radiation density $\Omega_{r} = \rho_r(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_{r}$.
 */
/**
 * nc_hicosmo_E2Omega_t: (virtual E2Omega_t)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Total density $E2\Omega_{t0} = \rho_t(z) / \rho_{\mathrm{crit}0}$.
 *
 * Returns: $E^2\Omega_{t}$.
 */

/**
 * nc_hicosmo_H:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * The value of the Hubble function in unity of $\mathrm{m}\,\mathrm{s}^{-1}\,\mathrm{kpc}^{-1}$,
 * see ncm_c_kpc().
 *
 * Returns: $H(z) \left[\mathrm{m}\,\mathrm{s}^{-1}\,\mathrm{kpc}^{-1}\right]$
 */
/**
 * nc_hicosmo_dH_dz:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the first derivative of the Hubble function with respect to redshift.
 *
 * Returns: $\frac{dH(z)}{dz}$ in units of $\mathrm{m}\,\mathrm{s}^{-1}\,\mathrm{kpc}^{-1}$
 */
/**
 * nc_hicosmo_E:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * This function computes the normalized Hubble function $E(z)$.
 *
 * Returns: $E(z)$.
 */
/**
 * nc_hicosmo_E2: (virtual E2)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Normalized Hubble function squared.
 *
 * Returns: $H^2 / H_0^2$.
 */
/**
 * nc_hicosmo_Em2:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * This function computes the inverse of the square normalized Hubble function.
 *
 * Returns: $E(z)^{-2}$.
 */
/**
 * nc_hicosmo_dE2_dz: (virtual dE2_dz)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the first derivative of the normalized Hubble function squared with respect to redshift.
 *
 * Returns: $\frac{dE^2(z)}{dz}$
 */
/**
 * nc_hicosmo_d2E2_dz2: (virtual d2E2_dz2)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the second derivative of the normalized Hubble function squared with respect to redshift.
 *
 * Returns: $\frac{d^2E^2(z)}{dz^2}$
 */

/**
 * nc_hicosmo_d3E2_dz3: (virtual d3E2_dz3)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the third derivative of the normalized Hubble function squared with respect to
 * the redshift.
 *
 * Returns: $\frac{d^3E^2(z)}{dz^3}$
 */

/**
 * nc_hicosmo_bgp_cs2: (virtual bgp_cs2)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Baryon-photon plasma speed of sound squared,
 * $$c_s^{b\gamma2} = (\dot{\rho}_b + \dot{\rho}_\gamma) / (p_b + p_\gamma).$$
 *
 * Returns: $c_s^{b\gamma2}$.
 */
/**
 * nc_hicosmo_Dc: (virtual Dc)
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the comoving distance to redshift @z.
 *
 * Returns: the comoving distance $D_c(z)$ in Mpc
 */
/**
 * nc_hicosmo_NMassNu: (virtual NMassNu)
 * @cosmo: a #NcHICosmo
 *
 * Gets the number of massive neutrino species.
 *
 * Returns: the number of massive neutrino species
 */
/**
 * nc_hicosmo_MassNuInfo: (virtual MassNuInfo)
 * @cosmo: a #NcHICosmo
 * @nu_i: the massive neutrino index
 * @mass_eV: (out): the neutrino mass in eV
 * @T_0: (out): the neutrino temperature today
 * @xi: (out): the chemical potential
 * @g: (out): the degeneracy factor
 *
 * Gets the physical properties of the @nu_i-th massive neutrino species.
 *
 */
/**
 * nc_hicosmo_get_bg_var: (virtual get_bg_var)
 * @cosmo: a #NcHICosmo
 * @t: conformal time
 * @bg_var: a #NcHIPertBGVar
 *
 * Gets the background variables at conformal time @t and stores them in @bg_var.
 *
 */
/**
 * nc_hicosmo_Neff:
 * @cosmo: a #NcHICosmo
 *
 * Computes the effective number of relativistic species.
 *
 * Returns: the effective number of relativistic species $N_{\mathrm{eff}}$
 */

/**
 * nc_hicosmo_E2Omega_k:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the curvature density parameter $E^2\Omega_k(z) = \Omega_{k0}(1+z)^2$.
 *
 * Returns: $E^2\Omega_k(z)$.
 */
/**
 * nc_hicosmo_q:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the deceleration parameter $q(z) = -\frac{\ddot{a}a}{\dot{a}^2}$.
 *
 * Returns: the deceleration parameter $q(z)$
 */
/**
 * nc_hicosmo_nec:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the null energy condition parameter.
 *
 * Returns: the null energy condition parameter
 */
/**
 * nc_hicosmo_dec:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the dominant energy condition.
 *
 * Returns: the dominant energy condition value.
 */
/**
 * nc_hicosmo_wec:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the weak energy condition.
 *
 * Returns: the weak energy condition value.
 */
/**
 * nc_hicosmo_qp:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the derivative of the deceleration parameter with respect to redshift.
 *
 * Returns: $\frac{dq(z)}{dz}$
 */
/**
 * nc_hicosmo_j:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the jerk parameter $j(z) = \frac{\dddot{a}}{aH^3}$.
 *
 * Returns: the jerk parameter $j(z)$
 */
/**
 * nc_hicosmo_snap:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the snap parameter $s(z) = \frac{\ddddot{a}}{aH^4}$.
 *
 * Returns: the snap parameter $s(z)$
 */
/**
 * nc_hicosmo_kinetic_w:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Computes the kinetic equation of state parameter.
 *
 * Returns: the kinetic equation of state parameter $w_k(z)$
 */
/**
 * nc_hicosmo_mqE2:
 * @cosmo: a #NcHICosmo
 * @z: redshift $z$
 *
 * Calculates $-q(z)E^2(z)$.
 *
 * Returns: $-q(z)E^2(z)$.
 */

/**
 * nc_hicosmo_abs_alpha:
 * @cosmo: a #NcHICosmo
 * @x: redshift variable $x = 1 + z$
 *
 * Computes the log-scale factor ratio $\alpha = \ln(x_b/x)$ where $x_b$ is the maximum scale factor.
 *
 * Returns: $|\alpha|$.
 */
/**
 * nc_hicosmo_x_alpha:
 * @cosmo: a #NcHICosmo
 * @alpha: power parameter $\alpha$
 *
 * Computes the inverse of abs_alpha, recovering the scale factor from $\alpha$.
 *
 * Returns: $x = x_b \exp(-|\alpha|)$.
 */

/**
 * nc_hicosmo_peek_prim:
 * @cosmo: a #NcHICosmo
 *
 * Gets the primordial power spectrum submodel without increasing its reference count.
 *
 * Returns: (transfer none): the #NcHIPrim submodel.
 */
/**
 * nc_hicosmo_peek_reion:
 * @cosmo: a #NcHICosmo
 *
 * Gets the reionization submodel without increasing its reference count.
 *
 * Returns: (transfer none): the #NcHIReion submodel.
 */

/**
 * nc_hicosmo_peek_bbn:
 * @cosmo: a #NcHICosmo
 *
 * Gets the primordial nucleosynthesis submodel without increasing its
 * reference count. Never %NULL: a default #NcBBNParthenope is created with the
 * cosmology unless one was supplied.
 *
 * Returns: (transfer none): the #NcBBN submodel.
 */

/*
 * nc_hicosmo_sigma8:
 * @cosmo: a #NcHICosmo
 * @psf: a #NcmPowspecFilter
 *
 * Computes the variance of the power spectrum at $R = 8 / h$ Mpc at redshift 0.
 *
 * Returns: $\sigma_8$
 *
 */
gdouble
nc_hicosmo_sigma8 (NcHICosmo *cosmo, NcmPowspecFilter *psf)
{
  NcmPowspecFilterType type = ncm_powspec_filter_get_filter_type (psf);

  if (type != NCM_POWSPEC_FILTER_TYPE_TOPHAT)
    g_error ("nc_hicosmo_sigma8: sigma_8 is defined with a tophat filter, but psf is another type of filter.");

  ncm_powspec_filter_prepare_if_needed (psf, NCM_MODEL (cosmo));

  return ncm_powspec_filter_eval_sigma (psf, 0.0, 8.0 / nc_hicosmo_h (cosmo));
}

#define _NC_HICOSMO_FUNC0_TO_FLIST(fname)                                                                                   \
        static void _nc_hicosmo_flist_ ## fname (NcmMSetFuncList * flist, NcmMSet * mset, const gdouble * x, gdouble * res) \
        {                                                                                                                   \
          NcHICosmo *cosmo = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));                                           \
          res[0] = nc_hicosmo_ ## fname (cosmo);                                                                            \
        }

_NC_HICOSMO_FUNC0_TO_FLIST (H0)
_NC_HICOSMO_FUNC0_TO_FLIST (RH_Mpc)
_NC_HICOSMO_FUNC0_TO_FLIST (RH_planck)
_NC_HICOSMO_FUNC0_TO_FLIST (h)
_NC_HICOSMO_FUNC0_TO_FLIST (h2)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_b0)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_c0)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_g0)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_nu0)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_mnu0)
_NC_HICOSMO_FUNC0_TO_FLIST (Press_mnu0)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_m0)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_r0)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_t0)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_k0)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_b0h2)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_c0h2)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_g0h2)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_nu0h2)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_mnu0h2)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_m0h2)
_NC_HICOSMO_FUNC0_TO_FLIST (Omega_r0h2)
_NC_HICOSMO_FUNC0_TO_FLIST (T_gamma0)
_NC_HICOSMO_FUNC0_TO_FLIST (Yp_4He)
_NC_HICOSMO_FUNC0_TO_FLIST (Yp_1H)
_NC_HICOSMO_FUNC0_TO_FLIST (XHe)
_NC_HICOSMO_FUNC0_TO_FLIST (z_lss)
_NC_HICOSMO_FUNC0_TO_FLIST (as_drag)
_NC_HICOSMO_FUNC0_TO_FLIST (xb)

static void
_nc_hicosmo_flist_sigma8 (NcmMSetFuncList *flist, NcmMSet *mset, const gdouble *x, gdouble *res)
{
  NcHICosmo *cosmo = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));

  res[0] = nc_hicosmo_sigma8 (cosmo, NCM_POWSPEC_FILTER (ncm_mset_func_list_peek_obj (flist)));
}

static void
_nc_hicosmo_flist_S8 (NcmMSetFuncList *flist, NcmMSet *mset, const gdouble *x, gdouble *res)
{
  NcHICosmo *cosmo       = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));
  const gdouble Omega_m0 = nc_hicosmo_Omega_m0 (cosmo);
  const gdouble sigma8   = nc_hicosmo_sigma8 (cosmo, NCM_POWSPEC_FILTER (ncm_mset_func_list_peek_obj (flist)));

  res[0] = sigma8 * sqrt (Omega_m0 / 0.3);
}

#define _NC_HICOSMO_FUNC1_TO_FLIST(fname)                                                                                   \
        static void _nc_hicosmo_flist_ ## fname (NcmMSetFuncList * flist, NcmMSet * mset, const gdouble * x, gdouble * res) \
        {                                                                                                                   \
          NcHICosmo *cosmo = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));                                           \
          res[0] = nc_hicosmo_ ## fname (cosmo, x[0]);                                                                      \
        }

_NC_HICOSMO_FUNC1_TO_FLIST (E2Omega_b)
_NC_HICOSMO_FUNC1_TO_FLIST (E2Omega_c)
_NC_HICOSMO_FUNC1_TO_FLIST (E2Omega_g)
_NC_HICOSMO_FUNC1_TO_FLIST (E2Omega_nu)
_NC_HICOSMO_FUNC1_TO_FLIST (E2Omega_mnu)
_NC_HICOSMO_FUNC1_TO_FLIST (E2Press_mnu)
_NC_HICOSMO_FUNC1_TO_FLIST (E2Omega_m)
_NC_HICOSMO_FUNC1_TO_FLIST (E2Omega_r)
_NC_HICOSMO_FUNC1_TO_FLIST (E2Omega_t)

_NC_HICOSMO_FUNC1_TO_FLIST (H)
_NC_HICOSMO_FUNC1_TO_FLIST (dH_dz)
_NC_HICOSMO_FUNC1_TO_FLIST (E)
_NC_HICOSMO_FUNC1_TO_FLIST (E2)
_NC_HICOSMO_FUNC1_TO_FLIST (Em2)
_NC_HICOSMO_FUNC1_TO_FLIST (dE2_dz)
_NC_HICOSMO_FUNC1_TO_FLIST (d2E2_dz2)
_NC_HICOSMO_FUNC1_TO_FLIST (d3E2_dz3)
_NC_HICOSMO_FUNC1_TO_FLIST (E2Omega_k)
_NC_HICOSMO_FUNC1_TO_FLIST (q)
_NC_HICOSMO_FUNC1_TO_FLIST (nec)
_NC_HICOSMO_FUNC1_TO_FLIST (dec)
_NC_HICOSMO_FUNC1_TO_FLIST (wec)
_NC_HICOSMO_FUNC1_TO_FLIST (qp)
_NC_HICOSMO_FUNC1_TO_FLIST (j)
_NC_HICOSMO_FUNC1_TO_FLIST (snap)
_NC_HICOSMO_FUNC1_TO_FLIST (kinetic_w)
_NC_HICOSMO_FUNC1_TO_FLIST (mqE2)
_NC_HICOSMO_FUNC1_TO_FLIST (zt)

#define _NC_HICOSMO_FUNC1R2_TO_FLIST(fname)                                                                                 \
        static void _nc_hicosmo_flist_ ## fname (NcmMSetFuncList * flist, NcmMSet * mset, const gdouble * x, gdouble * res) \
        {                                                                                                                   \
          NcHICosmo *cosmo = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));                                           \
          nc_hicosmo_ ## fname (cosmo, x[0], &res[0], &res[1]);                                                             \
        }

_NC_HICOSMO_FUNC1R2_TO_FLIST (mqE2_max)
_NC_HICOSMO_FUNC1R2_TO_FLIST (dec_min)
_NC_HICOSMO_FUNC1R2_TO_FLIST (q_min)

void
_nc_hicosmo_register_functions (void)
{
  ncm_mset_func_list_register ("H0",           "H_0",                        "NcHICosmo", "Hubble constant",                           G_TYPE_NONE, _nc_hicosmo_flist_H0,           0, 1);
  ncm_mset_func_list_register ("RH_Mpc",       "R_{H} [\\mathrm{Mpc}]",      "NcHICosmo", "Hubble radius today in Mpc",                G_TYPE_NONE, _nc_hicosmo_flist_RH_Mpc,       0, 1);
  ncm_mset_func_list_register ("RH_planck",    "R_{H} [l_\\mathrm{planck}]", "NcHICosmo", "Hubble radius today in l_planck",           G_TYPE_NONE, _nc_hicosmo_flist_RH_planck,    0, 1);
  ncm_mset_func_list_register ("h",            "h",                          "NcHICosmo", "Dimensionless Hubble constant",             G_TYPE_NONE, _nc_hicosmo_flist_h,            0, 1);
  ncm_mset_func_list_register ("h2",           "h^2",                        "NcHICosmo", "Dimensionless Hubble constant squared",     G_TYPE_NONE, _nc_hicosmo_flist_h2,           0, 1);
  ncm_mset_func_list_register ("Omega_b0",     "\\Omega_{b0}",               "NcHICosmo", "Baryons density today",                     G_TYPE_NONE, _nc_hicosmo_flist_Omega_b0,     0, 1);
  ncm_mset_func_list_register ("Omega_c0",     "\\Omega_{c0}",               "NcHICosmo", "CDM density today",                         G_TYPE_NONE, _nc_hicosmo_flist_Omega_c0,     0, 1);
  ncm_mset_func_list_register ("Omega_g0",     "\\Omega_{\\gamma0}",         "NcHICosmo", "Photons density today",                     G_TYPE_NONE, _nc_hicosmo_flist_Omega_g0,     0, 1);
  ncm_mset_func_list_register ("Omega_nu0",    "\\Omega_{\\nu0}",            "NcHICosmo", "Ultra-relativistic neutrino density today", G_TYPE_NONE, _nc_hicosmo_flist_Omega_nu0,    0, 1);
  ncm_mset_func_list_register ("Omega_mnu0",   "\\Omega_{m\\nu0}",           "NcHICosmo", "Massive neutrinos density today",           G_TYPE_NONE, _nc_hicosmo_flist_Omega_mnu0,   0, 1);
  ncm_mset_func_list_register ("Press_mnu0",   "P_{m\\nu0}",                 "NcHICosmo", "Massive neutrinos pressure today",          G_TYPE_NONE, _nc_hicosmo_flist_Press_mnu0,   0, 1);
  ncm_mset_func_list_register ("Omega_m0",     "\\Omega_{m0}",               "NcHICosmo", "Total dust matter density today",           G_TYPE_NONE, _nc_hicosmo_flist_Omega_m0,     0, 1);
  ncm_mset_func_list_register ("Omega_r0",     "\\Omega_{r0}",               "NcHICosmo", "Total radiation density today",             G_TYPE_NONE, _nc_hicosmo_flist_Omega_r0,     0, 1);
  ncm_mset_func_list_register ("Omega_t0",     "\\Omega_{t0}",               "NcHICosmo", "Total energy density today",                G_TYPE_NONE, _nc_hicosmo_flist_Omega_t0,     0, 1);
  ncm_mset_func_list_register ("Omega_k0",     "\\Omega_{k0}",               "NcHICosmo", "Curvature scale today",                     G_TYPE_NONE, _nc_hicosmo_flist_Omega_k0,     0, 1);
  ncm_mset_func_list_register ("Omega_b0h2",   "\\Omega_{b0}h^2",            "NcHICosmo", "Baryons density today times h^2",           G_TYPE_NONE, _nc_hicosmo_flist_Omega_b0h2,   0, 1);
  ncm_mset_func_list_register ("Omega_c0h2",   "\\Omega_{c0}h^2",            "NcHICosmo", "CDM density today times h^2",               G_TYPE_NONE, _nc_hicosmo_flist_Omega_c0h2,   0, 1);
  ncm_mset_func_list_register ("Omega_g0h2",   "\\Omega_{\\gamma0}h^2",      "NcHICosmo", "Photons density today times h^2",           G_TYPE_NONE, _nc_hicosmo_flist_Omega_g0h2,   0, 1);
  ncm_mset_func_list_register ("Omega_nu0h2",  "\\Omega_{\\mu0}h^2",         "NcHICosmo", "UR neutrinos density today times h^2",      G_TYPE_NONE, _nc_hicosmo_flist_Omega_nu0h2,  0, 1);
  ncm_mset_func_list_register ("Omega_mnu0h2", "\\Omega_{m\\mu0}h^2",        "NcHICosmo", "Massive neutrinos density today times h^2", G_TYPE_NONE, _nc_hicosmo_flist_Omega_mnu0h2, 0, 1);
  ncm_mset_func_list_register ("Omega_m0h2",   "\\Omega_{m0}h^2",            "NcHICosmo", "Total dust matter density today times h^2", G_TYPE_NONE, _nc_hicosmo_flist_Omega_m0h2,   0, 1);
  ncm_mset_func_list_register ("Omega_r0h2",   "\\Omega_{r0}h^2",            "NcHICosmo", "Total radiation density today times h^2",   G_TYPE_NONE, _nc_hicosmo_flist_Omega_r0h2,   0, 1);
  ncm_mset_func_list_register ("T_gamma0",     "T_{\\gamma0}",               "NcHICosmo", "Photons temperature today",                 G_TYPE_NONE, _nc_hicosmo_flist_T_gamma0,     0, 1);
  ncm_mset_func_list_register ("Yp_4He",       "Y_\\mathrm{p}",              "NcHICosmo", "Primordial Helium mass fraction",           G_TYPE_NONE, _nc_hicosmo_flist_Yp_4He,       0, 1);
  ncm_mset_func_list_register ("Yp_1H",        "Y_{\\mathrm{1H}p}",          "NcHICosmo", "Primordial Hydrogen mass fraction",         G_TYPE_NONE, _nc_hicosmo_flist_Yp_1H,        0, 1);
  ncm_mset_func_list_register ("XHe",          "X_\\mathrm{HeI}",            "NcHICosmo", "Primordial Helium abundance",               G_TYPE_NONE, _nc_hicosmo_flist_XHe,          0, 1);
  ncm_mset_func_list_register ("z_lss",        "z_\\mathrm{lss}",            "NcHICosmo", "Redshift at lss",                           G_TYPE_NONE, _nc_hicosmo_flist_z_lss,        0, 1);
  ncm_mset_func_list_register ("as_drag",      "r_\\mathrm{adrag}",          "NcHICosmo", "As_drag",                                   G_TYPE_NONE, _nc_hicosmo_flist_as_drag,      0, 1);
  ncm_mset_func_list_register ("xb",           "x_b",                        "NcHICosmo", "Bounce scale",                              G_TYPE_NONE, _nc_hicosmo_flist_xb,           0, 1);

  ncm_mset_func_list_register ("sigma8",       "\\sigma_8",                  "NcHICosmo", "sigma8",                                    NCM_TYPE_POWSPEC_FILTER, _nc_hicosmo_flist_sigma8,  0, 1);
  ncm_mset_func_list_register ("S8",           "S_8",                        "NcHICosmo", "S8",                                        NCM_TYPE_POWSPEC_FILTER, _nc_hicosmo_flist_S8,      0, 1);

  ncm_mset_func_list_register ("E2Omega_b",    "E^2\\Omega_b",               "NcHICosmo", "Baryons density",                           G_TYPE_NONE, _nc_hicosmo_flist_E2Omega_b,     1, 1);
  ncm_mset_func_list_register ("E2Omega_c",    "E^2\\Omega_c",               "NcHICosmo", "CDM density",                               G_TYPE_NONE, _nc_hicosmo_flist_E2Omega_c,     1, 1);
  ncm_mset_func_list_register ("E2Omega_g",    "E^2\\Omega_\\gamma",         "NcHICosmo", "Photons density",                           G_TYPE_NONE, _nc_hicosmo_flist_E2Omega_g,     1, 1);
  ncm_mset_func_list_register ("E2Omega_nu",   "E^2\\Omega_\\nu",            "NcHICosmo", "UR neutrinos density",                      G_TYPE_NONE, _nc_hicosmo_flist_E2Omega_nu,    1, 1);
  ncm_mset_func_list_register ("E2Omega_mnu",  "E^2\\Omega_{m\\nu}",         "NcHICosmo", "Massive neutrinos density",                 G_TYPE_NONE, _nc_hicosmo_flist_E2Omega_mnu,   1, 1);
  ncm_mset_func_list_register ("E2Press_mnu",  "E^2P_{m\\nu}",               "NcHICosmo", "Massive neutrinos pressure",                G_TYPE_NONE, _nc_hicosmo_flist_E2Press_mnu,   1, 1);
  ncm_mset_func_list_register ("E2Omega_m",    "E^2\\Omega_m",               "NcHICosmo", "Total dust matter density",                 G_TYPE_NONE, _nc_hicosmo_flist_E2Omega_m,     1, 1);
  ncm_mset_func_list_register ("E2Omega_r",    "E^2\\Omega_r",               "NcHICosmo", "Total radiation density",                   G_TYPE_NONE, _nc_hicosmo_flist_E2Omega_r,     1, 1);
  ncm_mset_func_list_register ("E2Omega_k",    "E^2\\Omega_k",               "NcHICosmo", "Spatial curvature",                         G_TYPE_NONE, _nc_hicosmo_flist_E2Omega_k,     1, 1);
  ncm_mset_func_list_register ("E2Omega_t",    "E^2\\Omega_t",               "NcHICosmo", "Total energy density",                      G_TYPE_NONE, _nc_hicosmo_flist_E2Omega_t,     1, 1);

  ncm_mset_func_list_register ("H",           "H",                               "NcHICosmo", "Hubble function",                           G_TYPE_NONE, _nc_hicosmo_flist_H,         1, 1);
  ncm_mset_func_list_register ("dH_dz",       "\\mathrm{d}H/\\mathrm{d}z",       "NcHICosmo", "Derivative of the Hubble function",         G_TYPE_NONE, _nc_hicosmo_flist_dH_dz,     1, 1);
  ncm_mset_func_list_register ("E",           "E",                               "NcHICosmo", "Hubble function over H_0",                  G_TYPE_NONE, _nc_hicosmo_flist_E,         1, 1);
  ncm_mset_func_list_register ("E2",          "E2",                              "NcHICosmo", "Hubble function over H_0 squared",          G_TYPE_NONE, _nc_hicosmo_flist_E2,        1, 1);
  ncm_mset_func_list_register ("Em2",         "E^{-2}",                          "NcHICosmo", "One over Hubble function over H_0 squared", G_TYPE_NONE, _nc_hicosmo_flist_Em2,       1, 1);
  ncm_mset_func_list_register ("dE2_dz",      "\\mathrm{d}E^2/\\mathrm{d}z",     "NcHICosmo", "First derivative of E2",                    G_TYPE_NONE, _nc_hicosmo_flist_dE2_dz,    1, 1);
  ncm_mset_func_list_register ("d2E2_dz2",    "\\mathrm{d}^2E^2/\\mathrm{d}z^2", "NcHICosmo", "Second derivative of E2",                   G_TYPE_NONE, _nc_hicosmo_flist_d2E2_dz2,  1, 1);
  ncm_mset_func_list_register ("d3E2_dz3",    "\\mathrm{d}^3E^2/\\mathrm{d}z^3", "NcHICosmo", "Third derivative of E2",                    G_TYPE_NONE, _nc_hicosmo_flist_d3E2_dz3,  1, 1);
  ncm_mset_func_list_register ("q",           "q",                               "NcHICosmo", "Deceleration function (also SEC >0)",       G_TYPE_NONE, _nc_hicosmo_flist_q,         1, 1);
  ncm_mset_func_list_register ("nec",         "\\mathrm{nec}",                   "NcHICosmo", "NEC violation function (>0)",               G_TYPE_NONE, _nc_hicosmo_flist_nec,       1, 1);
  ncm_mset_func_list_register ("dec",         "\\mathrm{dec}",                   "NcHICosmo", "DEC violation function (>0)",               G_TYPE_NONE, _nc_hicosmo_flist_dec,       1, 1);
  ncm_mset_func_list_register ("wec",         "\\mathrm{wec}",                   "NcHICosmo", "WEC violation function (>0)",               G_TYPE_NONE, _nc_hicosmo_flist_wec,       1, 1);
  ncm_mset_func_list_register ("qp",          "\\mathrm{d}q/\\mathrm{d}z",       "NcHICosmo", "Derivative of the deceleration function",   G_TYPE_NONE, _nc_hicosmo_flist_qp,        1, 1);
  ncm_mset_func_list_register ("j",           "j",                               "NcHICosmo", "Jerk function",                             G_TYPE_NONE, _nc_hicosmo_flist_j,         1, 1);
  ncm_mset_func_list_register ("snap",        "s",                               "NcHICosmo", "Snap function",                             G_TYPE_NONE, _nc_hicosmo_flist_snap,      1, 1);
  ncm_mset_func_list_register ("kinetic_w",   "w_\\mathrm{kinetic}",             "NcHICosmo", "Kinematic equation of state",               G_TYPE_NONE, _nc_hicosmo_flist_kinetic_w, 1, 1);
  ncm_mset_func_list_register ("mqE2",        "-qE^2",                           "NcHICosmo", "Effective geometric OmegaL",                G_TYPE_NONE, _nc_hicosmo_flist_mqE2,      1, 1);
  ncm_mset_func_list_register ("zt",          "z_t",                             "NcHICosmo", "Transition redshift",                       G_TYPE_NONE, _nc_hicosmo_flist_zt,        1, 1);

  ncm_mset_func_list_register ("mqE2_max",    "\\mathrm{max}(-qE^2)",            "NcHICosmo", "Maximum of mqE2",                           G_TYPE_NONE, _nc_hicosmo_flist_mqE2_max,  1, 2);
  ncm_mset_func_list_register ("q_min",       "\\mathrm{min}(q)",                "NcHICosmo", "Minimum of q",                              G_TYPE_NONE, _nc_hicosmo_flist_q_min,     1, 2);
  ncm_mset_func_list_register ("dec_min",     "\\mathrm{min}(dec)",              "NcHICosmo", "Minimum of DEC",                            G_TYPE_NONE, _nc_hicosmo_flist_dec_min,   1, 2);
}

