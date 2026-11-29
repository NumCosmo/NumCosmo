/***************************************************************************
 *            nc_galaxy_shape_factor_wtg.c
 *
 *  Thu Nov 26 2026
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * nc_galaxy_shape_factor_wtg.c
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

/**
 * NcGalaxyShapeFactorWtG:
 *
 * Tangential shear-estimator likelihood of Applegate et al. (2014).
 *
 * This is the per-galaxy likelihood of the "P(z) method" of Applegate et al. (2014)
 * (Weighing the Giants III, their Eqs. 8-10). The observed ellipticity of a galaxy gives
 * a linear estimate of its tangential reduced shear,
 * $$\hat g_t = \frac{\mathrm{Re}\left(\epsilon_\mathrm{obs}\, \bar u\right)}{s\,R},$$
 * where $u = e^{2i\phi}$ is the tangential direction of the galaxy in the frame of its
 * ellipticity, $s = 2$ for the distortion convention
 * (#NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE) and $s = 1$ for the ellipticity convention
 * (#NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET), and $R$ is the shear responsivity, read from
 * the catalog column "responsivity". The likelihood is the density of $\hat g_t$ about the
 * tangential component of the calibrated model shear,
 * $\mu_t = \mathrm{Re}\left\{\left[(1+m)\,g + c\right] \bar u\right\}$ (Applegate et al.
 * Eq. 10, the calibration applied to the model),
 * $$P(\hat g_t \mid \mu_t) = V(\hat g_t - \mu_t; \sigma_t, \Gamma),$$
 * the Voigt profile of the #NcGalaxyShearScatter of the #NcmMSet. The cross component of
 * the ellipticity is not used. The redshift marginalization
 * $\int \mathrm{d}z\, P(z)\, P(\hat g_t \mid \mu_t(z))$ is done by #NcDataClusterWLFactor.
 *
 * The variance of the Gaussian core is $\sigma_t^2 = \sigma_g^2 + \sigma_\mathrm{noise}^2/(sR)^2$,
 * the noise term only when #NcGalaxyShearScatter:include-noise is %TRUE. The width
 * $\sigma_g$ is #NcGalaxyShearScatter:sigma, or, when
 * #NcGalaxyShapeFactorWtG:sigma-from-catalog is %TRUE, the per-galaxy catalog column
 * "e_rms" (the per-component intrinsic ellipticity dispersion) in shear units,
 * $e_\mathrm{rms}/(sR)$; with $\Gamma = 0$ this is the per-galaxy Gaussian of the HSC
 * analyses, of variance $(e_\mathrm{rms}^2 + \sigma_\mathrm{noise}^2)/(sR)^2$.
 *
 * The defining approximation is the linear response $\langle \epsilon_t \rangle = s R\, g_t$,
 * with the scatter about it described in shear space. The responsivity calibrates the shape
 * estimator and the selected sample and is not fitted: for re-Gaussianization shapes (HSC)
 * it is $R = 1 - \langle e_\mathrm{rms}^2 \rangle$, the weighted mean over the analyzed
 * sample (Mandelbaum et al. 2018, Appendix A); for metacalibration or AnaCal it is the
 * ensemble mean response of the sample.
 *
 * The estimate is a projection on the direction $u$ of the halo center, so a free center
 * would change the data with the parameters: nc_galaxy_shape_factor_prepare() aborts when
 * the right ascension or the declination of the #NcHaloPosition is free, and when
 * #NcGalaxyShearScatter:sigma is free while sigma-from-catalog is %TRUE.
 *
 * See the
 * <a href="../../theory/nc/lss/galaxy/wl_ellipticity.html#the-shear-estimator-likelihood-weighing-the-giants">Shear-Estimator Likelihood</a>
 * section of the theory page.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/galaxy/nc_galaxy_shape_factor_wtg.h"
#include "nc/lss/galaxy/nc_galaxy_shear_scatter.h"
#include "nc/lss/halo/nc_halo_position.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <math.h>
#include <gsl/gsl_math.h>
#endif /* NUMCOSMO_GIR_SCAN */

struct _NcGalaxyShapeFactorWtG
{
  NcGalaxyShapeFactor parent_instance;
  gboolean sigma_from_catalog;
  /* s of the ellipticity convention, set at construction (ellip-conv is construct-only) */
  gdouble s;
};

enum
{
  PROP_0,
  PROP_SIGMA_FROM_CATALOG,
  PROP_LEN,
};

G_DEFINE_TYPE (NcGalaxyShapeFactorWtG, nc_galaxy_shape_factor_wtg, NC_TYPE_GALAXY_SHAPE_FACTOR)

typedef struct _NcGalaxyShapeFactorWtGData
{
  gdouble responsivity;
  gdouble e_rms;
} NcGalaxyShapeFactorWtGData;

/* The payload of the closure: the factor and the kernel it is bound to */
typedef struct _NcGalaxyShapeFactorWtGInteg
{
  NcGalaxyShapeFactorWtG *gsfwtg;
  NcGalaxyShearScatter *gss;
} NcGalaxyShapeFactorWtGInteg;

static void
nc_galaxy_shape_factor_wtg_init (NcGalaxyShapeFactorWtG *gsfwtg)
{
  gsfwtg->sigma_from_catalog = FALSE;
  gsfwtg->s                  = 0.0;
}

static void
_nc_galaxy_shape_factor_wtg_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcGalaxyShapeFactorWtG *gsfwtg = NC_GALAXY_SHAPE_FACTOR_WTG (object);

  g_return_if_fail (NC_IS_GALAXY_SHAPE_FACTOR_WTG (gsfwtg));

  switch (prop_id)
  {
    case PROP_SIGMA_FROM_CATALOG:
      gsfwtg->sigma_from_catalog = g_value_get_boolean (value);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shape_factor_wtg_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcGalaxyShapeFactorWtG *gsfwtg = NC_GALAXY_SHAPE_FACTOR_WTG (object);

  g_return_if_fail (NC_IS_GALAXY_SHAPE_FACTOR_WTG (gsfwtg));

  switch (prop_id)
  {
    case PROP_SIGMA_FROM_CATALOG:
      g_value_set_boolean (value, gsfwtg->sigma_from_catalog);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shape_factor_wtg_constructed (GObject *object)
{
  /* Chain up: start */
  G_OBJECT_CLASS (nc_galaxy_shape_factor_wtg_parent_class)->constructed (object);
  {
    NcGalaxyShapeFactorWtG *gsfwtg = NC_GALAXY_SHAPE_FACTOR_WTG (object);

    switch (nc_galaxy_shape_factor_get_ellip_conv (NC_GALAXY_SHAPE_FACTOR (gsfwtg)))
    {
      case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE:
        /* distortion chi: <chi> = 2 R g */
        gsfwtg->s = 2.0;
        break;
      case NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET:
        /* ellipticity epsilon: <epsilon> = R g */
        gsfwtg->s = 1.0;
        break;
      default:                   /* LCOV_EXCL_LINE */
        g_assert_not_reached (); /* LCOV_EXCL_LINE */
    }
  }
}

static void
_nc_galaxy_shape_factor_wtg_finalize (GObject *object)
{
  /* Chain up: end */
  G_OBJECT_CLASS (nc_galaxy_shape_factor_wtg_parent_class)->finalize (object);
}

static void
_nc_galaxy_shape_factor_wtg_ldata_read_row (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i)
{
  NcGalaxyShapeFactorWtGData *ldata = (NcGalaxyShapeFactorWtGData *) data->ldata;
  const gdouble responsivity        = ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_WTG_COL_RESPONSIVITY, i, NULL);

  if (!(responsivity > 0.0))
    g_error ("NcGalaxyShapeFactorWtG: row %u has a non-positive responsivity (%g).", i, responsivity);

  ldata->responsivity = responsivity;
}

static void
_nc_galaxy_shape_factor_wtg_ldata_read_row_e_rms (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i)
{
  NcGalaxyShapeFactorWtGData *ldata = (NcGalaxyShapeFactorWtGData *) data->ldata;

  _nc_galaxy_shape_factor_wtg_ldata_read_row (data, obs, i);
  ldata->e_rms = ncm_catalog_get (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_WTG_COL_E_RMS, i, NULL);
}

static void
_nc_galaxy_shape_factor_wtg_ldata_write_row (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i)
{
  NcGalaxyShapeFactorWtGData *ldata = (NcGalaxyShapeFactorWtGData *) data->ldata;

  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_WTG_COL_RESPONSIVITY, i, ldata->responsivity, NULL);
}

static void
_nc_galaxy_shape_factor_wtg_ldata_write_row_e_rms (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i)
{
  NcGalaxyShapeFactorWtGData *ldata = (NcGalaxyShapeFactorWtGData *) data->ldata;

  _nc_galaxy_shape_factor_wtg_ldata_write_row (data, obs, i);
  ncm_catalog_set (NCM_CATALOG (obs), NC_GALAXY_SHAPE_FACTOR_WTG_COL_E_RMS, i, ldata->e_rms, NULL);
}

static void
_nc_galaxy_shape_factor_wtg_ldata_required_columns (NcGalaxyShapeFactorData *data, GList **columns)
{
  *columns = g_list_append (*columns, g_strdup (NC_GALAXY_SHAPE_FACTOR_WTG_COL_RESPONSIVITY));
}

static void
_nc_galaxy_shape_factor_wtg_ldata_required_columns_e_rms (NcGalaxyShapeFactorData *data, GList **columns)
{
  _nc_galaxy_shape_factor_wtg_ldata_required_columns (data, columns);
  *columns = g_list_append (*columns, g_strdup (NC_GALAXY_SHAPE_FACTOR_WTG_COL_E_RMS));
}

/* data_init: the responsivity, and the e_rms of the galaxy with sigma-from-catalog */
static void
_nc_galaxy_shape_factor_wtg_data_init (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data)
{
  NcGalaxyShapeFactorWtG *gsfwtg    = NC_GALAXY_SHAPE_FACTOR_WTG (gsf);
  NcGalaxyShapeFactorWtGData *ldata = g_new0 (NcGalaxyShapeFactorWtGData, 1);

  /* The responsivity of an unbiased shear estimator, until a row is read or it is set */
  ldata->responsivity = 1.0;
  ldata->e_rms        = GSL_NAN;

  data->ldata         = ldata;
  data->ldata_destroy = &g_free;

  if (gsfwtg->sigma_from_catalog)
  {
    data->ldata_read_row         = &_nc_galaxy_shape_factor_wtg_ldata_read_row_e_rms;
    data->ldata_write_row        = &_nc_galaxy_shape_factor_wtg_ldata_write_row_e_rms;
    data->ldata_required_columns = &_nc_galaxy_shape_factor_wtg_ldata_required_columns_e_rms;
  }
  else
  {
    data->ldata_read_row         = &_nc_galaxy_shape_factor_wtg_ldata_read_row;
    data->ldata_write_row        = &_nc_galaxy_shape_factor_wtg_ldata_write_row;
    data->ldata_required_columns = &_nc_galaxy_shape_factor_wtg_ldata_required_columns;
  }
}

/* prepare: refuses a free halo center, and a free sigma with sigma-from-catalog */
static void
_nc_galaxy_shape_factor_wtg_prepare (NcGalaxyShapeFactor *gsf, NcmMSet *mset)
{
  NcGalaxyShapeFactorWtG *gsfwtg = NC_GALAXY_SHAPE_FACTOR_WTG (gsf);
  NcmModel *hp                   = ncm_mset_peek (mset, nc_halo_position_id ());
  NcmModel *gss                  = ncm_mset_peek (mset, nc_galaxy_shear_scatter_id ());

  if ((hp != NULL) &&
      ((ncm_model_param_get_ftype (hp, NC_HALO_POSITION_RA) == NCM_PARAM_TYPE_FREE) ||
       (ncm_model_param_get_ftype (hp, NC_HALO_POSITION_DEC) == NCM_PARAM_TYPE_FREE)))
    g_error ("NcGalaxyShapeFactorWtG: the halo center is free; the tangential shear estimate is a "
             "projection on the direction of the center and requires it fixed.");

  if (gsfwtg->sigma_from_catalog && (ncm_model_param_get_ftype (gss, NC_GALAXY_SHEAR_SCATTER_SIGMA) == NCM_PARAM_TYPE_FREE))
    g_error ("NcGalaxyShapeFactorWtG: sigma-from-catalog takes the width from the catalog, so "
             "NcGalaxyShearScatter:sigma is unused and must not be free.");
}

/* get_model_ids: the #NcGalaxyShearScatter */
static void
_nc_galaxy_shape_factor_wtg_get_model_ids (NcGalaxyShapeFactor *gsf, GArray *model_ids)
{
  const NcmModelID gss_id = nc_galaxy_shear_scatter_id ();

  g_array_append_val (model_ids, gss_id);
}

/* 1 / (s R): the factor that takes an ellipticity to the shear estimate */
static inline gdouble
_nc_galaxy_shape_factor_wtg_eps_to_g (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data)
{
  NcGalaxyShapeFactorWtGData *ldata = (NcGalaxyShapeFactorWtGData *) data->ldata;

  return 1.0 / (gsfwtg->s * ldata->responsivity);
}

/* The variance of the Gaussian core of the kernel for the galaxy of @data */
static inline gdouble
_nc_galaxy_shape_factor_wtg_var (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShearScatter *gss, NcGalaxyShapeFactorData *data, const gdouble eps_to_g)
{
  NcGalaxyShapeFactorWtGData *ldata = (NcGalaxyShapeFactorWtGData *) data->ldata;
  const gdouble sigma_g             = gsfwtg->sigma_from_catalog ? ldata->e_rms * eps_to_g : nc_galaxy_shear_scatter_get_sigma (gss);
  const gdouble noise_g             = nc_galaxy_shear_scatter_get_include_noise (gss) ? data->std_noise * eps_to_g : 0.0;

  return sigma_g * sigma_g + noise_g * noise_g;
}

static gdouble
_nc_galaxy_shape_factor_wtg_integ_eval (gpointer callback_data, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, const gboolean want_log)
{
  NcGalaxyShapeFactorWtGInteg *wi = (NcGalaxyShapeFactorWtGInteg *) callback_data;
  const gdouble eps_to_g          = _nc_galaxy_shape_factor_wtg_eps_to_g (wi->gsfwtg, data);
  const gdouble var               = _nc_galaxy_shape_factor_wtg_var (wi->gsfwtg, wi->gss, data, eps_to_g);
  const gdouble hat_g_t           = (data->epsilon_obs_1 * u_1 + data->epsilon_obs_2 * u_2) * eps_to_g;
  const gdouble mu_t              = g_1 * u_1 + g_2 * u_2;
  const gdouble ln_p              = nc_galaxy_shear_scatter_eval_ln_p (wi->gss, hat_g_t - mu_t, var);

  return want_log ? ln_p : exp (ln_p);
}

static void
_nc_galaxy_shape_factor_wtg_integ_eval_nodes (gpointer callback_data, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n,
                                              const gdouble *g_1, const gdouble *g_2, const gdouble u_1, const gdouble u_2, const gboolean want_log, gdouble *out)
{
  guint j;

  for (j = 0; j < n; j++)
    out[j] = _nc_galaxy_shape_factor_wtg_integ_eval (callback_data, data, g_1[j], g_2[j], u_1, u_2, want_log);
}

static gboolean
_nc_galaxy_shape_factor_wtg_integ_eval_line (gpointer callback_data, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *t,
                                             const gdouble u_1, const gdouble u_2, const gdouble b_1, const gdouble b_2, const gboolean want_log, gdouble *out)
{
  return FALSE;
}

static void
_nc_galaxy_shape_factor_wtg_integ_free (gpointer callback_data)
{
  NcGalaxyShapeFactorWtGInteg *wi = (NcGalaxyShapeFactorWtGInteg *) callback_data;

  nc_galaxy_shape_factor_wtg_clear (&wi->gsfwtg);
  nc_galaxy_shear_scatter_clear (&wi->gss);
  g_free (wi);
}

static gpointer
_nc_galaxy_shape_factor_wtg_integ_copy (gpointer callback_data)
{
  NcGalaxyShapeFactorWtGInteg *wi     = (NcGalaxyShapeFactorWtGInteg *) callback_data;
  NcGalaxyShapeFactorWtGInteg *new_wi = g_new0 (NcGalaxyShapeFactorWtGInteg, 1);

  new_wi->gsfwtg = nc_galaxy_shape_factor_wtg_ref (wi->gsfwtg);
  new_wi->gss    = nc_galaxy_shear_scatter_ref (wi->gss);

  return new_wi;
}

/* Binds the #NcGalaxyShearScatter of @mset, replacing the one bound before */
static void
_nc_galaxy_shape_factor_wtg_integ_prepare (gpointer callback_data, NcmMSet *mset)
{
  NcGalaxyShapeFactorWtGInteg *wi = (NcGalaxyShapeFactorWtGInteg *) callback_data;
  NcGalaxyShearScatter *gss       = NC_GALAXY_SHEAR_SCATTER (ncm_mset_peek (mset, nc_galaxy_shear_scatter_id ()));

  g_assert_nonnull (gss);

  nc_galaxy_shear_scatter_clear (&wi->gss);
  wi->gss = nc_galaxy_shear_scatter_ref (gss);
}

/* integ: the closure bound to the #NcGalaxyShearScatter of @mset */
static NcGalaxyShapeFactorIntegrand *
_nc_galaxy_shape_factor_wtg_integ (NcGalaxyShapeFactor *gsf, NcmMSet *mset)
{
  NcGalaxyShapeFactorWtGInteg *wi = g_new0 (NcGalaxyShapeFactorWtGInteg, 1);

  wi->gsfwtg = nc_galaxy_shape_factor_wtg_ref (NC_GALAXY_SHAPE_FACTOR_WTG (gsf));
  wi->gss    = NULL;
  _nc_galaxy_shape_factor_wtg_integ_prepare (wi, mset);

  return nc_galaxy_shape_factor_integrand_new (&_nc_galaxy_shape_factor_wtg_integ_eval,
                                               &_nc_galaxy_shape_factor_wtg_integ_eval_nodes,
                                               &_nc_galaxy_shape_factor_wtg_integ_eval_line,
                                               &_nc_galaxy_shape_factor_wtg_integ_free,
                                               &_nc_galaxy_shape_factor_wtg_integ_copy,
                                               &_nc_galaxy_shape_factor_wtg_integ_prepare,
                                               wi);
}

/*
 * gen_shear: the shear estimate is mu + delta in the tangential and cross components, each
 * delta drawn independently from the kernel, and the observed ellipticity is s R times it,
 * rotated by u to the frame of the galaxy. There is no intrinsic ellipticity: epsilon_int is
 * set to zero. In front of the lens the shear is the additive bias alone.
 */
static void
_nc_galaxy_shape_factor_wtg_gen_shear (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gboolean lensed,
                                       const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, NcmRNG *rng)
{
  NcGalaxyShapeFactorWtG *gsfwtg = NC_GALAXY_SHAPE_FACTOR_WTG (gsf);
  NcGalaxyShearScatter *gss      = NC_GALAXY_SHEAR_SCATTER (ncm_mset_peek (mset, nc_galaxy_shear_scatter_id ()));
  const gdouble eps_to_g         = _nc_galaxy_shape_factor_wtg_eps_to_g (gsfwtg, data);
  const gdouble var              = _nc_galaxy_shape_factor_wtg_var (gsfwtg, gss, data, eps_to_g);
  const gdouble mu_t             = g_1 * u_1 + g_2 * u_2;
  const gdouble mu_x             = g_2 * u_1 - g_1 * u_2;
  const gdouble hat_g_t          = mu_t + nc_galaxy_shear_scatter_gen (gss, rng, var);
  const gdouble hat_g_x          = mu_x + nc_galaxy_shear_scatter_gen (gss, rng, var);

  /* (hat_g_t + i hat_g_x) u / eps_to_g */
  data->epsilon_obs_1 = (hat_g_t * u_1 - hat_g_x * u_2) / eps_to_g;
  data->epsilon_obs_2 = (hat_g_t * u_2 + hat_g_x * u_1) / eps_to_g;
  data->epsilon_int_1 = 0.0;
  data->epsilon_int_2 = 0.0;
}

static void
nc_galaxy_shape_factor_wtg_class_init (NcGalaxyShapeFactorWtGClass *klass)
{
  NcGalaxyShapeFactorClass *gsf_class = NC_GALAXY_SHAPE_FACTOR_CLASS (klass);
  GObjectClass *object_class          = G_OBJECT_CLASS (klass);

  object_class->set_property = &_nc_galaxy_shape_factor_wtg_set_property;
  object_class->get_property = &_nc_galaxy_shape_factor_wtg_get_property;
  object_class->constructed  = &_nc_galaxy_shape_factor_wtg_constructed;
  object_class->finalize     = &_nc_galaxy_shape_factor_wtg_finalize;

  /**
   * NcGalaxyShapeFactorWtG:sigma-from-catalog:
   *
   * Whether the width of the Gaussian core is the per-galaxy catalog column "e_rms", in
   * ellipticity units, converted to shear units, instead of #NcGalaxyShearScatter:sigma.
   * The catalog columns the factor reads depend on it, so it is fixed at construction.
   */
  g_object_class_install_property (object_class,
                                   PROP_SIGMA_FROM_CATALOG,
                                   g_param_spec_boolean ("sigma-from-catalog",
                                                         NULL,
                                                         "Whether the width is the per-galaxy e_rms column",
                                                         FALSE,
                                                         G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  gsf_class->data_init     = &_nc_galaxy_shape_factor_wtg_data_init;
  gsf_class->prepare       = &_nc_galaxy_shape_factor_wtg_prepare;
  gsf_class->get_model_ids = &_nc_galaxy_shape_factor_wtg_get_model_ids;
  gsf_class->integ         = &_nc_galaxy_shape_factor_wtg_integ;
  gsf_class->gen_shear     = &_nc_galaxy_shape_factor_wtg_gen_shear;
}

/**
 * nc_galaxy_shape_factor_wtg_new:
 * @ellip_conv: a #NcGalaxyWLObsEllipConv
 * @sigma_from_catalog: whether the width is the per-galaxy e_rms column
 *
 * Creates a new #NcGalaxyShapeFactorWtG.
 *
 * Returns: (transfer full): a new #NcGalaxyShapeFactorWtG.
 */
NcGalaxyShapeFactorWtG *
nc_galaxy_shape_factor_wtg_new (NcGalaxyWLObsEllipConv ellip_conv, gboolean sigma_from_catalog)
{
  return g_object_new (NC_TYPE_GALAXY_SHAPE_FACTOR_WTG,
                       "ellip-conv", ellip_conv,
                       "sigma-from-catalog", sigma_from_catalog,
                       NULL);
}

/**
 * nc_galaxy_shape_factor_wtg_ref:
 * @gsfwtg: a #NcGalaxyShapeFactorWtG
 *
 * Increases the reference count of @gsfwtg by one.
 *
 * Returns: (transfer full): @gsfwtg.
 */
NcGalaxyShapeFactorWtG *
nc_galaxy_shape_factor_wtg_ref (NcGalaxyShapeFactorWtG *gsfwtg)
{
  return g_object_ref (gsfwtg);
}

/**
 * nc_galaxy_shape_factor_wtg_free:
 * @gsfwtg: a #NcGalaxyShapeFactorWtG
 *
 * Decreases the reference count of @gsfwtg by one.
 */
void
nc_galaxy_shape_factor_wtg_free (NcGalaxyShapeFactorWtG *gsfwtg)
{
  g_object_unref (gsfwtg);
}

/**
 * nc_galaxy_shape_factor_wtg_clear:
 * @gsfwtg: a #NcGalaxyShapeFactorWtG
 *
 * Decreases the reference count of *@gsfwtg by one and sets the pointer *@gsfwtg to NULL.
 */
void
nc_galaxy_shape_factor_wtg_clear (NcGalaxyShapeFactorWtG **gsfwtg)
{
  g_clear_object (gsfwtg);
}

/**
 * nc_galaxy_shape_factor_wtg_get_sigma_from_catalog:
 * @gsfwtg: a #NcGalaxyShapeFactorWtG
 *
 * Returns: #NcGalaxyShapeFactorWtG:sigma-from-catalog.
 */
gboolean
nc_galaxy_shape_factor_wtg_get_sigma_from_catalog (NcGalaxyShapeFactorWtG *gsfwtg)
{
  return gsfwtg->sigma_from_catalog;
}

/**
 * nc_galaxy_shape_factor_wtg_data_set_responsivity:
 * @gsfwtg: a #NcGalaxyShapeFactorWtG
 * @data: a #NcGalaxyShapeFactorData created by @gsfwtg
 * @responsivity: the shear responsivity $R > 0$
 *
 * Sets the shear responsivity of the galaxy in @data, the value of the "responsivity"
 * column.
 */
void
nc_galaxy_shape_factor_wtg_data_set_responsivity (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data, const gdouble responsivity)
{
  NcGalaxyShapeFactorWtGData *ldata = (NcGalaxyShapeFactorWtGData *) data->ldata;

  g_assert_cmpfloat (responsivity, >, 0.0);
  ldata->responsivity = responsivity;
}

/**
 * nc_galaxy_shape_factor_wtg_data_get_responsivity:
 * @gsfwtg: a #NcGalaxyShapeFactorWtG
 * @data: a #NcGalaxyShapeFactorData created by @gsfwtg
 *
 * Returns: the shear responsivity of the galaxy in @data.
 */
gdouble
nc_galaxy_shape_factor_wtg_data_get_responsivity (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data)
{
  NcGalaxyShapeFactorWtGData *ldata = (NcGalaxyShapeFactorWtGData *) data->ldata;

  return ldata->responsivity;
}

/**
 * nc_galaxy_shape_factor_wtg_data_set_e_rms:
 * @gsfwtg: a #NcGalaxyShapeFactorWtG
 * @data: a #NcGalaxyShapeFactorData created by @gsfwtg
 * @e_rms: the per-component intrinsic ellipticity dispersion of the galaxy
 *
 * Sets the e_rms of the galaxy in @data, the value of the "e_rms" column, used with
 * #NcGalaxyShapeFactorWtG:sigma-from-catalog.
 */
void
nc_galaxy_shape_factor_wtg_data_set_e_rms (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data, const gdouble e_rms)
{
  NcGalaxyShapeFactorWtGData *ldata = (NcGalaxyShapeFactorWtGData *) data->ldata;

  ldata->e_rms = e_rms;
}

/**
 * nc_galaxy_shape_factor_wtg_data_get_e_rms:
 * @gsfwtg: a #NcGalaxyShapeFactorWtG
 * @data: a #NcGalaxyShapeFactorData created by @gsfwtg
 *
 * Returns: the e_rms of the galaxy in @data, NaN when it was not read or set.
 */
gdouble
nc_galaxy_shape_factor_wtg_data_get_e_rms (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data)
{
  NcGalaxyShapeFactorWtGData *ldata = (NcGalaxyShapeFactorWtGData *) data->ldata;

  return ldata->e_rms;
}

/**
 * nc_galaxy_shape_factor_wtg_data_get_shear_estimate:
 * @gsfwtg: a #NcGalaxyShapeFactorWtG
 * @data: a #NcGalaxyShapeFactorData created by @gsfwtg
 * @u_1: real part of the tangential direction $u = e^{2 i \phi}$ of the galaxy, in the frame of @data
 * @u_2: imaginary part of the tangential direction
 *
 * Returns: the tangential shear estimate $\hat g_t$ of the galaxy in @data.
 */
gdouble
nc_galaxy_shape_factor_wtg_data_get_shear_estimate (NcGalaxyShapeFactorWtG *gsfwtg, NcGalaxyShapeFactorData *data, const gdouble u_1, const gdouble u_2)
{
  return (data->epsilon_obs_1 * u_1 + data->epsilon_obs_2 * u_2) * _nc_galaxy_shape_factor_wtg_eps_to_g (gsfwtg, data);
}

