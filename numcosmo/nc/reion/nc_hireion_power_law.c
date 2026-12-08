/***************************************************************************
 *            nc_hireion_power_law.c
 *
 *  Tue December 08 20:00:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_hireion_power_law.c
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

/**
 * NcHIReionPowerLaw:
 *
 * Reionization history with a power-law ionized fraction in redshift.
 *
 * The fraction of the reionization completed at redshift $z$ is
 * $$p(z) = \left(\frac{z_\mathrm{early} - z}{z_\mathrm{early} - z_\mathrm{end}}\right)^\alpha$$
 * for $z_\mathrm{end} < z < z_\mathrm{early}$, $p = 1$ for $z \leq z_\mathrm{end}$
 * and $p = 0$ for $z \geq z_\mathrm{early}$. The ionized fraction is
 * $X_e = X_{e,\mathrm{rec}} + (1 + X_\mathrm{He} - X_{e,\mathrm{rec}})\, p(z)$,
 * where $X_{e,\mathrm{rec}}$ is the value left by recombination and $X_\mathrm{He}$ is
 * the helium to hydrogen number ratio, see nc_hicosmo_XHe(). The second helium
 * reionization adds $X_\mathrm{He}$ through a hyperbolic tangent in redshift centered on
 * $z^\mathrm{He}_\mathrm{re}$ with width #NcHIReionPowerLaw:HeIII-reion-delta, unless
 * #NcHIReionPowerLaw:HeII-reionized is %FALSE.
 *
 * The model is valid for $z_\mathrm{end} < z_\mathrm{early}$, see ncm_model_params_valid().
 * The exponent is bounded below by 2, so that $X_e$ and its first derivative are
 * continuous at $z_\mathrm{early}$.
 *
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/reion/nc_hireion_power_law.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <gsl/gsl_math.h>
#include <gsl/gsl_machine.h>
#endif /* NUMCOSMO_GIR_SCAN */

struct _NcHIReionPowerLaw
{
  /*< private >*/
  NcHIReion parent_instance;
  gdouble HeIII_reion_delta;
  gboolean HeII_reionized;
};

enum
{
  PROP_0,
  PROP_HEIII_REION_DELTA,
  PROP_HEII_REIONIZED,
  PROP_SIZE,
};

G_DEFINE_TYPE (NcHIReionPowerLaw, nc_hireion_power_law, NC_TYPE_HIREION)

#define VECTOR  (NCM_MODEL (reion))
#define Z_END   (ncm_model_orig_param_get (VECTOR, NC_HIREION_POWER_LAW_Z_END))
#define ALPHA   (ncm_model_orig_param_get (VECTOR, NC_HIREION_POWER_LAW_ALPHA))
#define Z_EARLY (ncm_model_orig_param_get (VECTOR, NC_HIREION_POWER_LAW_Z_EARLY))
#define HEIII_Z (ncm_model_orig_param_get (VECTOR, NC_HIREION_POWER_LAW_HEIII_Z))

static void
nc_hireion_power_law_init (NcHIReionPowerLaw *reion_pl)
{
  reion_pl->HeIII_reion_delta = 0.0;
  reion_pl->HeII_reionized    = FALSE;
}

static void
_nc_hireion_power_law_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcHIReionPowerLaw *reion_pl = NC_HIREION_POWER_LAW (object);

  g_return_if_fail (NC_IS_HIREION_POWER_LAW (object));

  switch (prop_id)
  {
    case PROP_HEIII_REION_DELTA:
      reion_pl->HeIII_reion_delta = g_value_get_double (value);
      break;
    case PROP_HEII_REIONIZED:
      reion_pl->HeII_reionized = g_value_get_boolean (value);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }

  ncm_model_state_mark_outdated (NCM_MODEL (reion_pl));
}

static void
_nc_hireion_power_law_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcHIReionPowerLaw *reion_pl = NC_HIREION_POWER_LAW (object);

  g_return_if_fail (NC_IS_HIREION_POWER_LAW (object));

  switch (prop_id)
  {
    case PROP_HEIII_REION_DELTA:
      g_value_set_double (value, reion_pl->HeIII_reion_delta);
      break;
    case PROP_HEII_REIONIZED:
      g_value_set_boolean (value, reion_pl->HeII_reionized);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static gboolean _nc_hireion_power_law_valid (NcmModel *model);
static gdouble _nc_hireion_power_law_get_init_x (NcHIReion *reion, NcHICosmo *cosmo);
static gdouble _nc_hireion_power_law_get_Xe (NcHIReion *reion, NcHICosmo *cosmo, const gdouble lambda, const gdouble Xe_recomb);

static void
nc_hireion_power_law_class_init (NcHIReionPowerLawClass *klass)
{
  GObjectClass *object_class  = G_OBJECT_CLASS (klass);
  NcmModelClass *model_class  = NCM_MODEL_CLASS (klass);
  NcHIReionClass *reion_class = NC_HIREION_CLASS (klass);

  model_class->set_property = &_nc_hireion_power_law_set_property;
  model_class->get_property = &_nc_hireion_power_law_get_property;

  ncm_model_class_set_name_nick (model_class, "Reion-PowerLaw", "REION_POWER_LAW");
  ncm_model_class_add_params (model_class, NC_HIREION_POWER_LAW_SPARAM_LEN, 0, PROP_SIZE);

  ncm_model_class_set_sparam (model_class, NC_HIREION_POWER_LAW_Z_END, "z_\\mathrm{end}", "z_end",
                              0.0, 50.0, 1.0,
                              NC_HIREION_DEFAULT_PARAMS_ABSTOL, NC_HIREION_POWER_LAW_DEFAULT_Z_END,
                              NCM_PARAM_TYPE_FIXED);
  ncm_model_class_set_sparam (model_class, NC_HIREION_POWER_LAW_ALPHA, "\\alpha", "alpha",
                              2.0, 50.0, 1.0,
                              NC_HIREION_DEFAULT_PARAMS_ABSTOL, NC_HIREION_POWER_LAW_DEFAULT_ALPHA,
                              NCM_PARAM_TYPE_FIXED);
  ncm_model_class_set_sparam (model_class, NC_HIREION_POWER_LAW_Z_EARLY, "z_\\mathrm{early}", "z_early",
                              0.0, 50.0, 1.0,
                              NC_HIREION_DEFAULT_PARAMS_ABSTOL, NC_HIREION_POWER_LAW_DEFAULT_Z_EARLY,
                              NCM_PARAM_TYPE_FIXED);
  ncm_model_class_set_sparam (model_class, NC_HIREION_POWER_LAW_HEIII_Z, "z^\\mathrm{He}_\\mathrm{re}", "z_He_re",
                              0.0, 10.0, 1.0e-1,
                              NC_HIREION_DEFAULT_PARAMS_ABSTOL, NC_HIREION_POWER_LAW_DEFAULT_HEIII_Z,
                              NCM_PARAM_TYPE_FIXED);

  g_object_class_install_property (object_class,
                                   PROP_HEIII_REION_DELTA,
                                   g_param_spec_double ("HeIII-reion-delta",
                                                        NULL,
                                                        "Width in redshift of the second helium reionization",
                                                        0.0, G_MAXDOUBLE, NC_HIREION_POWER_LAW_DEFAULT_HEIII_REION_DELTA,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));
  g_object_class_install_property (object_class,
                                   PROP_HEII_REIONIZED,
                                   g_param_spec_boolean ("HeII-reionized",
                                                         NULL,
                                                         "Whether the second helium reionization is included",
                                                         TRUE,
                                                         G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  ncm_model_class_check_params_info (model_class);

  model_class->valid = &_nc_hireion_power_law_valid;

  reion_class->get_init_x = &_nc_hireion_power_law_get_init_x;
  reion_class->get_Xe     = &_nc_hireion_power_law_get_Xe;
}

static gboolean
_nc_hireion_power_law_valid (NcmModel *model)
{
  NcHIReion *reion = NC_HIREION (model);

  return Z_END < Z_EARLY;
}

static gdouble
_nc_hireion_power_law_get_init_x (NcHIReion *reion, NcHICosmo *cosmo)
{
  return 1.0 + Z_EARLY;
}

static gdouble
_nc_hireion_power_law_get_Xe (NcHIReion *reion, NcHICosmo *cosmo, const gdouble lambda, const gdouble Xe_recomb)
{
  NcHIReionPowerLaw *reion_pl = NC_HIREION_POWER_LAW (reion);
  const gdouble z             = expm1 (-lambda);
  const gdouble z_end         = Z_END;
  const gdouble z_early       = Z_EARLY;
  const gdouble XHe           = nc_hicosmo_XHe (cosmo);
  gdouble Xe                  = Xe_recomb;

  if (z <= z_end)
    Xe = 1.0 + XHe;
  else if (z < z_early)
    Xe += (1.0 + XHe - Xe_recomb) * pow ((z_early - z) / (z_early - z_end), ALPHA);

  if (reion_pl->HeII_reionized)
  {
    const gdouble arg = 2.0 * (z - HEIII_Z) / reion_pl->HeIII_reion_delta;

    if (arg < GSL_LOG_DBL_EPSILON)
      Xe += XHe;
    else
      Xe += XHe / (1.0 + exp (arg));
  }

  return Xe;
}

/**
 * nc_hireion_power_law_new:
 *
 * Creates a new #NcHIReionPowerLaw with the default parameters.
 *
 * Returns: (transfer full): a new #NcHIReionPowerLaw.
 */
NcHIReionPowerLaw *
nc_hireion_power_law_new (void)
{
  return g_object_new (NC_TYPE_HIREION_POWER_LAW, NULL);
}

