/***************************************************************************
 *            nc_hireion_power_law.h
 *
 *  Tue December 08 20:00:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_hireion_power_law.h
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

#ifndef _NC_HIREION_POWER_LAW_H_
#define _NC_HIREION_POWER_LAW_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/nc/reion/nc_hireion.h>

G_BEGIN_DECLS

#define NC_TYPE_HIREION_POWER_LAW (nc_hireion_power_law_get_type ())

G_DECLARE_FINAL_TYPE (NcHIReionPowerLaw, nc_hireion_power_law, NC, HIREION_POWER_LAW, NcHIReion)

/**
 * NcHIReionPowerLawSParams:
 * @NC_HIREION_POWER_LAW_Z_END: redshift $z_\mathrm{end}$ below which hydrogen and singly ionized helium are fully ionized
 * @NC_HIREION_POWER_LAW_ALPHA: exponent $\alpha$ of the ionized fraction between $z_\mathrm{end}$ and $z_\mathrm{early}$
 * @NC_HIREION_POWER_LAW_Z_EARLY: redshift $z_\mathrm{early}$ at which reionization starts
 * @NC_HIREION_POWER_LAW_HEIII_Z: redshift of the second helium reionization
 *
 * Parameters of #NcHIReionPowerLaw.
 *
 */
typedef enum _NcHIReionPowerLawSParams /*< prefix=NC_HIREION_POWER_LAW >*/
{
  NC_HIREION_POWER_LAW_Z_END = 0,
  NC_HIREION_POWER_LAW_ALPHA,
  NC_HIREION_POWER_LAW_Z_EARLY,
  NC_HIREION_POWER_LAW_HEIII_Z,
  /* < private > */
  NC_HIREION_POWER_LAW_SPARAM_LEN, /*< skip >*/
} NcHIReionPowerLawSParams;

#define NC_HIREION_POWER_LAW_DEFAULT_Z_END   (6.0)
#define NC_HIREION_POWER_LAW_DEFAULT_ALPHA   (6.0)
#define NC_HIREION_POWER_LAW_DEFAULT_Z_EARLY (20.0)
#define NC_HIREION_POWER_LAW_DEFAULT_HEIII_Z (3.5)

#define NC_HIREION_POWER_LAW_DEFAULT_HEIII_REION_DELTA (0.5)

NcHIReionPowerLaw *nc_hireion_power_law_new (void);

G_END_DECLS

#endif /* _NC_HIREION_POWER_LAW_H_ */

