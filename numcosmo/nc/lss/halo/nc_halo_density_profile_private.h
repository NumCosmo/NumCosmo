/***************************************************************************
 *            nc_halo_density_profile_private.h
 *
 *  Wed December 09 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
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

/*
 * Private to the NcHaloDensityProfile sources: the Levin integral of the Fourier
 * transform over an interval, and the large-argument form of the auxiliary functions of
 * the sine and cosine integrals, used by the closed-form Fourier transforms of the NFW
 * and Hernquist profiles.
 */

#ifndef _NC_HALO_DENSITY_PROFILE_PRIVATE_H_
#define _NC_HALO_DENSITY_PROFILE_PRIVATE_H_

#include <glib.h>
#include <math.h>
#include <float.h>
#include <numcosmo/nc/lss/halo/nc_halo_density_profile.h>

G_BEGIN_DECLS

gdouble _nc_halo_density_profile_fourier_levin (NcHaloDensityProfile *dp, const gdouble q, const gdouble a, const gdouble b);

/*
 * Lower bound of the argument z of _nc_halo_density_profile_sici_aux_AB(). The smallest
 * term of the series of A, near n = z / 2, is about z^2 sqrt(2 pi z) exp(-z) / 2 relative
 * to A: 4e-18 at z = 50, 5e-14 at z = 40.
 */
#define NC_HALO_DENSITY_PROFILE_SICI_AUX_ZMIN (50.0)

/*
 * Computes A(z) = 1 - z f(z) and B(z) = 1 - z^2 g(z), where f and g are the auxiliary
 * functions of Si(z) = pi / 2 - f(z) cos(z) - g(z) sin(z) and
 * Ci(z) = f(z) sin(z) - g(z) cos(z). Sums their asymptotic series
 * A = sum_{n >= 1} (-1)^(n+1) (2n)! / z^(2n), B = sum_{n >= 1} (-1)^(n+1) (2n+1)! / z^(2n)
 * until both terms are below DBL_EPSILON relative, or until the terms stop decreasing.
 * Requires z >= NC_HALO_DENSITY_PROFILE_SICI_AUX_ZMIN, where the first condition is met
 * before the second.
 */
static inline void
_nc_halo_density_profile_sici_aux_AB (const gdouble z, gdouble *A, gdouble *B)
{
  const gdouble iz2 = 1.0 / (z * z);
  gdouble t_A       = 2.0 * iz2;
  gdouble t_B       = 6.0 * iz2;
  gdouble sum_A     = 0.0;
  gdouble sum_B     = 0.0;
  guint n;

  for (n = 1; ; n++)
  {
    const gdouble r_A = (2.0 * n + 1.0) * (2.0 * n + 2.0) * iz2;
    const gdouble r_B = (2.0 * n + 2.0) * (2.0 * n + 3.0) * iz2;

    sum_A += t_A;
    sum_B += t_B;

    if ((fabs (t_A) < DBL_EPSILON * fabs (sum_A)) && (fabs (t_B) < DBL_EPSILON * fabs (sum_B)))
      break;

    if ((r_A >= 1.0) || (r_B >= 1.0))
      break;

    t_A *= -r_A;
    t_B *= -r_B;
  }

  *A = sum_A;
  *B = sum_B;
}

G_END_DECLS

#endif /* _NC_HALO_DENSITY_PROFILE_PRIVATE_H_ */

