/***************************************************************************
 *            ncm_spectral_diff2d.h
 *
 *  Wed Dec 02 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Sandro Dias Pinto Vitenti 2026 <vitenti@uel.br>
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

#ifndef _NCM_SPECTRAL_DIFF2D_H_
#define _NCM_SPECTRAL_DIFF2D_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>

G_BEGIN_DECLS

#define NCM_TYPE_SPECTRAL_DIFF2D (ncm_spectral_diff2d_get_type ())
#define NCM_SPECTRAL_DIFF2D_ERROR (ncm_spectral_diff2d_error_quark ())

G_DECLARE_FINAL_TYPE (NcmSpectralDiff2D, ncm_spectral_diff2d, NCM, SPECTRAL_DIFF2D, GObject)

/**
 * NcmSpectralDiff2DError:
 * @NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED: no box gives second derivatives with estimated errors below the derivatives
 * @NCM_SPECTRAL_DIFF2D_ERROR_NON_FINITE: a value of $F$ is not finite at the point, or on every box tried
 *
 * Errors of ncm_spectral_diff2d_eval().
 */
typedef enum _NcmSpectralDiff2DError /*< prefix=NCM_SPECTRAL_DIFF2D_ERROR >*/
{
  NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED,
  NCM_SPECTRAL_DIFF2D_ERROR_NON_FINITE,
} NcmSpectralDiff2DError;

/**
 * NcmSpectralDiff2DF:
 * @x: the first variable
 * @y: the second variable
 * @user_data: user data
 *
 * The function $F (x, y)$ a #NcmSpectralDiff2D differentiates.
 *
 * Returns: the value of $F$ at (@x, @y).
 */
typedef gdouble (*NcmSpectralDiff2DF) (gdouble x, gdouble y, gpointer user_data);

GQuark ncm_spectral_diff2d_error_quark (void);

NcmSpectralDiff2D *ncm_spectral_diff2d_new (void);
NcmSpectralDiff2D *ncm_spectral_diff2d_ref (NcmSpectralDiff2D *sd);
void ncm_spectral_diff2d_free (NcmSpectralDiff2D *sd);
void ncm_spectral_diff2d_clear (NcmSpectralDiff2D **sd);

void ncm_spectral_diff2d_set_reltol (NcmSpectralDiff2D *sd, gdouble reltol);
void ncm_spectral_diff2d_set_max_level (NcmSpectralDiff2D *sd, guint max_level);
void ncm_spectral_diff2d_set_max_halvings (NcmSpectralDiff2D *sd, guint max_halvings);
gdouble ncm_spectral_diff2d_get_reltol (NcmSpectralDiff2D *sd);
guint ncm_spectral_diff2d_get_max_level (NcmSpectralDiff2D *sd);
guint ncm_spectral_diff2d_get_max_halvings (NcmSpectralDiff2D *sd);

void ncm_spectral_diff2d_eval (NcmSpectralDiff2D *sd, NcmSpectralDiff2DF F, gdouble x, gdouble y, gdouble Rx, gdouble Ry, gdouble abs_prec, gpointer user_data, GArray **deriv, GArray **err, guint *n_eval, GError **error);

G_END_DECLS

#endif /* _NCM_SPECTRAL_DIFF2D_H_ */

