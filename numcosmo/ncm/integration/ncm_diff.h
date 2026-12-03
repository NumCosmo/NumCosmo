/***************************************************************************
 *            ncm_diff.h
 *
 *  Fri July 21 12:59:15 2017
 *  Copyright  2017  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * ncm_diff.h
 * Copyright (C) 2017 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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

#ifndef _NCM_DIFF_H_
#define _NCM_DIFF_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/ncm/algebra/ncm_vector.h>
#include <numcosmo/ncm/algebra/ncm_matrix.h>

G_BEGIN_DECLS

#define NCM_TYPE_DIFF (ncm_diff_get_type ())

G_DECLARE_FINAL_TYPE (NcmDiff, ncm_diff, NCM, DIFF, GObject)

#define NCM_TYPE_DIFF_WORK (ncm_diff_work_get_type ())

typedef struct _NcmDiffWork NcmDiffWork;

GType ncm_diff_work_get_type (void) G_GNUC_CONST;

/**
 * NcmDiffFuncNtoM:
 * @x: function argument, of length $N$
 * @y: function value, of length $M$
 * @user_data: (nullable): user data
 *
 * Function $f: \mathbb{R}^N \to \mathbb{R}^M$, writing $f(x)$ into @y.
 */
typedef void (*NcmDiffFuncNtoM) (NcmVector *x, NcmVector *y, gpointer user_data);

/**
 * NcmDiffFunc1toM:
 * @x: function argument
 * @y: function value, of length $M$
 * @user_data: (nullable): user data
 *
 * Function $f: \mathbb{R} \to \mathbb{R}^M$, writing $f(x)$ into @y.
 */
typedef void (*NcmDiffFunc1toM) (const gdouble x, NcmVector *y, gpointer user_data);

/**
 * NcmDiffFuncNto1:
 * @x: function argument, of length $N$
 * @user_data: (nullable): user data
 *
 * Function $f: \mathbb{R}^N \to \mathbb{R}$.
 *
 * Returns: $f(x)$.
 */
typedef gdouble (*NcmDiffFuncNto1) (NcmVector *x, gpointer user_data);

/**
 * NcmDiffFunc1to1:
 * @x: function argument
 * @user_data: (nullable): user data
 *
 * Function $f: \mathbb{R} \to \mathbb{R}$.
 *
 * Returns: $f(x)$.
 */
typedef gdouble (*NcmDiffFunc1to1) (const gdouble x, gpointer user_data);

/**
 * NcmDiffMethod:
 * @NCM_DIFF_METHOD_RICHARDSON_FORWARD: forward differences with Richardson extrapolation, the ncm_diff_rf_ functions
 * @NCM_DIFF_METHOD_RICHARDSON_CENTRAL: central differences with Richardson extrapolation, the ncm_diff_rc_ functions
 * @NCM_DIFF_METHOD_SPECTRAL: Chebyshev series on a window around the point, the ncm_diff_sc_ functions
 *
 * The method of a derivative computed with #NcmDiff, for the callers that take it as an
 * option. The central method takes more evaluations than the forward one and has a
 * smaller error. A caller that computes a Hessian uses the Richardson Hessian for both
 * Richardson members. See
 * <a href="../../theory/ncm/integration/diff.html">Numerical Differentiation</a>.
 *
 */
typedef enum _NcmDiffMethod /*< enum,prefix=NCM_DIFF_METHOD >*/
{
  NCM_DIFF_METHOD_RICHARDSON_FORWARD = 0,
  NCM_DIFF_METHOD_RICHARDSON_CENTRAL,
  NCM_DIFF_METHOD_SPECTRAL,
} NcmDiffMethod;

NcmDiff *ncm_diff_new (void);
NcmDiffWork *ncm_diff_work_new (void);
NcmDiffWork *ncm_diff_work_ref (NcmDiffWork *work);
void ncm_diff_work_unref (NcmDiffWork *work);
void ncm_diff_work_clear (NcmDiffWork **work);
NcmDiff *ncm_diff_ref (NcmDiff *diff);

void ncm_diff_free (NcmDiff *diff);
void ncm_diff_clear (NcmDiff **diff);

guint ncm_diff_get_max_order (NcmDiff *diff);
gdouble ncm_diff_get_richardson_step (NcmDiff *diff);
gdouble ncm_diff_get_func_precision (NcmDiff *diff);
gdouble ncm_diff_get_trunc_change_ratio (NcmDiff *diff);
gdouble ncm_diff_get_ini_h (NcmDiff *diff);
gboolean ncm_diff_get_dual_series (NcmDiff *diff);
gdouble ncm_diff_get_spectral_window (NcmDiff *diff);
gdouble ncm_diff_get_spectral_reltol (NcmDiff *diff);

void ncm_diff_set_max_order (NcmDiff *diff, const guint maxorder);
void ncm_diff_set_richardson_step (NcmDiff *diff, const gdouble rs);
void ncm_diff_set_func_precision (NcmDiff *diff, const gdouble func_prec);
void ncm_diff_set_trunc_change_ratio (NcmDiff *diff, const gdouble trunc_ratio);
void ncm_diff_set_ini_h (NcmDiff *diff, const gdouble ini_h);
void ncm_diff_set_dual_series (NcmDiff *diff, const gboolean dual_series);
void ncm_diff_set_spectral_window (NcmDiff *diff, const gdouble spectral_window);
void ncm_diff_set_spectral_reltol (NcmDiff *diff, const gdouble spectral_reltol);

void ncm_diff_set_domain (NcmDiff *diff, NcmVector *lb, NcmVector *ub);
void ncm_diff_clear_domain (NcmDiff *diff);
void ncm_diff_set_domain_warnings (NcmDiff *diff, const gboolean domain_warnings);
gboolean ncm_diff_get_domain_warnings (NcmDiff *diff);
void ncm_diff_set_func_abs_precision (NcmDiff *diff, const gdouble func_abs_prec);
gdouble ncm_diff_get_func_abs_precision (NcmDiff *diff);

void ncm_diff_log_central_tables (NcmDiff *diff);
void ncm_diff_log_forward_tables (NcmDiff *diff);
void ncm_diff_log_backward_tables (NcmDiff *diff);

GArray *ncm_diff_rf_d1_N_to_M (NcmDiff *diff, GArray *x_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rf_d1_N_to_M_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rc_d1_N_to_M (NcmDiff *diff, GArray *x_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rc_d1_N_to_M_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rc_d2_N_to_M (NcmDiff *diff, GArray *x_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rc_d2_N_to_M_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr);

GArray *ncm_diff_rf_d1_1_to_M (NcmDiff *diff, const gdouble x, const guint dim, NcmDiffFunc1toM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rc_d1_1_to_M (NcmDiff *diff, const gdouble x, const guint dim, NcmDiffFunc1toM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rc_d2_1_to_M (NcmDiff *diff, const gdouble x, const guint dim, NcmDiffFunc1toM f, gpointer user_data, GArray **Eerr);
void ncm_diff_rc_d1_1_to_M_ws (NcmDiff *diff, NcmDiffWork *work, const gdouble x, const guint dim, NcmDiffFunc1toM f, gpointer user_data, NcmVector *df, NcmVector *err);
void ncm_diff_rc_d2_1_to_M_ws (NcmDiff *diff, NcmDiffWork *work, const gdouble x, const guint dim, NcmDiffFunc1toM f, gpointer user_data, NcmVector *df, NcmVector *err);

GArray *ncm_diff_rf_d1_N_to_1 (NcmDiff *diff, GArray *x_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rf_d1_N_to_1_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rc_d1_N_to_1 (NcmDiff *diff, GArray *x_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rc_d1_N_to_1_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rc_d2_N_to_1 (NcmDiff *diff, GArray *x_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rc_d2_N_to_1_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);

GArray *ncm_diff_rf_Hessian_N_to_1 (NcmDiff *diff, GArray *x_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_rf_Hessian_N_to_1_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);

gdouble ncm_diff_rf_d1_1_to_1 (NcmDiff *diff, const gdouble x, NcmDiffFunc1to1 f, gpointer user_data, gdouble *err);
gdouble ncm_diff_rc_d1_1_to_1 (NcmDiff *diff, const gdouble x, NcmDiffFunc1to1 f, gpointer user_data, gdouble *err);
gdouble ncm_diff_rc_d2_1_to_1 (NcmDiff *diff, const gdouble x, NcmDiffFunc1to1 f, gpointer user_data, gdouble *err);

GArray *ncm_diff_sc_d1_N_to_M (NcmDiff *diff, GArray *x_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_sc_d1_N_to_M_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_sc_d2_N_to_M (NcmDiff *diff, GArray *x_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_sc_d2_N_to_M_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, const guint dim, NcmDiffFuncNtoM f, gpointer user_data, GArray **Eerr);

GArray *ncm_diff_sc_d1_1_to_M (NcmDiff *diff, const gdouble x, const guint dim, NcmDiffFunc1toM f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_sc_d2_1_to_M (NcmDiff *diff, const gdouble x, const guint dim, NcmDiffFunc1toM f, gpointer user_data, GArray **Eerr);

GArray *ncm_diff_sc_d1_N_to_1 (NcmDiff *diff, GArray *x_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_sc_d1_N_to_1_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_sc_d2_N_to_1 (NcmDiff *diff, GArray *x_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_sc_d2_N_to_1_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_sc_Hessian_N_to_1 (NcmDiff *diff, GArray *x_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);
GArray *ncm_diff_sc_Hessian_N_to_1_scaled (NcmDiff *diff, GArray *x_a, GArray *scale_a, NcmDiffFuncNto1 f, gpointer user_data, GArray **Eerr);

gdouble ncm_diff_sc_d1_1_to_1 (NcmDiff *diff, const gdouble x, NcmDiffFunc1to1 f, gpointer user_data, gdouble *err);
gdouble ncm_diff_sc_d2_1_to_1 (NcmDiff *diff, const gdouble x, NcmDiffFunc1to1 f, gpointer user_data, gdouble *err);

G_END_DECLS

#endif /* _NCM_DIFF_H_ */

