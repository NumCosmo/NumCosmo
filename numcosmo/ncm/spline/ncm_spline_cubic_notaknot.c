/***************************************************************************
 *            ncm_spline_cubic_notaknot.c
 *
 *  Wed Nov 21 19:09:20 2007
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

/**
 * NcmSplineCubicNotaknot:
 *
 * Cubic spline with not-a-knot end conditions: the third derivative is continuous at the
 * second and the next-to-last knots, so the first two and the last two intervals are each one
 * cubic; with four knots the spline is the cubic through them. It needs at least four knots,
 * strictly increasing; preparing aborts otherwise.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "ncm/spline/ncm_spline_cubic_notaknot.h"
#include "ncm/core/ncm_cfg.h"
#include "ncm/core/ncm_util.h"

struct _NcmSplineCubicNotaknot
{
  NcmSplineCubic parent_instance;
};

G_DEFINE_TYPE (NcmSplineCubicNotaknot, ncm_spline_cubic_notaknot, NCM_TYPE_SPLINE_CUBIC)

static void
ncm_spline_cubic_notaknot_init (NcmSplineCubicNotaknot *s)
{
  NCM_UNUSED (s);
}

static void
_ncm_spline_cubic_notaknot_finalize (GObject *object)
{
  /* Chain up : end */
  G_OBJECT_CLASS (ncm_spline_cubic_notaknot_parent_class)->finalize (object);
}

static const gchar *_ncm_spline_cubic_notaknot_name (NcmSpline *s);
static void _ncm_spline_cubic_notaknot_prepare_base (NcmSpline *s);
static void _ncm_spline_cubic_notaknot_prepare (NcmSpline *s);
static gsize _ncm_spline_cubic_notaknot_min_size (const NcmSpline *s);
static NcmSpline *_ncm_spline_cubic_notaknot_copy_empty (const NcmSpline *s);

static void
ncm_spline_cubic_notaknot_class_init (NcmSplineCubicNotaknotClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);
  NcmSplineClass *s_class    = NCM_SPLINE_CLASS (klass);

  object_class->finalize = &_ncm_spline_cubic_notaknot_finalize;

  s_class->name         = &_ncm_spline_cubic_notaknot_name;
  s_class->prepare      = &_ncm_spline_cubic_notaknot_prepare;
  s_class->prepare_base = &_ncm_spline_cubic_notaknot_prepare_base;
  s_class->min_size     = &_ncm_spline_cubic_notaknot_min_size;
  s_class->copy_empty   = &_ncm_spline_cubic_notaknot_copy_empty;
}

/**
 * ncm_spline_cubic_notaknot_new:
 *
 * Creates an empty not-a-knot spline.
 *
 * Returns: a new #NcmSplineCubicNotaknot.
 */
NcmSplineCubicNotaknot *
ncm_spline_cubic_notaknot_new ()
{
  return g_object_new (NCM_TYPE_SPLINE_CUBIC_NOTAKNOT, NULL);
}

/**
 * ncm_spline_cubic_notaknot_new_full:
 * @xv: the knots
 * @yv: the values at @xv
 * @init: whether to prepare the new spline
 *
 * Creates a not-a-knot spline with @xv and @yv, see ncm_spline_set().
 *
 * Returns: a new #NcmSplineCubicNotaknot.
 */
NcmSplineCubicNotaknot *
ncm_spline_cubic_notaknot_new_full (NcmVector *xv, NcmVector *yv, gboolean init)
{
  NcmSplineCubicNotaknot *s = ncm_spline_cubic_notaknot_new ();

  ncm_spline_set (NCM_SPLINE (s), xv, yv, init);

  return s;
}

static NcmSpline *
_ncm_spline_cubic_notaknot_copy_empty (const NcmSpline *s)
{
  return NCM_SPLINE (ncm_spline_cubic_notaknot_new ());
}

static gsize
_ncm_spline_cubic_notaknot_min_size (const NcmSpline *s)
{
  NCM_UNUSED (s);

  return 4;
}

static const gchar *
_ncm_spline_cubic_notaknot_name (NcmSpline *s)
{
  NCM_UNUSED (s);

  return "NcmSplineCubicNotaknot";
}

static void _ncm_spline_cubic_notaknot_check_step (const gdouble *x, const gsize xs, const gsize i);

/*
 * Computes c_i, half the second derivative at x_i, for i = 0..n, n = len - 1, into the c
 * vector. With h_i = x_{i+1} - x_i and s_i = (y_{i+1} - y_i) / h_i, c_1..c_{n-1} solve
 * h_{i-1} c_{i-1} + 2 (h_{i-1} + h_i) c_i + h_i c_{i+1} = 3 (s_i - s_{i-1}). The condition
 * (c_1 - c_0) / h_0 = (c_2 - c_1) / h_1 eliminates c_0 from the first row, which times
 * h_1 / (h_0 + h_1) is (h_0 + 2 h_1) c_1 + (h_1 - h_0) c_2 = 3 (s_1 - s_0) h_1 / (h_0 + h_1);
 * the last row is its mirror at x_{n-1}. Every row is strictly diagonally dominant, so the
 * elimination needs no pivoting. The forward sweep builds the rows and stores its
 * multipliers in the offdiag vector; back substitution, then c_0 and c_n from the
 * conditions. Aborts unless the knots are strictly increasing.
 */
static void
_ncm_spline_cubic_notaknot_prepare_base (NcmSpline *s)
{
  NcmSplineCubic *sc = NCM_SPLINE_CUBIC (s);
  NcmVector *s_xv    = ncm_spline_peek_xv (s);
  NcmVector *s_yv    = ncm_spline_peek_yv (s);
  const gdouble *x   = ncm_vector_data (s_xv);
  const gdouble *y   = ncm_vector_data (s_yv);
  const gsize xs     = ncm_vector_stride (s_xv);
  const gsize ys     = ncm_vector_stride (s_yv);
  const gsize n      = ncm_spline_get_len (s) - 1;
  gdouble *c         = ncm_vector_data (ncm_spline_cubic_peek_c_vec (sc));
  gdouble *w         = ncm_vector_data (ncm_spline_cubic_peek_offdiag_vec (sc));
  gsize i;

  g_assert_cmpuint (n, >=, 3);

  _ncm_spline_cubic_notaknot_check_step (x, xs, 0);
  _ncm_spline_cubic_notaknot_check_step (x, xs, 1);

  {
    const gdouble h_0    = x[xs] - x[0];
    const gdouble h_1    = x[2 * xs] - x[xs];
    const gdouble s_0    = (y[ys] - y[0]) / h_0;
    const gdouble s_1    = (y[2 * ys] - y[ys]) / h_1;
    const gdouble diag_1 = h_0 + 2.0 * h_1;
    gdouble h_im1        = h_1;
    gdouble s_im1        = s_1;

    w[1] = (h_1 - h_0) / diag_1;
    c[1] = 3.0 * (s_1 - s_0) * h_1 / ((h_0 + h_1) * diag_1);

    for (i = 2; i < n - 1; i++)
    {
      _ncm_spline_cubic_notaknot_check_step (x, xs, i);
      {
        const gdouble h_i   = x[(i + 1) * xs] - x[i * xs];
        const gdouble s_i   = (y[(i + 1) * ys] - y[i * ys]) / h_i;
        const gdouble pivot = 2.0 * (h_im1 + h_i) - h_im1 * w[i - 1];

        w[i]  = h_i / pivot;
        c[i]  = (3.0 * (s_i - s_im1) - h_im1 * c[i - 1]) / pivot;
        h_im1 = h_i;
        s_im1 = s_i;
      }
    }

    _ncm_spline_cubic_notaknot_check_step (x, xs, n - 1);

    {
      const gdouble h_nm1 = x[n * xs] - x[(n - 1) * xs];
      const gdouble s_nm1 = (y[n * ys] - y[(n - 1) * ys]) / h_nm1;
      const gdouble h_nm2 = h_im1;
      const gdouble sub   = h_nm2 - h_nm1;
      const gdouble pivot = h_nm1 + 2.0 * h_nm2 - sub * w[n - 2];
      const gdouble rhs   = 3.0 * (s_nm1 - s_im1) * h_nm2 / (h_nm1 + h_nm2);

      c[n - 1] = (rhs - sub * c[n - 2]) / pivot;

      for (i = n - 2; i >= 1; i--)
        c[i] -= w[i] * c[i + 1];

      c[0] = c[1] + h_0 * (c[1] - c[2]) / h_1;
      c[n] = c[n - 1] + h_nm1 * (c[n - 1] - c[n - 2]) / h_nm2;
    }
  }

  return;
}

static void
_ncm_spline_cubic_notaknot_check_step (const gdouble *x, const gsize xs, const gsize i)
{
  if (!(x[(i + 1) * xs] > x[i * xs]))
    g_error ("_ncm_spline_cubic_notaknot_prepare_base: the knots must be strictly increasing, "
             "but x[%zu] = % 20.15g and x[%zu] = % 20.15g.",
             i, x[i * xs], i + 1, x[(i + 1) * xs]);
}

static void
_ncm_spline_cubic_notaknot_prepare (NcmSpline *s)
{
  NcmSplineCubic *sc = NCM_SPLINE_CUBIC (s);
  NcmVector *s_xv    = ncm_spline_peek_xv (s);
  NcmVector *s_yv    = ncm_spline_peek_yv (s);
  const gdouble *x   = ncm_vector_data (s_xv);
  const gdouble *y   = ncm_vector_data (s_yv);
  const gsize xs     = ncm_vector_stride (s_xv);
  const gsize ys     = ncm_vector_stride (s_yv);
  const gsize n      = ncm_spline_get_len (s) - 1;
  gdouble *b         = ncm_vector_data (ncm_spline_cubic_peek_b_vec (sc));
  gdouble *c         = ncm_vector_data (ncm_spline_cubic_peek_c_vec (sc));
  gdouble *d         = ncm_vector_data (ncm_spline_cubic_peek_d_vec (sc));
  gsize i;

  _ncm_spline_cubic_notaknot_prepare_base (s);

  for (i = 0; i < n; i++)
  {
    const gdouble dx = x[(i + 1) * xs] - x[i * xs];
    const gdouble dy = y[(i + 1) * ys] - y[i * ys];

    b[i] = dy / dx - dx * (c[i + 1] + 2.0 * c[i]) / 3.0;
    d[i] = (c[i + 1] - c[i]) / (3.0 * dx);
  }

  return;
}

