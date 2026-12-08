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

static void _ncm_spline_cubic_notaknot_knot_error (const gdouble *x, const gsize xs, const gsize i) G_GNUC_NORETURN;

#define _NCM_SPLINE_CUBIC_NOTAKNOT_STEP(h, x, xs, i)              \
        G_STMT_START {                                            \
          (h) = (x)[((i) + 1) * (xs)] - (x)[(i) * (xs)];          \
          if (G_UNLIKELY (!((h) > 0.0)))                          \
          _ncm_spline_cubic_notaknot_knot_error ((x), (xs), (i)); \
        } G_STMT_END

/*
 * Computes c_i, half the second derivative at x_i, for i = 0..n, n = len - 1, into the c
 * vector. With h_i = x_{i+1} - x_i and s_i = (y_{i+1} - y_i) / h_i, c_1..c_{n-1} solve the
 * rows h_{i-1} c_{i-1} + 2 (h_{i-1} + h_i) c_i + h_i c_{i+1} = 3 (s_i - s_{i-1}). The
 * condition (c_1 - c_0) / h_0 = (c_2 - c_1) / h_1 eliminates c_0 from the first row, which
 * times h_1 / (h_0 + h_1) is (h_0 + 2 h_1) c_1 + (h_1 - h_0) c_2 = 3 (s_1 - s_0) h_1 / (h_0 +
 * h_1); the last row is its mirror at x_{n-1}. Every row is strictly diagonally dominant, so
 * elimination needs no pivoting in either direction.
 *
 * The elimination runs from both ends in one loop, rows 1..k down and rows n-1..k+1 up with
 * k = n / 2, so its two chains of dependent divisions overlap. The c vector holds the
 * eliminated right-hand sides and the offdiag vector the multipliers: of c_{i+1} for i <= k,
 * of c_{i-1} for i > k. The two middle rows give c_k and c_{k+1}, back substitution runs
 * outward from them, and the conditions give c_0 and c_n. Aborts unless the knots are
 * strictly increasing.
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
  const gsize k      = n / 2;
  const gsize n_down = k - 1;     /* rows 2..k */
  const gsize n_up   = n - 2 - k; /* rows n-2..k+1, n_up <= n_down <= n_up + 1 */
  /* c and offdiag come from ncm_vector_new in NcmSplineCubic, so their stride is 1 */
  gdouble *c = ncm_vector_data (ncm_spline_cubic_peek_c_vec (sc));
  gdouble *w = ncm_vector_data (ncm_spline_cubic_peek_offdiag_vec (sc));
  gdouble h_0, h_1, h_nm2, h_nm1;
  gdouble d_h, d_s, d_u, d_ip, d_g; /* down: h_{i-1}, s_{i-1}, upper entry and 1 / pivot of row i - 1, its c */
  gdouble u_h, u_s, u_l, u_ip, u_g; /* up: h_i, s_i, lower entry and 1 / pivot of row i + 1, its c */
  gsize j;

  g_assert_cmpuint (n, >=, 3);

  _NCM_SPLINE_CUBIC_NOTAKNOT_STEP (h_0, x, xs, 0);
  _NCM_SPLINE_CUBIC_NOTAKNOT_STEP (h_1, x, xs, 1);
  _NCM_SPLINE_CUBIC_NOTAKNOT_STEP (h_nm2, x, xs, n - 2);
  _NCM_SPLINE_CUBIC_NOTAKNOT_STEP (h_nm1, x, xs, n - 1);

  {
    const gdouble s_0   = (y[ys] - y[0]) / h_0;
    const gdouble s_1   = (y[2 * ys] - y[ys]) / h_1;
    const gdouble s_nm2 = (y[(n - 1) * ys] - y[(n - 2) * ys]) / h_nm2;
    const gdouble s_nm1 = (y[n * ys] - y[(n - 1) * ys]) / h_nm1;

    d_ip = 1.0 / (h_0 + 2.0 * h_1);
    d_u  = h_1 - h_0;
    d_g  = 3.0 * (s_1 - s_0) * h_1 / (h_0 + h_1) * d_ip;
    d_h  = h_1;
    d_s  = s_1;
    w[1] = d_u * d_ip;
    c[1] = d_g;

    u_ip     = 1.0 / (h_nm1 + 2.0 * h_nm2);
    u_l      = h_nm2 - h_nm1;
    u_g      = 3.0 * (s_nm1 - s_nm2) * h_nm2 / (h_nm1 + h_nm2) * u_ip;
    u_h      = h_nm2;
    u_s      = s_nm2;
    w[n - 1] = u_l * u_ip;
    c[n - 1] = u_g;
  }

  for (j = 0; j < n_down; j++)
  {
    const gsize id = 2 + j;
    gdouble h_d;

    _NCM_SPLINE_CUBIC_NOTAKNOT_STEP (h_d, x, xs, id);

    {
      const gdouble s_d  = (y[(id + 1) * ys] - y[id * ys]) / h_d;
      const gdouble ip_d = 1.0 / (2.0 * (d_h + h_d) - d_h * d_u * d_ip);

      d_g   = (3.0 * (s_d - d_s) - d_h * d_g) * ip_d;
      w[id] = h_d * ip_d;
      c[id] = d_g;
      d_u   = h_d;
      d_ip  = ip_d;
      d_h   = h_d;
      d_s   = s_d;
    }

    if (j < n_up)
    {
      const gsize iu = n - 2 - j;
      gdouble h_u;

      _NCM_SPLINE_CUBIC_NOTAKNOT_STEP (h_u, x, xs, iu - 1);

      {
        const gdouble s_u  = (y[iu * ys] - y[(iu - 1) * ys]) / h_u;
        const gdouble ip_u = 1.0 / (2.0 * (h_u + u_h) - u_h * u_l * u_ip);

        u_g   = (3.0 * (u_s - s_u) - u_h * u_g) * ip_u;
        w[iu] = h_u * ip_u;
        c[iu] = u_g;
        u_l   = h_u;
        u_ip  = ip_u;
        u_h   = h_u;
        u_s   = s_u;
      }
    }
  }

  /* d_g and u_g now hold the right-hand sides of rows k and k + 1 */
  d_g      = (d_g - w[k] * u_g) / (1.0 - w[k] * w[k + 1]);
  u_g      = u_g - w[k + 1] * d_g;
  c[k]     = d_g;
  c[k + 1] = u_g;

  for (j = 1; j <= n_down; j++)
  {
    d_g      = c[k - j] - w[k - j] * d_g;
    c[k - j] = d_g;

    if (j <= n_up)
    {
      u_g          = c[k + 1 + j] - w[k + 1 + j] * u_g;
      c[k + 1 + j] = u_g;
    }
  }

  c[0] = c[1] + h_0 * (c[1] - c[2]) / h_1;
  c[n] = c[n - 1] + h_nm1 * (c[n - 1] - c[n - 2]) / h_nm2;

  return;
}

static void
_ncm_spline_cubic_notaknot_knot_error (const gdouble *x, const gsize xs, const gsize i)
{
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
  /* b, c and d come from ncm_vector_new in NcmSplineCubic, so their stride is 1 */
  gdouble *b = ncm_vector_data (ncm_spline_cubic_peek_b_vec (sc));
  gdouble *c = ncm_vector_data (ncm_spline_cubic_peek_c_vec (sc));
  gdouble *d = ncm_vector_data (ncm_spline_cubic_peek_d_vec (sc));
  gsize i;

  _ncm_spline_cubic_notaknot_prepare_base (s);

  for (i = 0; i < n; i++)
  {
    const gdouble dx    = x[(i + 1) * xs] - x[i * xs];
    const gdouble dy    = y[(i + 1) * ys] - y[i * ys];
    const gdouble inv_h = 1.0 / dx;

    b[i] = dy * inv_h - dx * (c[i + 1] + 2.0 * c[i]) * (1.0 / 3.0);
    d[i] = (c[i + 1] - c[i]) * inv_h * (1.0 / 3.0);
  }

  return;
}

