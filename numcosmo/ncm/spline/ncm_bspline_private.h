/***************************************************************************
 *            ncm_bspline_private.h
 *
 *  Tue Nov 17 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * ncm_bspline_private.h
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

#ifndef _NCM_BSPLINE_PRIVATE_H_
#define _NCM_BSPLINE_PRIVATE_H_

#include <glib.h>
#include <math.h>
#include <string.h>
#include "ncm/spline/ncm_spline_bspline.h"

G_BEGIN_DECLS

/*
 * The B-spline of order k has ncontrol control points c and the ncontrol + k knots t. On
 * each span t[l] <= x < t[l + 1], l in [k - 1, ncontrol - 1], it is one polynomial of
 * degree k - 1. Each function below reads t and c, writes only its outputs and its stack
 * frame, and does not check k against NCM_SPLINE_BSPLINE_MAX_ORDER. Outside [t[k - 1],
 * t[ncontrol]] the value, the derivatives and the integral are those of the polynomial of
 * the edge span, computed from its Taylor expansion about the end knot
 * (_ncm_bspline_taylor()).
 */

/*
 * The span of x in [t[k - 1], t[ncontrol]]: the largest l in [k - 1, ncontrol - 1] with
 * t[l] <= x, by bisection; x = t[ncontrol] gives ncontrol - 1.
 */
static inline gsize
_ncm_bspline_find_span (const gsize k, const gsize ncontrol, const gdouble *t, const gdouble x)
{
  gsize lo = k - 1;
  gsize hi = ncontrol;

  while (hi - lo > 1)
  {
    const gsize mid = (lo + hi) / 2;

    if (x < t[mid])
      hi = mid;
    else
      lo = mid;
  }

  return lo;
}

/*
 * Writes into B[0..k - 1] the B-splines of order k that do not vanish on span l, evaluated
 * at x in [t[l], t[l + 1]]: B[i] is the basis function of control point l - (k - 1) + i.
 * De Boor's recursion (PPPACK bsplvb, as in GSL).
 */
static inline void
_ncm_bspline_basis (const gsize k, const gdouble *t, const gsize l, const gdouble x, gdouble *B)
{
  gdouble deltal[NCM_SPLINE_BSPLINE_MAX_ORDER];
  gdouble deltar[NCM_SPLINE_BSPLINE_MAX_ORDER];
  gsize i, j;

  B[0] = 1.0;

  for (j = 0; j + 1 < k; j++)
  {
    gdouble saved = 0.0;

    deltar[j] = t[l + j + 1] - x;
    deltal[j] = x - t[l - j];

    for (i = 0; i <= j; i++)
    {
      const gdouble term = B[i] / (deltar[i] + deltal[j - i]);

      B[i]  = saved + deltar[i] * term;
      saved = deltal[j - i] * term;
    }

    B[j + 1] = saved;
  }
}

/*
 * The derivative of order nderiv < k of the polynomial of span l at x in [t[l], t[l + 1]].
 * De Boor's algorithm on the k control points of the span (PPPACK bvalue, as in GSL): nderiv
 * differencing steps give the control points of the derivative, the remaining k - 1 -
 * nderiv steps evaluate it. Every denominator is t[l + j + 1] - t[l - i] with i, j >= 0, a
 * difference of knots across span l, positive because the span is not empty. For x in the
 * span every evaluation step is a convex combination.
 */
static inline gdouble
_ncm_bspline_span_deriv (const gsize k, const gdouble *t, const gdouble *c, const gsize l, const gsize nderiv, const gdouble x)
{
  gdouble deltal[NCM_SPLINE_BSPLINE_MAX_ORDER];
  gdouble deltar[NCM_SPLINE_BSPLINE_MAX_ORDER];
  gdouble a[NCM_SPLINE_BSPLINE_MAX_ORDER];
  gsize j, jj;

  for (j = 0; j < k; j++)
    a[j] = c[l - (k - 1) + j];

  for (j = 0; j + 1 < k; j++)
  {
    deltal[j] = x - t[l - j];
    deltar[j] = t[l + j + 1] - x;
  }

  for (j = 0; j + 1 < k; j++)
  {
    const gsize kmj = k - j - 1;

    for (jj = 0; jj < kmj; jj++)
    {
      const gdouble dl = deltal[kmj - 1 - jj];
      const gdouble dr = deltar[jj];

      if (j < nderiv)
        a[jj] = (a[jj + 1] - a[jj]) / (dl + dr) * kmj;
      else
        a[jj] = (a[jj + 1] * dl + a[jj] * dr) / (dl + dr);
    }
  }

  return a[0];
}

/*
 * Writes into a[0..k - 1] the Taylor coefficients of the polynomial of the edge span at its
 * end knot, a[m] = p^(m)(te) / m!, and returns te: t[k - 1] when left is TRUE, else
 * t[ncontrol]. The derivatives are evaluated at the knot, inside the span, where de Boor's
 * steps are convex combinations. At a point outside the span they are not, and the
 * rounding error of a direct evaluation grows with the distance to the span;
 * gsl_bspline_calc_deriv() extrapolates from the same expansion.
 */
static inline gdouble
_ncm_bspline_taylor (const gsize k, const gsize ncontrol, const gdouble *t, const gdouble *c, const gboolean left, gdouble *a)
{
  const gsize l    = left ? k - 1 : ncontrol - 1;
  const gdouble te = left ? t[k - 1] : t[ncontrol];
  gdouble fact     = 1.0;
  gsize m;

  for (m = 0; m < k; m++)
  {
    if (m > 0)
      fact *= m;

    a[m] = _ncm_bspline_span_deriv (k, t, c, l, m, te) / fact;
  }

  return te;
}

/* The derivative of order nderiv < k at h of the polynomial sum_m a[m] h^m of degree k - 1 */
static inline gdouble
_ncm_bspline_taylor_eval (const gsize k, const gdouble *a, const gsize nderiv, const gdouble h)
{
  gdouble res = 0.0;
  gsize m;

  for (m = k; m-- > nderiv;)
  {
    gdouble f = 1.0;
    gsize q;

    for (q = 0; q < nderiv; q++)
      f *= m - q;

    res = res * h + f * a[m];
  }

  return res;
}

/*
 * The derivative of order nderiv of the B-spline at x, zero for nderiv >= k; nderiv = 0
 * gives the value.
 */
static inline gdouble
_ncm_bspline_eval_deriv (const gsize k, const gsize ncontrol, const gdouble *t, const gdouble *c, const gsize nderiv, const gdouble x)
{
  if (nderiv >= k)
    return 0.0;

  if ((x < t[k - 1]) || (x > t[ncontrol]))
  {
    gdouble a[NCM_SPLINE_BSPLINE_MAX_ORDER];
    const gdouble te = _ncm_bspline_taylor (k, ncontrol, t, c, x < t[k - 1], a);

    return _ncm_bspline_taylor_eval (k, a, nderiv, x - te);
  }

  return _ncm_bspline_span_deriv (k, t, c, _ncm_bspline_find_span (k, ncontrol, t, x), nderiv, x);
}

/*
 * The value of the B-spline at x in [t[k - 1], t[ncontrol]]: the sum of the basis functions
 * of the span of x times their control points.
 */
static inline gdouble
_ncm_bspline_eval_inside (const gsize k, const gsize ncontrol, const gdouble *t, const gdouble *c, const gdouble x)
{
  const gsize l = _ncm_bspline_find_span (k, ncontrol, t, x);
  gdouble B[NCM_SPLINE_BSPLINE_MAX_ORDER];
  gdouble res = 0.0;
  gsize i;

  _ncm_bspline_basis (k, t, l, x, B);

  for (i = 0; i < k; i++)
    res += B[i] * c[l - (k - 1) + i];

  return res;
}

/*
 * The value of the B-spline at x outside [t[k - 1], t[ncontrol]]. The constant term of the
 * Taylor expansion is the value _ncm_bspline_eval_inside() gives at the end knot, so the
 * value at the knot is the limit from outside to the last bit.
 */
static inline gdouble
_ncm_bspline_eval_outside (const gsize k, const gsize ncontrol, const gdouble *t, const gdouble *c, const gdouble x)
{
  gdouble a[NCM_SPLINE_BSPLINE_MAX_ORDER];
  const gdouble te = _ncm_bspline_taylor (k, ncontrol, t, c, x < t[k - 1], a);

  a[0] = _ncm_bspline_eval_inside (k, ncontrol, t, c, te);

  return _ncm_bspline_taylor_eval (k, a, 0, x - te);
}

/*
 * The value of the B-spline at x. It is the one evaluation of NcmSplineBSpline and
 * NcmBSpline, compiled into each.
 */
static inline gdouble
_ncm_bspline_eval (const gsize k, const gsize ncontrol, const gdouble *t, const gdouble *c, const gdouble x)
{
  if (G_UNLIKELY ((x < t[k - 1]) || (x > t[ncontrol])))
    return _ncm_bspline_eval_outside (k, ncontrol, t, c, x);

  return _ncm_bspline_eval_inside (k, ncontrol, t, c, x);
}

/*
 * The pp-form of a B-spline: the polynomial of every span, for reads that do not run de
 * Boor's recursion. Span l, in [k - 1, ncontrol - 1], has the k coefficients
 * pp[(l - (k - 1)) k + m] = p^(m) (t[l]) / m!, its Taylor expansion about its left knot, so
 * that p (x) is the sum over m of pp[...] (x - t[l])^m. No span may be empty: the knots of an
 * interpolating B-spline are strictly increasing between the end knots.
 */
static inline void
_ncm_bspline_pp_coeffs (const gsize k, const gsize ncontrol, const gdouble *t, const gdouble *c, gdouble *pp)
{
  gsize l;

  for (l = k - 1; l < ncontrol; l++)
  {
    gdouble *a = pp + (l - (k - 1)) * k;
    gdouble B[NCM_SPLINE_BSPLINE_MAX_ORDER][NCM_SPLINE_BSPLINE_MAX_ORDER];
    gdouble deltal[NCM_SPLINE_BSPLINE_MAX_ORDER];
    gdouble deltar[NCM_SPLINE_BSPLINE_MAX_ORDER];
    gdouble d[NCM_SPLINE_BSPLINE_MAX_ORDER];
    gdouble fact = 1.0;
    gsize j, i, m;

    /*
     * De Boor's recursion of _ncm_bspline_basis() at the left knot, keeping every order:
     * B[q - 1][i], i < q, is the B-spline of order q of the control point l - (q - 1) + i.
     */
    B[0][0] = 1.0;

    for (j = 0; j + 1 < k; j++)
    {
      gdouble saved = 0.0;

      deltar[j] = t[l + j + 1] - t[l];
      deltal[j] = t[l] - t[l - j];

      for (i = 0; i <= j; i++)
      {
        const gdouble term = B[j][i] / (deltar[i] + deltal[j - i]);

        B[j + 1][i] = saved + deltar[i] * term;
        saved       = deltal[j - i] * term;
      }

      B[j + 1][j + 1] = saved;
    }

    /*
     * d holds the k - m control points of the m-th derivative on this span, a B-spline of
     * order k - m: d[i] is the one of index l - (k - 1) + m + i. Each step divides the
     * differences of the previous ones by the knot spans of the lower order. The derivative
     * at the left knot is the sum of d[i] times the B-splines of order k - m.
     */
    for (i = 0; i < k; i++)
      d[i] = c[l - (k - 1) + i];

    for (m = 0; m < k; m++)
    {
      const gsize order = k - m;
      gdouble sum       = 0.0;

      if (m > 0)
      {
        fact *= m;

        for (i = 0; i < order; i++)
        {
          const gsize ci = l - (k - 1) + m + i;

          d[i] = order * (d[i + 1] - d[i]) / (t[ci + order] - t[ci]);
        }
      }

      for (i = 0; i < order; i++)
        sum += B[order - 1][i] * d[i];

      a[m] = sum / fact;
    }
  }
}

/*
 * The lookup table of the spans: nb cells of equal width over [t[k - 1], t[ncontrol]], with
 * bucket[b] the span that holds the left end of cell b for b in [0, nb) and bucket[nb] the
 * last span. The span of a point of cell b is then in [bucket[b], bucket[b + 1]].
 */
static inline void
_ncm_bspline_pp_buckets (const gsize k, const gsize ncontrol, const gdouble *t, const gsize nb, guint *bucket)
{
  const gdouble width = (t[ncontrol] - t[k - 1]) / nb;
  gsize l             = k - 1;
  gsize b;

  for (b = 0; b < nb; b++)
  {
    const gdouble xb = t[k - 1] + b * width;

    while ((l + 1 < ncontrol) && (t[l + 1] <= xb))
      l++;

    bucket[b] = l;
  }

  bucket[nb] = ncontrol - 1;
}

/*
 * The span of x in [t[k - 1], t[ncontrol]], the one _ncm_bspline_find_span() returns: the
 * cell of x, inv_width being nb / (t[ncontrol] - t[k - 1]), bounds the span by two entries
 * of bucket, a bisection between them finds it, and the two loops correct a cell index that
 * rounding moved by one. A NaN is sent to the last cell.
 */
static inline gsize
_ncm_bspline_pp_find_span (const gsize k, const gsize ncontrol, const gdouble *t, const gsize nb, const guint *bucket, const gdouble inv_width, const gdouble x)
{
  const gdouble xb = (x - t[k - 1]) * inv_width;
  const gsize b    = (xb < nb) ? (gsize) xb : nb - 1;
  gsize lo         = bucket[b];
  gsize hi         = bucket[b + 1] + 1;

  while (hi - lo > 1)
  {
    const gsize mid = (lo + hi) / 2;

    if (x < t[mid])
      hi = mid;
    else
      lo = mid;
  }

  while ((lo > k - 1) && (x < t[lo]))
    lo--;

  while ((lo + 1 < ncontrol) && (x >= t[lo + 1]))
    lo++;

  return lo;
}

/* The polynomial with the k Taylor coefficients a at h by Horner's rule; always inlined */
static inline __attribute__ ((always_inline)) gdouble
_ncm_bspline_pp_horner (const gdouble *a, const gsize k, const gdouble h)
{
  gdouble res = a[k - 1];
  gsize m;

  for (m = k - 1; m-- > 0;)
    res = res * h + a[m];

  return res;
}

/* _ncm_bspline_pp_horner() with one copy of the recursion per order, the order a constant in each */
static inline gdouble
_ncm_bspline_pp_eval_span (const gdouble *a, const gsize k, const gdouble h)
{
  switch (k)
  {
    case 2:

      return _ncm_bspline_pp_horner (a, 2, h);

    case 3:

      return _ncm_bspline_pp_horner (a, 3, h);

    case 4:

      return _ncm_bspline_pp_horner (a, 4, h);

    case 5:

      return _ncm_bspline_pp_horner (a, 5, h);

    case 6:

      return _ncm_bspline_pp_horner (a, 6, h);

    case 7:

      return _ncm_bspline_pp_horner (a, 7, h);

    case 8:

      return _ncm_bspline_pp_horner (a, 8, h);

    case 9:

      return _ncm_bspline_pp_horner (a, 9, h);

    case 10:

      return _ncm_bspline_pp_horner (a, 10, h);

    default:

      return _ncm_bspline_pp_horner (a, k, h);
  }
}

/*
 * The value of the B-spline at x from its pp-form. Outside [t[k - 1], t[ncontrol]] it is the
 * Taylor expansion of the edge span about the end knot, as in _ncm_bspline_eval_outside(),
 * with the constant term replaced by the value the pp-form gives at that knot, so that the
 * value at the knot is the limit from outside.
 */
static inline gdouble
_ncm_bspline_pp_eval (const gsize k, const gsize ncontrol, const gdouble *t, const gdouble *c, const gdouble *pp, const gsize nb, const guint *bucket, const gdouble inv_width, const gdouble x)
{
  if (G_UNLIKELY ((x < t[k - 1]) || (x > t[ncontrol])))
  {
    const gboolean left = x < t[k - 1];
    gdouble a[NCM_SPLINE_BSPLINE_MAX_ORDER];
    const gdouble te = _ncm_bspline_taylor (k, ncontrol, t, c, left, a);

    a[0] = left ? pp[0] : _ncm_bspline_pp_eval_span (pp + (ncontrol - k) * k, k, te - t[ncontrol - 1]);

    return _ncm_bspline_taylor_eval (k, a, 0, x - te);
  }

  {
    const gsize l = _ncm_bspline_pp_find_span (k, ncontrol, t, nb, bucket, inv_width, x);

    return _ncm_bspline_pp_eval_span (pp + (l - (k - 1)) * k, k, x - t[l]);
  }
}

/* The derivative of order nderiv of the B-spline at x from its pp-form, as _ncm_bspline_eval_deriv() */
static inline gdouble
_ncm_bspline_pp_eval_deriv (const gsize k, const gsize ncontrol, const gdouble *t, const gdouble *c, const gdouble *pp, const gsize nb, const guint *bucket, const gdouble inv_width, const gsize nderiv, const gdouble x)
{
  if (nderiv >= k)
    return 0.0;

  if ((x < t[k - 1]) || (x > t[ncontrol]))
  {
    gdouble a[NCM_SPLINE_BSPLINE_MAX_ORDER];
    const gdouble te = _ncm_bspline_taylor (k, ncontrol, t, c, x < t[k - 1], a);

    return _ncm_bspline_taylor_eval (k, a, nderiv, x - te);
  }

  {
    const gsize l = _ncm_bspline_pp_find_span (k, ncontrol, t, nb, bucket, inv_width, x);

    return _ncm_bspline_taylor_eval (k, pp + (l - (k - 1)) * k, nderiv, x - t[l]);
  }
}

/*
 * Writes the ncontrol + k knots of the interpolating B-spline of order k >= 2 through the
 * strictly increasing samples x[0], x[xs], ..., x[(ncontrol - 1) xs] into t: x_0 and
 * x_{ncontrol - 1} with multiplicity k, and between them t[i + k] the mean of the k - 1
 * samples x_{i + 1}, ..., x_{i + k - 1}, i in [0, ncontrol - k), as gsl_bspline_init_interp()
 * places them. Each sample x_i then lies in [t[i], t[i + k]), the closed interval for the
 * last sample, so the collocation matrix is nonsingular (Schoenberg-Whitney condition).
 */
static inline void
_ncm_bspline_interp_knots (const gsize k, const gsize ncontrol, const gdouble *x, const gsize xs, gdouble *t)
{
  const gdouble x0 = x[0];
  const gdouble x1 = x[(ncontrol - 1) * xs];
  gsize i, j;

  for (i = 0; i < k; i++)
  {
    t[i]            = x0;
    t[ncontrol + i] = x1;
  }

  for (i = 0; i + k < ncontrol; i++)
  {
    gdouble sum = 0.0;

    for (j = 1; j < k; j++)
      sum += x[(i + j) * xs];

    t[i + k] = sum / (k - 1);
  }
}

/*
 * The leading dimension of the collocation matrix of order k in LAPACK band storage with
 * kl = ku = k - 1 sub- and superdiagonals: entry A(i, j), |i - j| <= k - 1, is ab[j ldab +
 * 2 (k - 1) + i - j]. The first k - 1 entries of each column are the fill-in space of
 * DGBTRF; _ncm_bspline_band_lu() does not use them.
 */
#define _NCM_BSPLINE_BAND_LDAB(k) (3 * ((k) - 1) + 1)

/*
 * Writes the collocation matrix A(i, j) = B_j(x_i) of the knots t at the samples x[i xs]
 * into ab, in the band storage of _NCM_BSPLINE_BAND_LDAB(k). The samples must be strictly
 * increasing and t placed by _ncm_bspline_interp_knots(): x_i in [t[i], t[i + k]) puts the
 * span l of row i in [i, i + k - 1], so the k nonzero columns l - k + 1 to l lie in the band.
 */
static inline void
_ncm_bspline_collocation (const gsize k, const gsize ncontrol, const gdouble *t, const gdouble *x, const gsize xs, gdouble *ab)
{
  const gsize p    = k - 1;
  const gsize ldab = _NCM_BSPLINE_BAND_LDAB (k);
  gsize i, m;

  memset (ab, 0, sizeof (gdouble) * ldab * ncontrol);

  for (i = 0; i < ncontrol; i++)
  {
    const gdouble xi = x[i * xs];
    const gsize l    = _ncm_bspline_find_span (k, ncontrol, t, xi);
    gdouble B[NCM_SPLINE_BSPLINE_MAX_ORDER];

    _ncm_bspline_basis (k, t, l, xi, B);

    for (m = 0; m < k; m++)
    {
      const gsize col = l - p + m;

      ab[col * ldab + 2 * p + i - col] = B[m];
    }
  }
}

/*
 * Factors in place the n x n matrix with p sub- and superdiagonals stored in ab as for
 * _NCM_BSPLINE_BAND_LDAB(p + 1), into A = L U without pivoting: the multipliers of L below
 * the diagonal, U on and above it. A B-spline collocation matrix that satisfies the
 * Schoenberg-Whitney condition is totally positive, and Gaussian elimination without
 * pivoting is stable for it (PPPACK SPLINT factors it with BANFAC, which does not pivot);
 * the function is meant for that matrix only. Returns 0, or j + 1 when the pivot of column
 * j is zero or not finite, with the factorization incomplete.
 */
static inline gsize
_ncm_bspline_band_lu (const gsize n, const gsize p, gdouble *ab)
{
  const gsize ldab = 3 * p + 1;
  gsize j, i, c;

#define _AB(r, s) ab[(s) * ldab + 2 * p + (r) - (s)]

  for (j = 0; j < n; j++)
  {
    const gsize last  = MIN (n - 1, j + p);
    const gdouble piv = _AB (j, j);

    if ((piv == 0.0) || !isfinite (piv))
      return j + 1;

    for (i = j + 1; i <= last; i++)
      _AB (i, j) /= piv;

    for (c = j + 1; c <= last; c++)
    {
      const gdouble u_jc = _AB (j, c);

      if (u_jc != 0.0)
        for (i = j + 1; i <= last; i++)
          _AB (i, c) -= _AB (i, j) * u_jc;
    }
  }

#undef _AB

  return 0;
}

/* Solves A y = b in place in b with the factors of _ncm_bspline_band_lu(). */
static inline void
_ncm_bspline_band_solve (const gsize n, const gsize p, const gdouble *ab, gdouble *b)
{
  const gsize ldab = 3 * p + 1;
  gsize j, i;

#define _AB(r, s) ab[(s) * ldab + 2 * p + (r) - (s)]

  for (j = 0; j < n; j++)
  {
    const gsize last = MIN (n - 1, j + p);

    for (i = j + 1; i <= last; i++)
      b[i] -= _AB (i, j) * b[j];
  }

  for (j = n; j-- > 0;)
  {
    const gsize first = (j > p) ? j - p : 0;

    b[j] /= _AB (j, j);

    for (i = first; i < j; i++)
      b[i] -= _AB (i, j) * b[j];
  }

#undef _AB
}

/*
 * Solves A y = b for two right-hand sides in one pass over the factors of
 * _ncm_bspline_band_lu(): b holds them interleaved, b[2 i] and b[2 i + 1] for row i, and is
 * overwritten by the two solutions.
 */
static inline void
_ncm_bspline_band_solve2 (const gsize n, const gsize p, const gdouble *ab, gdouble *b)
{
  const gsize ldab = 3 * p + 1;
  gsize j, i;

#define _AB(r, s) ab[(s) * ldab + 2 * p + (r) - (s)]

  for (j = 0; j < n; j++)
  {
    const gsize last  = MIN (n - 1, j + p);
    const gdouble b0j = b[2 * j];
    const gdouble b1j = b[2 * j + 1];

    for (i = j + 1; i <= last; i++)
    {
      const gdouble l_ij = _AB (i, j);

      b[2 * i]     -= l_ij * b0j;
      b[2 * i + 1] -= l_ij * b1j;
    }
  }

  for (j = n; j-- > 0;)
  {
    const gsize first  = (j > p) ? j - p : 0;
    const gdouble u_jj = _AB (j, j);
    const gdouble b0j  = b[2 * j] / u_jj;
    const gdouble b1j  = b[2 * j + 1] / u_jj;

    b[2 * j]     = b0j;
    b[2 * j + 1] = b1j;

    for (i = first; i < j; i++)
    {
      const gdouble u_ij = _AB (i, j);

      b[2 * i]     -= u_ij * b0j;
      b[2 * i + 1] -= u_ij * b1j;
    }
  }

#undef _AB
}

G_END_DECLS

#endif /* _NCM_BSPLINE_PRIVATE_H_ */

