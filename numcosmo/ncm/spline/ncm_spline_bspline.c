/***************************************************************************
 *            ncm_spline_bspline.c
 *
 *  Wed Aug 20 10:00:00 2026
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

/**
 * NcmSplineBSpline:
 *
 * Interpolating B-spline of order 2 to %NCM_SPLINE_BSPLINE_MAX_ORDER.
 *
 * Interpolates the values at the knots of #NcmSpline with one control point per knot. The
 * B-spline knots are the first and last samples, each repeated order times, and between
 * them the means of order - 1 consecutive samples. The control points solve the banded
 * collocation system, so preparation costs $O(n)$ in time and memory. Preparation aborts
 * when the samples are not strictly increasing. Outside the knots, the value, the
 * derivatives and the integral extrapolate the edge polynomial.
 *
 * The extrapolation multiplies errors of the samples. On uniform samples that change by
 * $\pm\delta$ alternately, the value $10$ sample spacings beyond an end knot changes by
 * about $10^5\,\delta$ at order $6$ and $10^8\,\delta$ at order $10$; the factor grows with
 * the order and with the distance.
 *
 * Inside the knots the interpolation also multiplies errors of the samples, by a factor
 * that grows with the order and with the ratio of adjacent sample spacings. On uniform
 * samples the condition number of the collocation matrix is about $5$, $20$ and $90$ at
 * orders $4$, $6$ and $8$. On $200$ samples in geometric progression it stays below
 * $10^3$ up to a spacing ratio of $1.2$ at order $6$ and of $1.08$ at order $8$, and
 * grows exponentially with the number of samples from ratios of $1.3$ and $1.12$; at
 * order $4$ it is below $10^2$ at a ratio of $1.66$. Preparation computes the condition
 * number, ncm_spline_bspline_get_cond(), and a bound on the error of the spline that
 * comes from the rounding of the samples, ncm_spline_bspline_get_rounding_bound(), and
 * aborts when the bound exceeds %NCM_SPLINE_BSPLINE_ROUNDING_BOUND_MAX; a lower order
 * or samples with more uniform spacing lower both.
 *
 * A cubic spline is $C^2$ and its interpolation error stays well above machine precision
 * at any sample density; higher orders reach it. Maximum error at the interval midpoints
 * for a Gaussian of mean $1200$ and standard deviation $300$ sampled uniformly on
 * $[0, 2400]$:
 *
 * |samples|degree 3 |degree 5 |degree 7 |degree 9 |
 * |------:|--------:|--------:|--------:|--------:|
 * |    100|  3.4e-07|  1.2e-09|  2.8e-11|  5.2e-13|
 * |    500|  5.2e-10|  6.6e-14|  6.7e-16|  6.7e-16|
 * |   2000|  2.0e-12|  4.4e-16|  4.4e-16|  4.4e-16|
 *
 * With #NcmSplineBSpline:pp-form, preparation also stores the polynomial of each interval
 * between B-spline knots, its Taylor coefficients about the left knot, and a lookup table
 * of the intervals with two cells of equal width per interval. The value and the
 * derivatives inside the knots are then read from the polynomial of the interval by
 * Horner's rule, without de Boor's recursion, which has order (order - 1) / 2 divisions, and
 * the interval is found from the cell of the point. The stored polynomials are those of
 * the same spline, so the two reads differ by rounding only. The derivative of the highest
 * order is constant on each interval: the pp-form returns one number there, while the
 * recursion carries a rounding that depends on the point. The storage grows by order
 * doubles and two integers per interval, and preparation by one pass of de Boor's recursion
 * and one table of differences of the control points per interval. The integral and the
 * reads outside the knots are not changed.
 *
 * On a prepared spline, the value, the derivatives and the integral may be computed
 * concurrently: they use stack scratch and read only state fixed by preparation. Preparing
 * concurrently with any evaluation is not supported, as for every #NcmSpline.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "ncm/spline/ncm_spline_bspline.h"
#include "ncm/spline/ncm_bspline_private.h"
#include "ncm/core/ncm_cfg.h"
#include "ncm/integration/ncm_integrate.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <float.h>
#include <math.h>
#include <string.h>
#endif /* NUMCOSMO_GIR_SCAN */

struct _NcmSplineBSpline
{
  /*< private >*/
  NcmSpline parent_instance;
  GArray *knots;       /* alloc_len + order B-spline knots */
  GArray *c;           /* alloc_len control points */
  GArray *band;        /* collocation matrix, NULL after ncm_spline_bspline_release_workspace() */
  GArray *work;        /* 2 alloc_len right-hand sides of the stability solves, released with band */
  GArray *pp;          /* pp-form: order coefficients for each of the alloc_len - order + 1 spans */
  GArray *buckets;     /* pp-form: guint, the lookup table of the spans, two cells per span plus one */
  gdouble inv_width;   /* pp-form: number of cells over the width of the range */
  gboolean pp_form;    /* requested with the property, used by the next prepare */
  gboolean pp_ready;   /* the pp-form of the present fit is built */
  const gdouble *gl_x; /* Gauss-Legendre rule of (order + 1) / 2 points, set with the order */
  const gdouble *gl_w;
  guint order;
  gsize alloc_len; /* number of control points the arrays hold */
  gdouble reltol;  /* > 0 selects the order automatically */
  gdouble abstol;
  gdouble achieved_err;   /* estimated interpolation error of the chosen order */
  gdouble cond;           /* infinity-norm condition number of the collocation matrix */
  gdouble rounding_bound; /* bound on the error from the rounding of the samples, over max |y| */
  gchar *inst_name;
  GMutex lock; /* guards inst_name */
};

G_DEFINE_TYPE (NcmSplineBSpline, ncm_spline_bspline, NCM_TYPE_SPLINE)

enum
{
  PROP_0,
  PROP_ORDER,
  PROP_RELTOL,
  PROP_ABSTOL,
  PROP_PP_FORM,
};

static void
ncm_spline_bspline_init (NcmSplineBSpline *sbs)
{
  sbs->knots          = NULL;
  sbs->c              = NULL;
  sbs->band           = NULL;
  sbs->work           = NULL;
  sbs->pp             = NULL;
  sbs->buckets        = NULL;
  sbs->inv_width      = 0.0;
  sbs->pp_form        = FALSE;
  sbs->pp_ready       = FALSE;
  sbs->gl_x           = NULL;
  sbs->gl_w           = NULL;
  sbs->order          = 0;
  sbs->alloc_len      = 0;
  sbs->reltol         = 0.0;
  sbs->abstol         = 0.0;
  sbs->achieved_err   = 0.0;
  sbs->cond           = 0.0;
  sbs->rounding_bound = 0.0;
  sbs->inst_name      = NULL;

  g_mutex_init (&sbs->lock);
}

static void
_ncm_spline_bspline_free_workspace (NcmSplineBSpline *sbs)
{
  g_clear_pointer (&sbs->knots, g_array_unref);
  g_clear_pointer (&sbs->c, g_array_unref);
  g_clear_pointer (&sbs->band, g_array_unref);
  g_clear_pointer (&sbs->work, g_array_unref);
  g_clear_pointer (&sbs->pp, g_array_unref);
  g_clear_pointer (&sbs->buckets, g_array_unref);
  sbs->alloc_len = 0;
  sbs->pp_ready  = FALSE;
}

static void
_ncm_spline_bspline_finalize (GObject *object)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE (object);

  _ncm_spline_bspline_free_workspace (sbs);
  g_clear_pointer (&sbs->inst_name, g_free);
  g_mutex_clear (&sbs->lock);

  /* Chain up: end */
  G_OBJECT_CLASS (ncm_spline_bspline_parent_class)->finalize (object);
}

static void
_ncm_spline_bspline_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE (object);

  g_return_if_fail (NCM_IS_SPLINE_BSPLINE (object));

  switch (prop_id)
  {
    case PROP_ORDER:
      ncm_spline_bspline_set_order (sbs, g_value_get_uint (value));
      break;
    case PROP_RELTOL:
      sbs->reltol = g_value_get_double (value);
      break;
    case PROP_ABSTOL:
      sbs->abstol = g_value_get_double (value);
      break;
    case PROP_PP_FORM:
      ncm_spline_bspline_set_pp_form (sbs, g_value_get_boolean (value));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_ncm_spline_bspline_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE (object);

  g_return_if_fail (NCM_IS_SPLINE_BSPLINE (object));

  switch (prop_id)
  {
    case PROP_ORDER:
      g_value_set_uint (value, sbs->order);
      break;
    case PROP_RELTOL:
      g_value_set_double (value, sbs->reltol);
      break;
    case PROP_ABSTOL:
      g_value_set_double (value, sbs->abstol);
      break;
    case PROP_PP_FORM:
      g_value_set_boolean (value, sbs->pp_form);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static const gchar *_ncm_spline_bspline_name (NcmSpline *s);
static void _ncm_spline_bspline_reset (NcmSpline *s);
static void _ncm_spline_bspline_prepare (NcmSpline *s);
static gsize _ncm_spline_bspline_min_size (const NcmSpline *s);
static gdouble _ncm_spline_bspline_eval (const NcmSpline *s, const gdouble x);
static gdouble _ncm_spline_bspline_deriv (const NcmSpline *s, const gdouble x);
static gdouble _ncm_spline_bspline_deriv2 (const NcmSpline *s, const gdouble x);
static gdouble _ncm_spline_bspline_deriv_nmax (const NcmSpline *s, const gdouble x);
static gdouble _ncm_spline_bspline_integ (const NcmSpline *s, const gdouble x0, const gdouble x1);
static NcmSpline *_ncm_spline_bspline_copy_empty (const NcmSpline *s);

static void
ncm_spline_bspline_class_init (NcmSplineBSplineClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);
  NcmSplineClass *s_class    = NCM_SPLINE_CLASS (klass);

  object_class->set_property = &_ncm_spline_bspline_set_property;
  object_class->get_property = &_ncm_spline_bspline_get_property;
  object_class->finalize     = &_ncm_spline_bspline_finalize;

  /**
   * NcmSplineBSpline:order:
   *
   * The B-spline order, the polynomial degree plus one.
   */
  g_object_class_install_property (object_class,
                                   PROP_ORDER,
                                   g_param_spec_uint ("order",
                                                      NULL,
                                                      "B-spline order (degree + 1)",
                                                      2, NCM_SPLINE_BSPLINE_MAX_ORDER,
                                                      NCM_SPLINE_BSPLINE_DEFAULT_ORDER,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmSplineBSpline:reltol:
   *
   * The relative interpolation error requested, or zero to use #NcmSplineBSpline:order.
   *
   * When positive, preparation sets #NcmSplineBSpline:order to the lowest even order from
   * $4$ whose estimated error is at most $\max(\mathrm{reltol}\,(y_\mathrm{max} -
   * y_\mathrm{min}), \mathrm{abstol})$, and aborts if none is. The error of order $m$
   * is estimated as the largest difference from order $m + 2$ at the interval midpoints,
   * so the highest order selected is %NCM_SPLINE_BSPLINE_MAX_ORDER minus $2$. Preparation
   * also aborts when the bound of ncm_spline_bspline_get_rounding_bound() for the selected
   * order, times the largest $|y|$, exceeds the same tolerance: the samples then do not
   * carry the precision requested.
   */
  g_object_class_install_property (object_class,
                                   PROP_RELTOL,
                                   g_param_spec_double ("reltol",
                                                        NULL,
                                                        "Requested relative interpolation error, 0 to select the order manually",
                                                        0.0, G_MAXDOUBLE, 0.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmSplineBSpline:abstol:
   *
   * The absolute interpolation error requested, see #NcmSplineBSpline:reltol; unused
   * when #NcmSplineBSpline:reltol is zero.
   */
  g_object_class_install_property (object_class,
                                   PROP_ABSTOL,
                                   g_param_spec_double ("abstol",
                                                        NULL,
                                                        "Absolute floor for the automatic order selection",
                                                        0.0, G_MAXDOUBLE, 0.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmSplineBSpline:pp-form:
   *
   * Whether preparation also builds the pp-form of the spline, the polynomial of each
   * interval between B-spline knots, which the value and the derivatives are then read
   * from. A change takes effect at the next preparation.
   */
  g_object_class_install_property (object_class,
                                   PROP_PP_FORM,
                                   g_param_spec_boolean ("pp-form",
                                                         NULL,
                                                         "Whether to build and read the pp-form",
                                                         FALSE,
                                                         G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  s_class->name         = &_ncm_spline_bspline_name;
  s_class->reset        = &_ncm_spline_bspline_reset;
  s_class->prepare      = &_ncm_spline_bspline_prepare;
  s_class->prepare_base = NULL;
  s_class->min_size     = &_ncm_spline_bspline_min_size;
  s_class->eval         = &_ncm_spline_bspline_eval;
  s_class->deriv        = &_ncm_spline_bspline_deriv;
  s_class->deriv2       = &_ncm_spline_bspline_deriv2;
  s_class->deriv_nmax   = &_ncm_spline_bspline_deriv_nmax;
  s_class->integ        = &_ncm_spline_bspline_integ;
  s_class->copy_empty   = &_ncm_spline_bspline_copy_empty;
}

static const gchar *
_ncm_spline_bspline_name (NcmSpline *s)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE (s);

  g_mutex_lock (&sbs->lock);

  if (sbs->inst_name == NULL)
    sbs->inst_name = g_strdup_printf ("NcmSplineBSpline[order %u]", sbs->order);

  g_mutex_unlock (&sbs->lock);

  return sbs->inst_name;
}

/*
 * Sizes the knots and the control points for the length of the spline. The arrays are
 * created once and resized afterwards, so a change of length reuses their memory; a change
 * of order frees them, see ncm_spline_bspline_set_order().
 */
static void
_ncm_spline_bspline_reset (NcmSpline *s)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE (s);
  const gsize s_len     = ncm_spline_get_len (s);

  if (sbs->knots == NULL)
  {
    sbs->knots = g_array_new (FALSE, FALSE, sizeof (gdouble));
    sbs->c     = g_array_new (FALSE, FALSE, sizeof (gdouble));
  }

  /* One control point per sample: the fit is an interpolation, not a smoothing. */
  g_array_set_size (sbs->knots, s_len + sbs->order);
  g_array_set_size (sbs->c, s_len);

  sbs->alloc_len = s_len;
  sbs->pp_ready  = FALSE;
}

/*
 * Fits the interpolating B-spline of @order through the @n samples (x[i xs], y[i ys]):
 * writes its knots into @t, its collocation matrix and LU factors into @ab and its control
 * points into @c. Aborts when the samples are not strictly increasing or the factorization
 * fails.
 *
 * It also measures the stability of the fit with two more right-hand sides solved in one
 * pass over the same factors, in @work, of 2 @n elements. The collocation matrix A is totally
 * positive, so the entries of its inverse have the signs (-1)^(i + j) and the solution of
 * A v = z with z_j = (-1)^j w_j, w_j >= 0, has |v_i| = sum_j |(A^-1)_ij| w_j. With w_j = 1
 * the largest |v_i| is the infinity norm of A^-1; the rows of A sum to one, so it is the
 * condition number of A, written into @cond. With w_j = |y_j| the samples rounded at
 * DBL_EPSILON |y_j| change the control points by at most DBL_EPSILON |v_i|, and the spline
 * by at most DBL_EPSILON max_i |v_i|, since the basis functions are non-negative and sum
 * to one; that bound divided by the largest |y_j| is written into @rounding_bound, zero
 * when every sample is zero.
 */
static void
_ncm_spline_bspline_fit (const gsize n, const gdouble *x, const gsize xs, const gdouble *y, const gsize ys,
                         const guint order, gdouble *t, gdouble *ab, gdouble *c, gdouble *work,
                         gdouble *cond, gdouble *rounding_bound)
{
  gdouble c_max     = 0.0;
  gdouble v_max     = 0.0;
  gdouble y_abs_max = 0.0;
  gsize info, i;

  /* Also rejects NaN */
  for (i = 0; i + 1 < n; i++)
    if (!(x[i * xs] < x[(i + 1) * xs]))
      g_error ("_ncm_spline_bspline_fit: the %u samples are not strictly increasing: "
               "x[%u] = %.17g, x[%u] = %.17g.", (guint) n, (guint) i, x[i * xs], (guint) (i + 1), x[(i + 1) * xs]);

  _ncm_bspline_interp_knots (order, n, x, xs, t);
  _ncm_bspline_collocation (order, n, t, x, xs, ab);

  info = _ncm_bspline_band_lu (n, order - 1, ab);

  if (info != 0)
    g_error ("_ncm_spline_bspline_fit: order %u interpolation of %u samples has pivot %u "
             "zero or not finite.", order, (guint) n, (guint) (info - 1));

  for (i = 0; i < n; i++)
    c[i] = y[i * ys];

  _ncm_bspline_band_solve (n, order - 1, ab, c);

  /* The two right-hand sides, interleaved: (-1)^i and (-1)^i |y_i| */
  for (i = 0; i < n; i++)
  {
    const gdouble y_abs = fabs (y[i * ys]);

    work[2 * i]     = (i % 2 == 0) ? 1.0 : -1.0;
    work[2 * i + 1] = (i % 2 == 0) ? y_abs : -y_abs;
    y_abs_max       = MAX (y_abs_max, y_abs);
  }

  _ncm_bspline_band_solve2 (n, order - 1, ab, work);

  for (i = 0; i < n; i++)
  {
    c_max = MAX (c_max, fabs (work[2 * i]));
    v_max = MAX (v_max, fabs (work[2 * i + 1]));
  }

  *cond           = c_max;
  *rounding_bound = (y_abs_max > 0.0) ? DBL_EPSILON * v_max / y_abs_max : 0.0;
}

/*
 * Aborts when the bound on the error of the spline that comes from the rounding of the
 * samples, relative to the largest |y|, exceeds NCM_SPLINE_BSPLINE_ROUNDING_BOUND_MAX.
 */
static void
_ncm_spline_bspline_check_rounding_bound (const guint order, const gsize n, const gdouble cond, const gdouble rounding_bound)
{
  if (rounding_bound > NCM_SPLINE_BSPLINE_ROUNDING_BOUND_MAX)
    g_error ("_ncm_spline_bspline_check_rounding_bound: the order %u interpolation of %u samples "
             "multiplies their rounding beyond use: the bound on the error of the spline, relative "
             "to the largest sample, is %.3e, above %.3e, and the condition number of the "
             "collocation matrix is %.3e. Lower the order or use samples with more uniform spacing.",
             order, (guint) n, rounding_bound, NCM_SPLINE_BSPLINE_ROUNDING_BOUND_MAX, cond);
}

/*
 * Largest difference at the interval midpoints between the fit of @order, (t_lo, c_lo), and
 * the fit of @order + 2, (t_hi, c_hi), of the same @n samples.
 */
static gdouble
_ncm_spline_bspline_midpoint_diff (const gsize n, const gdouble *x, const gsize xs, const guint order,
                                   const gdouble *t_lo, const gdouble *c_lo, const gdouble *t_hi, const gdouble *c_hi)
{
  gdouble worst = 0.0;
  gsize i;

  for (i = 0; i + 1 < n; i++)
  {
    const gdouble xm   = 0.5 * (x[i * xs] + x[(i + 1) * xs]);
    const gdouble v_lo = _ncm_bspline_eval (order, n, t_lo, c_lo, xm);
    const gdouble v_hi = _ncm_bspline_eval (order + 2, n, t_hi, c_hi, xm);

    worst = MAX (worst, fabs (v_lo - v_hi));
  }

  return worst;
}

/*
 * Sets the lowest even order meeting the tolerance, see #NcmSplineBSpline:reltol, and
 * writes the knots and the control points of its fit into @s; aborts when none does. Each
 * order is fitted once: the fit of order + 2, which gives the error estimate of order, is
 * the candidate of the next step, and the fit of the selected order is the one copied into
 * @s. The six buffers are temporaries of one selection, sized for the largest order.
 *
 * The rounding bound is checked for the selected order only. A reference fit of order + 2
 * that is unstable gives a large estimate for order, which is then not selected.
 */
static void
_ncm_spline_bspline_select_order (NcmSpline *s, const gsize n, const gdouble *x, const gsize xs, const gdouble *y, const gsize ys)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE (s);
  gdouble *t_lo         = g_new (gdouble, n + NCM_SPLINE_BSPLINE_MAX_ORDER);
  gdouble *t_hi         = g_new (gdouble, n + NCM_SPLINE_BSPLINE_MAX_ORDER);
  gdouble *c_lo         = g_new (gdouble, n);
  gdouble *c_hi         = g_new (gdouble, n);
  gdouble *ab           = g_new (gdouble, n * _NCM_BSPLINE_BAND_LDAB (NCM_SPLINE_BSPLINE_MAX_ORDER));
  gdouble *work         = g_new (gdouble, 2 * n);
  gdouble y_min         = y[0];
  gdouble y_max         = y[0];
  gdouble best_err      = INFINITY;
  guint best_order      = 0;
  gboolean selected     = FALSE;
  gdouble cond_lo       = 0.0;
  gdouble cond_hi       = 0.0;
  gdouble rb_lo         = 0.0;
  gdouble rb_hi         = 0.0;
  gdouble tol;
  guint order;
  gsize i;

  for (i = 1; i < n; i++)
  {
    y_min = MIN (y_min, y[i * ys]);
    y_max = MAX (y_max, y[i * ys]);
  }

  tol = MAX (sbs->reltol * fabs (y_max - y_min), sbs->abstol);

  /* The first candidate; the loop tries it only when n >= 6 */
  if (n >= 6)
    _ncm_spline_bspline_fit (n, x, xs, y, ys, 4, t_lo, ab, c_lo, work, &cond_lo, &rb_lo);

  /* The estimate of order needs the fit of order + 2, at most the maximum order */
  for (order = 4; order + 2 <= NCM_SPLINE_BSPLINE_MAX_ORDER; order += 2)
  {
    gdouble err;

    if (order + 2 > n)
      break;

    _ncm_spline_bspline_fit (n, x, xs, y, ys, order + 2, t_hi, ab, c_hi, work, &cond_hi, &rb_hi);
    err = _ncm_spline_bspline_midpoint_diff (n, x, xs, order, t_lo, c_lo, t_hi, c_hi);

    if (err < best_err)
    {
      best_err   = err;
      best_order = order;
    }

    if (err <= tol)
    {
      ncm_spline_bspline_set_order (sbs, order);
      _ncm_spline_bspline_reset (s);

      memcpy (sbs->knots->data, t_lo, sizeof (gdouble) * (n + order));
      memcpy (sbs->c->data, c_lo, sizeof (gdouble) * n);

      sbs->achieved_err   = err;
      sbs->cond           = cond_lo;
      sbs->rounding_bound = rb_lo;
      selected            = TRUE;

      break;
    }

    /* The fit of order + 2 is the candidate of the next step */
    {
      gdouble *t_tmp = t_lo;
      gdouble *c_tmp = c_lo;

      t_lo    = t_hi;
      c_lo    = c_hi;
      t_hi    = t_tmp;
      c_hi    = c_tmp;
      cond_lo = cond_hi;
      rb_lo   = rb_hi;
    }
  }

  g_free (t_lo);
  g_free (t_hi);
  g_free (c_lo);
  g_free (c_hi);
  g_free (ab);
  g_free (work);

  if (!selected)
    g_error ("_ncm_spline_bspline_select_order: %u samples cannot support a requested "
             "interpolation error of %.6e; the best supported order (%u) reaches only "
             "%.6e. Supply more samples, or relax reltol/abstol.",
             (guint) n, tol, best_order, best_err);

  _ncm_spline_bspline_check_rounding_bound (sbs->order, n, sbs->cond, sbs->rounding_bound);

  {
    const gdouble rounding_abs = sbs->rounding_bound * MAX (fabs (y_min), fabs (y_max));

    if (rounding_abs > tol)
      g_error ("_ncm_spline_bspline_select_order: the requested interpolation error of %.6e is "
               "below the bound %.6e on the error that the rounding of the %u samples gives at "
               "the selected order %u (condition number %.3e). Relax reltol/abstol.",
               tol, rounding_abs, (guint) n, sbs->order, sbs->cond);
  }
}

/*
 * Builds the pp-form of the fit in the knots and control points when
 * NcmSplineBSpline:pp-form is set: the coefficients of the spans and the lookup table, two
 * cells per span. Otherwise marks it as not built, and the reads use de Boor's recursion.
 */
static void
_ncm_spline_bspline_prepare_pp (NcmSplineBSpline *sbs)
{
  sbs->pp_ready = FALSE;

  if (!sbs->pp_form)
    return;

  {
    const gsize k      = sbs->order;
    const gsize n      = sbs->alloc_len;
    const gsize n_span = n - k + 1;
    const gsize nb     = 2 * n_span;
    const gdouble *t   = (const gdouble *) sbs->knots->data;

    if (sbs->pp == NULL)
    {
      sbs->pp      = g_array_new (FALSE, FALSE, sizeof (gdouble));
      sbs->buckets = g_array_new (FALSE, FALSE, sizeof (guint));
    }

    g_array_set_size (sbs->pp, n_span * k);
    g_array_set_size (sbs->buckets, nb + 1);

    _ncm_bspline_pp_coeffs (k, n, t, (const gdouble *) sbs->c->data, (gdouble *) sbs->pp->data);
    _ncm_bspline_pp_buckets (k, n, t, nb, (guint *) sbs->buckets->data);

    sbs->inv_width = nb / (t[n] - t[k - 1]);
    sbs->pp_ready  = TRUE;
  }
}

static void
_ncm_spline_bspline_prepare (NcmSpline *s)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE (s);
  NcmVector *s_xv       = ncm_spline_peek_xv (s);
  NcmVector *s_yv       = ncm_spline_peek_yv (s);
  const gsize s_len     = ncm_spline_get_len (s);
  const gdouble *x      = ncm_vector_const_data (s_xv);
  const gdouble *y      = ncm_vector_const_data (s_yv);
  const gsize xs        = ncm_vector_stride (s_xv);
  const gsize ys        = ncm_vector_stride (s_yv);

  /* The selection leaves the fit of the selected order in the knots and control points */
  if (sbs->reltol > 0.0)
  {
    _ncm_spline_bspline_select_order (s, s_len, x, xs, y, ys);
    _ncm_spline_bspline_prepare_pp (sbs);

    return;
  }

  /* ncm_spline_prepare() does not call reset(), and a change of order frees the arrays */
  if ((sbs->knots == NULL) || (sbs->alloc_len != s_len))
    _ncm_spline_bspline_reset (s);

  /* Released by ncm_spline_bspline_release_workspace() */
  if (sbs->band == NULL)
    sbs->band = g_array_new (FALSE, FALSE, sizeof (gdouble));

  if (sbs->work == NULL)
    sbs->work = g_array_new (FALSE, FALSE, sizeof (gdouble));

  g_array_set_size (sbs->band, s_len * _NCM_BSPLINE_BAND_LDAB (sbs->order));
  g_array_set_size (sbs->work, 2 * s_len);

  _ncm_spline_bspline_fit (s_len, x, xs, y, ys, sbs->order,
                           (gdouble *) sbs->knots->data, (gdouble *) sbs->band->data, (gdouble *) sbs->c->data,
                           (gdouble *) sbs->work->data, &sbs->cond, &sbs->rounding_bound);
  _ncm_spline_bspline_check_rounding_bound (sbs->order, s_len, sbs->cond, sbs->rounding_bound);
  _ncm_spline_bspline_prepare_pp (sbs);
}

static gsize
_ncm_spline_bspline_min_size (const NcmSpline *s)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE ((NcmSpline *) s);

  return sbs->order;
}

static gdouble
_ncm_spline_bspline_eval (const NcmSpline *s, const gdouble x)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE ((NcmSpline *) s);

  if (sbs->pp_ready)
    return _ncm_bspline_pp_eval (sbs->order, sbs->alloc_len, (const gdouble *) sbs->knots->data, (const gdouble *) sbs->c->data,
                                 (const gdouble *) sbs->pp->data, sbs->buckets->len - 1, (const guint *) sbs->buckets->data, sbs->inv_width, x);

  return _ncm_bspline_eval (sbs->order, sbs->alloc_len, (const gdouble *) sbs->knots->data, (const gdouble *) sbs->c->data, x);
}

static gdouble
_ncm_spline_bspline_deriv (const NcmSpline *s, const gdouble x)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE ((NcmSpline *) s);

  if (sbs->pp_ready)
    return _ncm_bspline_pp_eval_deriv (sbs->order, sbs->alloc_len, (const gdouble *) sbs->knots->data, (const gdouble *) sbs->c->data,
                                       (const gdouble *) sbs->pp->data, sbs->buckets->len - 1, (const guint *) sbs->buckets->data, sbs->inv_width, 1, x);

  return _ncm_bspline_eval_deriv (sbs->order, sbs->alloc_len, (const gdouble *) sbs->knots->data, (const gdouble *) sbs->c->data, 1, x);
}

static gdouble
_ncm_spline_bspline_deriv2 (const NcmSpline *s, const gdouble x)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE ((NcmSpline *) s);

  if (sbs->pp_ready)
    return _ncm_bspline_pp_eval_deriv (sbs->order, sbs->alloc_len, (const gdouble *) sbs->knots->data, (const gdouble *) sbs->c->data,
                                       (const gdouble *) sbs->pp->data, sbs->buckets->len - 1, (const guint *) sbs->buckets->data, sbs->inv_width, 2, x);

  return _ncm_bspline_eval_deriv (sbs->order, sbs->alloc_len, (const gdouble *) sbs->knots->data, (const gdouble *) sbs->c->data, 2, x);
}

/* The derivative of order equal to the degree */
static gdouble
_ncm_spline_bspline_deriv_nmax (const NcmSpline *s, const gdouble x)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE ((NcmSpline *) s);

  if (sbs->pp_ready)
    return _ncm_bspline_pp_eval_deriv (sbs->order, sbs->alloc_len, (const gdouble *) sbs->knots->data, (const gdouble *) sbs->c->data,
                                       (const gdouble *) sbs->pp->data, sbs->buckets->len - 1, (const guint *) sbs->buckets->data, sbs->inv_width, sbs->order - 1, x);

  return _ncm_bspline_eval_deriv (sbs->order, sbs->alloc_len, (const gdouble *) sbs->knots->data, (const gdouble *) sbs->c->data, sbs->order - 1, x);
}

/*
 * Integral over [a, b] in span l, t[l] <= a <= b <= t[l + 1]: Gauss-Legendre with
 * (order + 1) / 2 points is exact for its degree, order - 1. The rule is the one
 * ncm_spline_bspline_set_order() stored, so no call here takes the lock of
 * ncm_integral_gauss_legendre_rule().
 */
static gdouble
_ncm_spline_bspline_integ_span (NcmSplineBSpline *sbs, const gsize l, const gdouble a, const gdouble b)
{
  const guint k      = sbs->order;
  const guint n_gl   = (k + 1) / 2;
  const gdouble *t   = (const gdouble *) sbs->knots->data;
  const gdouble *c   = (const gdouble *) sbs->c->data;
  const gdouble half = 0.5 * (b - a);
  const gdouble mid  = 0.5 * (a + b);
  gdouble res        = 0.0;
  guint i, m;

  for (i = 0; i < n_gl; i++)
  {
    gdouble B[NCM_SPLINE_BSPLINE_MAX_ORDER];
    gdouble v = 0.0;

    _ncm_bspline_basis (k, t, l, mid + half * sbs->gl_x[i], B);

    for (m = 0; m < k; m++)
      v += B[m] * c[l - (k - 1) + m];

    res += sbs->gl_w[i] * v;
  }

  return half * res;
}

/*
 * Integral over [a, b], a <= b, of the edge polynomial on the @left or right side, outside
 * the knots: the integral of its Taylor expansion about the end knot te,
 * sum_m a_m ((b - te)^(m + 1) - (a - te)^(m + 1)) / (m + 1).
 */
static gdouble
_ncm_spline_bspline_integ_extrap (NcmSplineBSpline *sbs, const gboolean left, const gdouble a, const gdouble b)
{
  const gsize k = sbs->order;
  gdouble coef[NCM_SPLINE_BSPLINE_MAX_ORDER];
  const gdouble te  = _ncm_bspline_taylor (k, sbs->alloc_len, (const gdouble *) sbs->knots->data, (const gdouble *) sbs->c->data, left, coef);
  const gdouble h_a = a - te;
  const gdouble h_b = b - te;
  gdouble F_a       = 0.0;
  gdouble F_b       = 0.0;
  gsize m;

  /* Horner for the antiderivative that vanishes at te */
  for (m = k; m-- > 0;)
  {
    F_a = (F_a + coef[m] / (m + 1.0)) * h_a;
    F_b = (F_b + coef[m] / (m + 1.0)) * h_b;
  }

  return F_b - F_a;
}

/*
 * The parts of [x0, x1], x0 <= x1, below t[k - 1] and above t[n] are integrated from the
 * Taylor expansions about the end knots, consistently with the extrapolation of _eval; the
 * part inside the knots is the sum of the span integrals.
 */
static gdouble
_ncm_spline_bspline_integ (const NcmSpline *s, const gdouble x0, const gdouble x1)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE ((NcmSpline *) s);
  const gsize k         = sbs->order;
  const gsize n         = sbs->alloc_len;
  const gdouble *t      = (const gdouble *) sbs->knots->data;
  const gdouble t_lo    = t[k - 1];
  const gdouble t_hi    = t[n];
  const gdouble lo      = MAX (x0, t_lo);
  const gdouble hi      = MIN (x1, t_hi);
  gdouble res           = 0.0;

  if (x0 < t_lo)
    res += _ncm_spline_bspline_integ_extrap (sbs, TRUE, x0, MIN (x1, t_lo));

  if (x1 > t_hi)
    res += _ncm_spline_bspline_integ_extrap (sbs, FALSE, MAX (x0, t_hi), x1);

  if (lo < hi)
  {
    const gsize l0 = _ncm_bspline_find_span (k, n, t, lo);
    const gsize l1 = _ncm_bspline_find_span (k, n, t, hi);
    gsize l;

    for (l = l0; l <= l1; l++)
    {
      const gdouble a = (l == l0) ? lo : t[l];
      const gdouble b = (l == l1) ? hi : t[l + 1];

      if (b > a)
        res += _ncm_spline_bspline_integ_span (sbs, l, a, b);
    }
  }

  return res;
}

static NcmSpline *
_ncm_spline_bspline_copy_empty (const NcmSpline *s)
{
  NcmSplineBSpline *sbs = NCM_SPLINE_BSPLINE ((NcmSpline *) s);

  return NCM_SPLINE (g_object_new (NCM_TYPE_SPLINE_BSPLINE,
                                   "order", sbs->order,
                                   "reltol", sbs->reltol,
                                   "abstol", sbs->abstol,
                                   "pp-form", sbs->pp_form,
                                   NULL));
}

/**
 * ncm_spline_bspline_new:
 * @order: the B-spline order
 *
 * Creates an empty interpolating B-spline of order @order.
 *
 * Returns: (transfer full): a new #NcmSplineBSpline.
 */
NcmSplineBSpline *
ncm_spline_bspline_new (guint order)
{
  return g_object_new (NCM_TYPE_SPLINE_BSPLINE,
                       "order", order,
                       NULL);
}

/**
 * ncm_spline_bspline_new_full:
 * @order: the B-spline order
 * @xv: the knots
 * @yv: the values at @xv
 * @init: whether to prepare the spline
 *
 * Creates an interpolating B-spline of order @order over (@xv, @yv).
 *
 * Returns: (transfer full): a new #NcmSplineBSpline.
 */
NcmSplineBSpline *
ncm_spline_bspline_new_full (guint order, NcmVector *xv, NcmVector *yv, gboolean init)
{
  NcmSplineBSpline *sbs = ncm_spline_bspline_new (order);

  ncm_spline_set (NCM_SPLINE (sbs), xv, yv, init);

  return sbs;
}

/**
 * ncm_spline_bspline_set_order:
 * @sbs: a #NcmSplineBSpline
 * @order: the B-spline order
 *
 * Sets #NcmSplineBSpline:order, from $2$ to %NCM_SPLINE_BSPLINE_MAX_ORDER. The spline
 * must be prepared again afterwards.
 */
void
ncm_spline_bspline_set_order (NcmSplineBSpline *sbs, guint order)
{
  g_assert_cmpuint (order, >=, 2);
  g_assert_cmpuint (order, <=, NCM_SPLINE_BSPLINE_MAX_ORDER);

  if (order == sbs->order)
    return;

  sbs->order = order;
  ncm_integral_gauss_legendre_rule ((order + 1) / 2, &sbs->gl_x, &sbs->gl_w);

  /* The workspace depends on the order */
  _ncm_spline_bspline_free_workspace (sbs);
  g_clear_pointer (&sbs->inst_name, g_free);
}

/**
 * ncm_spline_bspline_new_tol:
 * @reltol: the relative interpolation error requested
 * @abstol: the absolute interpolation error requested
 *
 * Creates an empty B-spline that sets its order on preparation, see
 * #NcmSplineBSpline:reltol.
 *
 * Returns: (transfer full): a new #NcmSplineBSpline.
 */
NcmSplineBSpline *
ncm_spline_bspline_new_tol (gdouble reltol, gdouble abstol)
{
  return g_object_new (NCM_TYPE_SPLINE_BSPLINE,
                       "reltol", reltol,
                       "abstol", abstol,
                       NULL);
}

/**
 * ncm_spline_bspline_get_achieved_error:
 * @sbs: a #NcmSplineBSpline
 *
 * Gets the estimated interpolation error of the order chosen on preparation, see
 * #NcmSplineBSpline:reltol.
 *
 * Returns: the estimated error, or zero when #NcmSplineBSpline:reltol is zero.
 */
gdouble
ncm_spline_bspline_get_achieved_error (NcmSplineBSpline *sbs)
{
  return sbs->achieved_err;
}

/**
 * ncm_spline_bspline_get_cond:
 * @sbs: a #NcmSplineBSpline
 *
 * Gets the condition number, in the infinity norm, of the collocation matrix of the last
 * preparation: the largest factor by which a change of the samples is multiplied in the
 * control points. It does not depend on the values of the samples.
 *
 * Returns: the condition number, or zero before the first preparation.
 */
gdouble
ncm_spline_bspline_get_cond (NcmSplineBSpline *sbs)
{
  return sbs->cond;
}

/**
 * ncm_spline_bspline_get_rounding_bound:
 * @sbs: a #NcmSplineBSpline
 *
 * Gets the bound, from the last preparation, on the error of the spline inside the knots
 * that comes from the rounding of the samples, each at one part in $2^{52}$ of its
 * absolute value, divided by the largest absolute value of the samples. It is at most
 * $2^{-52}$ times ncm_spline_bspline_get_cond(), and smaller when the samples are small
 * where the interpolation multiplies them most. Preparation aborts when it exceeds
 * %NCM_SPLINE_BSPLINE_ROUNDING_BOUND_MAX.
 *
 * Returns: the bound, or zero before the first preparation and when every sample is zero.
 */
gdouble
ncm_spline_bspline_get_rounding_bound (NcmSplineBSpline *sbs)
{
  return sbs->rounding_bound;
}

/**
 * ncm_spline_bspline_release_workspace:
 * @sbs: a #NcmSplineBSpline
 *
 * Frees the memory that only preparation uses, the banded collocation matrix and its
 * factors, keeping the knots and the control points. For $n$ samples this leaves about
 * $8\,(2n + \mathrm{order})$ bytes. The value, the derivatives and the integral do not
 * need the freed memory, and the next preparation allocates it again. Must not be called
 * concurrently with any other use of @sbs.
 */
void
ncm_spline_bspline_release_workspace (NcmSplineBSpline *sbs)
{
  g_clear_pointer (&sbs->band, g_array_unref);
  g_clear_pointer (&sbs->work, g_array_unref);
}

/**
 * ncm_spline_bspline_get_breakpoints:
 * @sbs: a prepared #NcmSplineBSpline
 *
 * Gets the breakpoints of @sbs: the distinct knots from the first to the last sample, see
 * #NcmSplineBSpline. Between two consecutive breakpoints the spline is
 * one polynomial of degree #NcmSplineBSpline:order minus one.
 *
 * Returns: (transfer full): a newly allocated #NcmVector with the breakpoints in
 * increasing order.
 */
NcmVector *
ncm_spline_bspline_get_breakpoints (NcmSplineBSpline *sbs)
{
  const gsize k = sbs->order;
  const gdouble *t;
  GArray *brk;
  NcmVector *v;
  gsize i;

  g_assert_nonnull (sbs->knots);

  t   = (const gdouble *) sbs->knots->data;
  brk = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), sbs->alloc_len - k + 2);

  for (i = k - 1; i <= sbs->alloc_len; i++)
  {
    if ((brk->len == 0) || (t[i] > g_array_index (brk, gdouble, brk->len - 1)))
      g_array_append_val (brk, t[i]);
  }

  v = ncm_vector_new_array (brk);
  g_array_unref (brk);

  return v;
}

/**
 * ncm_spline_bspline_set_pp_form:
 * @sbs: a #NcmSplineBSpline
 * @pp_form: whether to build and read the pp-form
 *
 * Sets #NcmSplineBSpline:pp-form. The change takes effect at the next preparation: until
 * then the reads use what the last preparation built.
 */
void
ncm_spline_bspline_set_pp_form (NcmSplineBSpline *sbs, gboolean pp_form)
{
  sbs->pp_form = pp_form;
}

/**
 * ncm_spline_bspline_get_pp_form:
 * @sbs: a #NcmSplineBSpline
 *
 * Returns: #NcmSplineBSpline:pp-form.
 */
gboolean
ncm_spline_bspline_get_pp_form (NcmSplineBSpline *sbs)
{
  return sbs->pp_form;
}

/**
 * ncm_spline_bspline_get_order:
 * @sbs: a #NcmSplineBSpline
 *
 * Gets #NcmSplineBSpline:order.
 *
 * Returns: the B-spline order.
 */
guint
ncm_spline_bspline_get_order (NcmSplineBSpline *sbs)
{
  return sbs->order;
}

/**
 * ncm_spline_bspline_dup_bspline:
 * @sbs: a prepared #NcmSplineBSpline
 *
 * Creates the #NcmBSpline with the order, the B-spline knots and the control points of
 * @sbs, copied. The two evaluate to the same value at every point; the #NcmBSpline keeps
 * no samples or workspace and does not change when @sbs is prepared again.
 *
 * Returns: (transfer full): a newly allocated #NcmBSpline.
 */
NcmBSpline *
ncm_spline_bspline_dup_bspline (NcmSplineBSpline *sbs)
{
  NcmVector *knots, *control_points;
  NcmBSpline *bs;

  g_assert_nonnull (sbs->knots);

  knots          = ncm_vector_new (sbs->knots->len);
  control_points = ncm_vector_new (sbs->alloc_len);

  memcpy (ncm_vector_data (knots), sbs->knots->data, sizeof (gdouble) * sbs->knots->len);
  memcpy (ncm_vector_data (control_points), sbs->c->data, sizeof (gdouble) * sbs->c->len);

  bs = ncm_bspline_new (sbs->order, knots, control_points);

  ncm_vector_free (knots);
  ncm_vector_free (control_points);

  return bs;
}

