/***************************************************************************
 *            ncm_spectral_diff2d.c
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

/**
 * NcmSpectralDiff2D:
 *
 * Second derivatives of a function of two variables from a Chebyshev series on a box.
 *
 * An #NcmSpectralDiff2D computes the second derivatives $F_{xx}$, $F_{xy}$ and $F_{yy}$
 * of a function $F (x, y)$ at a point, with an estimated error for each, from a Chebyshev
 * series fitted to $F$ on a box centered at the point. An object must not be used by two
 * calls at the same time.
 *
 * See <a href="../../theory/ncm/integration/diff.html#hessian-from-chebyshev-fits">Hessian from
 * Chebyshev fits</a> for the method, the estimates and the cases without a result.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "ncm/algebra/ncm_spectral_diff2d.h"
#include "ncm/algebra/ncm_spectral.h"
#include "ncm/algebra/ncm_spectral_private.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <math.h>
#include <string.h>
#include <gsl/gsl_math.h>
#endif /* NUMCOSMO_GIR_SCAN */

/* Starting level of both variables, 2^2 + 1 points */
#define NCM_SPECTRAL_DIFF2D_LEVEL_MIN (2)
/* Largest value of NcmSpectralDiff2D:max-level, 2^6 + 1 points */
#define NCM_SPECTRAL_DIFF2D_LEVEL_MAX (6)

enum
{
  PROP_0,
  PROP_RELTOL,
  PROP_MAX_LEVEL,
  PROP_MAX_HALVINGS,
};

struct _NcmSpectralDiff2D
{
  /*< private >*/
  GObject parent_instance;
  gdouble reltol;
  guint max_level;
  guint max_halvings;
  NcmSpectral *spectral; /* the transforms from node values to Chebyshev coefficients */
  GArray *grid;          /* the values on the grid, entry a n[1] + b at node a of x and node b of y */
  GArray *grid_new;      /* the grid a raise of level writes */
  GArray *t1;            /* the input of a transform */
  GArray *t2;            /* the output of a transform */
};

/* The arguments and the state of one call */
typedef struct _NcmSpectralDiff2DCall
{
  NcmSpectralDiff2D *sd;
  NcmSpectralDiff2DF F;
  gpointer user_data;
  gdouble center[2];
  gdouble R[2];
  gdouble abs_prec;
  gdouble f_center;
  guint n[2];
  guint n_eval;
} NcmSpectralDiff2DCall;

/* *INDENT-OFF* */
G_DEFINE_QUARK (ncm-spectral-diff2d-error, ncm_spectral_diff2d_error)
/* *INDENT-ON* */
G_DEFINE_TYPE (NcmSpectralDiff2D, ncm_spectral_diff2d, G_TYPE_OBJECT)

static void
ncm_spectral_diff2d_init (NcmSpectralDiff2D *sd)
{
  sd->reltol       = 0.0;
  sd->max_level    = 0;
  sd->max_halvings = 0;
  sd->spectral     = ncm_spectral_new ();
  sd->grid         = g_array_new (FALSE, FALSE, sizeof (gdouble));
  sd->grid_new     = g_array_new (FALSE, FALSE, sizeof (gdouble));
  sd->t1           = g_array_new (FALSE, FALSE, sizeof (gdouble));
  sd->t2           = g_array_new (FALSE, FALSE, sizeof (gdouble));
}

static void
_ncm_spectral_diff2d_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcmSpectralDiff2D *sd = NCM_SPECTRAL_DIFF2D (object);

  g_return_if_fail (NCM_IS_SPECTRAL_DIFF2D (object));

  switch (prop_id)
  {
    case PROP_RELTOL:
      ncm_spectral_diff2d_set_reltol (sd, g_value_get_double (value));
      break;
    case PROP_MAX_LEVEL:
      ncm_spectral_diff2d_set_max_level (sd, g_value_get_uint (value));
      break;
    case PROP_MAX_HALVINGS:
      ncm_spectral_diff2d_set_max_halvings (sd, g_value_get_uint (value));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_ncm_spectral_diff2d_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcmSpectralDiff2D *sd = NCM_SPECTRAL_DIFF2D (object);

  g_return_if_fail (NCM_IS_SPECTRAL_DIFF2D (object));

  switch (prop_id)
  {
    case PROP_RELTOL:
      g_value_set_double (value, sd->reltol);
      break;
    case PROP_MAX_LEVEL:
      g_value_set_uint (value, sd->max_level);
      break;
    case PROP_MAX_HALVINGS:
      g_value_set_uint (value, sd->max_halvings);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_ncm_spectral_diff2d_dispose (GObject *object)
{
  NcmSpectralDiff2D *sd = NCM_SPECTRAL_DIFF2D (object);

  ncm_spectral_clear (&sd->spectral);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_spectral_diff2d_parent_class)->dispose (object);
}

static void
_ncm_spectral_diff2d_finalize (GObject *object)
{
  NcmSpectralDiff2D *sd = NCM_SPECTRAL_DIFF2D (object);

  g_array_unref (sd->grid);
  g_array_unref (sd->grid_new);
  g_array_unref (sd->t1);
  g_array_unref (sd->t2);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_spectral_diff2d_parent_class)->finalize (object);
}

static void
ncm_spectral_diff2d_class_init (NcmSpectralDiff2DClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);

  object_class->set_property = &_ncm_spectral_diff2d_set_property;
  object_class->get_property = &_ncm_spectral_diff2d_get_property;
  object_class->dispose      = &_ncm_spectral_diff2d_dispose;
  object_class->finalize     = &_ncm_spectral_diff2d_finalize;

  /**
   * NcmSpectralDiff2D:reltol:
   *
   * The relative tolerance of the second derivatives; with 0 the refinement ends at the
   * noise estimates.
   */
  g_object_class_install_property (object_class,
                                   PROP_RELTOL,
                                   g_param_spec_double ("reltol",
                                                        NULL,
                                                        "Relative tolerance of the second derivatives",
                                                        0.0, 1.0, 0.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmSpectralDiff2D:max-level:
   *
   * The largest level of a variable, $2^l + 1$ points; a box that needs more is halved.
   */
  g_object_class_install_property (object_class,
                                   PROP_MAX_LEVEL,
                                   g_param_spec_uint ("max-level",
                                                      NULL,
                                                      "Largest level of a variable",
                                                      NCM_SPECTRAL_DIFF2D_LEVEL_MIN, NCM_SPECTRAL_DIFF2D_LEVEL_MAX, 4,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmSpectralDiff2D:max-halvings:
   *
   * The largest number of halvings of the box in one call; a box that needs one more ends
   * the call with %NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED or
   * %NCM_SPECTRAL_DIFF2D_ERROR_NON_FINITE.
   */
  g_object_class_install_property (object_class,
                                   PROP_MAX_HALVINGS,
                                   g_param_spec_uint ("max-halvings",
                                                      NULL,
                                                      "Largest number of halvings of the box",
                                                      0, G_MAXUINT, 30,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));
}

/**
 * ncm_spectral_diff2d_new:
 *
 * Creates a new #NcmSpectralDiff2D.
 *
 * Returns: (transfer full): a new #NcmSpectralDiff2D.
 */
NcmSpectralDiff2D *
ncm_spectral_diff2d_new (void)
{
  return g_object_new (NCM_TYPE_SPECTRAL_DIFF2D, NULL);
}

/**
 * ncm_spectral_diff2d_ref:
 * @sd: a #NcmSpectralDiff2D
 *
 * Increases the reference count of @sd by one.
 *
 * Returns: (transfer full): @sd.
 */
NcmSpectralDiff2D *
ncm_spectral_diff2d_ref (NcmSpectralDiff2D *sd)
{
  return g_object_ref (sd);
}

/**
 * ncm_spectral_diff2d_free:
 * @sd: a #NcmSpectralDiff2D
 *
 * Decreases the reference count of @sd by one.
 */
void
ncm_spectral_diff2d_free (NcmSpectralDiff2D *sd)
{
  g_object_unref (sd);
}

/**
 * ncm_spectral_diff2d_clear:
 * @sd: a #NcmSpectralDiff2D
 *
 * Decreases the reference count of *@sd by one and sets *@sd to %NULL.
 */
void
ncm_spectral_diff2d_clear (NcmSpectralDiff2D **sd)
{
  g_clear_object (sd);
}

/**
 * ncm_spectral_diff2d_set_reltol:
 * @sd: a #NcmSpectralDiff2D
 * @reltol: the relative tolerance of the second derivatives
 *
 * Sets #NcmSpectralDiff2D:reltol. Requires $0 \le$ @reltol $\le 1$.
 */
void
ncm_spectral_diff2d_set_reltol (NcmSpectralDiff2D *sd, gdouble reltol)
{
  if (!(reltol >= 0.0) || !(reltol <= 1.0))
    g_error ("ncm_spectral_diff2d_set_reltol: %g is outside [0, 1].", reltol);

  sd->reltol = reltol;
}

/**
 * ncm_spectral_diff2d_set_max_level:
 * @sd: a #NcmSpectralDiff2D
 * @max_level: the largest level of a variable
 *
 * Sets #NcmSpectralDiff2D:max-level. Requires $2 \le$ @max_level $\le 6$.
 */
void
ncm_spectral_diff2d_set_max_level (NcmSpectralDiff2D *sd, guint max_level)
{
  if ((max_level < NCM_SPECTRAL_DIFF2D_LEVEL_MIN) || (max_level > NCM_SPECTRAL_DIFF2D_LEVEL_MAX))
    g_error ("ncm_spectral_diff2d_set_max_level: %u is outside [%d, %d].", max_level,
             NCM_SPECTRAL_DIFF2D_LEVEL_MIN, NCM_SPECTRAL_DIFF2D_LEVEL_MAX);

  sd->max_level = max_level;
}

/**
 * ncm_spectral_diff2d_set_max_halvings:
 * @sd: a #NcmSpectralDiff2D
 * @max_halvings: the largest number of halvings of the box
 *
 * Sets #NcmSpectralDiff2D:max-halvings.
 */
void
ncm_spectral_diff2d_set_max_halvings (NcmSpectralDiff2D *sd, guint max_halvings)
{
  sd->max_halvings = max_halvings;
}

/**
 * ncm_spectral_diff2d_get_reltol:
 * @sd: a #NcmSpectralDiff2D
 *
 * Returns: #NcmSpectralDiff2D:reltol.
 */
gdouble
ncm_spectral_diff2d_get_reltol (NcmSpectralDiff2D *sd)
{
  return sd->reltol;
}

/**
 * ncm_spectral_diff2d_get_max_level:
 * @sd: a #NcmSpectralDiff2D
 *
 * Returns: #NcmSpectralDiff2D:max-level.
 */
guint
ncm_spectral_diff2d_get_max_level (NcmSpectralDiff2D *sd)
{
  return sd->max_level;
}

/**
 * ncm_spectral_diff2d_get_max_halvings:
 * @sd: a #NcmSpectralDiff2D
 *
 * Returns: #NcmSpectralDiff2D:max-halvings.
 */
guint
ncm_spectral_diff2d_get_max_halvings (NcmSpectralDiff2D *sd)
{
  return sd->max_halvings;
}

static gboolean _ncm_spectral_diff2d_start (NcmSpectralDiff2DCall *call);
static void _ncm_spectral_diff2d_derivs (NcmSpectralDiff2DCall *call, guint stride_x, guint stride_y, gdouble *d, gdouble *noise);
static gboolean _ncm_spectral_diff2d_raise (NcmSpectralDiff2DCall *call, guint v);

/**
 * ncm_spectral_diff2d_eval:
 * @sd: a #NcmSpectralDiff2D
 * @F: (scope call): the function $F$
 * @x: the first variable of the point, $x_0$
 * @y: the second variable of the point, $y_0$
 * @Rx: the half-width $R_x$ of the largest box in the first variable
 * @Ry: the half-width $R_y$ of the largest box in the second variable
 * @abs_prec: the absolute precision $\delta_a$ of the values of $F$
 * @user_data: (nullable): user data for @F
 * @deriv: (out callee-allocates) (transfer full) (element-type gdouble): the derivatives $F_{xx}$, $F_{xy}$ and $F_{yy}$ at the point
 * @err: (out callee-allocates) (transfer full) (element-type gdouble): their estimated absolute errors
 * @n_eval: (out) (optional): number of values of $F$ computed
 * @error: a #GError
 *
 * Computes the second derivatives of @F at (@x, @y) and their estimated errors, with
 * values of @F inside the box only. The arrays @deriv and @err are allocated when they
 * point to %NULL and resized to three entries otherwise; with @error set they are not
 * changed. A point that is not finite, a half-width that is not positive and finite, and
 * a negative @abs_prec abort.
 */
void
ncm_spectral_diff2d_eval (NcmSpectralDiff2D *sd, NcmSpectralDiff2DF F, gdouble x, gdouble y, gdouble Rx, gdouble Ry, gdouble abs_prec, gpointer user_data, GArray **deriv, GArray **err, guint *n_eval, GError **error)
{
  NcmSpectralDiff2DCall call;
  gdouble d[3], noise[3], trunc[3];
  gboolean done  = FALSE;
  guint halvings = 0;
  guint c;

  g_return_if_fail (error == NULL || *error == NULL);

  if (!gsl_finite (x) || !gsl_finite (y))
    g_error ("ncm_spectral_diff2d_eval: the point (%g, %g) is not finite.", x, y);

  if (!(Rx > 0.0) || !(Ry > 0.0) || !gsl_finite (Rx) || !gsl_finite (Ry))
    g_error ("ncm_spectral_diff2d_eval: the half-widths (%g, %g) are not positive and finite.", Rx, Ry);

  if (!(abs_prec >= 0.0) || !gsl_finite (abs_prec))
    g_error ("ncm_spectral_diff2d_eval: the absolute precision %g is not non-negative and finite.", abs_prec);

  call.sd        = sd;
  call.F         = F;
  call.user_data = user_data;
  call.center[0] = x;
  call.center[1] = y;
  call.R[0]      = Rx;
  call.R[1]      = Ry;
  call.abs_prec  = abs_prec;
  call.f_center  = F (x, y, user_data);
  call.n_eval    = 1;

  if (n_eval != NULL)
    *n_eval = call.n_eval;

  if (!gsl_finite (call.f_center))
  {
    g_set_error (error, NCM_SPECTRAL_DIFF2D_ERROR, NCM_SPECTRAL_DIFF2D_ERROR_NON_FINITE,
                 "ncm_spectral_diff2d_eval: the function is not finite at (% 22.15g, % 22.15g).", x, y);

    return;
  }

  while (!done)
  {
    /* The smallest distance between two points of a variable at the largest level, in units of R. */
    const gdouble min_dist = 1.0 - cos (M_PI / (1u << sd->max_level));
    gdouble ratio[2]       = {0.0, 0.0};
    guint level[2]         = {NCM_SPECTRAL_DIFF2D_LEVEL_MIN, NCM_SPECTRAL_DIFF2D_LEVEL_MIN};
    gboolean finite;

    if ((call.R[0] * min_dist <= GSL_DBL_EPSILON * fabs (x)) || (call.R[1] * min_dist <= GSL_DBL_EPSILON * fabs (y)))
    {
      if (n_eval != NULL)
        *n_eval = call.n_eval;

      g_set_error (error, NCM_SPECTRAL_DIFF2D_ERROR, NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED,
                   "ncm_spectral_diff2d_eval: the box of half-widths (% 22.15g, % 22.15g) around (% 22.15g, % 22.15g) "
                   "has points closer than the spacing of the floating point numbers, after %u halvings.",
                   call.R[0], call.R[1], x, y, halvings);

      return;
    }

    finite = _ncm_spectral_diff2d_start (&call);

    while (finite)
    {
      gdouble d_x[3], d_y[3], noise_coarse[3], S[3];
      guint v;

      _ncm_spectral_diff2d_derivs (&call, 1, 1, d, noise);
      _ncm_spectral_diff2d_derivs (&call, 2, 1, d_x, noise_coarse);
      _ncm_spectral_diff2d_derivs (&call, 1, 2, d_y, noise_coarse);

      S[0] = fabs (d[0]);
      S[2] = fabs (d[2]);
      S[1] = sqrt (S[0] * S[2]);

      ratio[0] = ratio[1] = 0.0;

      for (c = 0; c < 3; c++)
      {
        const gdouble target  = GSL_MAX (sd->reltol * S[c], noise[c]) + GSL_DBL_MIN;
        const gdouble trunc_x = fabs (d[c] - d_x[c]);
        const gdouble trunc_y = fabs (d[c] - d_y[c]);

        trunc[c] = GSL_MAX (trunc_x, trunc_y);
        ratio[0] = GSL_MAX (ratio[0], trunc_x / target);
        ratio[1] = GSL_MAX (ratio[1], trunc_y / target);
      }

      if ((ratio[0] <= 1.0) && (ratio[1] <= 1.0))
      {
        done = TRUE;
        break;
      }

      v = (ratio[0] >= ratio[1]) ? 0 : 1;

      if (level[v] >= sd->max_level)
      {
        if ((ratio[1 - v] > 1.0) && (level[1 - v] < sd->max_level))
          v = 1 - v;
        else
          break;
      }

      finite = _ncm_spectral_diff2d_raise (&call, v);
      level[v]++;
    }

    if (done)
      break;

    if (halvings >= sd->max_halvings)
    {
      if (n_eval != NULL)
        *n_eval = call.n_eval;

      if (finite)
        g_set_error (error, NCM_SPECTRAL_DIFF2D_ERROR, NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED,
                     "ncm_spectral_diff2d_eval: the second derivatives at (% 22.15g, % 22.15g) are above their targets "
                     "at level %u after %u halvings of the box, half-widths (% 22.15g, % 22.15g).",
                     x, y, sd->max_level, halvings, call.R[0], call.R[1]);
      else
        g_set_error (error, NCM_SPECTRAL_DIFF2D_ERROR, NCM_SPECTRAL_DIFF2D_ERROR_NON_FINITE,
                     "ncm_spectral_diff2d_eval: the function is not finite on the box of half-widths "
                     "(% 22.15g, % 22.15g) around (% 22.15g, % 22.15g), after %u halvings.",
                     call.R[0], call.R[1], x, y, halvings);

      return;
    }

    /* A box with a value that is not finite is halved in both variables. */
    if (!finite || (ratio[0] > 1.0))
      call.R[0] *= 0.5;

    if (!finite || (ratio[1] > 1.0))
      call.R[1] *= 0.5;

    halvings++;
  }

  if (halvings > 0)
  {
    const gdouble size = GSL_MAX (fabs (d[0]), GSL_MAX (fabs (d[1]), fabs (d[2])));

    if ((trunc[0] + noise[0] > size) || (trunc[1] + noise[1] > size) || (trunc[2] + noise[2] > size))
    {
      if (n_eval != NULL)
        *n_eval = call.n_eval;

      g_set_error (error, NCM_SPECTRAL_DIFF2D_ERROR, NCM_SPECTRAL_DIFF2D_ERROR_UNRESOLVED,
                   "ncm_spectral_diff2d_eval: the estimated errors of the second derivatives at (% 22.15g, % 22.15g) "
                   "are larger than the derivatives after %u halvings of the box, half-widths (% 22.15g, % 22.15g): "
                   "the values have an error above the stated precision, or a second derivative does not exist at the point.",
                   x, y, halvings, call.R[0], call.R[1]);

      return;
    }
  }

  if (*deriv == NULL)
    *deriv = g_array_new (FALSE, FALSE, sizeof (gdouble));

  if (*err == NULL)
    *err = g_array_new (FALSE, FALSE, sizeof (gdouble));

  g_array_set_size (*deriv, 3);
  g_array_set_size (*err, 3);

  {
    const gdouble inv[3] = {1.0 / (call.R[0] * call.R[0]), 1.0 / (call.R[0] * call.R[1]), 1.0 / (call.R[1] * call.R[1])};

    for (c = 0; c < 3; c++)
    {
      g_array_index (*deriv, gdouble, c) = d[c] * inv[c];
      g_array_index (*err, gdouble, c)   = (trunc[c] + noise[c]) * inv[c];
    }
  }

  if (n_eval != NULL)
    *n_eval = call.n_eval;
}

static gdouble _ncm_spectral_diff2d_node (guint a, guint n);

/*
 * Fills the grid of the starting level on the box of call, keeping the value at the
 * center. Returns FALSE when a value is not finite; the grid is then partial.
 */
static gboolean
_ncm_spectral_diff2d_start (NcmSpectralDiff2DCall *call)
{
  const guint n = (1u << NCM_SPECTRAL_DIFF2D_LEVEL_MIN) + 1;
  guint a, b;

  call->n[0] = n;
  call->n[1] = n;

  g_array_set_size (call->sd->grid, n * n);

  for (a = 0; a < n; a++)
  {
    for (b = 0; b < n; b++)
    {
      gdouble f = call->f_center;

      if ((2 * a != n - 1) || (2 * b != n - 1))
      {
        f = call->F (call->center[0] + call->R[0] * _ncm_spectral_diff2d_node (a, n),
                     call->center[1] + call->R[1] * _ncm_spectral_diff2d_node (b, n), call->user_data);
        call->n_eval++;

        if (!gsl_finite (f))
          return FALSE;
      }

      g_array_index (call->sd->grid, gdouble, a * n + b) = f;
    }
  }

  return TRUE;
}

/* Chebyshev-Lobatto point a of n in [-1, 1], cos (pi a / (n - 1)), with the middle point exactly 0. */
static gdouble
_ncm_spectral_diff2d_node (guint a, guint n)
{
  return (2 * a == n - 1) ? 0.0 : cos (M_PI * a / (n - 1.0));
}

static gdouble _ncm_spectral_diff2d_T0 (guint k);
static gdouble _ncm_spectral_diff2d_T1 (guint k);
static gdouble _ncm_spectral_diff2d_T2 (guint k);

/*
 * Second derivatives at the center in units of the box, d[0] = xx, d[1] = xy, d[2] = yy,
 * and their noise estimates, of the series fitted to every stride_x-th point of x and
 * every stride_y-th point of y of the grid of call. The value at the center is subtracted
 * before the transforms, so its rounding does not enter every coefficient; it stays in
 * the coefficient error.
 */
static void
_ncm_spectral_diff2d_derivs (NcmSpectralDiff2DCall *call, guint stride_x, guint stride_y, gdouble *d, gdouble *noise)
{
  NcmSpectralDiff2D *sd = call->sd;
  const guint m0        = (call->n[0] - 1) / stride_x + 1;
  const guint m1        = (call->n[1] - 1) / stride_y + 1;
  const gdouble *grid   = &g_array_index (sd->grid, gdouble, 0);
  gdouble sum_abs       = fabs (call->f_center);
  gdouble *t1, *t2;
  gdouble nu;
  guint a, b, k, l;

  g_array_set_size (sd->t1, m0 * m1);
  g_array_set_size (sd->t2, m0 * m1);

  t1 = &g_array_index (sd->t1, gdouble, 0);
  t2 = &g_array_index (sd->t2, gdouble, 0);

  /* Along x: t1 row a, column b; t2 row k, column b. */
  for (a = 0; a < m0; a++)
    for (b = 0; b < m1; b++)
      t1[a * m1 + b] = grid[(a * stride_x) * call->n[1] + b * stride_y] - call->f_center;

  _ncm_spectral_transform (sd->spectral, m0, m1, t1, t2);

  /* Along y: t1 row b, column k; t2 row l, column k, the coefficient c^{kl}. */
  for (b = 0; b < m1; b++)
    for (k = 0; k < m0; k++)
      t1[b * m0 + k] = t2[k * m1 + b];

  _ncm_spectral_transform (sd->spectral, m1, m0, t1, t2);

  {
    /* The rounding of the points over the half-widths, see the description of the class. */
    const gdouble arg_x = (fabs (call->center[0]) + call->R[0]) / call->R[0];
    const gdouble arg_y = (fabs (call->center[1]) + call->R[1]) / call->R[1];

    for (l = 0; l < m1; l++)
      for (k = 0; k < m0; k++)
        sum_abs += (1.0 + k * k * arg_x + l * l * arg_y) * fabs (t2[l * m0 + k]);
  }

  nu = 2.0 * GSL_DBL_EPSILON * sum_abs + 4.0 * call->abs_prec;

  d[0]     = d[1] = d[2] = 0.0;
  noise[0] = noise[1] = noise[2] = 0.0;

  for (l = 0; l < m1; l++)
  {
    for (k = 0; k < m0; k++)
    {
      const gdouble ckl = t2[l * m0 + k];
      const gdouble wxx = _ncm_spectral_diff2d_T2 (k) * _ncm_spectral_diff2d_T0 (l);
      const gdouble wxy = _ncm_spectral_diff2d_T1 (k) * _ncm_spectral_diff2d_T1 (l);
      const gdouble wyy = _ncm_spectral_diff2d_T0 (k) * _ncm_spectral_diff2d_T2 (l);

      d[0] += ckl * wxx;
      d[1] += ckl * wxy;
      d[2] += ckl * wyy;

      noise[0] += nu * fabs (wxx);
      noise[1] += nu * fabs (wxy);
      noise[2] += nu * fabs (wyy);
    }
  }
}

/* T_k (0): (-1)^(k / 2) for even k, 0 for odd k. */
static gdouble
_ncm_spectral_diff2d_T0 (guint k)
{
  return ((k % 2) == 1) ? 0.0 : ((((k / 2) % 2) == 0) ? 1.0 : -1.0);
}

/* T'_k (0): k (-1)^((k - 1) / 2) for odd k, 0 for even k. */
static gdouble
_ncm_spectral_diff2d_T1 (guint k)
{
  return ((k % 2) == 0) ? 0.0 : k * (((((k - 1) / 2) % 2) == 0) ? 1.0 : -1.0);
}

/* T''_k (0) = -k^2 T_k (0), from the Chebyshev equation at 0. */
static gdouble
_ncm_spectral_diff2d_T2 (guint k)
{
  return -1.0 * k * k * _ncm_spectral_diff2d_T0 (k);
}

/*
 * Raises the level of variable v by one: the values of the grid go to the even indices of
 * that variable and F is evaluated at the odd ones. Returns FALSE when a value is not
 * finite; the grid is then partial.
 */
static gboolean
_ncm_spectral_diff2d_raise (NcmSpectralDiff2DCall *call, guint v)
{
  NcmSpectralDiff2D *sd = call->sd;
  const guint n_old[2]  = {call->n[0], call->n[1]};
  const guint n_new[2]  = {(v == 0) ? 2 * n_old[0] - 1 : n_old[0], (v == 1) ? 2 * n_old[1] - 1 : n_old[1]};
  const gdouble *grid;
  gdouble *grid_new;
  guint a, b;

  g_array_set_size (sd->grid_new, n_new[0] * n_new[1]);

  grid     = &g_array_index (sd->grid, gdouble, 0);
  grid_new = &g_array_index (sd->grid_new, gdouble, 0);

  for (a = 0; a < n_new[0]; a++)
  {
    for (b = 0; b < n_new[1]; b++)
    {
      const guint i_v = (v == 0) ? a : b;
      gdouble f;

      if ((i_v % 2) == 0)
      {
        f = (v == 0) ? grid[(a / 2) * n_old[1] + b] : grid[a * n_old[1] + b / 2];
      }
      else
      {
        f = call->F (call->center[0] + call->R[0] * _ncm_spectral_diff2d_node (a, n_new[0]),
                     call->center[1] + call->R[1] * _ncm_spectral_diff2d_node (b, n_new[1]), call->user_data);
        call->n_eval++;

        if (!gsl_finite (f))
          return FALSE;
      }

      grid_new[a * n_new[1] + b] = f;
    }
  }

  {
    GArray *tmp = sd->grid;

    sd->grid     = sd->grid_new;
    sd->grid_new = tmp;
  }

  call->n[0] = n_new[0];
  call->n[1] = n_new[1];

  return TRUE;
}

