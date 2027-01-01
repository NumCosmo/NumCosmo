/***************************************************************************
 *            nc_galaxy_shape_interp.c
 *
 *  Thu December 31 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_galaxy_shape_interp.c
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
 * NcGalaxyShapeInterp:
 *
 * The interpolant of $\ln P(\epsilon_\mathrm{obs} \mid g)$ of one galaxy.
 *
 * The interpolant gives $\ln P$, the logarithm of the marginal density of the observed
 * ellipticity of the galaxy, as a function of the reduced shear $g$ for $|g| \le
 * g_\mathrm{max}$ (nc_galaxy_shape_interp_get_g_max()). It is a #NcmSpectralTensor
 * (#NcGalaxyShapeInterp:tensor) in the variables $(\rho, \psi)$, with $g = e^{i \varphi}
 * (g_c + \rho e^{\pm i \psi})$, where $e^{i \varphi}$ is the phase of the observed
 * ellipticity (#NcGalaxyShapeInterp:frame-cos, #NcGalaxyShapeInterp:frame-sin), $g_c$ the
 * center (#NcGalaxyShapeInterp:center) and $\psi \in [0, \pi]$: $\ln P$ is even in the sign
 * of $\psi$. Each further variable of the tensor is a population variable, a parameter of
 * the population of intrinsic ellipticities over a range
 * (nc_galaxy_shape_interp_get_pop_range()).
 *
 * #NcGalaxyShapeFactorSpectral builds the object
 * (nc_galaxy_shape_factor_spectral_build_interp()). The object does not change after its
 * construction and its evaluations keep no state, so several threads may evaluate it. See
 * <a href="../../theory/nc/lss/galaxy/wl_shape_marginalization_spectral.html#interpolation-in-g">Interpolation
 * in g</a> for the coordinates and the build.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/lss/galaxy/nc_galaxy_shape_interp.h"
#include "ncm/core/ncm_vmath_private.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <math.h>
#include <string.h>
#endif /* NUMCOSMO_GIR_SCAN */

struct _NcGalaxyShapeInterp
{
  /*< private >*/
  GObject parent_instance;
  NcmSpectralTensor *tensor;
  gdouble center;
  gdouble frame_cos;
  gdouble frame_sin;
  gdouble g_max; /* the upper end of rho minus the center */
  guint n_pop;   /* the variables of the tensor after (rho, psi) */
};

enum
{
  PROP_0,
  PROP_TENSOR,
  PROP_CENTER,
  PROP_FRAME_COS,
  PROP_FRAME_SIN,
};

G_DEFINE_TYPE (NcGalaxyShapeInterp, nc_galaxy_shape_interp, G_TYPE_OBJECT)

static void
nc_galaxy_shape_interp_init (NcGalaxyShapeInterp *gsi)
{
  gsi->tensor    = NULL;
  gsi->center    = 0.0;
  gsi->frame_cos = 0.0;
  gsi->frame_sin = 0.0;
  gsi->g_max     = 0.0;
  gsi->n_pop     = 0;
}

static void
_nc_galaxy_shape_interp_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcGalaxyShapeInterp *gsi = NC_GALAXY_SHAPE_INTERP (object);

  switch (prop_id)
  {
    case PROP_TENSOR:
      ncm_spectral_tensor_clear (&gsi->tensor);
      gsi->tensor = g_value_dup_object (value);
      break;
    case PROP_CENTER:
      gsi->center = g_value_get_double (value);
      break;
    case PROP_FRAME_COS:
      gsi->frame_cos = g_value_get_double (value);
      break;
    case PROP_FRAME_SIN:
      gsi->frame_sin = g_value_get_double (value);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shape_interp_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcGalaxyShapeInterp *gsi = NC_GALAXY_SHAPE_INTERP (object);

  switch (prop_id)
  {
    case PROP_TENSOR:
      g_value_set_object (value, gsi->tensor);
      break;
    case PROP_CENTER:
      g_value_set_double (value, gsi->center);
      break;
    case PROP_FRAME_COS:
      g_value_set_double (value, gsi->frame_cos);
      break;
    case PROP_FRAME_SIN:
      g_value_set_double (value, gsi->frame_sin);
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_galaxy_shape_interp_constructed (GObject *object)
{
  NcGalaxyShapeInterp *gsi = NC_GALAXY_SHAPE_INTERP (object);
  gdouble rho_lo, rho_hi;

  /* Chain up : start */
  G_OBJECT_CLASS (nc_galaxy_shape_interp_parent_class)->constructed (object);

  if (gsi->tensor == NULL)
    g_error ("nc_galaxy_shape_interp: the object has no tensor (NcGalaxyShapeInterp:tensor).");

  if (ncm_spectral_tensor_get_n_vars (gsi->tensor) < 2)
    g_error ("nc_galaxy_shape_interp: the tensor has %u variable, fewer than the two of the shear.",
             ncm_spectral_tensor_get_n_vars (gsi->tensor));

  if (ncm_spectral_tensor_get_n_nodes (gsi->tensor) == 0)
    g_error ("nc_galaxy_shape_interp: the tensor has no domain.");

  ncm_spectral_tensor_get_range (gsi->tensor, 0, &rho_lo, &rho_hi);

  gsi->g_max = rho_hi - gsi->center;
  gsi->n_pop = ncm_spectral_tensor_get_n_vars (gsi->tensor) - 2;
}

static void
_nc_galaxy_shape_interp_dispose (GObject *object)
{
  NcGalaxyShapeInterp *gsi = NC_GALAXY_SHAPE_INTERP (object);

  ncm_spectral_tensor_clear (&gsi->tensor);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_galaxy_shape_interp_parent_class)->dispose (object);
}

static void
nc_galaxy_shape_interp_class_init (NcGalaxyShapeInterpClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);

  object_class->set_property = &_nc_galaxy_shape_interp_set_property;
  object_class->get_property = &_nc_galaxy_shape_interp_get_property;
  object_class->constructed  = &_nc_galaxy_shape_interp_constructed;
  object_class->dispose      = &_nc_galaxy_shape_interp_dispose;

  /**
   * NcGalaxyShapeInterp:tensor:
   *
   * The table of $\ln P$ in $(\rho, \psi)$ and the population variables, with its domain
   * set. An object constructed without it, or with a tensor of fewer than two variables or
   * without a domain, aborts.
   */
  g_object_class_install_property (object_class,
                                   PROP_TENSOR,
                                   g_param_spec_object ("tensor",
                                                        "Tensor",
                                                        "Table of ln P in (rho, psi) and the population variables",
                                                        NCM_TYPE_SPECTRAL_TENSOR,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));

  /**
   * NcGalaxyShapeInterp:center:
   *
   * The center $g_c \ge 0$ of the coordinates $(\rho, \psi)$, in the frame where the
   * observed ellipticity is on the positive real axis.
   */
  g_object_class_install_property (object_class,
                                   PROP_CENTER,
                                   g_param_spec_double ("center",
                                                        "Center",
                                                        "Center of the coordinates of the shear",
                                                        0.0, G_MAXDOUBLE, 0.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));

  /**
   * NcGalaxyShapeInterp:frame-cos:
   *
   * The cosine of the phase $\varphi$ of the observed ellipticity.
   */
  g_object_class_install_property (object_class,
                                   PROP_FRAME_COS,
                                   g_param_spec_double ("frame-cos",
                                                        "Frame cosine",
                                                        "Cosine of the phase of the observed ellipticity",
                                                        -1.0, 1.0, 1.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));

  /**
   * NcGalaxyShapeInterp:frame-sin:
   *
   * The sine of the phase $\varphi$ of the observed ellipticity.
   */
  g_object_class_install_property (object_class,
                                   PROP_FRAME_SIN,
                                   g_param_spec_double ("frame-sin",
                                                        "Frame sine",
                                                        "Sine of the phase of the observed ellipticity",
                                                        -1.0, 1.0, 0.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_STRINGS));
}

/**
 * nc_galaxy_shape_interp_new:
 * @tensor: the table of $\ln P$ in $(\rho, \psi)$ and the population variables
 * @center: the center $g_c$ of the coordinates
 * @frame_cos: the cosine of the phase of the observed ellipticity
 * @frame_sin: the sine of the phase of the observed ellipticity
 *
 * Creates the interpolant of a galaxy from @tensor, which is referenced, not copied.
 *
 * Returns: (transfer full): a new #NcGalaxyShapeInterp.
 */
NcGalaxyShapeInterp *
nc_galaxy_shape_interp_new (NcmSpectralTensor *tensor, const gdouble center, const gdouble frame_cos, const gdouble frame_sin)
{
  g_return_val_if_fail (NCM_IS_SPECTRAL_TENSOR (tensor), NULL);

  return g_object_new (NC_TYPE_GALAXY_SHAPE_INTERP,
                       "tensor", tensor,
                       "center", center,
                       "frame-cos", frame_cos,
                       "frame-sin", frame_sin,
                       NULL);
}

/**
 * nc_galaxy_shape_interp_ref:
 * @gsi: a #NcGalaxyShapeInterp
 *
 * Increases the reference count of @gsi.
 *
 * Returns: (transfer full): @gsi.
 */
NcGalaxyShapeInterp *
nc_galaxy_shape_interp_ref (NcGalaxyShapeInterp *gsi)
{
  return g_object_ref (gsi);
}

/**
 * nc_galaxy_shape_interp_free:
 * @gsi: a #NcGalaxyShapeInterp
 *
 * Decreases the reference count of @gsi.
 */
void
nc_galaxy_shape_interp_free (NcGalaxyShapeInterp *gsi)
{
  g_object_unref (gsi);
}

/**
 * nc_galaxy_shape_interp_clear:
 * @gsi: a #NcGalaxyShapeInterp
 *
 * Decreases the reference count of *@gsi when it is not %NULL, and sets *@gsi to %NULL.
 */
void
nc_galaxy_shape_interp_clear (NcGalaxyShapeInterp **gsi)
{
  g_clear_object (gsi);
}

/**
 * nc_galaxy_shape_interp_peek_tensor:
 * @gsi: a #NcGalaxyShapeInterp
 *
 * Returns: (transfer none): the #NcmSpectralTensor of @gsi.
 */
NcmSpectralTensor *
nc_galaxy_shape_interp_peek_tensor (NcGalaxyShapeInterp *gsi)
{
  return gsi->tensor;
}

/**
 * nc_galaxy_shape_interp_get_g_max:
 * @gsi: a #NcGalaxyShapeInterp
 *
 * Gets the range of @gsi: nc_galaxy_shape_interp_eval() and
 * nc_galaxy_shape_interp_eval_array() hold for $|g| \le g_\mathrm{max}$, and they do not
 * check it. nc_galaxy_shape_interp_in_range() tests one shear; a caller with many shears
 * may compare $|g|^2$ with $g_\mathrm{max}^2$ itself.
 *
 * Returns: $g_\mathrm{max}$, the upper end of $\rho$ minus the center.
 */
gdouble
nc_galaxy_shape_interp_get_g_max (NcGalaxyShapeInterp *gsi)
{
  return gsi->g_max;
}

/**
 * nc_galaxy_shape_interp_get_n_pop:
 * @gsi: a #NcGalaxyShapeInterp
 *
 * Returns: the number of population variables of @gsi.
 */
guint
nc_galaxy_shape_interp_get_n_pop (NcGalaxyShapeInterp *gsi)
{
  return gsi->n_pop;
}

/**
 * nc_galaxy_shape_interp_get_pop_range:
 * @gsi: a #NcGalaxyShapeInterp
 * @i: the population variable, below nc_galaxy_shape_interp_get_n_pop()
 * @lb: (out): the lower end of its range
 * @ub: (out): the upper end of its range
 *
 * Gets the range of the population variable @i.
 */
void
nc_galaxy_shape_interp_get_pop_range (NcGalaxyShapeInterp *gsi, const guint i, gdouble *lb, gdouble *ub)
{
  g_assert_cmpuint (i, <, gsi->n_pop);

  ncm_spectral_tensor_get_range (gsi->tensor, 2 + i, lb, ub);
}

/**
 * nc_galaxy_shape_interp_in_range:
 * @gsi: a #NcGalaxyShapeInterp
 * @g_1: the first component of the shear
 * @g_2: the second component of the shear
 *
 * Tests whether the shear (@g_1, @g_2) is in the range of @gsi.
 *
 * Returns: whether $|g|^2 \le g_\mathrm{max}^2$.
 */
gboolean
nc_galaxy_shape_interp_in_range (NcGalaxyShapeInterp *gsi, const gdouble g_1, const gdouble g_2)
{
  return !(g_1 * g_1 + g_2 * g_2 > gsi->g_max * gsi->g_max);
}

/**
 * nc_galaxy_shape_interp_eval:
 * @gsi: a #NcGalaxyShapeInterp
 * @g_1: the first component of the shear
 * @g_2: the second component of the shear
 * @pop: (element-type gdouble) (nullable): the values of the population variables
 *
 * Evaluates $\ln P$ at the shear (@g_1, @g_2), in the frame of the components of the
 * observed ellipticity, and at the population variables @pop, each inside its range. The
 * shear must have $|g| \le g_\mathrm{max}$ (nc_galaxy_shape_interp_get_g_max()). @pop may
 * be %NULL when @gsi has no population variable; otherwise a @pop with a length other than
 * nc_galaxy_shape_interp_get_n_pop() aborts.
 *
 * Returns: $\ln P$.
 */
gdouble
nc_galaxy_shape_interp_eval (NcGalaxyShapeInterp *gsi, const gdouble g_1, const gdouble g_2, GArray *pop)
{
  const gdouble gf_1 = g_1 * gsi->frame_cos + g_2 * gsi->frame_sin - gsi->center;
  const gdouble gf_2 = g_2 * gsi->frame_cos - g_1 * gsi->frame_sin;
  const guint n_pop  = gsi->n_pop;
  gdouble x[NCM_SPECTRAL_TENSOR_MAX_VARS];

  x[0] = hypot (gf_1, gf_2);
  x[1] = atan2 (fabs (gf_2), gf_1);

  if (n_pop > 0)
  {
    g_assert_nonnull (pop);
    g_assert_cmpuint (pop->len, ==, n_pop);
    memcpy (&x[2], &g_array_index (pop, gdouble, 0), sizeof (gdouble) * n_pop);
  }

  return ncm_spectral_tensor_eval (gsi->tensor, 2 + n_pop, x);
}

/**
 * nc_galaxy_shape_interp_eval_array:
 * @gsi: a #NcGalaxyShapeInterp
 * @g: (element-type gdouble): the shears, the two components of each together
 * @pop: (element-type gdouble): the values of the population variables, the same for every shear
 * @work: (element-type gdouble): a work array
 * @ln_P: (out callee-allocates) (transfer full) (element-type gdouble): $\ln P$ at the shears
 *
 * Evaluates $\ln P$ at several shears, as nc_galaxy_shape_interp_eval(), in one call of
 * ncm_spectral_tensor_eval_slice_array(): the values agree with those of
 * nc_galaxy_shape_interp_eval() to rounding, not bit by bit. @pop is empty when @gsi has
 * no population variable, and a @pop with a length other than
 * nc_galaxy_shape_interp_get_n_pop() aborts. The call resizes @work and keeps nothing in
 * it; a C caller may pass in @ln_P an array to reuse, or a pointer to %NULL for a new one.
 */
void
nc_galaxy_shape_interp_eval_array (NcGalaxyShapeInterp *gsi, GArray *g, GArray *pop, GArray *work, GArray **ln_P)
{
  const guint m           = g->len / 2;
  const gdouble frame_cos = gsi->frame_cos;
  const gdouble frame_sin = gsi->frame_sin;
  const gdouble center    = gsi->center;
  const gdouble *gd       = &g_array_index (g, gdouble, 0);
  gdouble *x;
  guint q;

  g_assert_cmpuint (pop->len, ==, gsi->n_pop);

  g_array_set_size (work, 2 * m);
  x = &g_array_index (work, gdouble, 0);

  /* rho by sqrt in place of hypot (rho < 2 here) and psi by the vector atan2 */
  #pragma omp simd

  for (q = 0; q < m; q++)
  {
    const gdouble gf_1 = gd[2 * q] * frame_cos + gd[2 * q + 1] * frame_sin - center;
    const gdouble gf_2 = gd[2 * q + 1] * frame_cos - gd[2 * q] * frame_sin;

    x[2 * q]     = sqrt (gf_1 * gf_1 + gf_2 * gf_2);
    x[2 * q + 1] = atan2 (fabs (gf_2), gf_1);
  }

  ncm_spectral_tensor_eval_slice_array (gsi->tensor, pop, work, ln_P);
}

