/***************************************************************************
 *            nc_powspec_ml_transfer.c
 *
 *  Thu March 17 14:57:40 2016
 *  Copyright  2016  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * nc_powspec_ml_transfer.c
 * Copyright (C) 2016 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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
 * NcPowspecMLTransfer:
 *
 * Class for linear matter power spectrum from a transfer function.
 *
 * Provides a linear matter power spectrum as a function of mode $k$ and redshift $z$
 * using a transfer function $T(k)$ #NcTransferFunc and the growth function $D(z)$
 * #NcGrowthFunc, $$P(k, z) = P_{\text{prim}} (k) T(k)^2 D(z)^2,$$ where
 * $P_{\text{prim}} (k)$ is the primordial power spectrum #NcHIPrim.
 *
 * The spectrum at $z = 0$ is tabulated as $\ln P$ in $\ln k$, for $k$ from $10^{-8}$ to
 * $10^{8}\,\mathrm{Mpc}^{-1}$ restricted to the range of the primordial model, by B-splines
 * of order 8 (#NcmSplineBSpline with its pp-form), one on each interval between consecutive
 * break points of the primordial model, see nc_hiprim_get_lnk_breaks(); a model without
 * break points has one B-spline on the whole range. The knots of each B-spline follow from
 * the tolerance of the table, $10^{-9}$ in $\ln P$: the function is first expanded in
 * Chebyshev panels to that tolerance (#NcmSpectralPanelsBuilder with trimmed coefficients),
 * each panel gets one knot per coefficient it keeps, the spacing at the two ends of the
 * interval is one eighth of that of the panel there, and the spacing of the knots is graded
 * so that neighboring spacings differ by at most 10%. The value and the derivative in $k$
 * are read from that table: inside an interval $\ln P$ is continuous together with six
 * derivatives, and at a break point, where the B-splines on its two sides interpolate the
 * spectrum, it is continuous. Outside the table $\ln P$ continues linearly in $\ln k$,
 * with the value and the slope of the table at that end: the spectrum is a power law of
 * $k$ there, positive, and continuous with its first derivative at the end of the table.
 * It is an error when the spectrum is zero or not finite at a point of the table.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/powspec/nc_powspec_ml_transfer.h"
#include "nc/primordial/nc_hiprim.h"
#include "ncm/spline/ncm_spline_bspline.h"
#include "ncm/algebra/ncm_spectral_panels.h"
#include "ncm/algebra/ncm_spectral_panels_builder.h"

/* Tolerance of the table of ln P, a relative tolerance of P, and the order of its B-splines */
#define NC_POWSPEC_ML_TRANSFER_TABLE_TOL (1.0e-9)
#define NC_POWSPEC_ML_TRANSFER_TABLE_ORDER (8)
/* Fraction of the tolerance given to the coefficients the panels leave out */
#define NC_POWSPEC_ML_TRANSFER_TRIM_FRAC (0.9)
/* Largest slope of the knot spacing as a function of ln k, ln (1.1): 10% per knot */
#define NC_POWSPEC_ML_TRANSFER_KNOT_GRADING (0.09531017980432486)
/* Ratio of the knot spacing of an end panel to the spacing at that end of a B-spline */
#define NC_POWSPEC_ML_TRANSFER_END_SPACING (8.0)

struct _NcPowspecMLTransfer
{
  /*< private > */
  NcPowspecML parent_instance;
  NcTransferFunc *tf;
  NcGrowthFunc *gf;
  gdouble Pm_k2Pzeta;
  /* NcmSpline: B-splines of ln P at z = 0 in ln k with their pp-form, one per interval */
  GPtrArray *lnPk;
  /* gdouble: break points of the primordial model inside the table, increasing */
  GArray *breaks;
  /* The two ends of the table in ln k, and ln P and its slope in ln k at each of them */
  gdouble lnk_lb;
  gdouble lnk_ub;
  gdouble lnPk_lb;
  gdouble lnPk_ub;
  gdouble dlnPk_lb;
  gdouble dlnPk_ub;
  /* Expands ln P on an interval to place its knots */
  NcmSpectralPanelsBuilder *builder;
  NcmSpectralPanels *panels;
  /* gdouble: pieces of the knot spacing, each start, length, spacing at the start, slope */
  GArray *segs;
  /* gdouble: the knots of one B-spline */
  GArray *knots;
};

enum
{
  PROP_0,
  PROP_TRANSFER,
  PROP_GROWTH,
  PROP_SIZE
};

G_DEFINE_TYPE (NcPowspecMLTransfer, nc_powspec_ml_transfer, NC_TYPE_POWSPEC_ML)

static void
nc_powspec_ml_transfer_init (NcPowspecMLTransfer *ps_mlt)
{
  ps_mlt->tf         = NULL;
  ps_mlt->gf         = NULL;
  ps_mlt->Pm_k2Pzeta = 0.0;
  ps_mlt->lnPk       = NULL;
  ps_mlt->breaks     = NULL;
  ps_mlt->lnk_lb     = 0.0;
  ps_mlt->lnk_ub     = 0.0;
  ps_mlt->lnPk_lb    = 0.0;
  ps_mlt->lnPk_ub    = 0.0;
  ps_mlt->dlnPk_lb   = 0.0;
  ps_mlt->dlnPk_ub   = 0.0;
  ps_mlt->builder    = NULL;
  ps_mlt->panels     = NULL;
  ps_mlt->segs       = NULL;
  ps_mlt->knots      = NULL;
}

static void
_nc_powspec_ml_transfer_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (object);

  g_return_if_fail (NC_IS_POWSPEC_ML_TRANSFER (object));

  switch (prop_id)
  {
    case PROP_TRANSFER:
      nc_powspec_ml_transfer_set_tf (ps_mlt, g_value_get_object (value));
      break;
    case PROP_GROWTH:
      nc_powspec_ml_transfer_set_gf (ps_mlt, g_value_get_object (value));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_powspec_ml_transfer_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (object);

  g_return_if_fail (NC_IS_POWSPEC_ML_TRANSFER (object));

  switch (prop_id)
  {
    case PROP_TRANSFER:
      g_value_set_object (value, nc_powspec_ml_transfer_peek_tf (ps_mlt));
      break;
    case PROP_GROWTH:
      g_value_set_object (value, nc_powspec_ml_transfer_peek_gf (ps_mlt));
      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_powspec_ml_transfer_constructed (GObject *object)
{
  /* Chain up : start */
  G_OBJECT_CLASS (nc_powspec_ml_transfer_parent_class)->constructed (object);
  {
    NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (object);

    if (ps_mlt->gf == NULL)
      ps_mlt->gf = nc_growth_func_new ();
  }
}

static void
_nc_powspec_ml_transfer_dispose (GObject *object)
{
  NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (object);

  nc_transfer_func_clear (&ps_mlt->tf);
  nc_growth_func_clear (&ps_mlt->gf);
  g_clear_pointer (&ps_mlt->lnPk, g_ptr_array_unref);
  g_clear_pointer (&ps_mlt->breaks, g_array_unref);
  ncm_spectral_panels_builder_clear (&ps_mlt->builder);
  ncm_spectral_panels_clear (&ps_mlt->panels);
  g_clear_pointer (&ps_mlt->segs, g_array_unref);
  g_clear_pointer (&ps_mlt->knots, g_array_unref);

  /* Chain up : end */
  G_OBJECT_CLASS (nc_powspec_ml_transfer_parent_class)->dispose (object);
}

static void
_nc_powspec_ml_transfer_finalize (GObject *object)
{
  /* Chain up : end */
  G_OBJECT_CLASS (nc_powspec_ml_transfer_parent_class)->finalize (object);
}

static void _nc_powspec_ml_transfer_prepare (NcmPowspec *powspec, NcmModel *model);
static gdouble _nc_powspec_ml_transfer_eval (NcmPowspec *powspec, NcmModel *model, const gdouble z, const gdouble k);
static void _nc_powspec_ml_transfer_eval_vec (NcmPowspec *powspec, NcmModel *model, const gdouble z, NcmVector *k, NcmVector *Pk);
static gdouble _nc_powspec_ml_transfer_deriv_z (NcmPowspec *powspec, NcmModel *model, const gdouble z, const gdouble k);
static gdouble _nc_powspec_ml_transfer_deriv_k (NcmPowspec *powspec, NcmModel *model, const gdouble z, const gdouble k);
static void _nc_powspec_ml_transfer_get_nknots (NcmPowspec *powspec, guint *Nz, guint *Nk);

static void
nc_powspec_ml_transfer_class_init (NcPowspecMLTransferClass *klass)
{
  GObjectClass *object_class     = G_OBJECT_CLASS (klass);
  NcmPowspecClass *powspec_class = NCM_POWSPEC_CLASS (klass);

  object_class->set_property = &_nc_powspec_ml_transfer_set_property;
  object_class->get_property = &_nc_powspec_ml_transfer_get_property;

  object_class->constructed = &_nc_powspec_ml_transfer_constructed;

  object_class->dispose  = &_nc_powspec_ml_transfer_dispose;
  object_class->finalize = &_nc_powspec_ml_transfer_finalize;

  /**
   * NcPowspecMLTransfer:transfer:
   *
   * The transfer function $T(k)$ used to compute $P(k,z)$.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_TRANSFER,
                                   g_param_spec_object ("transfer",
                                                        NULL,
                                                        "Transfer function",
                                                        NC_TYPE_TRANSFER_FUNC,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcPowspecMLTransfer:growth:
   *
   * The growth function $D(z)$ used to compute $P(k,z)$.
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_GROWTH,
                                   g_param_spec_object ("growth",
                                                        NULL,
                                                        "Growth function",
                                                        NC_TYPE_GROWTH_FUNC,
                                                        G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  powspec_class->prepare    = &_nc_powspec_ml_transfer_prepare;
  powspec_class->eval       = &_nc_powspec_ml_transfer_eval;
  powspec_class->eval_vec   = &_nc_powspec_ml_transfer_eval_vec;
  powspec_class->deriv_z    = &_nc_powspec_ml_transfer_deriv_z;
  powspec_class->deriv_k    = &_nc_powspec_ml_transfer_deriv_k;
  powspec_class->get_nknots = &_nc_powspec_ml_transfer_get_nknots;
}

typedef struct _NcPowspecMLTransferArg
{
  NcHICosmo *cosmo;
  NcHIPrim *prim;
  NcTransferFunc *tf;
  gdouble h;
  gdouble Pm_k2Pzeta;
} NcPowspecMLTransferArg;

static gint _nc_powspec_ml_transfer_cmp (gconstpointer a, gconstpointer b);
static gdouble _nc_powspec_ml_transfer_lnpk (NcPowspecMLTransferArg *arg, const gdouble lnk);
static void _nc_powspec_ml_transfer_eval_lnpk (gpointer user_data, guint i, gdouble lnk, NcmVector *fval);
static void _nc_powspec_ml_transfer_place_knots (NcPowspecMLTransfer *ps_mlt, const gdouble a, const gdouble b);

static void
_nc_powspec_ml_transfer_prepare (NcmPowspec *powspec, NcmModel *model)
{
  NcHICosmo *cosmo            = NC_HICOSMO (model);
  NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (powspec);

  g_assert (NC_IS_HICOSMO (model));
  g_assert (ncm_model_peek_submodel_by_mid (model, nc_hiprim_id ()) != NULL);

  nc_growth_func_prepare_if_needed (ps_mlt->gf, cosmo);
  nc_transfer_func_prepare_if_needed (ps_mlt->tf, cosmo);

  {
    const gdouble RH = nc_hicosmo_RH_Mpc (cosmo);

    ps_mlt->Pm_k2Pzeta = (2.0 * M_PI * M_PI) * gsl_pow_2 ((2.0 / 5.0) * nc_growth_func_get_dust_norma_Da0 (ps_mlt->gf) / nc_hicosmo_Omega_m0 (cosmo)) * gsl_pow_4 (RH);
  }

  {
    NcPowspecMLTransferArg arg = {cosmo, nc_hicosmo_peek_prim (cosmo), ps_mlt->tf, nc_hicosmo_h (cosmo), ps_mlt->Pm_k2Pzeta};
    gdouble lnk_lb             = -8.0 * M_LN10;
    gdouble lnk_ub             = +8.0 * M_LN10;
    guint n_breaks             = 0;
    guint i, j;

    /* Sample only where the primordial model is defined, see nc_hiprim_get_lnk_range() */
    {
      gdouble prim_lnk_min, prim_lnk_max;

      nc_hiprim_get_lnk_range (arg.prim, &prim_lnk_min, &prim_lnk_max);

      lnk_lb = GSL_MAX_DBL (lnk_lb, prim_lnk_min);
      lnk_ub = GSL_MIN_DBL (lnk_ub, prim_lnk_max);

      if (lnk_lb >= lnk_ub)
        g_error ("_nc_powspec_ml_transfer_prepare: the primordial model is defined on "
                 "ln k in [%g, %g], which does not overlap the range needed here, [%g, %g].",
                 prim_lnk_min, prim_lnk_max, -8.0 * M_LN10, 8.0 * M_LN10);
    }

    if (ps_mlt->builder == NULL)
    {
      ps_mlt->builder = ncm_spectral_panels_builder_new ();
      ps_mlt->panels  = ncm_spectral_panels_new (1);
      ps_mlt->segs    = g_array_new (FALSE, FALSE, sizeof (gdouble));
      ps_mlt->knots   = g_array_new (FALSE, FALSE, sizeof (gdouble));
      ps_mlt->lnPk    = g_ptr_array_new_with_free_func ((GDestroyNotify) ncm_spline_free);

      /* ln k is negative below 1 / Mpc */
      ncm_spectral_panels_builder_set_min_panels_per_efold (ps_mlt->builder, 0.0);
      ncm_spectral_panels_builder_set_trim_frac (ps_mlt->builder, NC_POWSPEC_ML_TRANSFER_TRIM_FRAC);
    }

    /* The break points inside the table, in increasing order */
    nc_hiprim_get_lnk_breaks (arg.prim, &ps_mlt->breaks);
    g_array_sort (ps_mlt->breaks, &_nc_powspec_ml_transfer_cmp);

    for (i = 0; i < ps_mlt->breaks->len; i++)
    {
      const gdouble lnk_b = g_array_index (ps_mlt->breaks, gdouble, i);

      if ((lnk_b > ((n_breaks == 0) ? lnk_lb : g_array_index (ps_mlt->breaks, gdouble, n_breaks - 1))) && (lnk_b < lnk_ub))
        g_array_index (ps_mlt->breaks, gdouble, n_breaks++) = lnk_b;
    }

    g_array_set_size (ps_mlt->breaks, n_breaks);

    for (i = 0; i <= n_breaks; i++)
    {
      const gdouble a = (i == 0) ? lnk_lb : g_array_index (ps_mlt->breaks, gdouble, i - 1);
      const gdouble b = (i == n_breaks) ? lnk_ub : g_array_index (ps_mlt->breaks, gdouble, i);
      NcmVector *xv, *yv;

      if (i == ps_mlt->lnPk->len)
      {
        NcmSplineBSpline *sbs = ncm_spline_bspline_new (NC_POWSPEC_ML_TRANSFER_TABLE_ORDER);

        ncm_spline_bspline_set_pp_form (sbs, TRUE);
        g_ptr_array_add (ps_mlt->lnPk, sbs);
      }

      ncm_spectral_panels_builder_build (ps_mlt->builder, &_nc_powspec_ml_transfer_eval_lnpk, &arg, a, b, NULL, NULL, NULL,
                                         0.0, NC_POWSPEC_ML_TRANSFER_TABLE_TOL, ps_mlt->panels);
      _nc_powspec_ml_transfer_place_knots (ps_mlt, a, b);

      xv = ncm_vector_new (ps_mlt->knots->len);
      yv = ncm_vector_new (ps_mlt->knots->len);

      for (j = 0; j < ps_mlt->knots->len; j++)
      {
        const gdouble lnk = g_array_index (ps_mlt->knots, gdouble, j);

        ncm_vector_set (xv, j, lnk);
        ncm_vector_set (yv, j, _nc_powspec_ml_transfer_lnpk (&arg, lnk));
      }

      ncm_spline_set (NCM_SPLINE (g_ptr_array_index (ps_mlt->lnPk, i)), xv, yv, TRUE);

      ncm_vector_free (xv);
      ncm_vector_free (yv);
    }

    g_ptr_array_set_size (ps_mlt->lnPk, n_breaks + 1);

    {
      NcmSpline *first = NCM_SPLINE (g_ptr_array_index (ps_mlt->lnPk, 0));
      NcmSpline *last  = NCM_SPLINE (g_ptr_array_index (ps_mlt->lnPk, n_breaks));

      ps_mlt->lnk_lb   = lnk_lb;
      ps_mlt->lnk_ub   = lnk_ub;
      ps_mlt->lnPk_lb  = ncm_spline_eval (first, lnk_lb);
      ps_mlt->lnPk_ub  = ncm_spline_eval (last, lnk_ub);
      ps_mlt->dlnPk_lb = ncm_spline_eval_deriv (first, lnk_lb);
      ps_mlt->dlnPk_ub = ncm_spline_eval_deriv (last, lnk_ub);
    }
  }
}

static gint
_nc_powspec_ml_transfer_cmp (gconstpointer a, gconstpointer b)
{
  const gdouble x = *(const gdouble *) a;
  const gdouble y = *(const gdouble *) b;

  return (x > y) - (x < y);
}

/* ln P at z = 0 and the wavenumber exp (lnk); it is an error when it is not finite, as for P = 0 */
static gdouble
_nc_powspec_ml_transfer_lnpk (NcPowspecMLTransferArg *arg, const gdouble lnk)
{
  const gdouble k   = exp (lnk);
  const gdouble tf  = nc_transfer_func_eval (arg->tf, arg->cosmo, k / arg->h);
  const gdouble lnp = lnk + nc_hiprim_lnSA_powspec_lnk (arg->prim, lnk) + log (arg->Pm_k2Pzeta * tf * tf);

  if (!gsl_finite (lnp))
    g_error ("_nc_powspec_ml_transfer_prepare: the logarithm of the power spectrum is not finite at k = %g, ln P = %g.", k, lnp);

  return lnp;
}

static void
_nc_powspec_ml_transfer_eval_lnpk (gpointer user_data, guint i, gdouble lnk, NcmVector *fval)
{
  ncm_vector_set (fval, 0, _nc_powspec_ml_transfer_lnpk ((NcPowspecMLTransferArg *) user_data, lnk));
}

/* Appends to segs a piece of the knot spacing: h (x) = h0 + slope (x - x0) on [x0, x0 + w] */
static void
_nc_powspec_ml_transfer_add_seg (GArray *segs, const gdouble x0, const gdouble w, const gdouble h0, const gdouble slope)
{
  if (w > 0.0)
  {
    const gdouble seg[4] = {x0, w, h0, slope};

    g_array_append_vals (segs, seg, 4);
  }
}

/* The integral of 1 / h over a piece of length w, spacing h0 at its start and the given slope */
static gdouble
_nc_powspec_ml_transfer_seg_count (const gdouble w, const gdouble h0, const gdouble slope)
{
  return (slope == 0.0) ? w / h0 : log1p (slope * w / h0) / slope;
}

/*
 * Places the knots of one B-spline on [a, b] from the panels of ln P on that interval, into
 * ps_mlt->knots. Panel i, on [a_i, b_i] with N_i coefficients, asks for the spacing
 * h_i = (b_i - a_i) / N_i, and the two ends ask for h_a = h_0 / F at a and h_b = h_last / F
 * at b, F NC_POWSPEC_ML_TRANSFER_END_SPACING: a B-spline has knots on one side only at its
 * ends and needs them closer there.
 * The spacing used is h (x) = min [h_a + L (x - a), h_b + L (b - x), min_i (h_i + L d_i (x))],
 * d_i the distance from x to panel i and L NC_POWSPEC_ML_TRANSFER_KNOT_GRADING, so that it
 * never grows faster than L: on a panel it is the smallest of h_i, a line of slope L from the
 * graded spacing at its left end and a line of slope -L to the one at its right end. The
 * knots are the points where the integral of 1 / h from a reaches equal steps, the number of
 * steps being that integral rounded up, at least the order of the B-spline.
 */
static void
_nc_powspec_ml_transfer_place_knots (NcPowspecMLTransfer *ps_mlt, const gdouble a, const gdouble b)
{
  NcmSpectralPanels *sp = ps_mlt->panels;
  const guint np        = ncm_spectral_panels_get_n_panels (sp);
  const gdouble L       = NC_POWSPEC_ML_TRANSFER_KNOT_GRADING;
  GArray *segs          = ps_mlt->segs;
  GArray *knots         = ps_mlt->knots;
  gdouble total         = 0.0, step, next, count = 0.0, limit;
  guint n_int, i;

  /* Per panel: its spacing, then the graded spacings that reach its left and its right end */
  g_array_set_size (knots, 3 * np);

  for (i = 0; i < np; i++)
  {
    gdouble pa, pb;
    guint N;

    ncm_spectral_panels_peek_panel (sp, i, &pa, &pb, &N);
    g_array_index (knots, gdouble, 3 * i) = (pb - pa) / N;
  }

  limit = g_array_index (knots, gdouble, 0) / NC_POWSPEC_ML_TRANSFER_END_SPACING;

  for (i = 0; i < np; i++)
  {
    gdouble pa, pb;
    guint N;

    ncm_spectral_panels_peek_panel (sp, i, &pa, &pb, &N);
    g_array_index (knots, gdouble, 3 * i + 1) = limit;
    limit                                     = MIN (g_array_index (knots, gdouble, 3 * i), limit + L * (pb - pa));
  }

  limit = g_array_index (knots, gdouble, 3 * (np - 1)) / NC_POWSPEC_ML_TRANSFER_END_SPACING;

  for (i = np; i-- > 0;)
  {
    gdouble pa, pb;
    guint N;

    ncm_spectral_panels_peek_panel (sp, i, &pa, &pb, &N);
    g_array_index (knots, gdouble, 3 * i + 2) = limit;
    limit                                     = MIN (g_array_index (knots, gdouble, 3 * i), limit + L * (pb - pa));
  }

  g_array_set_size (segs, 0);

  for (i = 0; i < np; i++)
  {
    const gdouble hc = g_array_index (knots, gdouble, 3 * i);
    const gdouble hl = g_array_index (knots, gdouble, 3 * i + 1);
    const gdouble hr = g_array_index (knots, gdouble, 3 * i + 2);
    gdouble pa, pb, x1, x2;
    guint N;

    ncm_spectral_panels_peek_panel (sp, i, &pa, &pb, &N);

    x1 = (hl < hc) ? MIN (pa + (hc - hl) / L, pb) : pa;
    x2 = (hr < hc) ? MAX (pb - (hc - hr) / L, pa) : pb;

    if (x1 <= x2)
    {
      _nc_powspec_ml_transfer_add_seg (segs, pa, x1 - pa, hl, L);
      _nc_powspec_ml_transfer_add_seg (segs, x1, x2 - x1, hc, 0.0);
      _nc_powspec_ml_transfer_add_seg (segs, x2, pb - x2, hc, -L);
    }
    else
    {
      /* The two lines meet below h_i */
      const gdouble xc = CLAMP (0.5 * ((hr - hl) / L + pa + pb), pa, pb);

      _nc_powspec_ml_transfer_add_seg (segs, pa, xc - pa, hl, L);
      _nc_powspec_ml_transfer_add_seg (segs, xc, pb - xc, hr + L * (pb - xc), -L);
    }
  }

  for (i = 0; i < segs->len / 4; i++)
  {
    const gdouble *seg = &g_array_index (segs, gdouble, 4 * i);

    total += _nc_powspec_ml_transfer_seg_count (seg[1], seg[2], seg[3]);
  }

  n_int = MAX ((guint) ceil (total), NC_POWSPEC_ML_TRANSFER_TABLE_ORDER);
  step  = total / n_int;
  next  = step;

  g_array_set_size (knots, 0);
  g_array_append_val (knots, a);

  for (i = 0; (i < segs->len / 4) && (knots->len < n_int); i++)
  {
    const gdouble *seg      = &g_array_index (segs, gdouble, 4 * i);
    const gdouble seg_count = _nc_powspec_ml_transfer_seg_count (seg[1], seg[2], seg[3]);

    while ((knots->len < n_int) && (next <= count + seg_count))
    {
      const gdouble dc = next - count;
      const gdouble x  = seg[0] + ((seg[3] == 0.0) ? seg[2] * dc : seg[2] * expm1 (seg[3] * dc) / seg[3]);

      g_array_append_val (knots, x);
      next += step;
    }

    count += seg_count;
  }

  g_array_append_val (knots, b);
}

/* The B-spline of the interval between break points that contains lnk, a point of the table */
static inline NcmSpline *
_nc_powspec_ml_transfer_peek_lnpk (NcPowspecMLTransfer *ps_mlt, const gdouble lnk)
{
  const guint n_breaks = ps_mlt->breaks->len;
  guint i              = 0;

  while ((i < n_breaks) && (lnk >= g_array_index (ps_mlt->breaks, gdouble, i)))
    i++;

  return NCM_SPLINE (g_ptr_array_index (ps_mlt->lnPk, i));
}

/*
 * ln P at z = 0 and the wavenumber exp (lnk): from the table, and outside it on the line
 * through the end of the table with the slope of the table there.
 */
static inline gdouble
_nc_powspec_ml_transfer_lnpk0 (NcPowspecMLTransfer *ps_mlt, const gdouble lnk)
{
  if (G_UNLIKELY (lnk < ps_mlt->lnk_lb))
    return ps_mlt->lnPk_lb + ps_mlt->dlnPk_lb * (lnk - ps_mlt->lnk_lb);
  else if (G_UNLIKELY (lnk > ps_mlt->lnk_ub))
    return ps_mlt->lnPk_ub + ps_mlt->dlnPk_ub * (lnk - ps_mlt->lnk_ub);

  return ncm_spline_eval (_nc_powspec_ml_transfer_peek_lnpk (ps_mlt, lnk), lnk);
}

/* The slope of ln P in ln k at z = 0, constant outside the table */
static inline gdouble
_nc_powspec_ml_transfer_dlnpk0 (NcPowspecMLTransfer *ps_mlt, const gdouble lnk)
{
  if (G_UNLIKELY (lnk < ps_mlt->lnk_lb))
    return ps_mlt->dlnPk_lb;
  else if (G_UNLIKELY (lnk > ps_mlt->lnk_ub))
    return ps_mlt->dlnPk_ub;

  return ncm_spline_eval_deriv (_nc_powspec_ml_transfer_peek_lnpk (ps_mlt, lnk), lnk);
}

static gdouble
_nc_powspec_ml_transfer_eval (NcmPowspec *powspec, NcmModel *model, const gdouble z, const gdouble k)
{
  NcHICosmo *cosmo            = NC_HICOSMO (model);
  NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (powspec);
  const gdouble growth        = nc_growth_func_eval (ps_mlt->gf, cosmo, z);
  const gdouble pk            = exp (_nc_powspec_ml_transfer_lnpk0 (ps_mlt, log (k)));

  return growth * growth * pk;
}

static void
_nc_powspec_ml_transfer_eval_vec (NcmPowspec *powspec, NcmModel *model, const gdouble z, NcmVector *k, NcmVector *Pk)
{
  NcHICosmo *cosmo            = NC_HICOSMO (model);
  NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (powspec);
  const gdouble growth        = nc_growth_func_eval (ps_mlt->gf, cosmo, z);
  const gdouble gf2           = gsl_pow_2 (growth);
  const guint len             = ncm_vector_len (k);
  guint i;

  for (i = 0; i < len; i++)
  {
    const gdouble pk = exp (_nc_powspec_ml_transfer_lnpk0 (ps_mlt, log (ncm_vector_get (k, i))));

    ncm_vector_set (Pk, i, pk * gf2);
  }
}

static gdouble
_nc_powspec_ml_transfer_deriv_z (NcmPowspec *powspec, NcmModel *model, const gdouble z, const gdouble k)
{
  NcHICosmo *cosmo            = NC_HICOSMO (model);
  NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (powspec);
  const gdouble growth        = nc_growth_func_eval (ps_mlt->gf, cosmo, z);
  const gdouble deriv_growth  = nc_growth_func_eval_deriv (ps_mlt->gf, cosmo, z);
  const gdouble pk            = exp (_nc_powspec_ml_transfer_lnpk0 (ps_mlt, log (k)));

  return pk * 2.0 * growth * deriv_growth;
}

static gdouble
_nc_powspec_ml_transfer_deriv_k (NcmPowspec *powspec, NcmModel *model, const gdouble z, const gdouble k)
{
  NcHICosmo *cosmo            = NC_HICOSMO (model);
  NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (powspec);
  const gdouble growth        = nc_growth_func_eval (ps_mlt->gf, cosmo, z);
  const gdouble gf2           = gsl_pow_2 (growth);
  const gdouble lnk           = log (k);
  const gdouble dpk_dlnk      = exp (_nc_powspec_ml_transfer_lnpk0 (ps_mlt, lnk)) * _nc_powspec_ml_transfer_dlnpk0 (ps_mlt, lnk);

  return gf2 * dpk_dlnk / k;
}

static void
_nc_powspec_ml_transfer_get_nknots (NcmPowspec *powspec, guint *Nz, guint *Nk)
{
  NcPowspecMLTransfer *ps_mlt = NC_POWSPEC_ML_TRANSFER (powspec);
  guint i;

  Nz[0] = 20;
  Nk[0] = 0;

  for (i = 0; i < ps_mlt->lnPk->len; i++)
    Nk[0] += ncm_vector_len (ncm_spline_peek_xv (NCM_SPLINE (g_ptr_array_index (ps_mlt->lnPk, i))));
}

/**
 * nc_powspec_ml_transfer_new:
 * @tf: a #NcTransferFunc
 *
 * Creates a new #NcPowspecMLTransfer from the transfer
 * function @tf.
 *
 * Returns: (transfer full): the newly created #NcPowspecMLTransfer.
 */
NcPowspecMLTransfer *
nc_powspec_ml_transfer_new (NcTransferFunc *tf)
{
  NcPowspecMLTransfer *ps_mlt = g_object_new (NC_TYPE_POWSPEC_ML_TRANSFER,
                                              "transfer", tf,
                                              NULL);

  return ps_mlt;
}

/**
 * nc_powspec_ml_transfer_set_tf:
 * @ps_mlt: a #NcPowspecMLTransfer
 * @tf: a #NcTransferFunc
 *
 * Sets the #NcTransferFunc to @tf.
 *
 */
void
nc_powspec_ml_transfer_set_tf (NcPowspecMLTransfer *ps_mlt, NcTransferFunc *tf)
{
  g_clear_object (&ps_mlt->tf);
  ps_mlt->tf = nc_transfer_func_ref (tf);
}

/**
 * nc_powspec_ml_transfer_set_gf:
 * @ps_mlt: a #NcPowspecMLTransfer
 * @gf: a #NcGrowthFunc
 *
 * Sets the #NcGrowthFunc to @gf.
 *
 */
void
nc_powspec_ml_transfer_set_gf (NcPowspecMLTransfer *ps_mlt, NcGrowthFunc *gf)
{
  g_clear_object (&ps_mlt->gf);
  ps_mlt->gf = nc_growth_func_ref (gf);
}

/**
 * nc_powspec_ml_transfer_peek_tf:
 * @ps_mlt: a #NcPowspecMLTransfer
 *
 * Peeks the #NcTransferFunc inside @ps_mlt.
 *
 * Returns: (transfer none): the #NcTransferFunc inside @ps_mlt.
 */
NcTransferFunc *
nc_powspec_ml_transfer_peek_tf (NcPowspecMLTransfer *ps_mlt)
{
  return ps_mlt->tf;
}

/**
 * nc_powspec_ml_transfer_peek_gf:
 * @ps_mlt: a #NcPowspecMLTransfer
 *
 * Peeks the #NcGrowthFunc inside @ps_mlt.
 *
 * Returns: (transfer none): the #NcGrowthFunc inside @ps_mlt.
 */
NcGrowthFunc *
nc_powspec_ml_transfer_peek_gf (NcPowspecMLTransfer *ps_mlt)
{
  return ps_mlt->gf;
}

