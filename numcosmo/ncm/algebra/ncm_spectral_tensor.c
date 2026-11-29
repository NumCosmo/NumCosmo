/***************************************************************************
 *            ncm_spectral_tensor.c
 *
 *  Thu Nov 19 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * numcosmo
 * Copyright (C) Sandro Dias Pinto Vitenti 2026 <vitenti@uel.br>
 * Copyright (C) Caio Lima de Oliveira 2026 <caiolimadeoliveira@pm.me>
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
 * NcmSpectralTensor:
 *
 * Tensor-product Chebyshev series of a function of several variables on a divided domain.
 *
 * A smooth scalar function of several variables that is expensive to evaluate can be
 * tabulated once and recomputed from the table. An #NcmSpectralTensor is such a table: it
 * divides the domain of the function into panels and stores, for each panel, the
 * coefficients of a tensor product of Chebyshev series. The value of the function at a
 * point is approximated by the sum of the series of the panel that contains the point. The
 * class #NcmSpectralTensorBuilder computes the table from the function, with an estimated
 * error below a requested tolerance; the table can also be filled by hand.
 *
 * The table approximates a real function $F (x_0, \dots, x_{n - 1})$ of $n$ variables, the
 * property #NcmSpectralTensor:n-vars, on the domain
 * $$\Omega \equiv [a_0, b_0] \times [a_1, b_1] \times \dots \times [a_{n - 1}, b_{n - 1}].$$
 * The table divides $\Omega$ recursively, and the subdomains form a tree. Each node of the
 * tree has a subdomain, the Cartesian product of one interval per variable. The interval
 * of a node in variable $i$ is $[p_i, q_i]$. The subdomain of the root is $\Omega$, so for
 * the root $p_i = a_i$ and $q_i = b_i$. A node has one of the three kinds of
 * #NcmSpectralTensorNodeKind, and only a split node has children. A split node divides its
 * subdomain along one variable $i$: with the interior edges
 * $p_i < e_1 < \dots < e_{m - 1} < q_i$, its $m$ children have the intervals
 * $[p_i, e_1], [e_1, e_2], \dots, [e_{m - 1}, q_i]$ in variable $i$ and the intervals of
 * the node in the other variables. A panel node is not divided and holds a series. An
 * empty node is not divided and holds no series. The panels of a table with no empty node
 * cover $\Omega$ and intersect only on their boundaries.
 *
 * A panel is the subdomain of a panel node,
 * $$\mathcal{P} \equiv [p_0, q_0] \times [p_1, q_1] \times \dots \times [p_{n - 1}, q_{n - 1}],$$
 * together with its series. For $(x_0, \dots, x_{n - 1}) \in \mathcal{P}$ the table
 * approximates
 * $$F (x_0, \dots, x_{n - 1}) \approx \sum_{k_0 = 0}^{K_0 - 1} \dots \sum_{k_{n - 1} = 0}^{K_{n - 1} - 1} c^{k_0 \dots k_{n - 1}} \prod_{i = 0}^{n - 1} T_{k_i} (s_i),$$
 * where $T_k$ is the Chebyshev polynomial of the first kind and degree $k$,
 * $s_i = (2 x_i - p_i - q_i) / (q_i - p_i)$, $K_i \ge 1$ is the number of coefficients of
 * the panel in variable $i$, and $c^{k_0 \dots k_{n - 1}}$ are its coefficients. The
 * numbers $K_i$ may differ between variables and between panels. The coefficients of a
 * panel are stored with the first variable running fastest: the coefficient
 * $c^{k_0 \dots k_{n - 1}}$ is at position $k_0 + K_0 (k_1 + K_1 (k_2 + \dots))$.
 *
 * A panel stores its series in one of the formats #NcmSpectralTensorPanelFormat. A panel of
 * format %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE stores the coefficients. A panel of format
 * %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER stores a Tucker decomposition of them, a core
 * $g^{\nu_0 \dots \nu_{n - 1}}$ with $r_i \le K_i$ entries in variable $i$ and one factor
 * $U_i$ of $K_i \times r_i$ entries per variable,
 * $$c^{k_0 \dots k_{n - 1}} = \sum_{\nu_0 = 0}^{r_0 - 1} \dots \sum_{\nu_{n - 1} = 0}^{r_{n - 1} - 1} g^{\nu_0 \dots \nu_{n - 1}} \prod_{i = 0}^{n - 1} U_i{}^{k_i}{}_{\nu_i},$$
 * which holds $\sum_i K_i r_i + \prod_i r_i$ numbers instead of $\prod_i K_i$. The
 * ranks $r_i$ may differ between variables and between panels. The function
 * ncm_spectral_tensor_set_panel_tucker() fills a panel in this format.
 *
 * Nodes are numbered from 0, the root, in the order they are created, and the children of
 * a split node have consecutive numbers. A panel node also has a panel number, from 0, in
 * the order the series are set. To fill the table by hand,
 * ncm_spectral_tensor_set_domain() sets $\Omega$ and makes the root an empty node,
 * ncm_spectral_tensor_split() makes an empty node a split node, and
 * ncm_spectral_tensor_set_panel() makes an empty node a panel node. One call of
 * ncm_spectral_tensor_split_empty() per variable divides $\Omega$ into a grid.
 *
 * The function ncm_spectral_tensor_eval() finds the panel that contains a point and sums
 * its series. The search starts at the root and, at each split node, continues at the
 * child whose interval contains the coordinate of the point in the variable of the split
 * node. A point on an interior edge belongs to the child whose interval starts at that
 * edge. The point is not checked to be in $\Omega$: a point outside $\Omega$ reaches the
 * panel that contains the point obtained by clamping each coordinate $x_i$ to
 * $[a_i, b_i]$, and the series of that panel is extrapolated. The tolerance of the table
 * does not apply to an extrapolated value, and the evaluation does not report it. A caller
 * whose points may be outside $\Omega$ compares each coordinate with the range given by
 * ncm_spectral_tensor_get_range() before the call, and computes the function directly for
 * a point outside. A search that reaches an empty node aborts with an error. The function
 * ncm_spectral_tensor_eval_array() evaluates several points in one call and sums
 * consecutive points on the same panel together, which takes less time per point.
 *
 * The functions ncm_spectral_tensor_set_domain() and ncm_spectral_tensor_reset() keep the
 * arrays, so a table refilled many times stops allocating once it has grown. Reading and
 * evaluating do not change the table, so one table may be evaluated in several threads.
 *
 * See <a href="../../theory/ncm/algebra/spectral_tensor.html">Tensor-Product Chebyshev
 * Tables</a> for the formulas.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "ncm/algebra/ncm_spectral_tensor.h"
#include "ncm/algebra/ncm_lapack.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <math.h>
#include <string.h>
#endif /* NUMCOSMO_GIR_SCAN */

/* Largest number of coefficients of a panel in one variable, 2^20 + 1 */
#define NCM_SPECTRAL_TENSOR_N_COEFFS_MAX ((1u << 20) + 1)

enum
{
  PROP_0,
  PROP_N_VARS,
  PROP_TREE,
};

/*
 * A node. A split node has its variable, its n_edges interior edges at edges_offset in
 * edges and the index of its first child in index; a panel node has its panel index in
 * index.
 */
typedef struct _NcmSpectralTensorNode
{
  guint kind;
  guint index;
  guint var;
  guint n_edges;
  gsize edges_offset;
} NcmSpectralTensorNode;

/*
 * A panel: its panel node, its NcmSpectralTensorPanelFormat and the position in coeffs of its
 * coefficients (DENSE) or of its factors followed by its core (TUCKER)
 */
/*
 * A panel: its node, format and offset in the coefficients; for a TUCKER panel,
 * short_from_factors, whether the short runs of an array are summed from its factors
 * (_ncm_spectral_tensor_tucker_points_from_factors()).
 */
typedef struct _NcmSpectralTensorPanel
{
  guint node;
  guint format;
  gsize offset;
  gboolean short_from_factors;
} NcmSpectralTensorPanel;

static inline gboolean _ncm_spectral_tensor_tucker_points_from_factors (const guint *K, const guint *r, const guint nf);
static gdouble _ncm_spectral_tensor_dense_point (const gdouble *c, const guint *K, const gdouble *lower, const gdouble *upper, const guint nf, const gdouble *x);

struct _NcmSpectralTensor
{
  /*< private >*/
  GObject parent_instance;
  guint n_vars;
  guint n_empty;       /* number of empty nodes */
  GArray *nodes;       /* NcmSpectralTensorNode; no node until the domain is set */
  GArray *node_bounds; /* gdouble, 2 n_vars per node: its lower ends, then its upper ends */
  GArray *splits;      /* guint, the split nodes, in creation order */
  GArray *edges;       /* gdouble, the interior edges of all split nodes in sequence */
  GArray *panels;      /* NcmSpectralTensorPanel, in creation order */
  GArray *n_coeffs;    /* guint, n_vars per panel */
  GArray *ranks;       /* guint, n_vars per panel: the Tucker ranks, n_coeffs for a DENSE panel */
  GArray *coeffs;      /* gdouble, the data of every panel one after the other */
  GVariant *init_tree; /* the construct-only property, consumed by constructed() */
  gsize stamp;         /* unique among all tables and renewed by every change, see _ncm_spectral_tensor_touch() */
};

/* The last stamp given to a table */
static gsize _ncm_spectral_tensor_last_stamp = 0;

/*
 * Gives st a new stamp, never given to a table before: the reduced panels that each thread
 * keeps (_ncm_spectral_tensor_reduced()) are those of a stamp, so that a changed table, or a
 * new one at the address of a freed one, never finds the panels of another.
 */
static void
_ncm_spectral_tensor_touch (NcmSpectralTensor *st)
{
  st->stamp = (gsize) g_atomic_pointer_add (&_ncm_spectral_tensor_last_stamp, 1) + 1;
}

G_DEFINE_TYPE (NcmSpectralTensor, ncm_spectral_tensor, G_TYPE_OBJECT)

static void
ncm_spectral_tensor_init (NcmSpectralTensor *st)
{
  st->n_vars      = 0;
  st->n_empty     = 0;
  st->nodes       = g_array_new (FALSE, FALSE, sizeof (NcmSpectralTensorNode));
  st->node_bounds = g_array_new (FALSE, FALSE, sizeof (gdouble));
  st->splits      = g_array_new (FALSE, FALSE, sizeof (guint));
  st->edges       = g_array_new (FALSE, FALSE, sizeof (gdouble));
  st->panels      = g_array_new (FALSE, FALSE, sizeof (NcmSpectralTensorPanel));
  st->n_coeffs    = g_array_new (FALSE, FALSE, sizeof (guint));
  st->ranks       = g_array_new (FALSE, FALSE, sizeof (guint));
  st->coeffs      = g_array_new (FALSE, FALSE, sizeof (gdouble));
  st->init_tree   = NULL;

  _ncm_spectral_tensor_touch (st);
}

static void
_ncm_spectral_tensor_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcmSpectralTensor *st = NCM_SPECTRAL_TENSOR (object);

  g_return_if_fail (NCM_IS_SPECTRAL_TENSOR (object));

  switch (prop_id)
  {
    case PROP_N_VARS:
      st->n_vars = g_value_get_uint (value);
      break;
    case PROP_TREE:
      st->init_tree = g_value_dup_variant (value);
      break;

    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static GVariant *_ncm_spectral_tensor_get_variant (NcmSpectralTensor *st);

static void
_ncm_spectral_tensor_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcmSpectralTensor *st = NCM_SPECTRAL_TENSOR (object);

  g_return_if_fail (NCM_IS_SPECTRAL_TENSOR (object));

  switch (prop_id)
  {
    case PROP_N_VARS:
      g_value_set_uint (value, st->n_vars);
      break;
    case PROP_TREE:
      g_value_take_variant (value, _ncm_spectral_tensor_get_variant (st));
      break;

    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static gsize _ncm_spectral_tensor_block_len (const guint *n_coeffs, guint n_vars);
static gsize _ncm_spectral_tensor_panel_len (NcmSpectralTensor *st, guint p);
static void _ncm_spectral_tensor_tucker_expand (const guint n_vars, const guint *K, const guint *r, const gdouble *data, gdouble *c);
static gdouble _ncm_spectral_tensor_eval_on_tucker (NcmSpectralTensor *st, guint p, guint n_vars, const gdouble *x);

/*
 * The tree as a (adada(uuad)a(uuauauad)): the lower and the upper ends of the domain, the
 * split nodes in creation order and the panel nodes in creation order, each with its format,
 * its numbers of coefficients, its ranks (empty for DENSE) and its data (the coefficients of
 * a DENSE panel, the factors and the core of a TUCKER one). The arrays are
 * copied: the functions that fill the table rewrite them in place, and a variant must not
 * change after it is made. The four arrays are empty when the domain is not set.
 */
static GVariant *
_ncm_spectral_tensor_get_variant (NcmSpectralTensor *st)
{
  const guint n_vars = st->n_vars;
  const guint n_dom  = (st->nodes->len > 0) ? n_vars : 0;
  GVariantBuilder splits_builder;
  GVariantBuilder panels_builder;
  guint q;

  g_variant_builder_init (&splits_builder, G_VARIANT_TYPE ("a(uuad)"));

  for (q = 0; q < st->splits->len; q++)
  {
    const guint node                = g_array_index (st->splits, guint, q);
    const NcmSpectralTensorNode *nd = &g_array_index (st->nodes, NcmSpectralTensorNode, node);

    g_variant_builder_add (&splits_builder, "(uu@ad)", node, nd->var,
                           g_variant_new_fixed_array (G_VARIANT_TYPE ("d"), &g_array_index (st->edges, gdouble, nd->edges_offset),
                                                      nd->n_edges, sizeof (gdouble)));
  }

  g_variant_builder_init (&panels_builder, G_VARIANT_TYPE ("a(uuauauad)"));

  for (q = 0; q < st->panels->len; q++)
  {
    const NcmSpectralTensorPanel *pn = &g_array_index (st->panels, NcmSpectralTensorPanel, q);
    const guint *K                   = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * q);
    const guint n_r                  = (pn->format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER) ? n_vars : 0;

    g_variant_builder_add (&panels_builder, "(uu@au@au@ad)", pn->node, pn->format,
                           g_variant_new_fixed_array (G_VARIANT_TYPE ("u"), K, n_vars, sizeof (guint)),
                           g_variant_new_fixed_array (G_VARIANT_TYPE ("u"), &g_array_index (st->ranks, guint, (gsize) n_vars * q),
                                                      n_r, sizeof (guint)),
                           g_variant_new_fixed_array (G_VARIANT_TYPE ("d"), &g_array_index (st->coeffs, gdouble, pn->offset),
                                                      _ncm_spectral_tensor_panel_len (st, q), sizeof (gdouble)));
  }

  return g_variant_ref_sink (g_variant_new ("(@ad@ad@a(uuad)@a(uuauauad))",
                                            g_variant_new_fixed_array (G_VARIANT_TYPE ("d"), st->node_bounds->data, n_dom, sizeof (gdouble)),
                                            g_variant_new_fixed_array (G_VARIANT_TYPE ("d"), st->node_bounds->data + sizeof (gdouble) * n_vars, n_dom, sizeof (gdouble)),
                                            g_variant_builder_end (&splits_builder), g_variant_builder_end (&panels_builder)));
}

/*
 * The tree given as a property: the domain, then the split nodes and the panel nodes in
 * their creation order, each through the public function, so that node and panel indices
 * are those of the original and every entry is checked as one made by hand. A panel of
 * format TUCKER is set by ncm_spectral_tensor_set_panel_tucker(), a DENSE one, whose ranks
 * must be empty, by ncm_spectral_tensor_set_panel().
 */
static void
_ncm_spectral_tensor_constructed (GObject *object)
{
  NcmSpectralTensor *st = NCM_SPECTRAL_TENSOR (object);

  /* Chain up : start */
  G_OBJECT_CLASS (ncm_spectral_tensor_parent_class)->constructed (object);

  if (st->init_tree != NULL)
  {
    GVariant *lower_var  = g_variant_get_child_value (st->init_tree, 0);
    GVariant *upper_var  = g_variant_get_child_value (st->init_tree, 1);
    GVariant *splits_var = g_variant_get_child_value (st->init_tree, 2);
    GVariant *panels_var = g_variant_get_child_value (st->init_tree, 3);
    const guint n_splits = g_variant_n_children (splits_var);
    const guint n_panels = g_variant_n_children (panels_var);
    gsize n_lower        = 0;
    gsize n_upper        = 0;
    const gdouble *lower = g_variant_get_fixed_array (lower_var, &n_lower, sizeof (gdouble));
    const gdouble *upper = g_variant_get_fixed_array (upper_var, &n_upper, sizeof (gdouble));
    guint q;

    if ((n_lower > 0) || (n_upper > 0) || (n_splits > 0) || (n_panels > 0))
      ncm_spectral_tensor_set_domain (st, n_lower, lower, n_upper, upper);

    for (q = 0; q < n_splits; q++)
    {
      GVariant *split_var = g_variant_get_child_value (splits_var, q);
      GVariant *edges_var;
      guint node, var;
      gsize n_edges = 0;
      const gdouble *edges;

      g_variant_get (split_var, "(uu@ad)", &node, &var, &edges_var);
      edges = g_variant_get_fixed_array (edges_var, &n_edges, sizeof (gdouble));

      ncm_spectral_tensor_split (st, node, var, n_edges, edges);

      g_variant_unref (edges_var);
      g_variant_unref (split_var);
    }

    for (q = 0; q < n_panels; q++)
    {
      GVariant *panel_var = g_variant_get_child_value (panels_var, q);
      GVariant *K_var, *r_var, *c_var;
      guint node, format;
      gsize n_K = 0;
      gsize n_r = 0;
      gsize len = 0;
      const guint *K;
      const guint *r;
      const gdouble *c;

      g_variant_get (panel_var, "(uu@au@au@ad)", &node, &format, &K_var, &r_var, &c_var);
      K = g_variant_get_fixed_array (K_var, &n_K, sizeof (guint));
      r = g_variant_get_fixed_array (r_var, &n_r, sizeof (guint));
      c = g_variant_get_fixed_array (c_var, &len, sizeof (gdouble));

      switch (format)
      {
        case NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE:

          if (n_r != 0)
            g_error ("ncm_spectral_tensor: the DENSE panel %u has %zu ranks.", q, n_r);

          ncm_spectral_tensor_set_panel (st, node, n_K, K, len, c);
          break;
        case NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER:
          ncm_spectral_tensor_set_panel_tucker (st, node, n_K, K, n_r, r, len, c);
          break;
        default:
          g_error ("ncm_spectral_tensor: panel %u has the unknown format %u.", q, format);
          break;
      }

      g_variant_unref (K_var);
      g_variant_unref (r_var);
      g_variant_unref (c_var);
      g_variant_unref (panel_var);
    }

    g_variant_unref (lower_var);
    g_variant_unref (upper_var);
    g_variant_unref (splits_var);
    g_variant_unref (panels_var);
    g_clear_pointer (&st->init_tree, g_variant_unref);
  }
}

static void
_ncm_spectral_tensor_finalize (GObject *object)
{
  NcmSpectralTensor *st = NCM_SPECTRAL_TENSOR (object);

  g_array_unref (st->nodes);
  g_array_unref (st->node_bounds);
  g_array_unref (st->splits);
  g_array_unref (st->edges);
  g_array_unref (st->panels);
  g_array_unref (st->n_coeffs);
  g_array_unref (st->ranks);
  g_array_unref (st->coeffs);

  /* Chain up : end */
  G_OBJECT_CLASS (ncm_spectral_tensor_parent_class)->finalize (object);
}

static void
ncm_spectral_tensor_class_init (NcmSpectralTensorClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);

  object_class->set_property = &_ncm_spectral_tensor_set_property;
  object_class->get_property = &_ncm_spectral_tensor_get_property;
  object_class->constructed  = &_ncm_spectral_tensor_constructed;
  object_class->finalize     = &_ncm_spectral_tensor_finalize;

  /**
   * NcmSpectralTensor:n-vars:
   *
   * The number of variables $n$ of $F$, from 1 to %NCM_SPECTRAL_TENSOR_MAX_VARS.
   */
  g_object_class_install_property (object_class,
                                   PROP_N_VARS,
                                   g_param_spec_uint ("n-vars",
                                                      NULL,
                                                      "Number of variables",
                                                      1, NCM_SPECTRAL_TENSOR_MAX_VARS, 1,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcmSpectralTensor:tree:
   *
   * The table as a #GVariant of type `(adada(uuad)a(uuauauad))`: the lower ends $a_i$ and
   * the upper ends $b_i$ of the domain, then for each split node, in creation order, its
   * node, its variable and its interior edges, then for each panel node, in creation order,
   * its node, its #NcmSpectralTensorPanelFormat, its numbers of coefficients $K_i$, its ranks
   * $r_i$ (empty for %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE) and its data: the coefficients,
   * the first variable running fastest, or the factors and the core in the layout of
   * ncm_spectral_tensor_set_panel_tucker().
   * The four arrays are empty when the domain is not set.
   */
  g_object_class_install_property (object_class,
                                   PROP_TREE,
                                   g_param_spec_variant ("tree",
                                                         NULL,
                                                         "Domain, split nodes and panel nodes",
                                                         G_VARIANT_TYPE ("(adada(uuad)a(uuauauad))"), NULL,
                                                         G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));
}

/**
 * ncm_spectral_tensor_new:
 * @n_vars: number of variables of $F$
 *
 * Creates a table of a function of @n_vars variables, with no domain.
 *
 * Returns: (transfer full): a new #NcmSpectralTensor.
 */
NcmSpectralTensor *
ncm_spectral_tensor_new (guint n_vars)
{
  return g_object_new (NCM_TYPE_SPECTRAL_TENSOR,
                       "n-vars", n_vars,
                       NULL);
}

/**
 * ncm_spectral_tensor_ref:
 * @st: a #NcmSpectralTensor
 *
 * Increases the reference count of @st by one.
 *
 * Returns: (transfer full): @st.
 */
NcmSpectralTensor *
ncm_spectral_tensor_ref (NcmSpectralTensor *st)
{
  return g_object_ref (st);
}

/**
 * ncm_spectral_tensor_free:
 * @st: a #NcmSpectralTensor
 *
 * Decreases the reference count of @st by one.
 */
void
ncm_spectral_tensor_free (NcmSpectralTensor *st)
{
  g_object_unref (st);
}

/**
 * ncm_spectral_tensor_clear:
 * @st: a #NcmSpectralTensor
 *
 * Decreases the reference count of *@st by one and sets *@st to %NULL.
 */
void
ncm_spectral_tensor_clear (NcmSpectralTensor **st)
{
  g_clear_object (st);
}

/* Leaves the tree with the root only, empty; its bounds, the first 2 n_vars values of node_bounds, are kept */
static void
_ncm_spectral_tensor_root_only (NcmSpectralTensor *st)
{
  const NcmSpectralTensorNode root = {NCM_SPECTRAL_TENSOR_NODE_KIND_EMPTY, 0, 0, 0, 0};

  g_array_set_size (st->nodes, 0);
  g_array_append_val (st->nodes, root);
  g_array_set_size (st->node_bounds, 2 * st->n_vars);
  g_array_set_size (st->splits, 0);
  g_array_set_size (st->edges, 0);
  g_array_set_size (st->panels, 0);
  g_array_set_size (st->n_coeffs, 0);
  g_array_set_size (st->ranks, 0);
  g_array_set_size (st->coeffs, 0);

  st->n_empty = 1;
  _ncm_spectral_tensor_touch (st);
}

/**
 * ncm_spectral_tensor_set_domain:
 * @st: a #NcmSpectralTensor
 * @n_lower: number of entries of @lower
 * @lower: (array length=n_lower): the lower ends $a_i$ of the domain
 * @n_upper: number of entries of @upper
 * @upper: (array length=n_upper): the upper ends $b_i$ of the domain
 *
 * To start filling a table, sets its domain $\Omega$ and removes every split node and
 * every panel node: the tree is then the root, node 0, an empty node. The call is an error
 * unless @n_lower and @n_upper are #NcmSpectralTensor:n-vars and every $a_i < b_i$.
 */
void
ncm_spectral_tensor_set_domain (NcmSpectralTensor *st, guint n_lower, const gdouble *lower, guint n_upper, const gdouble *upper)
{
  guint i;

  if ((n_lower != st->n_vars) || (n_upper != st->n_vars))
    g_error ("ncm_spectral_tensor_set_domain: %u lower ends and %u upper ends for %u variables.", n_lower, n_upper, st->n_vars);

  for (i = 0; i < st->n_vars; i++)
  {
    if (!(lower[i] < upper[i]))
      g_error ("ncm_spectral_tensor_set_domain: the range [%.17g, %.17g] of variable %u is empty.", lower[i], upper[i], i);
  }

  g_array_set_size (st->node_bounds, 0);
  g_array_append_vals (st->node_bounds, lower, st->n_vars);
  g_array_append_vals (st->node_bounds, upper, st->n_vars);

  _ncm_spectral_tensor_root_only (st);
}

/**
 * ncm_spectral_tensor_reset:
 * @st: a #NcmSpectralTensor
 *
 * Before a refill on the same domain, removes every split node and every panel node: the
 * tree is then the root, node 0, an empty node. A table with no domain is left as it is.
 * The arrays are kept for reuse, so refilling @st allocates nothing until it holds more
 * nodes or more coefficients than before.
 */
void
ncm_spectral_tensor_reset (NcmSpectralTensor *st)
{
  if (st->nodes->len > 0)
    _ncm_spectral_tensor_root_only (st);
}

/* Aborts unless node is an empty node of st; func is the function called, for the message */
static void
_ncm_spectral_tensor_check_empty (NcmSpectralTensor *st, const gchar *func, guint node)
{
  if (node >= st->nodes->len)
    g_error ("%s: node %u, the table has %u nodes.", func, node, st->nodes->len);

  if (g_array_index (st->nodes, NcmSpectralTensorNode, node).kind != NCM_SPECTRAL_TENSOR_NODE_KIND_EMPTY)
    g_error ("%s: node %u is not empty.", func, node);
}

/**
 * ncm_spectral_tensor_split:
 * @st: a #NcmSpectralTensor
 * @node: node index
 * @i: variable index
 * @n_edges: number of interior edges
 * @edges: (array length=n_edges): the interior edges $e_1, \dots, e_{m - 1}$
 *
 * To divide a subdomain, makes the empty node @node a split node of variable @i with
 * @n_edges + 1 children, copying @edges. The children are new empty nodes with consecutive
 * indices, in the order of their intervals. The call is an error unless @node is an empty
 * node, @i is below #NcmSpectralTensor:n-vars, @n_edges is 1 or more, and the edges are
 * ascending and strictly inside the interval of @node in variable @i.
 *
 * Returns: the index of the first child.
 */
guint
ncm_spectral_tensor_split (NcmSpectralTensor *st, guint node, guint i, guint n_edges, const gdouble *edges)
{
  const guint n_vars                = st->n_vars;
  const NcmSpectralTensorNode empty = {NCM_SPECTRAL_TENSOR_NODE_KIND_EMPTY, 0, 0, 0, 0};
  gdouble lower[NCM_SPECTRAL_TENSOR_MAX_VARS];
  gdouble upper[NCM_SPECTRAL_TENSOR_MAX_VARS];
  gsize edges_offset;
  guint first_child;
  gdouble a, b;
  guint k;

  _ncm_spectral_tensor_check_empty (st, "ncm_spectral_tensor_split", node);

  if (i >= n_vars)
    g_error ("ncm_spectral_tensor_split: variable %u, the table has %u variables.", i, n_vars);

  if (n_edges < 1)
    g_error ("ncm_spectral_tensor_split: a split needs one interior edge or more.");

  if ((guint64) st->nodes->len + n_edges + 1 > G_MAXUINT)
    g_error ("ncm_spectral_tensor_split: more than %u nodes.", G_MAXUINT);

  /* The bounds of the node are copied: appending the children may move node_bounds */
  memcpy (lower, &g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * node), sizeof (gdouble) * n_vars);
  memcpy (upper, &g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * node + n_vars), sizeof (gdouble) * n_vars);

  a = lower[i];
  b = upper[i];

  for (k = 0; k < n_edges; k++)
  {
    if (!(((k == 0) ? a : edges[k - 1]) < edges[k]) || !(edges[k] < b))
      g_error ("ncm_spectral_tensor_split: the interior edges of variable %u must be ascending and strictly inside "
               "(%.17g, %.17g), edge %u is %.17g.", i, a, b, k, edges[k]);
  }

  edges_offset = st->edges->len;
  first_child  = st->nodes->len;

  g_array_append_vals (st->edges, edges, n_edges);
  g_array_append_val (st->splits, node);

  {
    NcmSpectralTensorNode *nd = &g_array_index (st->nodes, NcmSpectralTensorNode, node);

    nd->kind         = NCM_SPECTRAL_TENSOR_NODE_KIND_SPLIT;
    nd->index        = first_child;
    nd->var          = i;
    nd->n_edges      = n_edges;
    nd->edges_offset = edges_offset;
  }

  for (k = 0; k <= n_edges; k++)
  {
    lower[i] = (k == 0) ? a : g_array_index (st->edges, gdouble, edges_offset + k - 1);
    upper[i] = (k == n_edges) ? b : g_array_index (st->edges, gdouble, edges_offset + k);

    g_array_append_val (st->nodes, empty);
    g_array_append_vals (st->node_bounds, lower, n_vars);
    g_array_append_vals (st->node_bounds, upper, n_vars);
  }

  st->n_empty += n_edges;
  _ncm_spectral_tensor_touch (st);

  return first_child;
}

/**
 * ncm_spectral_tensor_split_empty:
 * @st: a #NcmSpectralTensor
 * @i: variable index
 * @n_edges: number of edges
 * @edges: (array length=n_edges): edges of variable @i
 *
 * To divide the domain as a grid, one call per variable, splits every node that is empty
 * when the function is called along variable @i, as ncm_spectral_tensor_split() with the
 * entries of @edges that are strictly inside the interval of the node in that variable. A
 * node with no such entry is not split, so @edges may include the ends of the domain. The
 * call is an error unless the domain is set, @i is below #NcmSpectralTensor:n-vars and the
 * edges are ascending.
 *
 * Returns: the number of nodes split.
 */
guint
ncm_spectral_tensor_split_empty (NcmSpectralTensor *st, guint i, guint n_edges, const gdouble *edges)
{
  const guint n_vars  = st->n_vars;
  const guint n_nodes = st->nodes->len;
  guint n_split       = 0;
  guint node, k;

  if (n_nodes == 0)
    g_error ("ncm_spectral_tensor_split_empty: the domain is not set.");

  if (i >= n_vars)
    g_error ("ncm_spectral_tensor_split_empty: variable %u, the table has %u variables.", i, n_vars);

  for (k = 0; k + 1 < n_edges; k++)
  {
    if (!(edges[k] < edges[k + 1]))
      g_error ("ncm_spectral_tensor_split_empty: the edges of variable %u are not ascending at index %u.", i, k);
  }

  for (node = 0; node < n_nodes; node++)
  {
    if (g_array_index (st->nodes, NcmSpectralTensorNode, node).kind == NCM_SPECTRAL_TENSOR_NODE_KIND_EMPTY)
    {
      const gdouble a = g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * node + i);
      const gdouble b = g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * node + n_vars + i);
      guint k0        = 0;
      guint k1;

      while ((k0 < n_edges) && !(edges[k0] > a))
        k0++;

      k1 = k0;

      while ((k1 < n_edges) && (edges[k1] < b))
        k1++;

      if (k1 > k0)
      {
        ncm_spectral_tensor_split (st, node, i, k1 - k0, edges + k0);
        n_split++;
      }
    }
  }

  return n_split;
}

/**
 * ncm_spectral_tensor_set_panel:
 * @st: a #NcmSpectralTensor
 * @node: node index
 * @n_K: number of entries of @n_coeffs
 * @n_coeffs: (array length=n_K): the numbers of coefficients $K_i$ of the panel
 * @len: number of coefficients of the panel, $\prod_i K_i$
 * @coeffs: (array length=len): the coefficients of the panel, the first variable running fastest
 *
 * To give a subdomain its series, makes the empty node @node a panel node, copying
 * @coeffs. The call is an error unless @node is an empty node, @n_K is
 * #NcmSpectralTensor:n-vars, every $K_i \ge 1$ and @len is $\prod_i K_i$.
 *
 * Returns: the index of the panel.
 */
guint
ncm_spectral_tensor_set_panel (NcmSpectralTensor *st, guint node, guint n_K, const guint *n_coeffs, gsize len, const gdouble *coeffs)
{
  const NcmSpectralTensorPanel pn = {node, NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE, st->coeffs->len, FALSE};
  guint i;

  _ncm_spectral_tensor_check_empty (st, "ncm_spectral_tensor_set_panel", node);

  if (n_K != st->n_vars)
    g_error ("ncm_spectral_tensor_set_panel: %u numbers of coefficients for %u variables.", n_K, st->n_vars);

  for (i = 0; i < n_K; i++)
  {
    if ((n_coeffs[i] < 1) || (n_coeffs[i] > NCM_SPECTRAL_TENSOR_N_COEFFS_MAX))
      g_error ("ncm_spectral_tensor_set_panel: %u coefficients in variable %u, outside [1, %u].",
               n_coeffs[i], i, NCM_SPECTRAL_TENSOR_N_COEFFS_MAX);
  }

  if (len != _ncm_spectral_tensor_block_len (n_coeffs, n_K))
    g_error ("ncm_spectral_tensor_set_panel: %zu coefficients, the numbers of coefficients give %zu.",
             len, _ncm_spectral_tensor_block_len (n_coeffs, n_K));

  g_array_append_vals (st->coeffs, coeffs, len);
  g_array_append_vals (st->n_coeffs, n_coeffs, n_K);
  g_array_append_vals (st->ranks, n_coeffs, n_K);
  g_array_append_val (st->panels, pn);

  g_array_index (st->nodes, NcmSpectralTensorNode, node).kind  = NCM_SPECTRAL_TENSOR_NODE_KIND_PANEL;
  g_array_index (st->nodes, NcmSpectralTensorNode, node).index = st->panels->len - 1;

  st->n_empty--;
  _ncm_spectral_tensor_touch (st);

  return st->panels->len - 1;
}

/* The number of data of a Tucker panel: sum_i K_i r_i + prod_i r_i */
static gsize
_ncm_spectral_tensor_tucker_len (const guint *n_coeffs, const guint *ranks, guint n_vars)
{
  gsize len  = 0;
  gsize core = 1;
  guint i;

  for (i = 0; i < n_vars; i++)
  {
    len  += (gsize) n_coeffs[i] * ranks[i];
    core *= ranks[i];
  }

  return len + core;
}

/**
 * ncm_spectral_tensor_set_panel_tucker:
 * @st: a #NcmSpectralTensor
 * @node: node index
 * @n_K: number of entries of @n_coeffs
 * @n_coeffs: (array length=n_K): the numbers of coefficients $K_i$ of the panel
 * @n_r: number of entries of @ranks
 * @ranks: (array length=n_r): the ranks $r_i$ of the panel
 * @len: number of data of the panel, $\sum_i K_i r_i + \prod_i r_i$
 * @data: (array length=len): the factors $U_i$, $i = 0, \dots, n - 1$, each $K_i \times r_i$
 *   with $U_i{}^{k}{}_{\nu}$ at position $k r_i + \nu$, followed by the core $g^{\nu_0 \dots \nu_{n - 1}}$,
 *   the first index running fastest
 *
 * To give a subdomain a series stored in the format %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER,
 * makes the empty node @node a panel node, copying @data. The coefficients of the panel are
 * $$c^{k_0 \dots k_{n - 1}} = \sum_{\nu_0 = 0}^{r_0 - 1} \dots \sum_{\nu_{n - 1} = 0}^{r_{n - 1} - 1} g^{\nu_0 \dots \nu_{n - 1}} \prod_{i = 0}^{n - 1} U_i{}^{k_i}{}_{\nu_i}.$$
 * The call is an error unless @node is an empty node, @n_K and @n_r are
 * #NcmSpectralTensor:n-vars, every $K_i \ge 1$, every $1 \le r_i \le K_i$ and @len is
 * $\sum_i K_i r_i + \prod_i r_i$.
 *
 * Returns: the index of the panel.
 */
guint
ncm_spectral_tensor_set_panel_tucker (NcmSpectralTensor *st, guint node, guint n_K, const guint *n_coeffs, guint n_r, const guint *ranks, gsize len, const gdouble *data)
{
  NcmSpectralTensorPanel pn = {node, NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER, st->coeffs->len, FALSE};
  guint i;

  _ncm_spectral_tensor_check_empty (st, "ncm_spectral_tensor_set_panel_tucker", node);

  if ((n_K != st->n_vars) || (n_r != st->n_vars))
    g_error ("ncm_spectral_tensor_set_panel_tucker: %u numbers of coefficients and %u ranks for %u variables.", n_K, n_r, st->n_vars);

  for (i = 0; i < n_K; i++)
  {
    if ((n_coeffs[i] < 1) || (n_coeffs[i] > NCM_SPECTRAL_TENSOR_N_COEFFS_MAX))
      g_error ("ncm_spectral_tensor_set_panel_tucker: %u coefficients in variable %u, outside [1, %u].",
               n_coeffs[i], i, NCM_SPECTRAL_TENSOR_N_COEFFS_MAX);

    if ((ranks[i] < 1) || (ranks[i] > n_coeffs[i]))
      g_error ("ncm_spectral_tensor_set_panel_tucker: rank %u in variable %u, outside [1, %u].", ranks[i], i, n_coeffs[i]);
  }

  if (len != _ncm_spectral_tensor_tucker_len (n_coeffs, ranks, n_K))
    g_error ("ncm_spectral_tensor_set_panel_tucker: %zu data, the numbers of coefficients and the ranks give %zu.",
             len, _ncm_spectral_tensor_tucker_len (n_coeffs, ranks, n_K));

  g_array_append_vals (st->coeffs, data, len);
  g_array_append_vals (st->n_coeffs, n_coeffs, n_K);
  g_array_append_vals (st->ranks, ranks, n_K);
  pn.short_from_factors = _ncm_spectral_tensor_tucker_points_from_factors (n_coeffs, ranks, n_K);
  g_array_append_val (st->panels, pn);

  g_array_index (st->nodes, NcmSpectralTensorNode, node).kind  = NCM_SPECTRAL_TENSOR_NODE_KIND_PANEL;
  g_array_index (st->nodes, NcmSpectralTensorNode, node).index = st->panels->len - 1;

  st->n_empty--;
  _ncm_spectral_tensor_touch (st);

  return st->panels->len - 1;
}

/* The number of coefficients of a panel, prod_i n_coeffs[i] */
static gsize
_ncm_spectral_tensor_block_len (const guint *n_coeffs, guint n_vars)
{
  gsize len = 1;
  guint i;

  for (i = 0; i < n_vars; i++)
    len *= n_coeffs[i];

  return len;
}

/* The number of data of panel p in coeffs: its coefficients or its factors and core */
static gsize
_ncm_spectral_tensor_panel_len (NcmSpectralTensor *st, guint p)
{
  const guint n_vars = st->n_vars;
  const guint *K     = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);

  if (g_array_index (st->panels, NcmSpectralTensorPanel, p).format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER)
    return _ncm_spectral_tensor_tucker_len (K, &g_array_index (st->ranks, guint, (gsize) n_vars * p), n_vars);

  return _ncm_spectral_tensor_block_len (K, n_vars);
}

/**
 * ncm_spectral_tensor_get_n_vars:
 * @st: a #NcmSpectralTensor
 *
 * Returns: the number of variables, #NcmSpectralTensor:n-vars.
 */
guint
ncm_spectral_tensor_get_n_vars (NcmSpectralTensor *st)
{
  return st->n_vars;
}

/**
 * ncm_spectral_tensor_get_n_nodes:
 * @st: a #NcmSpectralTensor
 *
 * Returns: the number of nodes, 0 when the domain is not set.
 */
guint
ncm_spectral_tensor_get_n_nodes (NcmSpectralTensor *st)
{
  return st->nodes->len;
}

/**
 * ncm_spectral_tensor_get_n_empty:
 * @st: a #NcmSpectralTensor
 *
 * A table with a domain and no empty node can be evaluated at every point.
 *
 * Returns: the number of empty nodes.
 */
guint
ncm_spectral_tensor_get_n_empty (NcmSpectralTensor *st)
{
  return st->n_empty;
}

/**
 * ncm_spectral_tensor_get_n_panels:
 * @st: a #NcmSpectralTensor
 *
 * Returns: the number of panels.
 */
guint
ncm_spectral_tensor_get_n_panels (NcmSpectralTensor *st)
{
  return st->panels->len;
}

/**
 * ncm_spectral_tensor_get_range:
 * @st: a #NcmSpectralTensor
 * @i: variable index, below #NcmSpectralTensor:n-vars
 * @a: (out): the lower end $a_i$ of the domain
 * @b: (out): the upper end $b_i$ of the domain
 *
 * Gets the range of variable @i in the domain, which must be set.
 */
void
ncm_spectral_tensor_get_range (NcmSpectralTensor *st, guint i, gdouble *a, gdouble *b)
{
  g_assert_cmpuint (i, <, st->n_vars);
  g_assert_cmpuint (st->nodes->len, >, 0);

  *a = g_array_index (st->node_bounds, gdouble, i);
  *b = g_array_index (st->node_bounds, gdouble, st->n_vars + i);
}

/**
 * ncm_spectral_tensor_get_node_kind:
 * @st: a #NcmSpectralTensor
 * @node: node index, below ncm_spectral_tensor_get_n_nodes()
 *
 * Returns: the kind of node @node.
 */
NcmSpectralTensorNodeKind
ncm_spectral_tensor_get_node_kind (NcmSpectralTensor *st, guint node)
{
  g_assert_cmpuint (node, <, st->nodes->len);

  return g_array_index (st->nodes, NcmSpectralTensorNode, node).kind;
}

/**
 * ncm_spectral_tensor_peek_node_bounds: (skip)
 * @st: a #NcmSpectralTensor
 * @node: node index, below ncm_spectral_tensor_get_n_nodes()
 * @lower: (out): the lower ends of the subdomain of the node, one per variable
 * @upper: (out): the upper ends of the subdomain of the node, one per variable
 *
 * To read a subdomain without copies, gets the bounds of node @node. The pointers are valid
 * until @st is changed.
 */
void
ncm_spectral_tensor_peek_node_bounds (NcmSpectralTensor *st, guint node, const gdouble **lower, const gdouble **upper)
{
  g_assert_cmpuint (node, <, st->nodes->len);

  *lower = &g_array_index (st->node_bounds, gdouble, (gsize) 2 * st->n_vars * node);
  *upper = *lower + st->n_vars;
}

/**
 * ncm_spectral_tensor_get_node_bounds:
 * @st: a #NcmSpectralTensor
 * @node: node index, below ncm_spectral_tensor_get_n_nodes()
 * @lower: (out) (transfer full) (element-type gdouble): the lower ends of the subdomain of the node
 * @upper: (out) (transfer full) (element-type gdouble): the upper ends of the subdomain of the node
 *
 * As ncm_spectral_tensor_peek_node_bounds(), with copies in new arrays.
 */
void
ncm_spectral_tensor_get_node_bounds (NcmSpectralTensor *st, guint node, GArray **lower, GArray **upper)
{
  const gdouble *lo, *up;

  ncm_spectral_tensor_peek_node_bounds (st, node, &lo, &up);

  *lower = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), st->n_vars);
  *upper = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), st->n_vars);

  g_array_append_vals (*lower, lo, st->n_vars);
  g_array_append_vals (*upper, up, st->n_vars);
}

/**
 * ncm_spectral_tensor_get_node_split:
 * @st: a #NcmSpectralTensor
 * @node: node index of a split node
 * @i: (out): the variable of the split node
 * @first_child: (out): the index of its first child
 *
 * To walk the tree, gets the split node @node: its variable, its first child and a copy of
 * its interior edges; it has one child more than interior edges. A @node that is not a
 * split node is an error.
 *
 * Returns: (transfer full) (element-type gdouble): the interior edges of the split node.
 */
GArray *
ncm_spectral_tensor_get_node_split (NcmSpectralTensor *st, guint node, guint *i, guint *first_child)
{
  const NcmSpectralTensorNode *nd;
  GArray *edges;

  if ((node >= st->nodes->len) || (g_array_index (st->nodes, NcmSpectralTensorNode, node).kind != NCM_SPECTRAL_TENSOR_NODE_KIND_SPLIT))
    g_error ("ncm_spectral_tensor_get_node_split: node %u is not a split node.", node);

  nd    = &g_array_index (st->nodes, NcmSpectralTensorNode, node);
  edges = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), nd->n_edges);

  g_array_append_vals (edges, &g_array_index (st->edges, gdouble, nd->edges_offset), nd->n_edges);

  *i           = nd->var;
  *first_child = nd->index;

  return edges;
}

/**
 * ncm_spectral_tensor_get_node_panel:
 * @st: a #NcmSpectralTensor
 * @node: node index of a panel node
 *
 * To walk the tree, gets the panel number of the panel node @node. A @node that is not a
 * panel node is an error.
 *
 * Returns: the index of the panel.
 */
guint
ncm_spectral_tensor_get_node_panel (NcmSpectralTensor *st, guint node)
{
  if ((node >= st->nodes->len) || (g_array_index (st->nodes, NcmSpectralTensorNode, node).kind != NCM_SPECTRAL_TENSOR_NODE_KIND_PANEL))
    g_error ("ncm_spectral_tensor_get_node_panel: node %u is not a panel node.", node);

  return g_array_index (st->nodes, NcmSpectralTensorNode, node).index;
}

/**
 * ncm_spectral_tensor_peek_panel: (skip)
 * @st: a #NcmSpectralTensor
 * @p: panel index
 * @lower: (out): the lower ends $p_i$ of the panel, one per variable
 * @upper: (out): the upper ends $q_i$ of the panel, one per variable
 * @n_coeffs: (out): the numbers of coefficients $K_i$ of the panel, one per variable
 *
 * To read a panel without copies, gets panel @p, which must be below
 * ncm_spectral_tensor_get_n_panels(). Its $\prod_i K_i$ coefficients are contiguous, the
 * first variable running fastest. The returned pointers are valid until @st is changed.
 * The call is an error for a panel of format %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER,
 * which stores no coefficients: ncm_spectral_tensor_get_panel() computes them.
 *
 * Returns: (transfer none): the coefficients of panel @p.
 */
const gdouble *
ncm_spectral_tensor_peek_panel (NcmSpectralTensor *st, guint p, const gdouble **lower, const gdouble **upper, const guint **n_coeffs)
{
  const guint n_vars = st->n_vars;
  const NcmSpectralTensorPanel *pn;

  g_assert_cmpuint (p, <, st->panels->len);

  pn = &g_array_index (st->panels, NcmSpectralTensorPanel, p);

  if (pn->format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER)
    g_error ("ncm_spectral_tensor_peek_panel: panel %u is TUCKER and stores no coefficients.", p);

  *lower    = &g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * pn->node);
  *upper    = *lower + n_vars;
  *n_coeffs = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);

  return &g_array_index (st->coeffs, gdouble, pn->offset);
}

/**
 * ncm_spectral_tensor_get_panel:
 * @st: a #NcmSpectralTensor
 * @p: panel index
 * @lower: (out) (transfer full) (element-type gdouble): the lower ends $p_i$ of the panel
 * @upper: (out) (transfer full) (element-type gdouble): the upper ends $q_i$ of the panel
 * @n_coeffs: (out) (transfer full) (element-type guint): the numbers of coefficients $K_i$ of the panel
 *
 * As ncm_spectral_tensor_peek_panel(), with copies in new arrays. The coefficients have
 * the first variable running fastest. For a panel of format
 * %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER they are computed from its factors and its core
 * (ncm_spectral_tensor_set_panel_tucker()), equal to the coefficients the panel represents
 * up to rounding.
 *
 * Returns: (transfer full) (element-type gdouble): the coefficients of panel @p.
 */
GArray *
ncm_spectral_tensor_get_panel (NcmSpectralTensor *st, guint p, GArray **lower, GArray **upper, GArray **n_coeffs)
{
  const guint n_vars = st->n_vars;
  const NcmSpectralTensorPanel *pn;
  const gdouble *lo;
  const guint *K;
  GArray *coeffs;
  gsize len;

  g_assert_cmpuint (p, <, st->panels->len);

  pn     = &g_array_index (st->panels, NcmSpectralTensorPanel, p);
  lo     = &g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * pn->node);
  K      = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);
  len    = _ncm_spectral_tensor_block_len (K, n_vars);
  coeffs = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), len);

  *lower    = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), n_vars);
  *upper    = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), n_vars);
  *n_coeffs = g_array_sized_new (FALSE, FALSE, sizeof (guint), n_vars);

  g_array_append_vals (*lower, lo, n_vars);
  g_array_append_vals (*upper, lo + n_vars, n_vars);
  g_array_append_vals (*n_coeffs, K, n_vars);

  if (pn->format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER)
  {
    g_array_set_size (coeffs, len);
    _ncm_spectral_tensor_tucker_expand (n_vars, K, &g_array_index (st->ranks, guint, (gsize) n_vars * p),
                                        &g_array_index (st->coeffs, gdouble, pn->offset), &g_array_index (coeffs, gdouble, 0));
  }
  else
  {
    g_array_append_vals (coeffs, &g_array_index (st->coeffs, gdouble, pn->offset), len);
  }

  return coeffs;
}

/*
 * The mode product of the tensor in, with dims[j] entries in variable j and the first index
 * fastest, with the m_rows x dims[i] matrix M in variable i: out has m_rows entries in
 * variable i and the entries of in in the others, out[.., k, ..] = sum_a M^{k a} in[.., a, ..]
 * with M^{k a} at M[k rs + a cs]. Sets dims[i] to m_rows.
 */
static void
_ncm_spectral_tensor_mode_product (const gdouble *in, gsize *dims, const guint n_vars, const guint i, const gdouble *M, const gsize m_rows, const gsize rs, const gsize cs, gdouble *out)
{
  const gsize n_in = dims[i];
  gsize inner      = 1;
  gsize outer      = 1;
  gsize o, k, a, in_i;
  guint j;

  for (j = 0; j < i; j++)
    inner *= dims[j];

  for (j = i + 1; j < n_vars; j++)
    outer *= dims[j];

  /* The first variable with the rows of M stored contiguously: each output is a dot product,
   * kept in a register rather than stored and loaded at every term */
  if ((inner == 1) && (cs == 1))
  {
    for (o = 0; o < outer; o++)
    {
      const gdouble *src = in + o * n_in;

      for (k = 0; k < m_rows; k++)
      {
        const gdouble *Mk = M + k * rs;
        gdouble acc       = 0.0;

        for (a = 0; a < n_in; a++)
          acc += Mk[a] * src[a];

        out[o * m_rows + k] = acc;
      }
    }

    dims[i] = m_rows;

    return;
  }

  for (o = 0; o < outer; o++)
  {
    for (k = 0; k < m_rows; k++)
    {
      gdouble *dst = out + (o * m_rows + k) * inner;

      for (in_i = 0; in_i < inner; in_i++)
        dst[in_i] = 0.0;

      for (a = 0; a < n_in; a++)
      {
        const gdouble m    = M[k * rs + a * cs];
        const gdouble *src = in + (o * n_in + a) * inner;

        for (in_i = 0; in_i < inner; in_i++)
          dst[in_i] += m * src[in_i];
      }
    }
  }

  dims[i] = m_rows;
}

/*
 * The coefficients c of a Tucker panel from its data (factors, then core): the mode
 * products of the core with U_0, ..., U_{n - 1} in turn, each replacing r_i by K_i. Two
 * scratch tensors of the size of c, the largest of the chain since r_i <= K_i.
 */
static void
_ncm_spectral_tensor_tucker_expand (const guint n_vars, const guint *K, const guint *r, const gdouble *data, gdouble *c)
{
  const gsize len = _ncm_spectral_tensor_block_len (K, n_vars);
  gdouble *cur    = g_new (gdouble, len);
  gdouble *next   = g_new (gdouble, len);
  gsize dims[NCM_SPECTRAL_TENSOR_MAX_VARS];
  const gdouble *U = data;
  guint i;

  for (i = 0; i < n_vars; i++)
  {
    dims[i] = r[i];
    U      += (gsize) K[i] * r[i];
  }

  memcpy (cur, U, sizeof (gdouble) * _ncm_spectral_tensor_block_len (r, n_vars));
  U = data;

  for (i = 0; i < n_vars; i++)
  {
    gdouble *tmp;

    _ncm_spectral_tensor_mode_product (cur, dims, n_vars, i, U, K[i], r[i], 1, next);
    U += (gsize) K[i] * r[i];

    tmp  = cur;
    cur  = next;
    next = tmp;
  }

  memcpy (c, cur, sizeof (gdouble) * len);
  g_free (cur);
  g_free (next);
}

/**
 * ncm_spectral_tensor_get_panel_format:
 * @st: a #NcmSpectralTensor
 * @p: panel index, below ncm_spectral_tensor_get_n_panels()
 *
 * Returns: the storage format of panel @p.
 */
NcmSpectralTensorPanelFormat
ncm_spectral_tensor_get_panel_format (NcmSpectralTensor *st, guint p)
{
  g_assert_cmpuint (p, <, st->panels->len);

  return g_array_index (st->panels, NcmSpectralTensorPanel, p).format;
}

/**
 * ncm_spectral_tensor_get_panel_tucker:
 * @st: a #NcmSpectralTensor
 * @p: panel index, below ncm_spectral_tensor_get_n_panels()
 * @ranks: (out) (transfer full) (element-type guint): the ranks $r_i$ of the panel
 *
 * Gets the data of panel @p, of format %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER, in the
 * layout of ncm_spectral_tensor_set_panel_tucker(); ncm_spectral_tensor_get_panel() gives
 * its bounds and its numbers of coefficients. The call is an error for a panel of format
 * %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE.
 *
 * Returns: (transfer full) (element-type gdouble): the factors and the core of panel @p.
 */
GArray *
ncm_spectral_tensor_get_panel_tucker (NcmSpectralTensor *st, guint p, GArray **ranks)
{
  const guint n_vars = st->n_vars;
  GArray *data;
  gsize len;

  g_assert_cmpuint (p, <, st->panels->len);

  if (g_array_index (st->panels, NcmSpectralTensorPanel, p).format != NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER)
    g_error ("ncm_spectral_tensor_get_panel_tucker: panel %u is DENSE.", p);

  len  = _ncm_spectral_tensor_panel_len (st, p);
  data = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), len);
  g_array_append_vals (data, &g_array_index (st->coeffs, gdouble, g_array_index (st->panels, NcmSpectralTensorPanel, p).offset), len);

  *ranks = g_array_sized_new (FALSE, FALSE, sizeof (guint), n_vars);
  g_array_append_vals (*ranks, &g_array_index (st->ranks, guint, (gsize) n_vars * p), n_vars);

  return data;
}

/**
 * ncm_spectral_tensor_find_panel:
 * @st: a #NcmSpectralTensor
 * @n_vars: number of variables, #NcmSpectralTensor:n-vars
 * @x: (array length=n_vars): the point
 *
 * In a filled table, finds the panel that contains @x. The search starts at the root and,
 * at each split node, counts by bisection the interior edges at or below the coordinate of
 * @x in the variable of the split node, and continues at the child of that position. A
 * point on an interior edge belongs to the child whose interval starts at that edge, and a
 * point outside the domain reaches the panel that contains the point obtained by clamping
 * each coordinate to the domain. The call is an error
 * when @n_vars is not #NcmSpectralTensor:n-vars, the domain is not set, or the search
 * reaches an empty node.
 *
 * Returns: the index of the panel.
 */
guint
ncm_spectral_tensor_find_panel (NcmSpectralTensor *st, guint n_vars, const gdouble *x)
{
  const NcmSpectralTensorNode *nodes = (const NcmSpectralTensorNode *) st->nodes->data;
  const gdouble *edges               = (const gdouble *) st->edges->data;
  guint node                         = 0;

  if (n_vars != st->n_vars)
    g_error ("ncm_spectral_tensor_find_panel: a point of %u values for %u variables.", n_vars, st->n_vars);

  if (st->nodes->len == 0)
    g_error ("ncm_spectral_tensor_find_panel: the domain is not set.");

  while (nodes[node].kind == NCM_SPECTRAL_TENSOR_NODE_KIND_SPLIT)
  {
    const NcmSpectralTensorNode *nd = &nodes[node];
    const gdouble *e                = edges + nd->edges_offset;
    const gdouble xi                = x[nd->var];
    guint lo                        = 0;
    guint hi                        = nd->n_edges;

    /* The number of interior edges at or below xi, the index of the child */
    while (lo < hi)
    {
      const guint mid = (lo + hi) / 2;

      if (xi >= e[mid])
        lo = mid + 1;
      else
        hi = mid;
    }

    node = nd->index + lo;
  }

  if (nodes[node].kind != NCM_SPECTRAL_TENSOR_NODE_KIND_PANEL)
    g_error ("ncm_spectral_tensor_find_panel: the point is in the empty node %u.", node);

  return nodes[node].index;
}

/**
 * ncm_spectral_tensor_eval:
 * @st: a #NcmSpectralTensor
 * @n_vars: number of variables, #NcmSpectralTensor:n-vars
 * @x: (array length=n_vars): the point
 *
 * In a filled table, evaluates the function at @x on the panel given by
 * ncm_spectral_tensor_find_panel(), with its errors. Outside the domain the series of the
 * panel that contains the point obtained by clamping each coordinate to the domain is
 * extrapolated, without an error and outside the tolerance of the table: the caller
 * compares the point with the range of ncm_spectral_tensor_get_range() before the call.
 *
 * Returns: $F (x)$.
 */
gdouble
ncm_spectral_tensor_eval (NcmSpectralTensor *st, guint n_vars, const gdouble *x)
{
  return ncm_spectral_tensor_eval_on (st, ncm_spectral_tensor_find_panel (st, n_vars, x), n_vars, x);
}

/* The series sum_{k < K} c[k] T_k (s) by the Clenshaw recurrence */
static inline __attribute__ ((always_inline)) gdouble

_ncm_spectral_tensor_clenshaw_1 (const gdouble *c, guint K, gdouble s)
{
  const gdouble s2 = 2.0 * s;
  gdouble b1       = 0.0;
  gdouble b2       = 0.0;
  guint k;

  for (k = K - 1; k > 0; k--)
  {
    const gdouble b0 = s2 * b1 - b2 + c[k];

    b2 = b1;
    b1 = b0;
  }

  return s * b1 - b2 + c[0];
}

/*
 * The series of a panel in the variables 0, ..., d, d >= 1, at s[0..d]: the Clenshaw
 * recurrence in variable d, whose coefficient k is the series in the variables below d of
 * the block at c + k stride[d]. Used for five variables or more, and for a panel with more
 * than NCM_SPECTRAL_TENSOR_BASIS_K_MAX coefficients in a variable.
 */
static gdouble
_ncm_spectral_tensor_clenshaw (const gdouble *c, const guint *K, const gsize *stride, const gdouble *s, guint d)
{
  const gdouble s2 = 2.0 * s[d];
  gdouble b1       = 0.0;
  gdouble b2       = 0.0;
  guint k;

  for (k = K[d] - 1; k > 0; k--)
  {
    const gdouble *ck = c + (gsize) k * stride[d];
    const gdouble a   = (d == 1) ? _ncm_spectral_tensor_clenshaw_1 (ck, K[0], s[0]) : _ncm_spectral_tensor_clenshaw (ck, K, stride, s, d - 1);
    const gdouble b0  = s2 * b1 - b2 + a;

    b2 = b1;
    b1 = b0;
  }

  {
    const gdouble a = (d == 1) ? _ncm_spectral_tensor_clenshaw_1 (c, K[0], s[0]) : _ncm_spectral_tensor_clenshaw (c, K, stride, s, d - 1);

    return s[d] * b1 - b2 + a;
  }
}

/*
 * Largest number of coefficients in a variable of the sums with the values T_k (s_i): that
 * of a panel of NcmSpectralTensorBuilder, 2^10 + 1. The values are on the stack.
 */
#define NCM_SPECTRAL_TENSOR_BASIS_K_MAX (1025)

/*
 * Largest number of values T_k (s) computed by the product formulas or by four chains; above
 * it the three-term recurrence is used. Measured error of the values near s = +-1, against
 * the three-term recurrence: equal up to 17 values, twice at 33, five times at 129. It is
 * also the largest row length with its own copy of the sums.
 */
#define NCM_SPECTRAL_TENSOR_BASIS_K_FAST (33)

/* T_0 (s), ..., T_{K - 1} (s) by the three-term recurrence */
static inline __attribute__ ((always_inline)) void

_ncm_spectral_tensor_cheb_T (gdouble *T, const guint K, const gdouble s)
{
  const gdouble s2 = 2.0 * s;
  guint k;

  T[0] = 1.0;

  if (K > 1)
    T[1] = s;

  for (k = 2; k < K; k++)
    T[k] = s2 * T[k - 1] - T[k - 2];
}

/*
 * T_0 (s), ..., T_{K - 1} (s) by the product formulas T_2k = 2 T_k^2 - 1 and
 * T_2k+1 = 2 T_k T_k+1 - s: the value k depends on about log2 (k) earlier ones. For K a
 * constant at the call site, where the loop unrolls.
 */
static inline __attribute__ ((always_inline)) void

_ncm_spectral_tensor_cheb_T_prod (gdouble *T, const guint K, const gdouble s)
{
  guint k;

  T[0] = 1.0;

  if (K > 1)
    T[1] = s;

  for (k = 2; k < K; k++)
  {
    const guint h = k / 2;

    T[k] = (k & 1) ? 2.0 * T[h] * T[h + 1] - s : 2.0 * T[h] * T[h] - 1.0;
  }
}

/*
 * T_0 (s), ..., T_{K - 1} (s) in four chains held in registers, T_k+4 = 2 T_4 T_k - T_k-4
 * with T_-k = T_k for the first step: four values per dependent step. Writes up to
 * 4 ceil (K / 4) values, at least four, so T has room for three values more than K.
 */
static inline __attribute__ ((always_inline)) void

_ncm_spectral_tensor_cheb_T_chains (gdouble *T, const guint K, const gdouble s)
{
  const gdouble s2 = 2.0 * s;
  gdouble a0       = 1.0;
  gdouble a1       = s;
  gdouble a2       = s2 * s - 1.0;
  gdouble a3       = s2 * a2 - s;
  const gdouble T4 = 2.0 * a2 * a2 - 1.0;
  const gdouble m4 = 2.0 * T4;
  gdouble b0       = T4;
  gdouble b1       = m4 * a1 - a3;
  gdouble b2       = m4 * a2 - a2;
  gdouble b3       = m4 * a3 - a1;
  guint k;

  T[0] = a0;
  T[1] = a1;
  T[2] = a2;
  T[3] = a3;

  for (k = 4; k < K; k += 4)
  {
    const gdouble c0 = m4 * b0 - a0;
    const gdouble c1 = m4 * b1 - a1;
    const gdouble c2 = m4 * b2 - a2;
    const gdouble c3 = m4 * b3 - a3;

    T[k]     = b0;
    T[k + 1] = b1;
    T[k + 2] = b2;
    T[k + 3] = b3;

    a0 = b0;
    a1 = b1;
    a2 = b2;
    a3 = b3;
    b0 = c0;
    b1 = c1;
    b2 = c2;
    b3 = c3;
  }
}

/* T_0 (s), ..., T_{K - 1} (s) for K known at run time: four chains up to K_FAST values */
static inline __attribute__ ((always_inline)) void

_ncm_spectral_tensor_cheb_T_any (gdouble *T, const guint K, const gdouble s)
{
  if (K <= NCM_SPECTRAL_TENSOR_BASIS_K_FAST)
    _ncm_spectral_tensor_cheb_T_chains (T, K, s);
  else
    _ncm_spectral_tensor_cheb_T (T, K, s);
}

/*
 * The series of a block of two variables, sum_k1 T1[k1] (row k1 . T0), from the values
 * T0[k0] = T_k0 (s_0) and T1[k1] = T_k1 (s_1). A row is a dot product with T0, four rows in
 * one pass over the columns: the dot products are independent, and a pass is one loop.
 * With K0 a constant at the call site the loops have no remainder.
 */
static inline __attribute__ ((always_inline)) gdouble

_ncm_spectral_tensor_basis_2 (const gdouble *c, const guint K0, const guint K1, const gdouble *T0, const gdouble *T1)
{
  gdouble acc = 0.0;
  guint j, k;

  for (k = 0; k + 4 <= K1; k += 4)
  {
    const gdouble *r0 = c + (gsize) k * K0;
    const gdouble *r1 = r0 + K0;
    const gdouble *r2 = r1 + K0;
    const gdouble *r3 = r2 + K0;
    gdouble d0        = 0.0;
    gdouble d1        = 0.0;
    gdouble d2        = 0.0;
    gdouble d3        = 0.0;

    #pragma omp simd reduction(+:d0,d1,d2,d3)

    for (j = 0; j < K0; j++)
    {
      const gdouble t = T0[j];

      d0 += r0[j] * t;
      d1 += r1[j] * t;
      d2 += r2[j] * t;
      d3 += r3[j] * t;
    }

    acc += T1[k] * d0 + T1[k + 1] * d1 + T1[k + 2] * d2 + T1[k + 3] * d3;
  }

  for ( ; k < K1; k++)
  {
    const gdouble *row = c + (gsize) k * K0;
    gdouble d          = 0.0;

    #pragma omp simd reduction(+:d)

    for (j = 0; j < K0; j++)
      d += row[j] * T0[j];

    acc += T1[k] * d;
  }

  return acc;
}

typedef void (*NcmSpectralTensorChebFunc) (gdouble *T, const gdouble s);
typedef gdouble (*NcmSpectralTensorBlockFunc) (const gdouble *c, const guint K0, const guint K1, const gdouble *T0, const gdouble *T1);

/*
 * The copies for the row lengths k0 = 1, ..., NCM_SPECTRAL_TENSOR_BASIS_K_FAST: the values
 * T_0 (s), ..., T_{k0 - 1} (s) by the product formulas, and
 * _ncm_spectral_tensor_basis_2() with K0 = k0, which ignores its argument K0. The tables
 * have the copies of row length k0 at index k0 - 1.
 */
/* *INDENT-OFF* */
#define NCM_SPECTRAL_TENSOR_BASIS_K0_LIST(X) \
  X (1) X (2) X (3) X (4) X (5) X (6) X (7) X (8) X (9) X (10) X (11) \
  X (12) X (13) X (14) X (15) X (16) X (17) X (18) X (19) X (20) X (21) X (22) \
  X (23) X (24) X (25) X (26) X (27) X (28) X (29) X (30) X (31) X (32) X (33)

#define NCM_SPECTRAL_TENSOR_BASIS_FIXED(k0) \
  static void \
  _ncm_spectral_tensor_cheb_T_ ## k0 (gdouble *T, const gdouble s) \
  { \
    _ncm_spectral_tensor_cheb_T_prod (T, k0, s); \
  } \
  static gdouble \
  _ncm_spectral_tensor_block_ ## k0 (const gdouble *c, const guint K0, const guint K1, const gdouble *T0, const gdouble *T1) \
  { \
    return _ncm_spectral_tensor_basis_2 (c, k0, K1, T0, T1); \
  }

#define NCM_SPECTRAL_TENSOR_BASIS_CHEB_ENTRY(k0) &_ncm_spectral_tensor_cheb_T_ ## k0,
#define NCM_SPECTRAL_TENSOR_BASIS_BLOCK_ENTRY(k0) &_ncm_spectral_tensor_block_ ## k0,

NCM_SPECTRAL_TENSOR_BASIS_K0_LIST (NCM_SPECTRAL_TENSOR_BASIS_FIXED)

static const NcmSpectralTensorChebFunc _ncm_spectral_tensor_cheb_T_fixed[NCM_SPECTRAL_TENSOR_BASIS_K_FAST] = {
  NCM_SPECTRAL_TENSOR_BASIS_K0_LIST (NCM_SPECTRAL_TENSOR_BASIS_CHEB_ENTRY)
};

static const NcmSpectralTensorBlockFunc _ncm_spectral_tensor_block_fixed[NCM_SPECTRAL_TENSOR_BASIS_K_FAST] = {
  NCM_SPECTRAL_TENSOR_BASIS_K0_LIST (NCM_SPECTRAL_TENSOR_BASIS_BLOCK_ENTRY)
};
/* *INDENT-ON* */

/* _ncm_spectral_tensor_basis_2() for a row length above NCM_SPECTRAL_TENSOR_BASIS_K_FAST */
static gdouble
_ncm_spectral_tensor_block_any (const gdouble *c, const guint K0, const guint K1, const gdouble *T0, const gdouble *T1)
{
  return _ncm_spectral_tensor_basis_2 (c, K0, K1, T0, T1);
}

/*
 * The coefficients of panel p, with its numbers of coefficients in *K and the Chebyshev
 * variables of x on it in s. Always inlined, so that n_vars is a constant in each caller.
 */
static inline __attribute__ ((always_inline)) const gdouble *

_ncm_spectral_tensor_panel_at (NcmSpectralTensor *st, guint p, const guint n_vars, const gdouble *x, const guint **K, gdouble *s)
{
  const NcmSpectralTensorPanel *pn = &g_array_index (st->panels, NcmSpectralTensorPanel, p);
  const gdouble *lower             = &g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * pn->node);
  const gdouble *upper             = lower + n_vars;
  guint i;

  for (i = 0; i < n_vars; i++)
    s[i] = (2.0 * x[i] - lower[i] - upper[i]) / (upper[i] - lower[i]);

  *K = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);

  return &g_array_index (st->coeffs, gdouble, pn->offset);
}

/*
 * The series with the coefficients c, K[0] ... K[n_vars - 1] of them (the first variable
 * fastest), at the Chebyshev variables s, by nested Clenshaw recurrences: any number of
 * variables and of coefficients.
 */
static gdouble
_ncm_spectral_tensor_dense_clenshaw (const gdouble *c, const guint *K, const guint n_vars, const gdouble *s)
{
  gsize stride[NCM_SPECTRAL_TENSOR_MAX_VARS];
  guint i;

  if (n_vars == 1)
    return _ncm_spectral_tensor_clenshaw_1 (c, K[0], s[0]);

  stride[0] = 1;

  for (i = 1; i < n_vars; i++)
    stride[i] = stride[i - 1] * K[i - 1];

  return _ncm_spectral_tensor_clenshaw (c, K, stride, s, n_vars - 1);
}

/*
 * The series with the coefficients c, K[0] ... K[n_vars - 1] of them, n_vars from two to four,
 * at the Chebyshev variables s. The values T_k (s_i) of every variable are computed first,
 * those of the first variable by the copy of its row length. The series is then the sum over
 * the blocks of the last variables of T_k (s_i) times the series of the block, the blocks of
 * two variables summed by the copy of the row length. A variable with more than
 * NCM_SPECTRAL_TENSOR_BASIS_K_MAX coefficients takes the Clenshaw recurrences. Always
 * inlined, n_vars a constant.
 */
static inline __attribute__ ((always_inline)) gdouble

_ncm_spectral_tensor_dense_basis (const gdouble *c, const guint *K, const guint n_vars, const gdouble *s)
{
  gdouble T0[NCM_SPECTRAL_TENSOR_BASIS_K_MAX + 3];
  gdouble T1[NCM_SPECTRAL_TENSOR_BASIS_K_MAX + 3];
  NcmSpectralTensorBlockFunc block;
  guint K0, i;

  for (i = 0; i < n_vars; i++)
  {
    if (K[i] > NCM_SPECTRAL_TENSOR_BASIS_K_MAX)
      return _ncm_spectral_tensor_dense_clenshaw (c, K, n_vars, s);
  }

  K0 = K[0];

  if (K0 <= NCM_SPECTRAL_TENSOR_BASIS_K_FAST)
  {
    _ncm_spectral_tensor_cheb_T_fixed[K0 - 1](T0, s[0]);
    block = _ncm_spectral_tensor_block_fixed[K0 - 1];
  }
  else
  {
    _ncm_spectral_tensor_cheb_T (T0, K0, s[0]);
    block = &_ncm_spectral_tensor_block_any;
  }

  _ncm_spectral_tensor_cheb_T_any (T1, K[1], s[1]);

  if (n_vars == 2)
  {
    return block (c, K0, K[1], T0, T1);
  }
  else
  {
    const gsize stride2 = (gsize) K0 * K[1];
    gdouble T2[NCM_SPECTRAL_TENSOR_BASIS_K_MAX + 3];
    gdouble acc2 = 0.0;
    guint k2;

    _ncm_spectral_tensor_cheb_T_any (T2, K[2], s[2]);

    if (n_vars == 3)
    {
      for (k2 = 0; k2 < K[2]; k2++)
        acc2 += T2[k2] * block (c + (gsize) k2 * stride2, K0, K[1], T0, T1);

      return acc2;
    }
    else
    {
      const gsize stride3 = stride2 * K[2];
      gdouble T3[NCM_SPECTRAL_TENSOR_BASIS_K_MAX + 3];
      gdouble acc3 = 0.0;
      guint k3;

      _ncm_spectral_tensor_cheb_T_any (T3, K[3], s[3]);

      for (k3 = 0; k3 < K[3]; k3++)
      {
        const gdouble *c3 = c + (gsize) k3 * stride3;

        acc2 = 0.0;

        for (k2 = 0; k2 < K[2]; k2++)
          acc2 += T2[k2] * block (c3 + (gsize) k2 * stride2, K0, K[1], T0, T1);

        acc3 += T3[k3] * acc2;
      }

      return acc3;
    }
  }
}

/*
 * The series of the DENSE panel p at x, n_vars from one to four: the Clenshaw recurrence for
 * one variable, the values T_k (s_i) for two to four. Always inlined, n_vars a constant.
 */
static inline __attribute__ ((always_inline)) gdouble

_ncm_spectral_tensor_eval_on_dense (NcmSpectralTensor *st, guint p, const guint n_vars, const gdouble *x)
{
  const guint *K;
  gdouble s[NCM_SPECTRAL_TENSOR_MAX_VARS];
  const gdouble *c = _ncm_spectral_tensor_panel_at (st, p, n_vars, x, &K, s);

  if (n_vars == 1)
    return _ncm_spectral_tensor_clenshaw_1 (c, K[0], s[0]);

  return _ncm_spectral_tensor_dense_basis (c, K, n_vars, s);
}

/**
 * ncm_spectral_tensor_eval_on:
 * @st: a #NcmSpectralTensor
 * @p: panel index
 * @n_vars: number of variables, #NcmSpectralTensor:n-vars
 * @x: (array length=n_vars): the point
 *
 * For a point whose panel is known, evaluates the series of panel @p at @x. With one
 * variable the series is summed by the Clenshaw recurrence. With two to four variables and
 * at most 1025 coefficients in each, it is summed from the values $T_k (s_i)$, computed by
 * recurrences of the Chebyshev polynomials. Otherwise it is summed by Clenshaw recurrences,
 * nested from the last variable, outermost, to the first. A panel of format
 * %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER is summed from its factors and its core: the
 * vectors $\sum_k U_i{}^{k}{}_{\nu} T_k (s_i)$ by Clenshaw recurrences, then their products with the
 * core. The index @p must be below ncm_spectral_tensor_get_n_panels() and @n_vars must be
 * #NcmSpectralTensor:n-vars; neither is checked.
 *
 * Returns: the series of panel @p at @x.
 */
gdouble
ncm_spectral_tensor_eval_on (NcmSpectralTensor *st, guint p, guint n_vars, const gdouble *x)
{
  if (g_array_index (st->panels, NcmSpectralTensorPanel, p).format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER)
    return _ncm_spectral_tensor_eval_on_tucker (st, p, n_vars, x);

  switch (n_vars)
  {
    case 1:
      return _ncm_spectral_tensor_eval_on_dense (st, p, 1, x);

    case 2:
      return _ncm_spectral_tensor_eval_on_dense (st, p, 2, x);

    case 3:
      return _ncm_spectral_tensor_eval_on_dense (st, p, 3, x);

    case 4:
      return _ncm_spectral_tensor_eval_on_dense (st, p, 4, x);

    default:
    {
      const guint *K;
      gdouble s[NCM_SPECTRAL_TENSOR_MAX_VARS];
      const gdouble *c = _ncm_spectral_tensor_panel_at (st, p, n_vars, x, &K, s);

      return _ncm_spectral_tensor_dense_clenshaw (c, K, n_vars, s);
    }
  }
}

/*
 * The core of a Tucker panel contracted with the vectors u[i] (r[i] entries) of the variables
 * 0, ..., d: the dot product with u[0] for d = 0, otherwise the sum over the index of variable
 * d of u[d] times the contraction of the block at core + a stride[d].
 */
static gdouble
_ncm_spectral_tensor_tucker_contract (const gdouble *core, const guint *r, const gsize *stride, const gdouble * const *u, guint d)
{
  gdouble acc = 0.0;
  guint a;

  if (d == 0)
    for (a = 0; a < r[0]; a++)
      acc += core[a] * u[0][a];

  else
    for (a = 0; a < r[d]; a++)
      acc += u[d][a] * _ncm_spectral_tensor_tucker_contract (core + (gsize) a * stride[d], r, stride, u, d - 1);



  return acc;
}

/*
 * Largest sum of the ranks of a Tucker panel whose vectors u_i are on the stack; a larger
 * panel takes them from the heap.
 */
#define NCM_SPECTRAL_TENSOR_TUCKER_STACK (4096)
#define NCM_SPECTRAL_TENSOR_TUCKER_ROWS (8)  /* measured: rank 8 and 16 gain, 2 and 4 lose */

/*
 * The series of a TUCKER panel in its first nf variables at their Chebyshev variables s, from
 * the factors of those variables, U (U_0, ..., U_{nf - 1} one after the other, U_i of K_i rows
 * and r_i columns, stored by rows), and a core g in their ranks (r_0 ... r_{nf - 1}, the first
 * fastest): for each variable u_i^a = sum_k U_i^{k a} T_k (s_i) by one Clenshaw recurrence per
 * column a, then g contracted with u_0, ..., u_{nf - 1}. A panel evaluated at a point has its
 * own core; the points of a slice, the core summed over the fixed variables.
 */
static inline __attribute__ ((always_inline)) gdouble

_ncm_spectral_tensor_tucker_point (const gdouble *U, const guint *K, const guint *r, const guint nf, const gdouble *g, const gdouble *s)
{
  gdouble ustack[NCM_SPECTRAL_TENSOR_TUCKER_STACK];
  const gdouble *u[NCM_SPECTRAL_TENSOR_MAX_VARS] = {NULL};
  gsize stride[NCM_SPECTRAL_TENSOR_MAX_VARS];
  gdouble *ubuf, *ui;
  gsize r_sum = 0;
  gsize K_max = 0;
  gdouble *T;
  gdouble val;
  guint i, a, k;

  for (i = 0; i < nf; i++)
  {
    r_sum += r[i];
    K_max  = MAX (K_max, K[i]);
  }

  ubuf = (r_sum + K_max <= NCM_SPECTRAL_TENSOR_TUCKER_STACK) ? ustack : g_new (gdouble, r_sum + K_max);
  ui   = ubuf;
  T    = ubuf + r_sum;

  /* u_i = U_i^T T (s_i). From rank NCM_SPECTRAL_TENSOR_TUCKER_ROWS on: the values T_k (s_i)
   * once, then one row of U_i per k, so that the multiply-adds run across the ranks; below it
   * (rows too short to vectorize) one Clenshaw recurrence per rank, as master */
  for (i = 0; i < nf; i++)
  {
    if (r[i] >= NCM_SPECTRAL_TENSOR_TUCKER_ROWS)
    {
      _ncm_spectral_tensor_cheb_T (T, K[i], s[i]);

      for (a = 0; a < r[i]; a++)
        ui[a] = U[a];

      for (k = 1; k < K[i]; k++)
      {
        const gdouble *Uk = U + (gsize) k * r[i];
        const gdouble Tk  = T[k];

        for (a = 0; a < r[i]; a++)
          ui[a] += Uk[a] * Tk;
      }
    }
    else
    {
      const gdouble s2 = 2.0 * s[i];

      for (a = 0; a < r[i]; a++)
      {
        gdouble b1 = 0.0;
        gdouble b2 = 0.0;

        for (k = K[i] - 1; k > 0; k--)
        {
          const gdouble b0 = s2 * b1 - b2 + U[(gsize) k * r[i] + a];

          b2 = b1;
          b1 = b0;
        }

        ui[a] = s[i] * b1 - b2 + U[a];
      }
    }

    u[i] = ui;
    ui  += r[i];
    U   += (gsize) K[i] * r[i];
  }

  stride[0] = 1;

  for (i = 1; i < nf; i++)
    stride[i] = stride[i - 1] * r[i - 1];

  val = _ncm_spectral_tensor_tucker_contract (g, r, stride, u, nf - 1);

  if (ubuf != ustack)
    g_free (ubuf);

  return val;
}

/* The series of the TUCKER panel p at x, from its factors and its core */
static gdouble
_ncm_spectral_tensor_eval_on_tucker (NcmSpectralTensor *st, guint p, guint n_vars, const gdouble *x)
{
  const NcmSpectralTensorPanel *pn = &g_array_index (st->panels, NcmSpectralTensorPanel, p);
  const gdouble *lower             = &g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * pn->node);
  const gdouble *upper             = lower + n_vars;
  const guint *K                   = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);
  const guint *r                   = &g_array_index (st->ranks, guint, (gsize) n_vars * p);
  const gdouble *U                 = &g_array_index (st->coeffs, gdouble, pn->offset);
  gdouble s[NCM_SPECTRAL_TENSOR_MAX_VARS];
  gsize factors = 0;
  guint i;

  for (i = 0; i < n_vars; i++)
  {
    s[i]     = (2.0 * x[i] - lower[i] - upper[i]) / (upper[i] - lower[i]);
    factors += (gsize) K[i] * r[i];
  }

  return _ncm_spectral_tensor_tucker_point (U, K, r, n_vars, U + factors, s);
}

/*
 * Largest number of coefficients in a variable of the sums of several points at once of
 * three or four variables: that of a panel at the default level-cap of
 * NcmSpectralTensorBuilder, 2^7 + 1. The values T_k (s_i) of the points of a pass are on the
 * stack; one variable, summed by Clenshaw recurrences, has no such limit.
 */
#define NCM_SPECTRAL_TENSOR_LANES_K_MAX (129)

/*
 * The series of a panel of n_vars variables, one to four, at M points at once: s[i][j] is
 * the Chebyshev variable i of point j. With one variable, M Clenshaw recurrences. With two
 * to four, the values T[i][k][j] = T_k (s_i) of point j by the three-term recurrence, then
 * the sums with every coefficient loaded once and multiplied into the M points: the loops
 * over the points are over M entries, a constant at the call site, as n_vars is. Every sum
 * runs from the last index to the first, so that the terms of a decaying series are added
 * from the smallest: the rounding error is then that of the Clenshaw recurrences.
 */
static inline __attribute__ ((always_inline)) void

_ncm_spectral_tensor_lanes (const gdouble *c, const guint n_vars, const guint M, const guint *K, gdouble s[4][8], gdouble *out)
{
  guint i, j, k;

  if (n_vars == 1)
  {
    gdouble b1[8];
    gdouble b2[8];

    for (j = 0; j < M; j++)
      b1[j] = b2[j] = 0.0;

    for (k = K[0] - 1; k > 0; k--)
    {
      const gdouble ck = c[k];

      for (j = 0; j < M; j++)
      {
        const gdouble b0 = 2.0 * s[0][j] * b1[j] - b2[j] + ck;

        b2[j] = b1[j];
        b1[j] = b0;
      }
    }

    for (j = 0; j < M; j++)
      out[j] = s[0][j] * b1[j] - b2[j] + c[0];
  }
  else
  {
    const guint K0 = K[0];
    const guint K1 = K[1];
    const guint K2 = (n_vars > 2) ? K[2] : 1;
    const guint K3 = (n_vars > 3) ? K[3] : 1;
    gdouble T[4][NCM_SPECTRAL_TENSOR_LANES_K_MAX][8];
    gdouble acc3[8];
    guint k1, k2, k3;

    for (i = 0; i < n_vars; i++)
    {
      for (j = 0; j < M; j++)
      {
        T[i][0][j] = 1.0;
        T[i][1][j] = s[i][j];
      }

      for (k = 2; k < K[i]; k++)
      {
        for (j = 0; j < M; j++)
          T[i][k][j] = 2.0 * s[i][j] * T[i][k - 1][j] - T[i][k - 2][j];
      }
    }

    for (j = 0; j < M; j++)
      acc3[j] = 0.0;

    for (k3 = K3; k3-- > 0; )
    {
      gdouble acc2[8];

      for (j = 0; j < M; j++)
        acc2[j] = 0.0;

      for (k2 = K2; k2-- > 0; )
      {
        const gdouble *block = c + ((gsize) k3 * K2 + k2) * K1 * K0;
        gdouble acc1[8];

        for (j = 0; j < M; j++)
          acc1[j] = 0.0;

        for (k1 = K1; k1-- > 0; )
        {
          const gdouble *row = block + (gsize) k1 * K0;
          gdouble u[8];

          for (j = 0; j < M; j++)
            u[j] = 0.0;

          for (k = K0; k-- > 0; )
          {
            const gdouble ck = row[k];

            for (j = 0; j < M; j++)
              u[j] += ck * T[0][k][j];
          }

          for (j = 0; j < M; j++)
            acc1[j] += T[1][k1][j] * u[j];
        }

        if (n_vars > 2)
          for (j = 0; j < M; j++)
            acc2[j] += T[2][k2][j] * acc1[j];

        else
          for (j = 0; j < M; j++)
            acc2[j] = acc1[j];
      }

      if (n_vars > 3)
        for (j = 0; j < M; j++)
          acc3[j] += T[3][k3][j] * acc2[j];

      else
        for (j = 0; j < M; j++)
          acc3[j] = acc2[j];
    }

    for (j = 0; j < M; j++)
      out[j] = acc3[j];
  }
}

/*
 * The series of a panel of two variables, K0 x K1 coefficients c (k0 running fastest), at W
 * points at once (s0[w], s1[w]) by nested Clenshaw recurrences: the outer one over k1 of the
 * rows R_{k1} (s0), each the inner one over k0. The rows are taken two at a time, two
 * independent inner recurrences per point that the processor overlaps. Nothing is stored but
 * the recurrences, unlike _ncm_spectral_tensor_lanes(). W is a constant at the call site.
 */
static inline __attribute__ ((always_inline)) void

_ncm_spectral_tensor_clenshaw2 (const gdouble *c, const guint K0, const guint K1, const guint W,
                                const gdouble *s0, const gdouble *s1, gdouble *out)
{
  gdouble s02[8], s12[8], B1[8], B2[8];
  gint l = (gint) K1 - 1;
  guint w;

  #pragma omp simd

  for (w = 0; w < W; w++)
  {
    s02[w] = 2.0 * s0[w];
    s12[w] = 2.0 * s1[w];
    B1[w]  = 0.0;
    B2[w]  = 0.0;
  }

  for ( ; l >= 1; l -= 2)
  {
    const gdouble *ra = c + (gsize) l * K0;
    const gdouble *rb = c + (gsize) (l - 1) * K0;
    gdouble a1[8], a2[8], b1[8], b2[8];
    gint k;

    #pragma omp simd

    for (w = 0; w < W; w++)
      a1[w] = a2[w] = b1[w] = b2[w] = 0.0;

    for (k = (gint) K0 - 1; k >= 1; k--)
    {
      const gdouble ca = ra[k];
      const gdouble cb = rb[k];

      #pragma omp simd

      for (w = 0; w < W; w++)
      {
        const gdouble a0 = s02[w] * a1[w] - a2[w] + ca;
        const gdouble b0 = s02[w] * b1[w] - b2[w] + cb;

        a2[w] = a1[w];
        a1[w] = a0;
        b2[w] = b1[w];
        b1[w] = b0;
      }
    }

    #pragma omp simd

    for (w = 0; w < W; w++)
    {
      const gdouble Ra = s0[w] * a1[w] - a2[w] + ra[0];
      const gdouble Rb = s0[w] * b1[w] - b2[w] + rb[0];
      const gdouble Bl = s12[w] * B1[w] - B2[w] + Ra;

      if (l - 1 > 0)
      {
        const gdouble Bm = s12[w] * Bl - B1[w] + Rb;

        B2[w] = Bl;
        B1[w] = Bm;
      }
      else
      {
        out[w] = s1[w] * Bl - B1[w] + Rb;
      }
    }
  }

  if (l == 0)
  {
    gdouble a1[8], a2[8];
    gint k;

    #pragma omp simd

    for (w = 0; w < W; w++)
      a1[w] = a2[w] = 0.0;

    for (k = (gint) K0 - 1; k >= 1; k--)
    {
      const gdouble ca = c[k];

      #pragma omp simd

      for (w = 0; w < W; w++)
      {
        const gdouble a0 = s02[w] * a1[w] - a2[w] + ca;

        a2[w] = a1[w];
        a1[w] = a0;
      }
    }

    #pragma omp simd

    for (w = 0; w < W; w++)
      out[w] = s1[w] * B1[w] - B2[w] + (s0[w] * a1[w] - a2[w] + c[0]);
  }
}


/*
 * The series of a DENSE panel of two variables with K0 x K1 coefficients c on [lower, upper]
 * at the n points of x (two values each), for blocks small enough
 * (_ncm_spectral_tensor_use_clenshaw2()): passes of 8 points by the nested Clenshaw
 * recurrences, then of 4, 2 or 3 points left padded to 4 by repeating the last one. Returns the
 * number of points left, 0 or 1: one point padded to 4 costs more than the single-point kernels,
 * which the caller uses for it. Not inlined, so that it leaves the code of the other kernels as
 * it was.
 */
static __attribute__ ((noinline)) guint
_ncm_spectral_tensor_clenshaw2_points (const gdouble *c, const guint *K, const gdouble *lower, const gdouble *upper,
                                       guint n, const gdouble *x, gdouble *fval)
{
  const gdouble a0 = lower[0] + upper[0], i0 = 1.0 / (upper[0] - lower[0]);
  const gdouble a1 = lower[1] + upper[1], i1 = 1.0 / (upper[1] - lower[1]);
  gdouble s0[8], s1[8], o[8];
  guint j;

  while (n >= 8)
  {
    for (j = 0; j < 8; j++)
    {
      s0[j] = (2.0 * x[2 * j] - a0) * i0;
      s1[j] = (2.0 * x[2 * j + 1] - a1) * i1;
    }

    _ncm_spectral_tensor_clenshaw2 (c, K[0], K[1], 8, s0, s1, fval);

    x    += 16;
    fval += 8;
    n    -= 8;
  }

  while (n >= 2)
  {
    const guint m = MIN (n, 4);

    for (j = 0; j < 4; j++)
    {
      const guint jj = MIN (j, m - 1);

      s0[j] = (2.0 * x[2 * jj] - a0) * i0;
      s1[j] = (2.0 * x[2 * jj + 1] - a1) * i1;
    }

    _ncm_spectral_tensor_clenshaw2 (c, K[0], K[1], 4, s0, s1, o);

    for (j = 0; j < m; j++)
      fval[j] = o[j];

    x    += 2 * m;
    fval += m;
    n    -= m;
  }

  return n;
}

/* Where the nested Clenshaw recurrences beat the values T_k of _ncm_spectral_tensor_lanes() */
#define NCM_SPECTRAL_TENSOR_CLENSHAW2_MAX (400)

static inline gboolean
_ncm_spectral_tensor_use_clenshaw2 (const guint *K, const guint nf, const guint n)
{
  return (nf == 2) && (n >= 2) && ((gsize) K[0] * K[1] <= NCM_SPECTRAL_TENSOR_CLENSHAW2_MAX);
}

/*
 * The series of panel p at the n consecutive points of x, for n_vars from one to four and at
 * most NCM_SPECTRAL_TENSOR_LANES_K_MAX coefficients in each variable: passes of 8 points,
 * then one of 4, then the points left one at a time. Always inlined, n_vars a constant.
 */
static inline __attribute__ ((always_inline)) void

_ncm_spectral_tensor_eval_on_run (NcmSpectralTensor *st, guint p, const guint n_vars, guint n, const gdouble *x, gdouble *fval)
{
  const NcmSpectralTensorPanel *pn = &g_array_index (st->panels, NcmSpectralTensorPanel, p);
  const gdouble *lower             = &g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * pn->node);
  const gdouble *upper             = lower + n_vars;
  const guint *K                   = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);
  const gdouble *c                 = &g_array_index (st->coeffs, gdouble, pn->offset);
  gdouble s[4][8];
  guint i, j;

  while (n >= 8)
  {
    for (i = 0; i < n_vars; i++)
    {
      for (j = 0; j < 8; j++)
        s[i][j] = (2.0 * x[n_vars * j + i] - lower[i] - upper[i]) / (upper[i] - lower[i]);
    }

    _ncm_spectral_tensor_lanes (c, n_vars, 8, K, s, fval);

    x    += 8 * n_vars;
    fval += 8;
    n    -= 8;
  }

  if (n >= 4)
  {
    for (i = 0; i < n_vars; i++)
    {
      for (j = 0; j < 4; j++)
        s[i][j] = (2.0 * x[n_vars * j + i] - lower[i] - upper[i]) / (upper[i] - lower[i]);
    }

    _ncm_spectral_tensor_lanes (c, n_vars, 4, K, s, fval);

    x    += 4 * n_vars;
    fval += 4;
    n    -= 4;
  }

  for (j = 0; j < n; j++)
    fval[j] = ncm_spectral_tensor_eval_on (st, p, n_vars, &x[n_vars * j]);
}

/*
 * _ncm_spectral_tensor_eval_on_run() for the number of variables of st, one copy for each.
 * The arrays of DENSE panels keep this driver of their own, master's, rather than the one of
 * the reduced panels of slices (_ncm_spectral_tensor_dense_run()): with the same kernel inside,
 * GCC's vectorizer cost model gave the shared driver's copies of _ncm_spectral_tensor_lanes()
 * a worse vectorization of the sums (the 8 accumulators in scalar registers, up to 1.3 times
 * the instructions), depending on the function it was inlined into.
 */
static void
_ncm_spectral_tensor_eval_on_array (NcmSpectralTensor *st, guint p, guint n, const gdouble *x, gdouble *fval)
{
  const guint n_vars = st->n_vars;
  const guint *K     = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);
  gboolean lanes     = (n_vars <= 4) && (n >= 4) &&
                       (g_array_index (st->panels, NcmSpectralTensorPanel, p).format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE);
  guint i, j;

  if (_ncm_spectral_tensor_use_clenshaw2 (K, n_vars, n) &&
      (g_array_index (st->panels, NcmSpectralTensorPanel, p).format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE))
  {
    const NcmSpectralTensorPanel *pn = &g_array_index (st->panels, NcmSpectralTensorPanel, p);
    const gdouble *lower             = &g_array_index (st->node_bounds, gdouble, (gsize) 4 * pn->node);
    const gdouble *c                 = &g_array_index (st->coeffs, gdouble, pn->offset);

    if (_ncm_spectral_tensor_clenshaw2_points (c, K, lower, lower + 2, n, x, fval) == 1)
      fval[n - 1] = ncm_spectral_tensor_eval_on (st, p, 2, &x[2 * (n - 1)]);

    return;
  }

  for (i = 0; lanes && (i < n_vars); i++)
    lanes = (K[i] <= NCM_SPECTRAL_TENSOR_LANES_K_MAX);

  if (!lanes)
  {
    for (j = 0; j < n; j++)
      fval[j] = ncm_spectral_tensor_eval_on (st, p, n_vars, &x[n_vars * j]);

    return;
  }

  switch (n_vars)
  {
    case 1:
      _ncm_spectral_tensor_eval_on_run (st, p, 1, n, x, fval);
      break;

    case 2:
      _ncm_spectral_tensor_eval_on_run (st, p, 2, n, x, fval);
      break;

    case 3:
      _ncm_spectral_tensor_eval_on_run (st, p, 3, n, x, fval);
      break;

    default:
      _ncm_spectral_tensor_eval_on_run (st, p, 4, n, x, fval);
      break;
  }
}

/* Number of reduced panels each thread keeps, and the largest kept (in values, 512 KiB) */
#define NCM_SPECTRAL_TENSOR_KEPT (8)
#define NCM_SPECTRAL_TENSOR_KEPT_MAX_LEN (65536)

/*
 * A reduced panel kept by a thread: the block of _ncm_spectral_tensor_slice_reduce() for panel
 * p and expand (NULL for the stored core of a TUCKER panel of an array), and spent, the extra
 * operations of the points of that panel summed from the factors instead of an expansion
 * (_ncm_spectral_tensor_tucker_run()), with the costs of the choice once found (costed): a point
 * from the factors, a point of the lanes and a point left of the expanded panel, the expansion
 * and the size of the expanded panel (_ncm_spectral_tensor_tucker_costs()).
 */
typedef struct _NcmSpectralTensorKept
{
  guint p;
  gboolean expand;
  gdouble spent;
  GArray *block;
  gboolean costed;
  gdouble factor_point;
  gdouble lane_point;
  gdouble one_point;
  gdouble pass4;
  gdouble expand_cost;
  gdouble size;
} NcmSpectralTensorKept;

/*
 * Per-thread work of the evaluation of runs, kept between calls: the scratch of the
 * reductions, and the reduced panels of the table of stamp stamp at the m fixed values x_fixed,
 * the last n_kept of them, next the one to replace. A caller that evaluates a table in several
 * calls with the same fixed values, as the nodes of one galaxy at a point of a fit, reduces each
 * panel once.
 */
typedef struct _NcmSpectralTensorWork
{
  GArray *scratch;
  gsize stamp;
  guint m;
  gdouble x_fixed[NCM_SPECTRAL_TENSOR_MAX_VARS];
  guint n_kept;
  guint next;
  NcmSpectralTensorKept kept[NCM_SPECTRAL_TENSOR_KEPT];
} NcmSpectralTensorWork;

static void
_ncm_spectral_tensor_work_free (gpointer data)
{
  NcmSpectralTensorWork *sw = data;
  guint k;

  for (k = 0; k < NCM_SPECTRAL_TENSOR_KEPT; k++)
    g_clear_pointer (&sw->kept[k].block, g_array_unref);

  g_array_unref (sw->scratch);
  g_free (sw);
}

static GPrivate _ncm_spectral_tensor_work = G_PRIVATE_INIT (_ncm_spectral_tensor_work_free);

static NcmSpectralTensorWork *
_ncm_spectral_tensor_work_get (void)
{
  NcmSpectralTensorWork *sw = g_private_get (&_ncm_spectral_tensor_work);

  if (G_UNLIKELY (sw == NULL))
  {
    sw          = g_new0 (NcmSpectralTensorWork, 1);
    sw->scratch = g_array_new (FALSE, FALSE, sizeof (gdouble));
    g_private_set (&_ncm_spectral_tensor_work, sw);
  }

  return sw;
}

/*
 * The entry kept by sw for panel p of st and expand at the m fixed values x_fixed, or a new
 * one (block NULL, spent 0) in place of the oldest. The kept panels are dropped first when the
 * stamp of st or the fixed values differ from those they were reduced for.
 */
static NcmSpectralTensorKept *
_ncm_spectral_tensor_kept (NcmSpectralTensorWork *sw, NcmSpectralTensor *st, guint p, const guint m, const gdouble *x_fixed, const gboolean expand, gboolean *found)
{
  NcmSpectralTensorKept *kb;
  guint k;

  if ((sw->stamp != st->stamp) || (sw->m != m) || ((m > 0) && (memcmp (sw->x_fixed, x_fixed, sizeof (gdouble) * m) != 0)))
  {
    sw->stamp  = st->stamp;
    sw->m      = m;
    sw->n_kept = 0;
    sw->next   = 0;

    if (m > 0)
      memcpy (sw->x_fixed, x_fixed, sizeof (gdouble) * m);
  }

  for (k = 0; k < sw->n_kept; k++)
  {
    kb = &sw->kept[k];

    if ((kb->p == p) && (kb->expand == expand))
    {
      *found = TRUE;

      return kb;
    }
  }

  kb         = &sw->kept[sw->next];
  kb->p      = p;
  kb->expand = expand;
  kb->spent  = 0.0;
  kb->costed = FALSE;

  if (kb->block != NULL)
    g_array_set_size (kb->block, 0);

  sw->next   = (sw->next + 1) % NCM_SPECTRAL_TENSOR_KEPT;
  sw->n_kept = MIN (sw->n_kept + 1, NCM_SPECTRAL_TENSOR_KEPT);
  *found     = FALSE;

  return kb;
}

static void _ncm_spectral_tensor_slice_reduce (NcmSpectralTensor *st, guint p, const guint nf, const gdouble *x_fixed, GArray *scratch, const gboolean expand, gdouble **block);

/*
 * The block of _ncm_spectral_tensor_slice_reduce() for panel p of st at the m fixed values
 * x_fixed, from the entry kept in sw when it holds it, otherwise reduced and, when it has at
 * most NCM_SPECTRAL_TENSOR_KEPT_MAX_LEN values, kept. kb is the entry of _ncm_spectral_tensor_kept(), found whether it was
 * there. The result is valid until the next call in this thread.
 */
static const gdouble *
_ncm_spectral_tensor_reduced (NcmSpectralTensor *st, guint p, const guint nf, const gdouble *x_fixed, NcmSpectralTensorWork *sw, NcmSpectralTensorKept *kb, const gboolean found)
{
  const guint *K = &g_array_index (st->n_coeffs, guint, (gsize) st->n_vars * p);
  const guint *r = &g_array_index (st->ranks, guint, (gsize) st->n_vars * p);
  gdouble *block;
  gsize len = 1;
  guint k;

  if (found && (kb->block != NULL) && (kb->block->len > 0))
    return &g_array_index (kb->block, gdouble, 0);

  _ncm_spectral_tensor_slice_reduce (st, p, nf, x_fixed, sw->scratch, kb->expand, &block);

  /* The size of the block: the expanded panel, or the core of a TUCKER panel in its free ranks */
  for (k = 0; k < nf; k++)
    len *= (kb->expand || (g_array_index (st->panels, NcmSpectralTensorPanel, p).format != NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER)) ? K[k] : r[k];

  if (len <= NCM_SPECTRAL_TENSOR_KEPT_MAX_LEN)
  {
    if (kb->block == NULL)
      kb->block = g_array_new (FALSE, FALSE, sizeof (gdouble));

    g_array_set_size (kb->block, len);
    memcpy (kb->block->data, block, sizeof (gdouble) * len);
  }

  return block;
}

static inline __attribute__ ((always_inline)) void _ncm_spectral_tensor_dense_run (const gdouble *c, const guint *K, const gdouble *lower, const gdouble *upper, const guint nf, guint n, const gdouble *x, gdouble *fval);

/*
 * The costs of the choice, for the points of a TUCKER panel, between summing every point from
 * the factors (_ncm_spectral_tensor_tucker_point(): F = sum_i K_i r_i + prod_i r_i operations a
 * point) and expanding the panel once (mode products: E operations) to sum the points as a
 * DENSE block (prod_i K_i coefficients a point, in passes of 8 or 4 points and the points left
 * one at a time). The costs are in cycles, fitted on the tensor benchmark (forced builds of each
 * strategy, TUCKER panels of 1 to 5 free variables, K = 9 and 33, ranks K/2 and K/4):
 *
 *   a point from the factors   FACTOR_POINT + FACTOR_OP F
 *   a point of the lanes       DENSE_POINT + DENSE_LANE prod_i K_i + DENSE_T sum_i K_i
 *   a point left               DENSE_ONE_POINT + DENSE_ONE prod_i K_i + DENSE_T sum_i K_i
 *                              (a point alone waits on the latency of its recurrences)
 *   the expansion              EXPAND_FIXED + EXPAND_OP E
 *
 * Slices (fixed variables) were refitted after the faster mode product and factor vectors, by a
 * search of the constants that pick the faster forced build (K = 5 to 33, 1 to 4 free variables,
 * fixed values new every call): a point from the factors SLICE_FACTOR_POINT + FACTOR_OP F, the
 * expansion SLICE_EXPAND_OP E, the 2-variable DENSE runs priced with the nested Clenshaw passes.
 *
 * See _ncm_spectral_tensor_tucker_run().
 */
#define NCM_SPECTRAL_TENSOR_COST_SLICE_FACTOR_POINT (150.0)
#define NCM_SPECTRAL_TENSOR_COST_SLICE_EXPAND_OP (2.25)
#define NCM_SPECTRAL_TENSOR_COST_FACTOR_POINT (53.0)
#define NCM_SPECTRAL_TENSOR_COST_FACTOR_OP (2.2)
#define NCM_SPECTRAL_TENSOR_COST_DENSE_POINT (21.0)
#define NCM_SPECTRAL_TENSOR_COST_DENSE_LANE (0.31)
#define NCM_SPECTRAL_TENSOR_COST_DENSE_ONE (1.1)
#define NCM_SPECTRAL_TENSOR_COST_DENSE_ONE_POINT (100.0)
#define NCM_SPECTRAL_TENSOR_COST_DENSE_T (1.2)
#define NCM_SPECTRAL_TENSOR_COST_EXPAND_FIXED (500.0)
#define NCM_SPECTRAL_TENSOR_COST_EXPAND_OP (1.5)
/* Two free variables with K0 K1 <= NCM_SPECTRAL_TENSOR_CLENSHAW2_MAX: the nested Clenshaw
 * recurrences, a + b K0 K1 per point in passes of 8, c + d K0 K1 per (padded) pass of 4,
 * fitted on the 2-variable array cells of K 5, 9 and 17 */
#define NCM_SPECTRAL_TENSOR_COST_C2_POINT (8.1)
#define NCM_SPECTRAL_TENSOR_COST_C2_LANE (0.224)
#define NCM_SPECTRAL_TENSOR_COST_C2_PASS4 (125.0)
#define NCM_SPECTRAL_TENSOR_COST_C2_PASS4_OP (1.78)

/* The costs of the entry ke of a TUCKER panel of K coefficients and ranks r in nf free variables (see above) */
static void
_ncm_spectral_tensor_tucker_costs (const guint *K, const guint *r, const guint nf, const gboolean slice, NcmSpectralTensorKept *ke)
{
  gdouble F = 1.0, Kprod = 1.0, Ksum = 0.0, E = 0.0;
  guint i, j;

  for (i = 0; i < nf; i++)
  {
    F     *= r[i];
    Kprod *= K[i];
    Ksum  += K[i];
  }

  for (i = 0; i < nf; i++)
    F += (gdouble) K[i] * r[i];

  /* The mode product of variable i takes the dimensions K_j (j < i), K_i r_i and r_j (j > i) */
  for (i = 0; i < nf; i++)
  {
    gdouble cost = (gdouble) K[i] * r[i];

    for (j = 0; j < i; j++)
      cost *= K[j];

    for (j = i + 1; j < nf; j++)
      cost *= r[j];

    E += cost;
  }

  ke->factor_point = (slice ? NCM_SPECTRAL_TENSOR_COST_SLICE_FACTOR_POINT : NCM_SPECTRAL_TENSOR_COST_FACTOR_POINT) + NCM_SPECTRAL_TENSOR_COST_FACTOR_OP * F;
  ke->one_point    = NCM_SPECTRAL_TENSOR_COST_DENSE_ONE_POINT + NCM_SPECTRAL_TENSOR_COST_DENSE_ONE * Kprod + NCM_SPECTRAL_TENSOR_COST_DENSE_T * Ksum;

  if (_ncm_spectral_tensor_use_clenshaw2 (K, nf, 2))
  {
    ke->lane_point = NCM_SPECTRAL_TENSOR_COST_C2_POINT + NCM_SPECTRAL_TENSOR_COST_C2_LANE * Kprod;
    ke->pass4      = NCM_SPECTRAL_TENSOR_COST_C2_PASS4 + NCM_SPECTRAL_TENSOR_COST_C2_PASS4_OP * Kprod;
  }
  else
  {
    ke->lane_point = NCM_SPECTRAL_TENSOR_COST_DENSE_POINT + NCM_SPECTRAL_TENSOR_COST_DENSE_LANE * Kprod + NCM_SPECTRAL_TENSOR_COST_DENSE_T * Ksum;
    ke->pass4      = 4.0 * ke->lane_point;
  }
  ke->expand_cost  = slice ? NCM_SPECTRAL_TENSOR_COST_SLICE_EXPAND_OP * E : NCM_SPECTRAL_TENSOR_COST_EXPAND_FIXED + NCM_SPECTRAL_TENSOR_COST_EXPAND_OP * E;
  ke->size         = Kprod;
  ke->costed       = TRUE;
}

/*
 * Whether a point left of the expanded TUCKER panel of K coefficients and ranks r in its nf
 * variables costs no less than a point from the factors (see above): then the short runs of an
 * array (no lanes) are summed from the factors by the driver of single points,
 * _ncm_spectral_tensor_eval_on_array(), without the work of the thread (they add nothing to the
 * cost spent, and a kept expansion would not be used for them).
 */
static inline gboolean
_ncm_spectral_tensor_tucker_points_from_factors (const guint *K, const guint *r, const guint nf)
{
  gdouble F = 1.0, Kprod = 1.0, Ksum = 0.0, KR = 0.0;
  guint i;

  for (i = 0; i < nf; i++)
  {
    F     *= r[i];
    Kprod *= K[i];
    Ksum  += K[i];
    KR    += (gdouble) K[i] * r[i];
  }

  return NCM_SPECTRAL_TENSOR_COST_FACTOR_POINT + NCM_SPECTRAL_TENSOR_COST_FACTOR_OP * (F + KR) <=
         NCM_SPECTRAL_TENSOR_COST_DENSE_ONE_POINT + NCM_SPECTRAL_TENSOR_COST_DENSE_ONE * Kprod + NCM_SPECTRAL_TENSOR_COST_DENSE_T * Ksum;
}

/*
 * The DENSE run of a reduced block (a slice of a DENSE panel, or an expanded TUCKER panel), not
 * inlined: the large frame of its lanes, inlined in the run loop, was set up for every call,
 * also for the arrays, which never take it, and made their single points slower.
 */
static void __attribute__ ((noinline))

_ncm_spectral_tensor_block_run (const gdouble *block, const guint *K, const gdouble *lower, const gdouble *upper, const guint nf, const guint n, const gdouble *x, gdouble *fval)
{
  if (_ncm_spectral_tensor_use_clenshaw2 (K, nf, n))
  {
    if (_ncm_spectral_tensor_clenshaw2_points (block, K, lower, upper, n, x, fval) == 1)
      fval[n - 1] = _ncm_spectral_tensor_dense_point (block, K, lower, upper, 2, &x[2 * (n - 1)]);

    return;
  }

  _ncm_spectral_tensor_dense_run (block, K, lower, upper, nf, n, x, fval);
}

static void _ncm_spectral_tensor_tucker_run (NcmSpectralTensor *st, guint p, const guint m, const gdouble *x_fixed, NcmSpectralTensorWork **swp, const guint n, const gdouble *x, gdouble *fval);

/*
 * The values of the table at n_points points that share their last m variables, x_fixed
 * (m = 0: none, every variable free): point j is the n_vars - m values of x that start at
 * j (n_vars - m), followed by x_fixed. The points are taken in runs of consecutive points on
 * the same panel, the panel of ncm_spectral_tensor_find_panel(). With m = 0 a run is summed on
 * the panel; otherwise the panel is first summed over its last m variables at x_fixed, then
 * the run is summed on the series in the others. *fval is set to n_points values. Always
 * inlined, with m = 0 a constant in eval_array: each caller has its own copy, as the two
 * loops this one replaces, and a point of an array is searched where it is, not copied.
 */
static inline __attribute__ ((always_inline)) void

_ncm_spectral_tensor_eval_points (NcmSpectralTensor *st, const guint m, const gdouble *x_fixed, const guint n_points, const gdouble *x, GArray **fval)
{
  const guint n_vars        = st->n_vars;
  const guint nf            = n_vars - m;
  NcmSpectralTensorWork *sw = NULL;
  gdouble full[NCM_SPECTRAL_TENSOR_MAX_VARS];
  gdouble *fd;
  guint j = 0;
  guint p;

  if (*fval == NULL)
    *fval = g_array_new (FALSE, FALSE, sizeof (gdouble));

  g_array_set_size (*fval, n_points);

  if (n_points == 0)
    return;

  fd = &g_array_index (*fval, gdouble, 0);

  /* An array on a filled DENSE table of one panel: every point is on it (inside the domain, or
   * clamped to it as by ncm_spectral_tensor_find_panel()), one run without a search */
  if ((m == 0) && (st->panels->len == 1) && (st->n_empty == 0) &&
      (g_array_index (st->panels, NcmSpectralTensorPanel, 0).format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE))
  {
    _ncm_spectral_tensor_eval_on_array (st, 0, n_points, x, fd);

    return;
  }

  if (m > 0)
  {
    sw = _ncm_spectral_tensor_work_get ();
    memcpy (full + nf, x_fixed, sizeof (gdouble) * m);
  }

  if (m > 0)
    memcpy (full, x, sizeof (gdouble) * nf);

  p = ncm_spectral_tensor_find_panel (st, n_vars, (m > 0) ? full : x);

  while (j < n_points)
  {
    const gdouble *p_lower = &g_array_index (st->node_bounds, gdouble,
                                             (gsize) 2 * n_vars * g_array_index (st->panels, NcmSpectralTensorPanel, p).node);
    const gdouble *p_upper = p_lower + n_vars;
    guint p_next           = p;
    guint run              = 1;

    /* The run of points after j on the panel of j, and the panel of the point that ends it. A
     * point inside the bounds of the panel, [lower, upper) as ncm_spectral_tensor_find_panel()
     * assigns the edges, is on it without a search; the fixed values are on it already */
    while (j + run < n_points)
    {
      const gdouble *xj = &x[(gsize) nf * (j + run)];
      gboolean inside   = TRUE;
      guint i;

      for (i = 0; i < nf; i++)
        inside = inside && (xj[i] >= p_lower[i]) && (xj[i] < p_upper[i]);

      if (!inside)
      {
        if (m > 0)
          memcpy (full, xj, sizeof (gdouble) * nf);

        p_next = ncm_spectral_tensor_find_panel (st, n_vars, (m > 0) ? full : xj);

        if (p_next != p)
          break;
      }

      run++;
    }

    {
      const NcmSpectralTensorPanel *pn = &g_array_index (st->panels, NcmSpectralTensorPanel, p);
      const gdouble *lower             = &g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * pn->node);
      const guint *K                   = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);
      const gdouble *xr                = &x[(gsize) nf * j];

      if ((m == 0) && ((pn->format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE) ||
                       ((run < 4) && pn->short_from_factors)))
      {
        _ncm_spectral_tensor_eval_on_array (st, p, run, xr, &fd[j]);
      }
      else if (pn->format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER)
      {
        _ncm_spectral_tensor_tucker_run (st, p, m, x_fixed, &sw, run, xr, &fd[j]);
      }
      else
      {
        /* A slice of a DENSE panel: summed as a DENSE block, kept for the next calls */
        gboolean found;
        NcmSpectralTensorKept *kb = _ncm_spectral_tensor_kept (sw, st, p, m, x_fixed, TRUE, &found);
        const gdouble *block      = _ncm_spectral_tensor_reduced (st, p, nf, x_fixed, sw, kb, found);

        _ncm_spectral_tensor_block_run (block, K, lower, lower + n_vars, nf, run, xr, &fd[j]);
      }
    }

    j += run;
    p  = p_next;
  }
}

/**
 * ncm_spectral_tensor_eval_array:
 * @st: a #NcmSpectralTensor
 * @x: (element-type gdouble): the points, the variables of a point together
 * @fval: (out callee-allocates) (transfer full) (element-type gdouble): the values at the points
 *
 * In a filled table, evaluates the function at several points: point $j$ is the
 * #NcmSpectralTensor:n-vars entries of @x that start at $j$ times that number, and its
 * value is entry $j$ of @fval. A C caller may pass in @fval an array to reuse, or a pointer
 * to %NULL for a new one. The panel of each point is the one of
 * ncm_spectral_tensor_find_panel(), with its errors, and a point outside the domain is
 * extrapolated as in ncm_spectral_tensor_eval(). Consecutive points on the same panel
 * are summed together, 8 points at a time, which takes less time per point than
 * ncm_spectral_tensor_eval(): points ordered along a line, or grouped by panel, gain the
 * most. The values agree with those of ncm_spectral_tensor_eval() to rounding, not bit by
 * bit. The call is an error when the length of @x is not a multiple of
 * #NcmSpectralTensor:n-vars.
 */
void
ncm_spectral_tensor_eval_array (NcmSpectralTensor *st, GArray *x, GArray **fval)
{
  const guint n_vars   = st->n_vars;
  const guint n_points = x->len / n_vars;

  if (x->len != n_points * n_vars)
    g_error ("ncm_spectral_tensor_eval_array: %u values are not points of %u variables.", x->len, n_vars);

  _ncm_spectral_tensor_eval_points (st, 0, NULL, n_points, &g_array_index (x, gdouble, 0), fval);
}

/**
 * ncm_spectral_tensor_eval_slice_array:
 * @st: a #NcmSpectralTensor
 * @x_fixed: (element-type gdouble): the values of the last variables, the same for every point
 * @x: (element-type gdouble): the points, the other variables of a point together
 * @fval: (out callee-allocates) (transfer full) (element-type gdouble): the values at the points
 *
 * In a filled table, evaluates the function at several points that share the values of
 * their last $m$ variables, $m$ the length of @x_fixed, from 1 to
 * #NcmSpectralTensor:n-vars minus one: point $j$ is the $n - m$ entries of @x that start at
 * $j (n - m)$ followed by @x_fixed, and its value is entry $j$ of @fval. A C caller may pass
 * in @fval an array to reuse, or a pointer to %NULL for a new one. With @x_fixed empty the
 * call is ncm_spectral_tensor_eval_array(). The panel of each point is the one of
 * ncm_spectral_tensor_find_panel(), and a point outside the domain is extrapolated as in
 * ncm_spectral_tensor_eval(). For each run of consecutive points on the same panel, the
 * series of the panel is first summed over its last $m$ variables at @x_fixed, which gives
 * the coefficients of a series in the first $n - m$ variables: for a panel of format
 * %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER, the core is summed with the vectors
 * $\sum_k U_i{}^{k}{}_{\nu} T_k (s_i)$ of the fixed variables and multiplied by the factors of the
 * others. The points of the run are then summed on that series, 8 at a time. The values
 * agree with those of ncm_spectral_tensor_eval() to rounding, not bit by bit. The call is
 * an error when @x_fixed has #NcmSpectralTensor:n-vars entries or more, or when the length
 * of @x is not a multiple of the number of other variables.
 */
void
ncm_spectral_tensor_eval_slice_array (NcmSpectralTensor *st, GArray *x_fixed, GArray *x, GArray **fval)
{
  const guint n_vars = st->n_vars;
  const guint m      = x_fixed->len;
  guint nf, n_points;

  if (m >= n_vars)
    g_error ("ncm_spectral_tensor_eval_slice_array: %u fixed values for %u variables.", m, n_vars);

  nf       = n_vars - m;
  n_points = x->len / nf;

  if (x->len != n_points * nf)
    g_error ("ncm_spectral_tensor_eval_slice_array: %u values are not points of %u variables.", x->len, nf);

  _ncm_spectral_tensor_eval_points (st, m, &g_array_index (x_fixed, gdouble, 0), n_points, &g_array_index (x, gdouble, 0), fval);
}

/*
 * The coefficients, in the first nf variables, of the series of panel p summed over its
 * other variables at x_fixed: *block points to them in scratch, the first variable fastest,
 * K_0 ... K_{nf - 1} of them. DENSE: block[q] = sum_{q'} c[q + F q'] w[q'], with F the size
 * of the block and w[q'] the product of T_k (s_i) over the fixed variables. TUCKER: the core
 * summed the same way with the vectors u_i^a = sum_k U_i^{k a} T_k (s_i) of the fixed
 * variables, then the mode products with U_0, ..., U_{nf - 1}, unless expand is FALSE: then
 * *block is the core in the ranks of the free variables (r_0 ... r_{nf - 1}).
 */
static void
_ncm_spectral_tensor_slice_reduce (NcmSpectralTensor *st, guint p, const guint nf, const gdouble *x_fixed, GArray *scratch, const gboolean expand, gdouble **block)
{
  const guint n_vars               = st->n_vars;
  const NcmSpectralTensorPanel *pn = &g_array_index (st->panels, NcmSpectralTensorPanel, p);
  const gdouble *lower             = &g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * pn->node);
  const gdouble *upper             = lower + n_vars;
  const guint *K                   = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);
  const guint *r                   = &g_array_index (st->ranks, guint, (gsize) n_vars * p);
  const gboolean tucker            = (pn->format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER);
  const gdouble *data              = &g_array_index (st->coeffs, gdouble, pn->offset);
  const guint *D                   = tucker ? r : K; /* the sizes of the stored tensor */
  gsize F                          = 1;              /* the block, prod_{i < nf} K_i */
  gsize Fd                         = 1;              /* the stored tensor in the free variables */
  gsize P                          = 1;              /* the stored tensor in the fixed variables */
  gsize T_max                      = 1;
  gsize u_len                      = 0;
  gdouble *out, *tmp1, *tmp2, *w, *T, *u;
  const gdouble *stored;
  gsize q, qf;
  guint i;

  for (i = 0; i < nf; i++)
  {
    F  *= K[i];
    Fd *= D[i];
  }

  for (i = nf; i < n_vars; i++)
  {
    P     *= D[i];
    T_max  = MAX (T_max, K[i]);
    u_len += D[i];
  }

  g_array_set_size (scratch, 3 * F + P + T_max + 3 + u_len);
  out  = &g_array_index (scratch, gdouble, 0);
  tmp1 = out + F;
  tmp2 = tmp1 + F;
  w    = tmp2 + F;
  T    = w + P;
  u    = T + T_max + 3;

  /* The vectors of the fixed variables: T_k (s_i) for DENSE, u_i for TUCKER */
  {
    const gdouble *U = data;
    gdouble *ui      = u;

    if (tucker)
      for (i = 0; i < nf; i++)
        U += (gsize) K[i] * r[i];

    for (i = nf; i < n_vars; i++)
    {
      const gdouble s = (2.0 * x_fixed[i - nf] - lower[i] - upper[i]) / (upper[i] - lower[i]);
      guint k, a;

      _ncm_spectral_tensor_cheb_T (T, K[i], s);

      if (tucker)
      {
        for (a = 0; a < r[i]; a++)
          ui[a] = 0.0;

        for (k = 0; k < K[i]; k++)
          for (a = 0; a < r[i]; a++)
            ui[a] += U[(gsize) k * r[i] + a] * T[k];

        U += (gsize) K[i] * r[i];
      }
      else
      {
        memcpy (ui, T, sizeof (gdouble) * K[i]);
      }

      ui += D[i];
    }

    stored = tucker ? U : data;
  }

  /* w: the products over the fixed variables, the first of them fastest */
  {
    const gdouble *ui = u;
    gsize len         = 1;

    w[0] = 1.0;

    for (i = nf; i < n_vars; i++)
    {
      guint a;

      for (a = D[i]; a-- > 0; )
        for (q = 0; q < len; q++)
          w[a * len + q] = ui[a] * w[q];

      len *= D[i];
      ui  += D[i];
    }
  }

  /* The stored tensor summed over the fixed variables */
  {
    gdouble *dst = tucker ? tmp1 : out;

    for (q = 0; q < Fd; q++)
      dst[q] = 0.0;

    for (qf = 0; qf < P; qf++)
    {
      const gdouble wq   = w[qf];
      const gdouble *src = stored + qf * Fd;

      for (q = 0; q < Fd; q++)
        dst[q] += wq * src[q];
    }
  }

  /* Without the expansion of a TUCKER panel: its core in the ranks of the free variables */
  if (tucker && !expand)
  {
    *block = tmp1;

    return;
  }

  if (tucker)
  {
    gsize dims[NCM_SPECTRAL_TENSOR_MAX_VARS];
    const gdouble *U = data;
    gdouble *cur     = tmp1;
    gdouble *next    = (nf == 1) ? out : tmp2;

    for (i = 0; i < nf; i++)
      dims[i] = r[i];

    for (i = 0; i < nf; i++)
    {
      _ncm_spectral_tensor_mode_product (cur, dims, nf, i, U, K[i], r[i], 1, next);
      U += (gsize) K[i] * r[i];

      if (i + 2 == nf)
      {
        cur  = next;
        next = out;
      }
      else
      {
        gdouble *t = cur;

        cur  = next;
        next = t;
      }
    }
  }

  *block = out;
}

/*
 * The series with the coefficients c (K_0 ... K_{nf - 1}, the first fastest) at the point x
 * of the box [lower, upper], by the single-point kernels of ncm_spectral_tensor_eval_on(). Not
 * inlined: the values T_k (s_i) of _ncm_spectral_tensor_dense_basis() take up to 33 KB of
 * stack, which inlined beside the passes of _ncm_spectral_tensor_lanes() made those slower
 * (three variables, K = 9: 1.5 times).
 */
static gdouble __attribute__ ((noinline))

_ncm_spectral_tensor_dense_point (const gdouble *c, const guint *K, const gdouble *lower, const gdouble *upper, const guint nf, const gdouble *x)
{
  gdouble s[NCM_SPECTRAL_TENSOR_MAX_VARS];
  guint i;

  for (i = 0; i < nf; i++)
    s[i] = (2.0 * x[i] - lower[i] - upper[i]) / (upper[i] - lower[i]);

  switch (nf)
  {
    case 1:
      return _ncm_spectral_tensor_clenshaw_1 (c, K[0], s[0]);

    case 2:
      return _ncm_spectral_tensor_dense_basis (c, K, 2, s);

    case 3:
      return _ncm_spectral_tensor_dense_basis (c, K, 3, s);

    case 4:
      return _ncm_spectral_tensor_dense_basis (c, K, 4, s);

    default:
      return _ncm_spectral_tensor_dense_clenshaw (c, K, nf, s);
  }
}

/*
 * The series with the coefficients c (K_0 ... K_{nf - 1}, the first fastest) on the box
 * [lower, upper] at the n points of x, nf values each, nf from one to four: passes of 8
 * points and one of 4 by _ncm_spectral_tensor_lanes(), then the points left one at a time.
 * Always inlined, nf a constant.
 */
static inline __attribute__ ((always_inline)) void

_ncm_spectral_tensor_dense_run_n (const gdouble *c, const guint *K, const gdouble *lower, const gdouble *upper, const guint nf, guint n,
                                  const gdouble *x, gdouble *fval)
{
  gdouble s[4][8];
  guint i, j;

  while (n >= 8)
  {
    for (i = 0; i < nf; i++)
      for (j = 0; j < 8; j++)
        s[i][j] = (2.0 * x[nf * j + i] - lower[i] - upper[i]) / (upper[i] - lower[i]);

    _ncm_spectral_tensor_lanes (c, nf, 8, K, s, fval);

    x    += 8 * nf;
    fval += 8;
    n    -= 8;
  }

  if (n >= 4)
  {
    for (i = 0; i < nf; i++)
      for (j = 0; j < 4; j++)
        s[i][j] = (2.0 * x[nf * j + i] - lower[i] - upper[i]) / (upper[i] - lower[i]);

    _ncm_spectral_tensor_lanes (c, nf, 4, K, s, fval);

    x    += 4 * nf;
    fval += 4;
    n    -= 4;
  }

  for (j = 0; j < n; j++)
    fval[j] = _ncm_spectral_tensor_dense_point (c, K, lower, upper, nf, &x[nf * j]);
}

/*
 * The series with the coefficients c (K_0 ... K_{nf - 1}, the first fastest) on the box
 * [lower, upper] at the n points of x, nf values each: by _ncm_spectral_tensor_dense_run_n()
 * for nf <= 4 and every K_i at most NCM_SPECTRAL_TENSOR_LANES_K_MAX, otherwise one point at a
 * time as in ncm_spectral_tensor_eval_on(). The DENSE panels of eval_array and the reduced
 * panels of eval_slice_array are both summed here.
 */
static inline __attribute__ ((always_inline)) void

_ncm_spectral_tensor_dense_run (const gdouble *c, const guint *K, const gdouble *lower, const gdouble *upper, const guint nf, guint n, const gdouble *x, gdouble *fval)
{
  gboolean lanes = (nf <= 4);
  guint i, j;

  /* One variable stores nothing but the recurrences: any number of coefficients */
  for (i = 0; lanes && (nf > 1) && (i < nf); i++)
    lanes = (K[i] <= NCM_SPECTRAL_TENSOR_LANES_K_MAX);

  if (!lanes)
  {
    for (j = 0; j < n; j++)
      fval[j] = _ncm_spectral_tensor_dense_point (c, K, lower, upper, nf, &x[(gsize) nf * j]);

    return;
  }

  switch (nf)
  {
    case 1:
      _ncm_spectral_tensor_dense_run_n (c, K, lower, upper, 1, n, x, fval);
      break;
    case 2:
      _ncm_spectral_tensor_dense_run_n (c, K, lower, upper, 2, n, x, fval);
      break;
    case 3:
      _ncm_spectral_tensor_dense_run_n (c, K, lower, upper, 3, n, x, fval);
      break;
    default:
      _ncm_spectral_tensor_dense_run_n (c, K, lower, upper, 4, n, x, fval);
      break;
  }
}

/* The n points x of a run on a TUCKER panel summed from the factors U and the core g (see _ncm_spectral_tensor_tucker_point()) */
static inline void
_ncm_spectral_tensor_tucker_factors (const gdouble *U, const guint *K, const guint *r, const guint nf, const gdouble *g, const gdouble *lower, const gdouble *upper,
                                     const guint n, const gdouble *x, gdouble *fval)
{
  gdouble s[NCM_SPECTRAL_TENSOR_MAX_VARS];
  guint q, i;

  for (q = 0; q < n; q++)
  {
    for (i = 0; i < nf; i++)
      s[i] = (2.0 * x[(gsize) nf * q + i] - lower[i] - upper[i]) / (upper[i] - lower[i]);

    fval[q] = _ncm_spectral_tensor_tucker_point (U, K, r, nf, g, s);
  }
}

/*
 * The n points x of a run on the TUCKER panel p (nf = n_vars - m free values each, the last m
 * variables at x_fixed), into fval: each point from the factors of the free variables and the
 * core in their ranks (the stored core for an array, the core summed over the fixed variables
 * for a slice), or the panel expanded into a DENSE block. The choice is the one of renting or
 * buying (_ncm_spectral_tensor_tucker_costs()): an expansion kept by this thread for these
 * fixed values is used for the runs it sums faster (not for the short runs of large panels, whose
 * points left cost more than from the factors); otherwise the points are summed from the factors, the extra cost of
 * doing so added up on the entry of the expansion, until that sum would reach the cost of the
 * expansion, which is then done and kept. An expansion too large to keep is not reused: then a
 * run is expanded when its own extra cost reaches that of the expansion. The work of the thread
 * is *swp, got here when NULL. Not inlined: inside the run loop it made the DENSE runs slower.
 */
/*
 * The cost of a run of n points on the expanded block (_ncm_spectral_tensor_block_run()): the
 * nested Clenshaw passes of 8 and of 4 (2 or 3 points padded), or the lanes' passes of 8 and one
 * of 4; a point left alone takes the single-point kernels.
 */
static gdouble
_ncm_spectral_tensor_dense_run_cost (const NcmSpectralTensorKept *ke, const guint *K, const guint nf, const guint n)
{
  const guint n8 = n / 8;
  guint rem      = n % 8;
  gdouble cost   = 8.0 * n8 * ke->lane_point;

  if (_ncm_spectral_tensor_use_clenshaw2 (K, nf, n))
  {
    while (rem >= 2)
    {
      cost += ke->pass4;
      rem  -= MIN (rem, 4);
    }
  }
  else if (rem >= 4)
  {
    cost += ke->pass4;
    rem  -= 4;
  }

  return cost + rem * ke->one_point;
}

static void __attribute__ ((noinline))

_ncm_spectral_tensor_tucker_run (NcmSpectralTensor *st, guint p, const guint m, const gdouble *x_fixed, NcmSpectralTensorWork **swp, const guint n,
                                 const gdouble *x, gdouble *fval)
{
  NcmSpectralTensorWork *sw;
  const guint n_vars               = st->n_vars;
  const guint nf                   = n_vars - m;
  const NcmSpectralTensorPanel *pn = &g_array_index (st->panels, NcmSpectralTensorPanel, p);
  const gdouble *lower             = &g_array_index (st->node_bounds, gdouble, (gsize) 2 * n_vars * pn->node);
  const gdouble *upper             = lower + n_vars;
  const guint *K                   = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);
  const guint *r                   = &g_array_index (st->ranks, guint, (gsize) n_vars * p);
  const gdouble *U                 = &g_array_index (st->coeffs, gdouble, pn->offset);
  NcmSpectralTensorKept *ke;
  gboolean found, kept;
  const gdouble *block;

  if (*swp == NULL)
    *swp = _ncm_spectral_tensor_work_get ();

  sw   = *swp;
  ke   = _ncm_spectral_tensor_kept (sw, st, p, m, x_fixed, TRUE, &found);
  kept = found && (ke->block != NULL) && (ke->block->len > 0);

  if (G_UNLIKELY (!ke->costed))
    _ncm_spectral_tensor_tucker_costs (K, r, nf, m > 0, ke);

  {
    /* The extra cost of the run from the factors (negative when they are cheaper) */
    const gdouble extra = n * ke->factor_point - _ncm_spectral_tensor_dense_run_cost (ke, K, nf, n);
    const gdouble spent = (ke->size <= NCM_SPECTRAL_TENSOR_KEPT_MAX_LEN) ? ke->spent : 0.0;

    if (kept ? (extra < 0.0) : (spent + extra < ke->expand_cost))
    {
      const gdouble *g;
      guint i;

      if (!kept)
        ke->spent += MAX (extra, 0.0);

      if (m == 0)
      {
        gsize factors = 0;

        for (i = 0; i < n_vars; i++)
          factors += (gsize) K[i] * r[i];

        g = U + factors;
      }
      else
      {
        gboolean cfound;
        NcmSpectralTensorKept *kc = _ncm_spectral_tensor_kept (sw, st, p, m, x_fixed, FALSE, &cfound);

        g = _ncm_spectral_tensor_reduced (st, p, nf, x_fixed, sw, kc, cfound);
      }

      _ncm_spectral_tensor_tucker_factors (U, K, r, nf, g, lower, upper, n, x, fval);

      return;
    }
  }

  block = _ncm_spectral_tensor_reduced (st, p, nf, x_fixed, sw, ke, found);
  _ncm_spectral_tensor_block_run (block, K, lower, upper, nf, n, x, fval);
}

/* At most 2 + 16 ranks are tried by _ncm_spectral_tensor_tucker_from_dense() */
#define NCM_SPECTRAL_TENSOR_HOSVD_MEMO 18

/*
 * The truncated higher-order SVD of a DENSE panel, for ncm_spectral_tensor_compress(): U[i]
 * holds the left singular vectors of the unfolding of variable i (K_i rows, column-major,
 * m[i] columns) and sv[i] its singular values, decreasing.
 */
typedef struct _NcmSpectralTensorHOSVD
{
  guint n_vars;
  const guint *K;
  const gdouble *c;
  gsize len;
  gdouble *U[NCM_SPECTRAL_TENSOR_MAX_VARS];
  gdouble *sv[NCM_SPECTRAL_TENSOR_MAX_VARS];
  guint m[NCM_SPECTRAL_TENSOR_MAX_VARS];
  gdouble *core; /* the core of the ranks core_r */
  guint core_r[NCM_SPECTRAL_TENSOR_MAX_VARS];
  gdouble *work1; /* scratch tensors of len entries */
  gdouble *work2;
  guint n_memo; /* the ranks already tried and their error bounds */
  guint memo_r[NCM_SPECTRAL_TENSOR_HOSVD_MEMO][NCM_SPECTRAL_TENSOR_MAX_VARS];
  gdouble memo_err[NCM_SPECTRAL_TENSOR_HOSVD_MEMO];
  gdouble slack; /* the rounding allowed to the bounds of _ncm_spectral_tensor_hosvd_fits() */
} NcmSpectralTensorHOSVD;

/* The ranks for the relative threshold eps: the singular values above eps sv[0], at least one */
static void
_ncm_spectral_tensor_hosvd_ranks (NcmSpectralTensorHOSVD *h, const gdouble eps, guint *r)
{
  guint i;

  for (i = 0; i < h->n_vars; i++)
  {
    guint k = 1;

    while ((k < h->m[i]) && (h->sv[i][k] > eps * h->sv[i][0]))
      k++;

    r[i] = k;
  }
}

/*
 * For the ranks r, the core g = c x_i U_i^T (truncated factors) in h->core, and the sum of
 * |c - g x_i U_i| over the coefficients: the bound of the error of the series on the panel.
 * Ranks already tried return their error from the memo, and h->core is then left as it is
 * (its ranks are h->core_r). Nearby thresholds of the bisection mostly give the same ranks.
 */
static gdouble
_ncm_spectral_tensor_hosvd_error (NcmSpectralTensorHOSVD *h, const guint *r)
{
  const guint n_vars = h->n_vars;
  gsize dims[NCM_SPECTRAL_TENSOR_MAX_VARS];
  gdouble * const buf[2] = {h->work1, h->work2};
  const gdouble *cur     = h->c;
  gdouble err            = 0.0;
  guint b                = 0;
  gsize q;
  guint i;

  for (q = 0; q < h->n_memo; q++)
    if (memcmp (h->memo_r[q], r, sizeof (guint) * n_vars) == 0)
      return h->memo_err[q];

  for (i = 0; i < n_vars; i++)
    dims[i] = h->K[i];

  /* The core: the transposed factors, M^{a k} = U_i[k + K_i a]; the last product writes h->core */
  for (i = 0; i < n_vars; i++)
  {
    gdouble *dst = (i == n_vars - 1) ? h->core : buf[b];

    _ncm_spectral_tensor_mode_product (cur, dims, n_vars, i, h->U[i], r[i], h->K[i], 1, dst);
    cur = dst;
    b   = 1 - b;
  }

  /* The approximation: M^{k a} = U_i[k + K_i a]; source and destination alternate between the scratch tensors */
  for (i = 0; i < n_vars; i++)
  {
    gdouble *dst = buf[b];

    _ncm_spectral_tensor_mode_product (cur, dims, n_vars, i, h->U[i], h->K[i], 1, h->K[i], dst);
    cur = dst;
    b   = 1 - b;
  }

  for (q = 0; q < h->len; q++)
    err += fabs (h->c[q] - cur[q]);

  memcpy (h->core_r, r, sizeof (guint) * n_vars);

  if (h->n_memo < NCM_SPECTRAL_TENSOR_HOSVD_MEMO)
  {
    memcpy (h->memo_r[h->n_memo], r, sizeof (guint) * n_vars);
    h->memo_err[h->n_memo] = err;
    h->n_memo++;
  }

  return err;
}

/*
 * Whether the error bound of the ranks r (_ncm_spectral_tensor_hosvd_error()) is at most tol.
 * Two bounds from the discarded singular values s_i (variable i) decide most ranks without
 * forming the approximation g: the truncated HOSVD satisfies
 * max_i |s_i|_2 <= |c - g|_2 <= sqrt (sum_i |s_i|_2^2), and |x|_2 <= |x|_1 <= sqrt (len) |x|_2.
 * A bound decides only when it is farther than h->slack from tol, so the rounding of the
 * computed error cannot reverse the decision; otherwise the error is computed.
 */
static gboolean
_ncm_spectral_tensor_hosvd_fits (NcmSpectralTensorHOSVD *h, const guint *r, const gdouble tol)
{
  gdouble tail_max = 0.0;
  gdouble tail_sum = 0.0;
  guint i;

  for (i = 0; i < h->n_vars; i++)
  {
    gdouble t = 0.0;
    guint k;

    for (k = r[i]; k < h->m[i]; k++)
      t += h->sv[i][k] * h->sv[i][k];

    tail_max  = MAX (tail_max, t);
    tail_sum += t;
  }

  if (sqrt (tail_max) > tol + h->slack)
    return FALSE;

  if (sqrt ((gdouble) h->len * tail_sum) < tol - h->slack)
    return TRUE;

  return _ncm_spectral_tensor_hosvd_error (h, r) <= tol;
}

/*
 * The Tucker data (factors U_i^{k a} at k r_i + a, then the core) of the DENSE coefficients c
 * whose bound of the error is at most tol, written to data with the ranks in r, when it
 * holds fewer numbers than c; FALSE otherwise. The ranks follow one relative threshold eps
 * on the singular values of every unfolding: the largest eps in [1e-16, 1], by bisection on
 * log10 (eps) in 16 steps, whose error bound is at most tol.
 */
static gboolean
_ncm_spectral_tensor_tucker_from_dense (const guint n_vars, const guint *K, const gdouble *c, const gdouble tol, NcmLapackWS *ws, guint *r, GArray *data)
{
  const gsize len = _ncm_spectral_tensor_block_len (K, n_vars);
  NcmSpectralTensorHOSVD h;
  gdouble *unfold = g_new (gdouble, len);
  gdouble *vt     = g_new (gdouble, len);
  gboolean found  = FALSE;
  gdouble lo      = -16.0;
  gdouble hi      = 0.0;
  guint r_try[NCM_SPECTRAL_TENSOR_MAX_VARS];
  guint i, step;

  h.n_vars = n_vars;
  h.K      = K;
  h.c      = c;
  h.len    = len;
  h.core   = g_new (gdouble, len);
  h.work1  = g_new (gdouble, len);
  h.work2  = g_new (gdouble, len);
  h.n_memo = 0;
  h.slack  = 0.0;
  memset (h.core_r, 0, sizeof (h.core_r)); /* no core yet: ranks are at least one */

  {
    gsize q;

    for (q = 0; q < len; q++)
      h.slack += fabs (c[q]);

    /* far above the rounding of the singular values and of the computed error */
    h.slack *= 1024.0 * GSL_DBL_EPSILON;
  }

  for (i = 0; i < n_vars; i++)
  {
    const gsize Ki   = K[i];
    const gsize cols = len / Ki;
    gsize inner      = 1;
    guint j;
    gsize q;
    gint info;

    for (j = 0; j < i; j++)
      inner *= K[j];

    /* Unfolding of variable i: row k_i, column the other indices, column-major */
    for (q = 0; q < len; q++)
    {
      const gsize k   = (q / inner) % Ki;
      const gsize col = (q % inner) + inner * (q / (inner * Ki));

      unfold[k + Ki * col] = c[q];
    }

    h.m[i]  = (guint) MIN (Ki, cols);
    h.U[i]  = g_new (gdouble, Ki * h.m[i]);
    h.sv[i] = g_new (gdouble, h.m[i]);

    info = ncm_lapack_dgesdd ('S', Ki, cols, unfold, Ki, h.sv[i], h.U[i], Ki, vt, h.m[i], ws);

    if (info != 0)
      g_error ("ncm_spectral_tensor_compress: DGESDD returned %d for variable %u.", info, i);
  }

  _ncm_spectral_tensor_hosvd_ranks (&h, pow (10.0, lo), r);

  if (_ncm_spectral_tensor_hosvd_fits (&h, r, tol))
  {
    _ncm_spectral_tensor_hosvd_ranks (&h, pow (10.0, hi), r_try);

    if (_ncm_spectral_tensor_hosvd_fits (&h, r_try, tol))
    {
      memcpy (r, r_try, sizeof (guint) * n_vars);
    }
    else
    {
      for (step = 0; step < 16; step++)
      {
        const gdouble mid = 0.5 * (lo + hi);

        _ncm_spectral_tensor_hosvd_ranks (&h, pow (10.0, mid), r_try);

        if (_ncm_spectral_tensor_hosvd_fits (&h, r_try, tol))
        {
          lo = mid;
          memcpy (r, r_try, sizeof (guint) * n_vars);
        }
        else
        {
          hi = mid;
        }
      }
    }

    if (_ncm_spectral_tensor_tucker_len (K, r, n_vars) < len)
    {
      gdouble *d;

      /* h.core holds the core of the last ranks computed (if any): compute it for the chosen ones */
      if (memcmp (h.core_r, r, sizeof (guint) * n_vars) != 0)
      {
        gdouble err;

        h.n_memo = 0;
        err      = _ncm_spectral_tensor_hosvd_error (&h, r);
        g_assert_cmpfloat (err, <=, tol);
      }

      g_array_set_size (data, _ncm_spectral_tensor_tucker_len (K, r, n_vars));
      d = &g_array_index (data, gdouble, 0);

      for (i = 0; i < n_vars; i++)
      {
        guint k, a;

        for (k = 0; k < K[i]; k++)
          for (a = 0; a < r[i]; a++)
            d[(gsize) k * r[i] + a] = h.U[i][k + (gsize) K[i] * a];

        d += (gsize) K[i] * r[i];
      }

      memcpy (d, h.core, sizeof (gdouble) * _ncm_spectral_tensor_block_len (r, n_vars));
      found = TRUE;
    }
  }

  for (i = 0; i < n_vars; i++)
  {
    g_free (h.U[i]);
    g_free (h.sv[i]);
  }

  g_free (h.core);
  g_free (h.work1);
  g_free (h.work2);
  g_free (unfold);
  g_free (vt);

  return found;
}

/**
 * ncm_spectral_tensor_compress:
 * @st: a #NcmSpectralTensor
 * @tol: the bound of the error of the series of each converted panel, $\ge 0$
 *
 * Replaces each panel of format %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE by a panel of format
 * %NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER when one holds fewer numbers within @tol. The
 * Tucker form of a panel is the truncated higher-order singular value decomposition of its
 * coefficients: the factor $U_i$ is made of the leading left singular vectors of the matrix
 * whose rows are the index $k_i$ and whose columns are the other indices, and the core is
 * the coefficients multiplied by every $U_i^T$. The ranks keep, in every variable, the
 * singular values above $\epsilon$ times the largest, with the largest $\epsilon$ in
 * $[10^{-16}, 1]$ (bisection on $\log_{10} \epsilon$) for which the sum of the absolute
 * values of the differences between the coefficients and those of the Tucker form is at
 * most @tol. Since $|T_k (s)| \le 1$ inside the panel, the series of a converted panel
 * differs by at most @tol from the original there. A panel stays DENSE when no Tucker form
 * meets @tol with fewer numbers; a table of one variable is not changed. The singular value
 * decompositions use LAPACK DGESDD (ncm_lapack_dgesdd()); the call is an error without
 * LAPACK, for a negative @tol, or when DGESDD fails. The call rewrites the data of @st, so
 * no other thread may read or evaluate @st during it.
 *
 * Returns: the number of panels converted.
 */
guint
ncm_spectral_tensor_compress (NcmSpectralTensor *st, gdouble tol)
{
  const guint n_vars = st->n_vars;
  GArray *coeffs;
  GArray *data;
  NcmLapackWS *ws;
  guint n_conv = 0;
  guint p;

  if (!(tol >= 0.0))
    g_error ("ncm_spectral_tensor_compress: the tolerance %g is negative or not a number.", tol);

  if ((n_vars < 2) || (st->panels->len == 0))
    return 0;

  /* Not reserved at the DENSE size: an array keeps its allocation, and the new one is smaller */
  coeffs = g_array_new (FALSE, FALSE, sizeof (gdouble));
  data   = g_array_new (FALSE, FALSE, sizeof (gdouble));
  ws     = ncm_lapack_ws_new ();

  for (p = 0; p < st->panels->len; p++)
  {
    NcmSpectralTensorPanel *pn = &g_array_index (st->panels, NcmSpectralTensorPanel, p);
    const guint *K             = &g_array_index (st->n_coeffs, guint, (gsize) n_vars * p);
    const gdouble *c           = &g_array_index (st->coeffs, gdouble, pn->offset);
    const gsize offset         = coeffs->len;
    guint r[NCM_SPECTRAL_TENSOR_MAX_VARS];

    /* The ranks of the table change only for a converted panel: a DENSE panel keeps r_i = K_i */
    if ((pn->format == NCM_SPECTRAL_TENSOR_PANEL_FORMAT_DENSE) &&
        _ncm_spectral_tensor_tucker_from_dense (n_vars, K, c, tol, ws, r, data))
    {
      g_array_append_vals (coeffs, data->data, data->len);
      memcpy (&g_array_index (st->ranks, guint, (gsize) n_vars * p), r, sizeof (guint) * n_vars);
      pn->format             = NCM_SPECTRAL_TENSOR_PANEL_FORMAT_TUCKER;
      pn->short_from_factors = _ncm_spectral_tensor_tucker_points_from_factors (K, r, n_vars);
      n_conv++;
    }
    else
    {
      g_array_append_vals (coeffs, c, _ncm_spectral_tensor_panel_len (st, p));
    }

    pn->offset = offset;
  }

  g_array_unref (st->coeffs);
  st->coeffs = coeffs;
  _ncm_spectral_tensor_touch (st);

  g_array_unref (data);
  ncm_lapack_ws_free (ws);

  return n_conv;
}

