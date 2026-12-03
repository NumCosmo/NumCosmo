/***************************************************************************
 *            nc_data_cluster_wl_factor.c
 *
 *  Sun Jul 5 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * nc_data_cluster_wl_factor.c
 * Copyright (C) 2026 Sandro Dias Pinto Vitenti <vitenti@uel.br>
 * Copyright (C) 2026 Caio Lima de Oliveira <caiolimadeoliveira@pm.me>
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
 * with this program. If not, see <http://www.gnu.org/licenses/>.
 */

/**
 * NcDataClusterWLFactor:
 *
 * Cluster weak-lensing likelihood built on the per-galaxy Factor
 * calculators (#NcGalaxyPositionFactor / #NcGalaxyRedshiftFactor /
 * #NcGalaxyShapeFactor).
 *
 * The per-galaxy shape factor is
 * $$P(\epsilon_\mathrm{obs} \mid g) = \int_{|\chi_I|<1} \mathrm{d}^2\chi_I\,
 *   P_\mathrm{pop}(\chi_I)\, N_2\big(\epsilon_\mathrm{obs} - f_g(\chi_I);
 *   \sigma_\mathrm{noise}^2\big),$$
 * combined with the position and redshift factors and integrated over source
 * redshift.
 *
 * The redshift integral is done once, by this class, against every other
 * $z$-dependent factor. This follows #NcGalaxyRedshiftFactor's contract: the
 * calculator never integrates $z$ itself.
 *
 * Three methods are available: `CHEB_WEIGHTS`, the default, nested Chebyshev-Lobatto
 * levels whose weights integrate $p(z)$ exactly (nc_galaxy_redshift_factor_cheb_moments()),
 * with the level of each galaxy chosen at each evaluation, see
 * #NcDataClusterWLFactor:cheb-tol and #NcDataClusterWLFactor:cheb-level-min; `LNINT`,
 * an adaptive log-domain 1D integral; and `CUBATURE`, an adaptive #NcmIntegralND over the
 * linear-domain product. All three converge to the same integral and differ only in
 * numerical strategy and cost, and all three support bootstrap resampling.
 *
 * Under `CHEB_WEIGHTS` the nodes and weights of every galaxy form an
 * #NcGalaxyWLObsChebGrid. The dataset reads the one stored with the catalog
 * (#NcGalaxyWLObs:cheb-grid, see nc_data_cluster_wl_factor_write_cheb_grid()) when it
 * describes the current rows, so the copies a sampler makes of a dataset on a shared catalog
 * read one grid; otherwise it builds its own, in parallel, at prepare.
 *
 * nc_data_cluster_wl_factor_data_prepare() precomputes the galaxies in
 * parallel with OpenMP (thread count from `OMP_NUM_THREADS`), including the
 * redshift grid, for every position, redshift and shape factor. The
 * per-cycle prepare() of a fit runs inside the sampler's own threads and is
 * serial.
 *
 * No `r_min`/`r_max` weighting is applied at fit time, because applying it
 * biases the mass estimate.
 *
 * All preparation happens in prepare(): resolving models, refreshing each
 * Factor's caches, and re-preparing the $z$-integrands. m2lnL_val() and
 * resample() only use already-prepared state. The three Factor objects are
 * held as construct-only references, since calculators are designed to be
 * shared across likelihoods. This class never computes a Factor's
 * change-detection hash, never calls ncm_model_state_get_pkey(), and never
 * knows which #NcmModel a Factor depends on; it only compares the opaque
 * #guint64 values each Factor's prepare() returns, and those of #NcGalaxyHaloWL and
 * #NcWLClusterLens. See the Factor classes for that get_hash() and update_data()
 * contract.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif /* HAVE_CONFIG_H */
#include "build_cfg.h"

#include "nc/data/nc_data_cluster_wl_factor.h"
#include "nc/lss/galaxy/nc_galaxy_shape_factor_moments_tilt.h"
#include "nc/lss/galaxy/nc_galaxy_shape_factor_spectral.h"
#include "nc_enum_types.h"
#include "nc/background/nc_hicosmo.h"
#include "nc/lss/halo/nc_halo_position.h"
#include "nc/lss/wl/nc_wl_surface_mass_density.h"
#include "nc/lss/wl/nc_wl_cluster_lens.h"
#include "nc/lss/wl/nc_wl_ellipticity.h"
#include "nc/lss/galaxy/nc_galaxy_halo_wl.h"
#include "nc/background/nc_distance.h"
#include "ncm/core/ncm_cfg.h"
#include "ncm/core/ncm_serialize.h"
#include "ncm/integration/ncm_integral1d_ptr.h"
#include "ncm/integration/ncm_integral_nd.h"
#include "ncm/integration/ncm_integrate.h"

#ifndef NUMCOSMO_GIR_SCAN
#include <gsl/gsl_math.h>
#include <complex.h>
#ifdef _OPENMP
#include <omp.h>
#endif /* _OPENMP */
#endif /* NUMCOSMO_GIR_SCAN */

/* Fallback -2lnP for a galaxy whose marginal is not positive. */
#define NC_GALAXY_LOW_PROB 1.0e6

/*
 * The parts of one galaxy: the fragments of the position, redshift and shape factors, each
 * created by its factor and reading and writing its own catalog columns; the
 * #NcGalaxyHaloWLData of the galaxy, which has no columns.
 */
typedef struct _NcDataClusterWLFactorGalaxy
{
  NcGalaxyPositionFactorData *pos_data;
  NcGalaxyRedshiftFactorData *z_data;
  NcGalaxyHaloWLData *h_data;
  NcGalaxyShapeFactorData *s_data;
  gdouble z_lo; /* the redshift limits of z_data, set by _step_z: reading them through the */
  gdouble z_hi; /* redshift factor misses the cache several times per galaxy */
} NcDataClusterWLFactorGalaxy;

typedef struct _NcDataClusterWLFactorIntArg
{
  NcGalaxyPositionFactorIntegrand *integ_pos;
  NcGalaxyRedshiftFactorIntegrand *integ_z;
  NcGalaxyShapeFactorIntegrand *integ_shape;
  struct _NcDataClusterWLFactorPrivate *self;
  NcDataClusterWLFactorGalaxy *gal;
  /* The cosmology of the evaluation in progress, not referenced */
  NcHICosmo *cosmo;
} NcDataClusterWLFactorIntArg;

/* Linear-domain argument for the cubature product integrand. */
typedef struct _NcDataClusterWLFactorCubatureIntArg
{
  NcGalaxyPositionFactorIntegrand *integ_pos_lin;
  NcGalaxyRedshiftFactorIntegrand *integ_z_lin;
  NcGalaxyShapeFactorIntegrand *integ_shape;
  struct _NcDataClusterWLFactorPrivate *self;
  NcDataClusterWLFactorGalaxy *gal;
  /* The cosmology of the evaluation in progress, not referenced */
  NcHICosmo *cosmo;
} NcDataClusterWLFactorCubatureIntArg;

static gdouble _nc_data_cluster_wl_factor_shape_at_z (struct _NcDataClusterWLFactorPrivate * const self, NcHICosmo *cosmo, NcGalaxyShapeFactorIntegrand *integ_shape,
                                                      NcGalaxyShapeFactorData *s_data, NcGalaxyHaloWLData *h_data, const gdouble z, const gboolean want_log);

static void _nc_data_cluster_wl_factor_cubature_integrand (NcmIntegralND *intnd, NcmVector *x, guint dim, guint npoints, guint fdim, NcmVector *fval);
static void _nc_data_cluster_wl_factor_cubature_dim (NcmIntegralND *intnd, guint *dim, guint *fdim);

NCM_INTEGRAL_ND_DEFINE_TYPE (NC, DATA_CLUSTER_WL_FACTOR_CUBATURE_INTEGRAND, NcDataClusterWLFactorCubatureIntegrand, nc_data_cluster_wl_factor_cubature_integrand, _nc_data_cluster_wl_factor_cubature_dim, _nc_data_cluster_wl_factor_cubature_integrand, NcDataClusterWLFactorCubatureIntArg);

/* Linear-domain product int_pos*int_z*int_shape at each of the @npoints
 * values of z in @x. */
static void
_nc_data_cluster_wl_factor_cubature_integrand (NcmIntegralND *intnd, NcmVector *x, guint dim, guint npoints, guint fdim, NcmVector *fval)
{
  NcDataClusterWLFactorCubatureIntegrand *lh_int = NC_DATA_CLUSTER_WL_FACTOR_CUBATURE_INTEGRAND (intnd);
  NcDataClusterWLFactorCubatureIntArg *arg       = &lh_int->data;
  guint i;

  for (i = 0; i < npoints; i++)
  {
    const gdouble z         = ncm_vector_fast_get (x, i);
    const gdouble int_pos   = nc_galaxy_position_factor_integrand_eval (arg->integ_pos_lin, arg->gal->pos_data);
    const gdouble int_z     = nc_galaxy_redshift_factor_integrand_eval (arg->integ_z_lin, z, arg->gal->z_data);
    const gdouble int_shape = _nc_data_cluster_wl_factor_shape_at_z (arg->self, arg->cosmo, arg->integ_shape, arg->gal->s_data, arg->gal->h_data, z, FALSE);

    ncm_vector_set (fval, i, int_pos * int_z * int_shape);
  }
}

static void
_nc_data_cluster_wl_factor_cubature_dim (NcmIntegralND *intnd, guint *dim, guint *fdim)
{
  *dim  = 1;
  *fdim = 1;
}

typedef struct _NcDataClusterWLFactorPrivate
{
  NcGalaxyWLObs *obs;

  /* keep: one gboolean per row of obs, whether the likelihood uses it, or NULL for every
   * row (NcDataClusterWLFactor:mask); mask: the rows it keeps, increasing (guint), derived
   * from keep. set_mask() replaces both arrays and never changes them. */
  GArray *keep;
  GArray *mask;
  NcGalaxyPositionFactor *position_factor;
  NcGalaxyRedshiftFactor *redshift_factor;
  NcGalaxyShapeFactor *shape_factor;

  gdouble r_min;
  gdouble r_max;
  gdouble prec;
  guint len;
  NcDataClusterWLResampleFlag resample_flag;

  NcDataClusterWLIntegMethod integ_method;

  /* CHEB_WEIGHTS: the tolerance of the nested levels, relative to the numerator of the
   * marginal of a galaxy, see _nc_data_cluster_wl_factor_cheb_levels(). */
  gdouble cheb_tol;

  /* CHEB_WEIGHTS: the level whose nodes are evaluated in the first call, 2 to 7 */
  guint cheb_level_min;

  /* Set by nc_data_cluster_wl_factor_data_prepare(): the next prepare() runs
   * the per-galaxy steps even when the staleness checks would skip them, in
   * parallel, and clears the flag. */
  gboolean force_data_prepare;
  gboolean skip_cheb_grid; /* a prepare for the shape interpolants: no CHEB_WEIGHTS grid */

  /* The outer interpolants of the writers (NcDataClusterWLFactor:outer-mode): the box, one
   * entry per parameter name as given, with its limits (-inf/+inf: none), in the order set;
   * outer_built: the outer interpolants the last writer built. */
  NcDataClusterWLOuterMode outer_mode;
  gdouble outer_t_max;
  GPtrArray *outer_box_names;
  GArray *outer_box_lower;
  GArray *outer_box_upper;
  guint outer_built;

  /* TRUE while ncm_data_resample() drives prepare(), read from
   * ncm_data_is_resampling() at the top of every prepare(). That prepare()
   * only feeds gen(), which never evaluates the marginal, so the shape
   * factor's data_prepare() and the redshift grid are skipped. */
  gboolean resampling;

  /* TRUE after ncm_data_notify_shared_duplicate(): @obs is shared with other duplicates,
   * so the first resample() writes to a catalog of its own (_obs_make_private()). */
  gboolean shared_duplicate;

  /* How many NC_GALAXY_LOW_PROB substitutions happened during the LAST eval_m2lnP. Zeroed at the top of every evaluation. */
  guint low_prob_count;

  /* CHEB_WEIGHTS, for the LAST eval_m2lnP: the galaxies that reached the last level without
   * meeting cheb_tol, and the worst |B_7 - B_6| / |numerator| among them. */
  guint cheb_unconverged;
  gdouble cheb_worst_relerr;
  guint cheb_fallback;

  /* CHEB_WEIGHTS: the redshift grid of the rows of obs, the one stored with obs
   * (#NcGalaxyWLObs:cheb-grid) when it is current, otherwise one this dataset built;
   * NULL until prepare() needs one. z_nodes holds, for each galaxy, a view of its row of
   * the grid: the anchor z_lo followed by its nodes. grid_z_cl is the cluster redshift of
   * the grid and grid_z_max its largest node, the end of the lens' 1/Sigma_cr table. */
  NcGalaxyWLObsChebGrid *cheb_grid;
  GPtrArray *z_nodes; /* element type: NcmVector* */
  gdouble grid_z_cl;
  gdouble grid_z_max;

  /* 1/Sigma_cr of the lens at the nodes of z_nodes, the rows of the galaxies one after the
   * other (sc_inv_off: the first entry of each galaxy), kept with the grid and the lens geometry */
  GArray *sc_inv_nodes; /* gdouble */
  GArray *sc_inv_off; /* guint */

  /*
   * The position and redshift integrands in the linear domain, counterparts of
   * integ_pos/integ_z below: integ_pos_lin for the CHEB_WEIGHTS evaluation and
   * integ_z_lin for the CUBATURE product integrand. Built lazily with integ_pos/integ_z
   * and prepared every cycle like them.
   */
  NcGalaxyPositionFactorIntegrand *integ_pos_lin;
  NcGalaxyRedshiftFactorIntegrand *integ_z_lin;

  /* The parts of each galaxy under the mask */
  GArray *galaxies; /* element type: NcDataClusterWLFactorGalaxy */

  /* The weak-lensing quantities of the galaxies around the halo, with its lens */
  NcGalaxyHaloWL *halo_wl;

  /*
   * Rebuild trigger: set whenever obs is replaced; this is the *only*
   * structural-rebuild trigger (orthogonal to any Factor's hash -- a
   * Factor's model-derived state changing never requires reallocating
   * the galaxies, only refreshing what is cached in them).
   */
  gboolean obs_changed;

  /*
   * The largest upper limit of the redshift integration over the galaxies of obs, set
   * when obs is loaded and required of the distance of the surface mass density at every
   * prepare (_nc_data_cluster_wl_factor_require_zf()).
   */
  gdouble z_top;

  /*
   * Last-seen change values of the position, redshift and shape factors, NcGalaxyHaloWL
   * and NcWLClusterLens, compared with their current ones at every prepare() cycle.
   */
  guint64 pos_hash;
  guint64 z_hash;
  guint64 shape_model_hash;
  guint64 halo_radius_hash;
  guint64 halo_profile_hash;
  guint64 lens_geometry_hash;

  /* The cluster redshift of the last prepare(), read by m2lnL_val() and resample() */
  gdouble z_cl;

  /* z-integrands, built once (lazily) and re-prepared every prepare()
   * cycle: they only capture mset-level model references, so their
   * freshness is unrelated to obs_changed or any Factor hash -- see the
   * class documentation. */
  NcGalaxyPositionFactorIntegrand *integ_pos;
  NcGalaxyRedshiftFactorIntegrand *integ_z;
  NcGalaxyShapeFactorIntegrand *integ_shape; /* serves both domains: want_log is an argument of its evaluations */
  NcmIntegral1dPtr *int1d;
  NcDataClusterWLFactorIntArg int_arg;

  /* CUBATURE-only state: built lazily alongside int1d, reusing
   * integ_pos_lin/integ_z_lin (no re-preparation needed beyond what those
   * already get every cycle). zpi/zpf/res/err are
   * length-1 vectors reused across every ncm_integral_nd_eval() call. */
  NcmIntegralND *cub_intnd;
  NcDataClusterWLFactorCubatureIntArg *cub_arg; /* owned by cub_intnd, not freed separately */
  NcmVector *cub_zpi;
  NcmVector *cub_zpf;
  NcmVector *cub_res;
  NcmVector *cub_err;

  gboolean constructed;
} NcDataClusterWLFactorPrivate;

enum
{
  PROP_0,
  PROP_OBS,
  PROP_POSITION_FACTOR,
  PROP_REDSHIFT_FACTOR,
  PROP_SHAPE_FACTOR,
  PROP_R_MIN,
  PROP_R_MAX,
  PROP_PREC,
  PROP_LEN,
  PROP_RESAMPLE_FLAG,
  PROP_INTEG_METHOD,
  PROP_CHEB_TOL,
  PROP_CHEB_LEVEL_MIN,
  PROP_MASK,
  PROP_OUTER_MODE,
  PROP_OUTER_T_MAX,
  PROP_OUTER_BOX,
};

struct _NcDataClusterWLFactor
{
  /*< private >*/
  NcmData parent_instance;
};

G_DEFINE_TYPE_WITH_PRIVATE (NcDataClusterWLFactor, nc_data_cluster_wl_factor, NCM_TYPE_DATA)

/*
 * Update-step dispatch: "specialize and choose once" -- the flags below are
 * decided once per prepare() cycle, then a fixed, pre-built list of steps is
 * applied uniformly per galaxy, with no per-galaxy branch on which of them
 * needed updating. Deliberately not a generic "N update levels" mechanism:
 * this is not a generic factor orchestrator, it has four fixed participants (position,
 * redshift, #NcGalaxyHaloWL with its radius and profile levels, shape). `mset` and `gal_i`
 * are ignored by _step_pos(), _step_z() and _step_halo_radius(), kept uniform across all
 * steps for one shared loop.
 */
typedef void (*NcDataClusterWLFactorStep) (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal, guint gal_i);

static inline guint _nc_data_cluster_wl_factor_row (NcDataClusterWLFactorPrivate *self, const guint gal_i);
static inline NcDataClusterWLFactorGalaxy *_galaxy_at (NcDataClusterWLFactorPrivate *self, const guint gal_i);
static void _galaxy_init (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal);
static void _galaxy_read_row (NcDataClusterWLFactorGalaxy *gal, NcGalaxyWLObs *obs, const guint row);
static void _galaxy_write_row (NcDataClusterWLFactorGalaxy *gal, NcGalaxyWLObs *obs, const guint row);
static GList *_galaxy_required_columns (NcDataClusterWLFactorGalaxy *gal);
static void _galaxy_clear (gpointer data);
static NcmVector *_cheb_grid_view (NcDataClusterWLFactorPrivate *self, const guint gal_i);
static gdouble _cheb_grid_z_max (NcDataClusterWLFactorPrivate *self);
static void _sc_inv_nodes_fill (NcDataClusterWLFactorPrivate *self);

static void
_step_pos (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal, guint gal_i)
{
  nc_galaxy_position_factor_update_data (self->position_factor, gal->pos_data);
}

static void
_step_z (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal, guint gal_i)
{
  nc_galaxy_redshift_factor_update_data (self->redshift_factor, gal->z_data);
  nc_galaxy_redshift_factor_get_integ_lim (self->redshift_factor, mset, gal->z_data, &gal->z_lo, &gal->z_hi);
}

static void
_step_halo_radius (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal, guint gal_i)
{
  nc_galaxy_halo_wl_update_data_radius (self->halo_wl, gal->h_data, gal->pos_data);
}

static void
_step_halo_profile (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal, guint gal_i)
{
  NcHaloDensityProfile *dp = NC_HALO_DENSITY_PROFILE (ncm_mset_peek (mset, nc_halo_density_profile_id ()));

  nc_galaxy_halo_wl_update_data_profile (self->halo_wl, dp, gal->h_data);
}

static void
_step_shape_update (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal, guint gal_i)
{
  nc_galaxy_shape_factor_update_data (self->shape_factor, mset, gal->s_data);
}

/*
 * CHEB_WEIGHTS layout. The background [a, z_hi], a = max (z_lo, z_cl), of a galaxy has the
 * nested Chebyshev-Lobatto nodes of levels 2 to 7: level L has the 2^L + 1 nodes
 * x_j = cos (pi j / 2^L), and its nodes are those of level 7 at j 2^(7 - L). The nodes are
 * stored by level, those of level 2 first and then the new ones of each level in ascending j,
 * so the 2^L + 1 nodes of level L are the first ones. _cheb_j_of_pos maps a stored position to
 * the index of the node at level 7, _cheb_pos_of_j the reverse, and _cheb_cos holds
 * cos (pi q / 128), q < 256.
 */
#define NC_DATA_CLUSTER_WL_CHEB_LEVEL_MIN (2)
#define NC_DATA_CLUSTER_WL_CHEB_LEVEL_MAX (7)
#define NC_DATA_CLUSTER_WL_CHEB_N_MAX (1 << NC_DATA_CLUSTER_WL_CHEB_LEVEL_MAX)
#define NC_DATA_CLUSTER_WL_CHEB_N_NODES (NC_DATA_CLUSTER_WL_CHEB_N_MAX + 1)

/* The weights of levels 2 to 7, 5 + 9 + 17 + 33 + 65 + 129 values, and the offset of each level */
#define NC_DATA_CLUSTER_WL_CHEB_N_WEIGHTS (258)
static const guint _cheb_w_offset[NC_DATA_CLUSTER_WL_CHEB_LEVEL_MAX + 1] = {0, 0, 0, 5, 14, 31, 64, 129};

static guint _cheb_j_of_pos[NC_DATA_CLUSTER_WL_CHEB_N_NODES];
static guint _cheb_pos_of_j[NC_DATA_CLUSTER_WL_CHEB_N_NODES];
static gdouble _cheb_cos[2 * NC_DATA_CLUSTER_WL_CHEB_N_MAX];
/* The Clenshaw-Curtis weights of level 7 on [-1, 1], all positive, in the order of the positions */
static gdouble _cheb_cc_w[NC_DATA_CLUSTER_WL_CHEB_N_NODES];

static void
_cheb_layout_init (void)
{
  static gsize init = 0;

  if (g_once_init_enter (&init))
  {
    guint pos = 0;
    guint L, j, q;

    for (L = NC_DATA_CLUSTER_WL_CHEB_LEVEL_MIN; L <= NC_DATA_CLUSTER_WL_CHEB_LEVEL_MAX; L++)
    {
      const guint step = NC_DATA_CLUSTER_WL_CHEB_N_MAX >> L;

      for (j = 0; j <= NC_DATA_CLUSTER_WL_CHEB_N_MAX; j += step)
      {
        /* A node of a lower level has j a multiple of 2 step */
        if ((L == NC_DATA_CLUSTER_WL_CHEB_LEVEL_MIN) || ((j / step) % 2 == 1))
        {
          _cheb_j_of_pos[pos] = j;
          _cheb_pos_of_j[j]   = pos;
          pos++;
        }
      }
    }

    g_assert_cmpuint (pos, ==, NC_DATA_CLUSTER_WL_CHEB_N_NODES);

    for (q = 0; q < 2 * NC_DATA_CLUSTER_WL_CHEB_N_MAX; q++)
      _cheb_cos[q] = cos (M_PI * q / NC_DATA_CLUSTER_WL_CHEB_N_MAX);

    for (pos = 0; pos < NC_DATA_CLUSTER_WL_CHEB_N_NODES; pos++)
    {
      const guint N = NC_DATA_CLUSTER_WL_CHEB_N_MAX;
      const guint j = _cheb_j_of_pos[pos];
      gdouble acc   = 1.0;
      guint k;

      for (k = 1; k <= N / 2; k++)
        acc -= ((k == N / 2) ? 1.0 : 2.0) / (4.0 * k * k - 1.0) * cos (2.0 * M_PI * j * k / N);

      _cheb_cc_w[pos] = (((j == 0) || (j == N)) ? 1.0 : 2.0) / N * acc;
    }

    g_once_init_leave (&init, 1);
  }
}

/*
 * Builds galaxy gal_i's row of the CHEB_WEIGHTS grid, at its row of obs: the anchor z_lo at
 * index 0 and the nodes of levels 2 to 7 after it (see _cheb_layout_init), the weights of
 * every level, and the exact masses, then takes the view of its nodes. With m_k = int_a^z_hi p T_k dz, k <= 128 (nc_galaxy_redshift_factor_cheb_moments()),
 * the weight of node j of level L, N = 2^L, is
 *   w_j = (2 / N) g_j sum_k c_k m_k cos (pi k j / N),  c_k, g_j = 1/2 at 0 and N, 1 otherwise,
 * so sum_j w_j F (z_j) = int_a^z_hi p F_N dz for F_N the interpolant of F on those nodes. The
 * background mass is m_0 and the foreground one the moment of order 0 on [z_lo, z_cl].
 */
static void
_step_cheb_grid (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal, guint gal_i)
{
  GArray *w       = NULL;
  gdouble bg_norm = 0.0;
  gdouble fg_norm = 0.0;
  guint n_total   = 0;
  gdouble z_lo, z_hi, norm;
  NcmVector *z_nodes;

  _cheb_layout_init ();

  z_lo = gal->z_lo;
  z_hi = gal->z_hi;
  norm = nc_galaxy_redshift_factor_norm (self->redshift_factor, mset, gal->z_data);

  if (z_hi > self->z_cl)
  {
    const gdouble a = MAX (z_lo, self->z_cl);
    const gdouble c = 0.5 * (a + z_hi);
    const gdouble h = 0.5 * (z_hi - a);
    GArray *m_arr   = NULL;
    const gdouble *m;
    gdouble *wd;
    guint L, p;

    nc_galaxy_redshift_factor_cheb_moments (self->redshift_factor, mset, gal->z_data, a, z_hi, NC_DATA_CLUSTER_WL_CHEB_N_MAX, &m_arr);
    m       = &g_array_index (m_arr, gdouble, 0);
    bg_norm = m[0];

    w = g_array_sized_new (FALSE, FALSE, sizeof (gdouble), NC_DATA_CLUSTER_WL_CHEB_N_WEIGHTS);
    g_array_set_size (w, NC_DATA_CLUSTER_WL_CHEB_N_WEIGHTS);
    wd = &g_array_index (w, gdouble, 0);

    for (L = NC_DATA_CLUSTER_WL_CHEB_LEVEL_MIN; L <= NC_DATA_CLUSTER_WL_CHEB_LEVEL_MAX; L++)
    {
      const guint N    = 1u << L;
      const guint step = NC_DATA_CLUSTER_WL_CHEB_N_MAX / N;
      guint jL, k;

      for (jL = 0; jL <= N; jL++)
      {
        const gdouble g_j = ((jL == 0) || (jL == N)) ? 0.5 : 1.0;
        gdouble acc       = 0.5 * m[0];

        /* cos (pi k jL / N) = _cheb_cos[(k jL step) mod 256] */
        for (k = 1; k < N; k++)
          acc += m[k] * _cheb_cos[(k * jL * step) % (2 * NC_DATA_CLUSTER_WL_CHEB_N_MAX)];

        acc += 0.5 * m[N] * _cheb_cos[(N * jL * step) % (2 * NC_DATA_CLUSTER_WL_CHEB_N_MAX)];

        wd[_cheb_w_offset[L] + _cheb_pos_of_j[jL * step]] = (2.0 / N) * g_j * acc;
      }
    }

    n_total = NC_DATA_CLUSTER_WL_CHEB_N_NODES;
    z_nodes = ncm_vector_new (n_total + 1);

    for (p = 0; p < n_total; p++)
      ncm_vector_set (z_nodes, p + 1, c + h * _cheb_cos[_cheb_j_of_pos[p]]);

    g_array_unref (m_arr);

    if (z_lo < self->z_cl)
    {
      GArray *m_fg = NULL;

      nc_galaxy_redshift_factor_cheb_moments (self->redshift_factor, mset, gal->z_data, z_lo, self->z_cl, 0, &m_fg);
      fg_norm = g_array_index (m_fg, gdouble, 0);
      g_array_unref (m_fg);
    }
  }
  else
  {
    z_nodes = ncm_vector_new (1);
  }

  ncm_vector_set (z_nodes, 0, z_lo);

  nc_galaxy_wl_obs_cheb_grid_set_galaxy (self->cheb_grid, _nc_data_cluster_wl_factor_row (self, gal_i), n_total, w, z_nodes, norm, bg_norm, fg_norm);
  g_ptr_array_index (self->z_nodes, gal_i) = _cheb_grid_view (self, gal_i);

  ncm_vector_free (z_nodes);

  if (w != NULL)
    g_array_unref (w);
}

/*
 * Calls nc_galaxy_shape_factor_data_prepare() for one galaxy with the mset and the
 * galaxy's data, after setting the shear bound of the galaxy through #NcGalaxyHaloWL, so
 * a shape factor that caches something depending on both builds it here instead of
 * lazily in the evaluation. Runs after the halo radius and shape update steps, whose results it
 * may read. z_hi bounds the galaxy's redshift support under every integration method.
 */
static void
_step_shape_data_prepare (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal, guint gal_i)
{
  NcHICosmo *cosmo            = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));
  NcWLSurfaceMassDensity *smd = NC_WL_SURFACE_MASS_DENSITY (ncm_mset_peek (mset, nc_wl_surface_mass_density_id ()));

  nc_galaxy_halo_wl_set_shape_bound (self->halo_wl, smd, cosmo, gal->h_data, gal->z_hi, gal->s_data);
  nc_galaxy_shape_factor_data_prepare (self->shape_factor, mset, gal->s_data, gal->z_hi);
}

/* Creates the parts of a galaxy with the factors of the dataset and the models of @mset */
static void
_galaxy_init (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal)
{
  gal->pos_data = nc_galaxy_position_factor_data_new (self->position_factor, mset);
  gal->z_data   = nc_galaxy_redshift_factor_data_new (self->redshift_factor, mset);
  gal->h_data   = nc_galaxy_halo_wl_data_new ();
  gal->s_data   = nc_galaxy_shape_factor_data_new (self->shape_factor, mset);
  gal->z_lo     = 0.0;
  gal->z_hi     = 0.0;
}

/* Reads row @row of @obs into the position, redshift and shape parts of a galaxy */
static void
_galaxy_read_row (NcDataClusterWLFactorGalaxy *gal, NcGalaxyWLObs *obs, const guint row)
{
  nc_galaxy_position_factor_data_read_row (gal->pos_data, obs, row);
  nc_galaxy_redshift_factor_data_read_row (gal->z_data, obs, row);
  nc_galaxy_shape_factor_data_read_row (gal->s_data, obs, row);
}

/* Writes the position, redshift and shape parts of a galaxy to row @row of @obs */
static void
_galaxy_write_row (NcDataClusterWLFactorGalaxy *gal, NcGalaxyWLObs *obs, const guint row)
{
  nc_galaxy_position_factor_data_write_row (gal->pos_data, obs, row);
  nc_galaxy_redshift_factor_data_write_row (gal->z_data, obs, row);
  nc_galaxy_shape_factor_data_write_row (gal->s_data, obs, row);
}

/* The catalog columns of a galaxy: those of the shape, position and redshift parts */
static GList *
_galaxy_required_columns (NcDataClusterWLFactorGalaxy *gal)
{
  GList *columns = nc_galaxy_shape_factor_data_required_columns (gal->s_data);

  columns = g_list_concat (columns, nc_galaxy_position_factor_data_required_columns (gal->pos_data));
  columns = g_list_concat (columns, nc_galaxy_redshift_factor_data_required_columns (gal->z_data));

  return columns;
}

/* Releases the parts of a galaxy, the clear function of the galaxies array */
static void
_galaxy_clear (gpointer data)
{
  NcDataClusterWLFactorGalaxy *gal = (NcDataClusterWLFactorGalaxy *) data;

  g_clear_pointer (&gal->pos_data, nc_galaxy_position_factor_data_unref);
  g_clear_pointer (&gal->z_data, nc_galaxy_redshift_factor_data_unref);
  g_clear_pointer (&gal->h_data, nc_galaxy_halo_wl_data_unref);
  g_clear_pointer (&gal->s_data, nc_galaxy_shape_factor_data_unref);
}

/* z_nodes entries are NULL until the grid step sets them */
static void
_z_nodes_free_entry (gpointer z_nodes)
{
  if (z_nodes != NULL)
    ncm_vector_free ((NcmVector *) z_nodes);
}

/* The number of galaxies of the likelihood: the rows of the mask, or of obs */
static guint
_nc_data_cluster_wl_factor_n_rows (NcDataClusterWLFactorPrivate *self)
{
  if (self->mask != NULL)
    return self->mask->len;

  return (self->obs != NULL) ? ncm_catalog_len (NCM_CATALOG (self->obs)) : 0;
}

/* The row of obs of galaxy gal_i */
static inline guint
_nc_data_cluster_wl_factor_row (NcDataClusterWLFactorPrivate *self, const guint gal_i)
{
  return (self->mask != NULL) ? g_array_index (self->mask, guint, gal_i) : gal_i;
}

static inline NcDataClusterWLFactorGalaxy *
_galaxy_at (NcDataClusterWLFactorPrivate *self, const guint gal_i)
{
  return &g_array_index (self->galaxies, NcDataClusterWLFactorGalaxy, gal_i);
}

/* Aborts unless the mask has one entry per row of obs */
static void
_nc_data_cluster_wl_factor_check_mask (NcDataClusterWLFactorPrivate *self)
{
  if ((self->keep != NULL) && (self->obs != NULL) && (self->keep->len != ncm_catalog_len (NCM_CATALOG (self->obs))))
    g_error ("nc_data_cluster_wl_factor: the mask has %u entries, but the catalog has %u rows.",
             self->keep->len, ncm_catalog_len (NCM_CATALOG (self->obs)));
}

/* The view of galaxy gal_i's nodes in its row of the grid: the anchor z_lo and its nodes */
static NcmVector *
_cheb_grid_view (NcDataClusterWLFactorPrivate *self, const guint gal_i)
{
  const gdouble *w, *z_nodes, *norms;
  const guint n_total = nc_galaxy_wl_obs_cheb_grid_peek_galaxy (self->cheb_grid, _nc_data_cluster_wl_factor_row (self, gal_i), &w, &z_nodes, &norms);

  return (NcmVector *) ncm_vector_const_new_data (z_nodes, n_total + 1, 1);
}

static void
_cheb_grid_clear (NcDataClusterWLFactorPrivate *self)
{
  g_ptr_array_set_size (self->z_nodes, 0);
  g_array_set_size (self->sc_inv_nodes, 0);
  g_array_set_size (self->sc_inv_off, 0);
  nc_galaxy_wl_obs_cheb_grid_clear (&self->cheb_grid);
  self->grid_z_cl  = GSL_NAN;
  self->grid_z_max = GSL_NAN;
}

/*
 * Takes the CHEB_WEIGHTS grid of the rows of obs: the one stored with obs when it is
 * current and the redshift factor does not depend on the model, with a view per galaxy;
 * otherwise a new grid for this dataset to build (_step_cheb_grid). Returns whether the
 * grid must be built. A stored grid of another redshift factor or cluster redshift aborts.
 */
static gboolean
_cheb_grid_take (NcDataClusterWLFactorPrivate *self)
{
  const guint n_gal           = self->galaxies->len;
  NcGalaxyWLObsChebGrid *grid = (nc_galaxy_redshift_factor_get_hash (self->redshift_factor) == 0) ?
                                nc_galaxy_wl_obs_peek_cheb_grid (self->obs) : NULL;
  guint i;

  g_ptr_array_set_size (self->z_nodes, n_gal);
  self->grid_z_cl = self->z_cl;

  if (grid == NULL)
  {
    gchar *data_hash = ncm_catalog_get_data_hash (NCM_CATALOG (self->obs));

    self->cheb_grid = nc_galaxy_wl_obs_cheb_grid_new (ncm_catalog_len (NCM_CATALOG (self->obs)),
                                                      NC_DATA_CLUSTER_WL_CHEB_N_WEIGHTS,
                                                      NC_DATA_CLUSTER_WL_CHEB_N_NODES + 1,
                                                      self->z_cl,
                                                      G_OBJECT_TYPE_NAME (self->redshift_factor),
                                                      data_hash);
    g_free (data_hash);

    return TRUE;
  }

  if (g_strcmp0 (nc_galaxy_wl_obs_cheb_grid_peek_z_type (grid), G_OBJECT_TYPE_NAME (self->redshift_factor)) != 0)
    g_error ("nc_data_cluster_wl_factor: the Chebyshev grid of the catalog was built by a %s, the dataset has a %s; "
             "rebuild the tables of the catalog.", nc_galaxy_wl_obs_cheb_grid_peek_z_type (grid), G_OBJECT_TYPE_NAME (self->redshift_factor));

  if (nc_galaxy_wl_obs_cheb_grid_get_z_cl (grid) != self->z_cl)
    g_error ("nc_data_cluster_wl_factor: the Chebyshev grid of the catalog was built for the cluster redshift %.15g, "
             "the dataset has %.15g; rebuild the tables of the catalog for this redshift.",
             nc_galaxy_wl_obs_cheb_grid_get_z_cl (grid), self->z_cl);

  self->cheb_grid = nc_galaxy_wl_obs_cheb_grid_ref (grid);

  for (i = 0; i < n_gal; i++)
    g_ptr_array_index (self->z_nodes, i) = _cheb_grid_view (self, i);

  return FALSE;
}

/*
 * Requires of the distance of the surface mass density a final redshift of at least
 * self->z_top, so that NcDistance evaluates the distance to every source redshift from
 * its spline. It is called at every prepare, before the prepare of the factors: a raised
 * final redshift takes effect when the shape factor prepares the surface mass density,
 * and a distance that already reaches self->z_top is not changed. Calling it at every
 * prepare covers a surface mass density replaced in the model set under the same obs.
 */
static void
_nc_data_cluster_wl_factor_require_zf (NcDataClusterWLFactorPrivate *self, NcmMSet *mset)
{
  NcWLSurfaceMassDensity *smd = NC_WL_SURFACE_MASS_DENSITY (ncm_mset_peek (mset, nc_wl_surface_mass_density_id ()));

  g_assert_nonnull (smd);
  g_assert_nonnull (smd->dist);

  nc_distance_require_zf (smd->dist, self->z_top);
}

/*
 * Returns the largest upper limit of the redshift integration over the galaxies of obs,
 * from the redshift data that _nc_data_cluster_wl_factor_load_obs() read. The limits come
 * from the rows of obs and from the limits of the population, so prepare computes it once,
 * when obs is loaded. A redshift above it is still evaluated, by the integral of
 * NcDistance above its final redshift.
 */
static gdouble
_nc_data_cluster_wl_factor_z_top (NcDataClusterWLFactorPrivate *self, NcmMSet *mset)
{
  gdouble z_top = 0.0;
  guint i;

  for (i = 0; i < self->galaxies->len; i++)
  {
    NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, i);
    gdouble z_lo, z_hi;

    nc_galaxy_redshift_factor_get_integ_lim (self->redshift_factor, mset, gal->z_data, &z_lo, &z_hi);
    z_top = MAX (z_top, z_hi);
  }

  return z_top;
}

static void
nc_data_cluster_wl_factor_init (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  self->obs             = NULL;
  self->keep            = NULL;
  self->mask            = NULL;
  self->position_factor = NULL;
  self->redshift_factor = NULL;
  self->shape_factor    = NULL;

  self->r_min         = 0.0;
  self->r_max         = 5.0;
  self->prec          = 1.0e-6;
  self->len           = 0;
  self->resample_flag = NC_DATA_CLUSTER_WL_RESAMPLE_FLAG_ALL;

  self->galaxies = g_array_new (FALSE, TRUE, sizeof (NcDataClusterWLFactorGalaxy));
  g_array_set_clear_func (self->galaxies, &_galaxy_clear);

  self->obs_changed        = TRUE; /* the very first prepare() always rebuilds */
  self->z_top              = 0.0;
  self->pos_hash           = 0;
  self->z_hash             = 0;
  self->shape_model_hash   = 0;
  self->halo_radius_hash   = 0;
  self->halo_profile_hash  = 0;
  self->lens_geometry_hash = 0;

  self->halo_wl = NULL;

  self->z_cl = 0.0;

  self->integ_pos           = NULL;
  self->integ_z             = NULL;
  self->integ_shape         = NULL;
  self->int1d               = NULL;
  self->int_arg.self        = self;
  self->int_arg.gal         = NULL;
  self->int_arg.cosmo       = NULL;
  self->int_arg.integ_shape = NULL;

  self->integ_method   = NC_DATA_CLUSTER_WL_INTEG_METHOD_LNINT;
  self->low_prob_count = 0;
  self->cheb_tol       = 0.0;
  self->cheb_level_min = 0;

  self->cheb_unconverged  = 0;
  self->cheb_worst_relerr = 0.0;
  self->cheb_fallback     = 0;

  self->force_data_prepare = FALSE;
  self->shared_duplicate   = FALSE;
  self->skip_cheb_grid     = FALSE;

  self->outer_mode      = NC_DATA_CLUSTER_WL_OUTER_MODE_NONE;
  self->outer_t_max     = 0.0;
  self->outer_box_names = g_ptr_array_new_with_free_func (g_free);
  self->outer_box_lower = g_array_new (FALSE, FALSE, sizeof (gdouble));
  self->outer_box_upper = g_array_new (FALSE, FALSE, sizeof (gdouble));
  self->outer_built     = 0;

  self->cheb_grid    = NULL;
  self->z_nodes      = g_ptr_array_new_with_free_func (&_z_nodes_free_entry);
  self->grid_z_cl    = GSL_NAN;
  self->grid_z_max   = GSL_NAN;
  self->sc_inv_nodes = g_array_new (FALSE, FALSE, sizeof (gdouble));
  self->sc_inv_off   = g_array_new (FALSE, FALSE, sizeof (guint));

  self->integ_pos_lin = NULL;
  self->integ_z_lin   = NULL;

  self->cub_intnd = NULL;
  self->cub_arg   = NULL;
  self->cub_zpi   = NULL;
  self->cub_zpf   = NULL;
  self->cub_res   = NULL;
  self->cub_err   = NULL;

  self->constructed = FALSE;
}

static void
_nc_data_cluster_wl_factor_set_property (GObject *object, guint prop_id, const GValue *value, GParamSpec *pspec)
{
  NcDataClusterWLFactor *dcwlf              = NC_DATA_CLUSTER_WL_FACTOR (object);
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  g_return_if_fail (NC_IS_DATA_CLUSTER_WL_FACTOR (object));

  switch (prop_id)
  {
    case PROP_OBS:
      nc_data_cluster_wl_factor_set_obs (dcwlf, g_value_get_object (value));
      break;
    case PROP_POSITION_FACTOR:
      g_assert_null (self->position_factor); /* construct-only */
      self->position_factor = g_value_dup_object (value);
      break;
    case PROP_REDSHIFT_FACTOR:
      g_assert_null (self->redshift_factor); /* construct-only */
      self->redshift_factor = g_value_dup_object (value);
      break;
    case PROP_SHAPE_FACTOR:
      g_assert_null (self->shape_factor); /* construct-only */
      self->shape_factor = g_value_dup_object (value);
      break;
    case PROP_R_MIN:
      nc_data_cluster_wl_factor_set_cut (dcwlf, g_value_get_double (value), self->r_max);
      break;
    case PROP_R_MAX:
      nc_data_cluster_wl_factor_set_cut (dcwlf, self->r_min, g_value_get_double (value));
      break;
    case PROP_PREC:
      nc_data_cluster_wl_factor_set_prec (dcwlf, g_value_get_double (value));
      break;
    case PROP_RESAMPLE_FLAG:
      nc_data_cluster_wl_factor_set_resample_flag (dcwlf, g_value_get_flags (value));
      break;
    case PROP_INTEG_METHOD:
      nc_data_cluster_wl_factor_set_integ_method (dcwlf, g_value_get_enum (value));
      break;
    case PROP_CHEB_TOL:
      nc_data_cluster_wl_factor_set_cheb_tol (dcwlf, g_value_get_double (value));
      break;
    case PROP_CHEB_LEVEL_MIN:
      nc_data_cluster_wl_factor_set_cheb_level_min (dcwlf, g_value_get_uint (value));
      break;
    case PROP_MASK:
    {
      GVariant *var = g_value_get_variant (value);

      if (var == NULL)
      {
        nc_data_cluster_wl_factor_set_mask (dcwlf, NULL);
      }
      else
      {
        /* The booleans of a GVariant array are one byte each */
        gsize n_rows        = 0;
        const guchar *bytes = g_variant_get_fixed_array (var, &n_rows, sizeof (guchar));
        GArray *keep        = g_array_sized_new (FALSE, FALSE, sizeof (gboolean), n_rows);
        gsize i;

        for (i = 0; i < n_rows; i++)
        {
          const gboolean keep_i = (bytes[i] != 0);

          g_array_append_val (keep, keep_i);
        }

        nc_data_cluster_wl_factor_set_mask (dcwlf, keep);
        g_array_unref (keep);
      }

      break;
    }
    case PROP_OUTER_MODE:
      nc_data_cluster_wl_factor_set_outer_mode (dcwlf, g_value_get_enum (value));
      break;
    case PROP_OUTER_T_MAX:
      nc_data_cluster_wl_factor_set_outer_t_max (dcwlf, g_value_get_double (value));
      break;
    case PROP_OUTER_BOX:
    {
      GVariant *var = g_value_get_variant (value);

      nc_data_cluster_wl_factor_outer_box_clear (dcwlf);

      if (var != NULL)
      {
        GVariantIter iter;
        const gchar *name;
        gdouble lo, hi;

        g_variant_iter_init (&iter, var);

        while (g_variant_iter_next (&iter, "{&s(dd)}", &name, &lo, &hi))
        {
          g_ptr_array_add (self->outer_box_names, g_strdup (name));
          g_array_append_val (self->outer_box_lower, lo);
          g_array_append_val (self->outer_box_upper, hi);
        }
      }

      break;
    }
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

static void
_nc_data_cluster_wl_factor_get_property (GObject *object, guint prop_id, GValue *value, GParamSpec *pspec)
{
  NcDataClusterWLFactor *dcwlf              = NC_DATA_CLUSTER_WL_FACTOR (object);
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  g_return_if_fail (NC_IS_DATA_CLUSTER_WL_FACTOR (object));

  switch (prop_id)
  {
    case PROP_OBS:
      g_value_set_object (value, nc_data_cluster_wl_factor_peek_obs (dcwlf));
      break;
    case PROP_POSITION_FACTOR:
      g_value_set_object (value, self->position_factor);
      break;
    case PROP_REDSHIFT_FACTOR:
      g_value_set_object (value, self->redshift_factor);
      break;
    case PROP_SHAPE_FACTOR:
      g_value_set_object (value, self->shape_factor);
      break;
    case PROP_R_MIN:
      g_value_set_double (value, self->r_min);
      break;
    case PROP_R_MAX:
      g_value_set_double (value, self->r_max);
      break;
    case PROP_PREC:
      g_value_set_double (value, self->prec);
      break;
    case PROP_LEN:
      g_value_set_uint (value, self->len);
      break;
    case PROP_RESAMPLE_FLAG:
      g_value_set_flags (value, nc_data_cluster_wl_factor_get_resample_flag (dcwlf));
      break;
    case PROP_INTEG_METHOD:
      g_value_set_enum (value, self->integ_method);
      break;
    case PROP_CHEB_TOL:
      g_value_set_double (value, self->cheb_tol);
      break;
    case PROP_CHEB_LEVEL_MIN:
      g_value_set_uint (value, self->cheb_level_min);
      break;
    case PROP_MASK:

      if (self->keep == NULL)
      {
        g_value_set_variant (value, NULL);
      }
      else
      {
        guchar *bytes = g_new (guchar, MAX (self->keep->len, 1));
        guint i;

        for (i = 0; i < self->keep->len; i++)
          bytes[i] = g_array_index (self->keep, gboolean, i) ? 1 : 0;

        g_value_set_variant (value, g_variant_new_fixed_array (G_VARIANT_TYPE_BOOLEAN, bytes, self->keep->len, sizeof (guchar)));
        g_free (bytes);
      }

      break;
    case PROP_OUTER_MODE:
      g_value_set_enum (value, self->outer_mode);
      break;
    case PROP_OUTER_T_MAX:
      g_value_set_double (value, self->outer_t_max);
      break;
    case PROP_OUTER_BOX:

      if (self->outer_box_names->len == 0)
      {
        g_value_set_variant (value, NULL);
      }
      else
      {
        GVariantBuilder builder;
        guint i;

        g_variant_builder_init (&builder, G_VARIANT_TYPE ("a{s(dd)}"));

        for (i = 0; i < self->outer_box_names->len; i++)
          g_variant_builder_add (&builder, "{s(dd)}", (const gchar *) g_ptr_array_index (self->outer_box_names, i),
                                 g_array_index (self->outer_box_lower, gdouble, i), g_array_index (self->outer_box_upper, gdouble, i));

        g_value_set_variant (value, g_variant_builder_end (&builder));
      }

      break;
    default:                                                      /* LCOV_EXCL_LINE */
      G_OBJECT_WARN_INVALID_PROPERTY_ID (object, prop_id, pspec); /* LCOV_EXCL_LINE */
      break;                                                      /* LCOV_EXCL_LINE */
  }
}

/*
 * Gives this dataset a catalog of its own before resample() writes its rows: a shallow copy
 * of @obs (ncm_catalog_shallow_dup()) with storage of its own for every column a resample
 * can write, the columns the galaxy data reads. The other columns, the p(z) objects and the
 * stored tables stay shared. The matrix of the DOUBLE columns is copied whole, once, when
 * one of these columns is a DOUBLE column.
 */
static void
_obs_make_private (NcDataClusterWLFactorPrivate *self)
{
  NcGalaxyWLObs *copy  = NC_GALAXY_WL_OBS (ncm_catalog_shallow_dup (NCM_CATALOG (self->obs)));
  GList *columns       = _galaxy_required_columns (_galaxy_at (self, 0));
  gboolean copy_matrix = FALSE;
  GList *l;

  for (l = columns; l != NULL; l = l->next)
  {
    if (ncm_catalog_get_col_type (NCM_CATALOG (copy), l->data, NULL) == NCM_CATALOG_COL_TYPE_DOUBLE)
      copy_matrix = TRUE;
    else
      ncm_catalog_replace_by_copy (NCM_CATALOG (copy), l->data, NULL);
  }

  if (copy_matrix)
    ncm_catalog_replace_data_by_copy (NCM_CATALOG (copy));

  g_list_free_full (columns, g_free);
  nc_galaxy_wl_obs_free (self->obs);
  self->obs = copy;
}

static void
_nc_data_cluster_wl_factor_dispose (GObject *object)
{
  NcDataClusterWLFactor *dcwlf              = NC_DATA_CLUSTER_WL_FACTOR (object);
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  nc_galaxy_wl_obs_clear (&self->obs);
  nc_galaxy_position_factor_clear (&self->position_factor);
  nc_galaxy_redshift_factor_clear (&self->redshift_factor);
  nc_galaxy_shape_factor_clear (&self->shape_factor);

  g_clear_pointer (&self->galaxies, g_array_unref);
  nc_galaxy_halo_wl_clear (&self->halo_wl);


  g_clear_pointer (&self->integ_pos, nc_galaxy_position_factor_integrand_free);
  g_clear_pointer (&self->integ_z, nc_galaxy_redshift_factor_integrand_free);
  g_clear_pointer (&self->integ_shape, nc_galaxy_shape_factor_integrand_free);
  g_clear_pointer (&self->int1d, ncm_integral1d_ptr_free);
  g_clear_pointer (&self->integ_pos_lin, nc_galaxy_position_factor_integrand_free);
  g_clear_pointer (&self->integ_z_lin, nc_galaxy_redshift_factor_integrand_free);

  /* cub_arg is owned by cub_intnd (embedded, not a separate allocation);
   * freeing cub_intnd is enough. */
  self->cub_arg = NULL;
  g_clear_pointer (&self->cub_intnd, ncm_integral_nd_free);
  g_clear_pointer (&self->cub_zpi, ncm_vector_free);
  g_clear_pointer (&self->cub_zpf, ncm_vector_free);
  g_clear_pointer (&self->cub_res, ncm_vector_free);
  g_clear_pointer (&self->cub_err, ncm_vector_free);

  g_clear_pointer (&self->z_nodes, g_ptr_array_unref);
  nc_galaxy_wl_obs_cheb_grid_clear (&self->cheb_grid);
  g_clear_pointer (&self->sc_inv_nodes, g_array_unref);
  g_clear_pointer (&self->sc_inv_off, g_array_unref);

  /* Chain up: end */
  G_OBJECT_CLASS (nc_data_cluster_wl_factor_parent_class)->dispose (object);
}

static void
_nc_data_cluster_wl_factor_finalize (GObject *object)
{
  NcDataClusterWLFactor *dcwlf              = NC_DATA_CLUSTER_WL_FACTOR (object);
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  g_clear_pointer (&self->keep, g_array_unref);
  g_clear_pointer (&self->mask, g_array_unref);
  g_clear_pointer (&self->outer_box_names, g_ptr_array_unref);
  g_clear_pointer (&self->outer_box_lower, g_array_unref);
  g_clear_pointer (&self->outer_box_upper, g_array_unref);

  /* Chain up: end */
  G_OBJECT_CLASS (nc_data_cluster_wl_factor_parent_class)->finalize (object);
}

static void
_nc_data_cluster_wl_factor_constructed (GObject *object)
{
  /* Chain up: start */
  G_OBJECT_CLASS (nc_data_cluster_wl_factor_parent_class)->constructed (object);
  {
    NcDataClusterWLFactor *dcwlf              = NC_DATA_CLUSTER_WL_FACTOR (object);
    NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

    g_assert_nonnull (self->position_factor);
    g_assert_nonnull (self->redshift_factor);
    g_assert_nonnull (self->shape_factor);
    g_assert_cmpfloat (self->r_min, <, self->r_max);

    self->constructed = TRUE;
  }
}

/* Creates the parts of every galaxy under the mask and reads them from its row of @obs */
static void
_nc_data_cluster_wl_factor_load_obs (NcDataClusterWLFactorPrivate * const self, NcmMSet *mset, NcGalaxyWLObs *obs)
{
  guint i;

  g_array_set_size (self->galaxies, 0);
  _nc_data_cluster_wl_factor_check_mask (self);
  g_array_set_size (self->galaxies, _nc_data_cluster_wl_factor_n_rows (self));

  for (i = 0; i < self->galaxies->len; i++)
  {
    NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, i);

    _galaxy_init (self, mset, gal);
    _galaxy_read_row (gal, obs, _nc_data_cluster_wl_factor_row (self, i));
  }
}

static gdouble
_nc_data_cluster_wl_factor_lnint_integrand (gpointer user_data, const gdouble z, const gdouble w)
{
  NcDataClusterWLFactorIntArg *arg = (NcDataClusterWLFactorIntArg *) user_data;
  const gdouble int_pos            = nc_galaxy_position_factor_integrand_eval (arg->integ_pos, arg->gal->pos_data);
  const gdouble int_z              = nc_galaxy_redshift_factor_integrand_eval (arg->integ_z, z, arg->gal->z_data);
  const gdouble int_shape          = _nc_data_cluster_wl_factor_shape_at_z (arg->self, arg->cosmo, arg->integ_shape, arg->gal->s_data, arg->gal->h_data, z, TRUE);

  return int_pos + int_z + int_shape;
}

static inline void _nc_data_cluster_wl_factor_rotation (NcGalaxyShapeFactorData *s_data, NcGalaxyHaloWLData *h_data, gdouble *rot_re, gdouble *rot_im);

/*
 * The shape factor of the galaxy at redshift z, or its logarithm: the marginal at
 * g = (1 + m) g_t (z) e^{2 i phi} + c, in the frame of the galaxy. In front of the lens g_t
 * is that just behind it times exp ((z - z_cl) / 0.001), which keeps the integrand
 * continuous at z_cl.
 */
static gdouble
_nc_data_cluster_wl_factor_shape_at_z (NcDataClusterWLFactorPrivate * const self, NcHICosmo *cosmo, NcGalaxyShapeFactorIntegrand *integ_shape,
                                       NcGalaxyShapeFactorData *s_data, NcGalaxyHaloWLData *h_data, const gdouble z, const gboolean want_log)
{
  NcWLClusterLens *lens = nc_galaxy_halo_wl_peek_lens (self->halo_wl);
  gdouble sigma, mean_sigma, rot_re, rot_im, gt;

  nc_galaxy_halo_wl_data_get_sigma (h_data, &sigma, &mean_sigma);
  _nc_data_cluster_wl_factor_rotation (s_data, h_data, &rot_re, &rot_im);

  if (z > self->z_cl)
  {
    gt = nc_wl_cluster_lens_reduced_shear_at (lens, cosmo, sigma, mean_sigma, z);
  }
  else
  {
    const gdouble gt0  = nc_wl_cluster_lens_reduced_shear_at (lens, cosmo, sigma, mean_sigma, self->z_cl * (1.0 + GSL_DBL_EPSILON));
    const gdouble step = exp ((z - self->z_cl) / 0.001);

    gt = step * gt0;
  }

  {
    const complex double g = (1.0 + s_data->m) * gt * (rot_re + I * rot_im) + (s_data->c1 + I * s_data->c2);

    return nc_galaxy_shape_factor_integrand_eval (integ_shape, s_data, creal (g), cimag (g), rot_re, rot_im, want_log);
  }
}

/* The rotation factor e^{2 i phi} of the galaxy in the frame of its ellipticity */
static inline void
_nc_data_cluster_wl_factor_rotation (NcGalaxyShapeFactorData *s_data, NcGalaxyHaloWLData *h_data, gdouble *rot_re, gdouble *rot_im)
{
  gdouble re, im;

  nc_galaxy_halo_wl_data_get_rotation (h_data, &re, &im);

  {
    const NcmComplex rot = nc_wl_ellipticity_celestial_to_frame (s_data->coord, re + I * im);

    *rot_re = creal (rot);
    *rot_im = cimag (rot);
  }
}

static void
_nc_data_cluster_wl_factor_prepare (NcmData *data, NcmMSet *mset)
{
  NcDataClusterWLFactor *dcwlf              = NC_DATA_CLUSTER_WL_FACTOR (data);
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  GError *error                             = NULL;
  gboolean pos_changed, z_changed, shape_changed, grid_changed;
  gboolean halo_radius_changed, halo_profile_changed, lens_geometry_changed;
  NcDataClusterWLFactorStep steps[9];
  guint n_steps       = 0;
  gboolean cheb_build = FALSE;

  self->resampling = ncm_data_is_resampling (data);

  /* The cluster redshift, read by the split integration and the redshift grid */
  {
    NcHICosmo *cosmo   = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));
    NcHaloPosition *hp = NC_HALO_POSITION (ncm_mset_peek (mset, nc_halo_position_id ()));

    g_assert_nonnull (cosmo);
    g_assert_nonnull (hp);

    nc_halo_position_prepare_if_needed (hp, cosmo);
    self->z_cl = nc_halo_position_get_redshift (hp);
  }

  if (!nc_galaxy_shape_factor_check_obs (self->shape_factor, self->obs, &error))
    g_error ("nc_data_cluster_wl_factor_prepare: %s", error->message);

  /* Captured before self->obs_changed is reset to FALSE just below: the change flags
   * computed further down all need to know whether obs was replaced *this* cycle, and
   * must read that fact through this local -- reading self->obs_changed itself at that
   * point would always see FALSE. A pure obs swap changes no NcmModel, so obs_was_changed
   * is the only thing that signals that the grid must be taken again. */
  const gboolean obs_was_changed = self->obs_changed;

  if (obs_was_changed)
  {
    _nc_data_cluster_wl_factor_load_obs (self, mset, self->obs);
    self->obs_changed = FALSE;
    self->z_top       = _nc_data_cluster_wl_factor_z_top (self, mset);
  }

  _nc_data_cluster_wl_factor_require_zf (self, mset);

  nc_galaxy_position_factor_prepare (self->position_factor, mset);
  nc_galaxy_redshift_factor_prepare (self->redshift_factor, mset);
  nc_galaxy_shape_factor_prepare (self->shape_factor, mset);

  /*
   * Creates the #NcGalaxyHaloWL, again when the #NcDistance of the surface mass density is
   * another object, and prepares it; its lens uses that distance, whose range
   * _nc_data_cluster_wl_factor_require_zf() set.
   */
  {
    NcWLSurfaceMassDensity *smd = NC_WL_SURFACE_MASS_DENSITY (ncm_mset_peek (mset, nc_wl_surface_mass_density_id ()));

    if ((self->halo_wl == NULL) || (nc_wl_cluster_lens_peek_distance (nc_galaxy_halo_wl_peek_lens (self->halo_wl)) != smd->dist))
    {
      NcWLClusterLens *lens = nc_wl_cluster_lens_new (smd->dist);

      nc_galaxy_halo_wl_clear (&self->halo_wl);
      self->halo_wl = nc_galaxy_halo_wl_new (lens);
      nc_wl_cluster_lens_free (lens);

      /* The hashes of the new objects count from zero, so equal values would not mean the
       * same state: 0 is below any count after a prepare, and every halo step and the lens
       * table run again */
      self->halo_radius_hash   = 0;
      self->halo_profile_hash  = 0;
      self->lens_geometry_hash = 0;
    }

    nc_galaxy_halo_wl_prepare (self->halo_wl, mset);
  }

  /* z-integrands: built once, re-prepared unconditionally every cycle (see
   * the class documentation for why this is decoupled from obs_changed and
   * from every Factor's hash). */
  if (self->integ_pos == NULL)
  {
    self->integ_pos   = nc_galaxy_position_factor_integ (self->position_factor, mset, TRUE);
    self->integ_z     = nc_galaxy_redshift_factor_integ (self->redshift_factor, mset, TRUE);
    self->integ_shape = nc_galaxy_shape_factor_integ (self->shape_factor, mset);

    /*
     * The linear-domain position and redshift integrands: integ_pos_lin for the
     * CHEB_WEIGHTS evaluation and integ_z_lin for the CUBATURE product integrand.
     */
    self->integ_pos_lin = nc_galaxy_position_factor_integ (self->position_factor, mset, FALSE);
    self->integ_z_lin   = nc_galaxy_redshift_factor_integ (self->redshift_factor, mset, FALSE);

    self->int_arg.integ_pos   = self->integ_pos;
    self->int_arg.integ_z     = self->integ_z;
    self->int_arg.integ_shape = self->integ_shape;

    self->int1d = ncm_integral1d_ptr_new (&_nc_data_cluster_wl_factor_lnint_integrand, NULL);
    ncm_integral1d_ptr_set_userdata (self->int1d, &self->int_arg);

    /* CUBATURE-only state: an NcmIntegralND wrapping the linear-domain
     * product int_pos_lin*int_z_lin*int_shape_lin, built once here alongside
     * int1d -- no re-preparation needed beyond what the three _lin twins
     * already get every cycle, since the ND integrator object itself is
     * stateless across calls. */
    self->cub_intnd = g_object_new (nc_data_cluster_wl_factor_cubature_integrand_get_type (), NULL);
    self->cub_arg   = &NC_DATA_CLUSTER_WL_FACTOR_CUBATURE_INTEGRAND (self->cub_intnd)->data;

    self->cub_arg->integ_pos_lin = self->integ_pos_lin;
    self->cub_arg->integ_z_lin   = self->integ_z_lin;
    self->cub_arg->self          = self;
    self->cub_arg->gal           = NULL;
    self->cub_arg->cosmo         = NULL;
    self->cub_arg->integ_shape   = self->integ_shape;

    ncm_integral_nd_set_reltol (self->cub_intnd, self->prec);
    ncm_integral_nd_set_abstol (self->cub_intnd, 0.0);
    ncm_integral_nd_set_method (self->cub_intnd, NCM_INTEGRAL_ND_METHOD_CUBATURE_H_V);

    self->cub_zpi = ncm_vector_new (1);
    self->cub_zpf = ncm_vector_new (1);
    self->cub_res = ncm_vector_new (1);
    self->cub_err = ncm_vector_new (1);
  }
  else
  {
    nc_galaxy_position_factor_integrand_prepare (self->integ_pos, mset);
    nc_galaxy_redshift_factor_integrand_prepare (self->integ_z, mset);
    nc_galaxy_position_factor_integrand_prepare (self->integ_pos_lin, mset);
    nc_galaxy_redshift_factor_integrand_prepare (self->integ_z_lin, mset);
    nc_galaxy_shape_factor_integrand_prepare (self->integ_shape, mset);
  }

  ncm_integral1d_set_reltol (NCM_INTEGRAL1D (self->int1d), self->prec);
  ncm_integral1d_set_abstol (NCM_INTEGRAL1D (self->int1d), 0.0);
  ncm_integral_nd_set_reltol (self->cub_intnd, self->prec);

  /*
   * halo_radius_changed:   R and e^{2 i phi} of the galaxies (halo_position/cosmo).
   * halo_profile_changed:  Sigma and mean Sigma at R (the profile, its mass summary,
   *                        halo_position, cosmo).
   * lens_geometry_changed: the lens' 1/Sigma_cr table (cosmo, z_cl).
   * grid_changed:          CHEB_WEIGHTS needs its redshift grid taken again. The grid
   *                        depends on the rows of obs, the redshift factor and z_cl only,
   *                        so it is dropped when one of those changes; the halo radius
   *                        value also changes with the RA/Dec of a miscentering model,
   *                        which leave the grid unchanged. The resampling prepare() feeds
   *                        resample() only and takes no grid. Neither does the prepare of
   *                        the interpolant writers (skip_cheb_grid): the interpolants
   *                        need the redshift limits, not the grid, and the next prepare
   *                        of a fit takes it.
   */
  pos_changed   = obs_was_changed || (nc_galaxy_position_factor_get_hash (self->position_factor) != self->pos_hash);
  z_changed     = obs_was_changed || (nc_galaxy_redshift_factor_get_hash (self->redshift_factor) != self->z_hash);
  shape_changed = obs_was_changed || (nc_galaxy_shape_factor_get_model_hash (self->shape_factor) != self->shape_model_hash);

  halo_radius_changed   = obs_was_changed || (nc_galaxy_halo_wl_get_radius_hash (self->halo_wl) != self->halo_radius_hash);
  halo_profile_changed  = halo_radius_changed || (nc_galaxy_halo_wl_get_profile_hash (self->halo_wl) != self->halo_profile_hash);
  lens_geometry_changed = obs_was_changed || (nc_wl_cluster_lens_get_geometry_hash (nc_galaxy_halo_wl_peek_lens (self->halo_wl)) != self->lens_geometry_hash);

  if (z_changed || (self->z_cl != self->grid_z_cl))
    _cheb_grid_clear (self);

  grid_changed = (self->integ_method == NC_DATA_CLUSTER_WL_INTEG_METHOD_CHEB_WEIGHTS) &&
                 (self->cheb_grid == NULL) && !self->resampling && !self->skip_cheb_grid;

  self->pos_hash           = nc_galaxy_position_factor_get_hash (self->position_factor);
  self->z_hash             = nc_galaxy_redshift_factor_get_hash (self->redshift_factor);
  self->shape_model_hash   = nc_galaxy_shape_factor_get_model_hash (self->shape_factor);
  self->halo_radius_hash   = nc_galaxy_halo_wl_get_radius_hash (self->halo_wl);
  self->halo_profile_hash  = nc_galaxy_halo_wl_get_profile_hash (self->halo_wl);
  self->lens_geometry_hash = nc_wl_cluster_lens_get_geometry_hash (nc_galaxy_halo_wl_peek_lens (self->halo_wl));

  if (!pos_changed && !z_changed && !shape_changed && !grid_changed &&
      !halo_radius_changed && !halo_profile_changed && !lens_geometry_changed && !self->force_data_prepare)
    return;  /* nothing to do this cycle */

  if (grid_changed)
    cheb_build = _cheb_grid_take (self);

  /* Specialize and choose once: no per-galaxy branch on any of these. Ordering
   * matters: _step_halo_radius before _step_halo_profile (the profile is evaluated at the
   * projected radius). */
  if (pos_changed)
    steps[n_steps++] = &_step_pos;

  if (z_changed)
    steps[n_steps++] = &_step_z;

  if (halo_radius_changed)
    steps[n_steps++] = &_step_halo_radius;

  if (halo_profile_changed)
    steps[n_steps++] = &_step_halo_profile;

  if (shape_changed)
    steps[n_steps++] = &_step_shape_update;

  /*
   * _step_shape_data_prepare runs after the halo radius and shape update steps, whose results it
   * reads. It is not gated on halo_radius_changed: what a shape factor precomputes here
   * holds over the whole parameter box, so running it on every halo move would repeat
   * per-galaxy work for a result that does not change. A shape factor whose cache
   * depends on the current point must key it by value and refresh lazily, as it must for
   * resample() anyway.
   *
   * Skipped while resampling: nc_galaxy_shape_factor_gen_shear() never evaluates the
   * marginal, and resample() sets obs_changed, so the next prepare() runs this step on
   * the new data.
   */
  if ((z_changed || shape_changed || grid_changed || self->force_data_prepare) && !self->resampling)
  {
    nc_galaxy_halo_wl_prepare_bound (self->halo_wl, mset);
    steps[n_steps++] = &_step_shape_data_prepare;
  }

  if (cheb_build)
    steps[n_steps++] = &_step_cheb_grid;


  {
    const guint n_gal       = self->galaxies->len;
    const gboolean parallel = self->force_data_prepare || cheb_build;
    guint gal_i;

    /* Serial loop: runs every step for one galaxy at a time until a galaxy has run every
     * step (in a grid build, a galaxy with background support, which reaches the
     * redshift factor's moments), or for every galaxy when not parallel. Several models
     * the factors reach update shared state lazily on the first call after their
     * parameters change: the redshift population's derived
     * constants, the splines of the numerically integrated density profiles and Cuba's
     * settings. Those first calls must not come from several threads at once: the writes
     * would race, and in the profile's case corrupt a shared spline. The serial galaxy
     * performs all of them. */
    for (gal_i = 0; gal_i < n_gal; gal_i++)
    {
      NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, gal_i);
      guint j;

      for (j = 0; j < n_steps; j++)
        steps[j](self, mset, gal, gal_i);

      if (parallel && (!cheb_build || (ncm_vector_len (g_ptr_array_index (self->z_nodes, gal_i)) > 1)))
      {
        gal_i++;
        break;
      }
    }

    /* Parallel loop over the remaining galaxies, from
     * nc_data_cluster_wl_factor_data_prepare() or a CHEB_WEIGHTS grid build. Every
     * position, redshift and shape factor supports this: their per-galaxy methods write
     * only the galaxy's own data (see the thread safety note of #NcGalaxyShapeFactor,
     * #NcGalaxyPositionFactor and #NcGalaxyRedshiftFactor), and each galaxy writes only
     * its own row of the grid and its own view. Any other per-cycle prepare() of a fit is
     * serial: it runs inside the sampler's own threads, where a nested region adds only
     * overhead. */
    if (parallel && (gal_i < n_gal))
    {
      const gint first = (gint) gal_i;
      const gint last  = (gint) n_gal;
      gint k;

#ifdef _OPENMP
      #pragma omp parallel for schedule(dynamic, 1) if (!omp_in_parallel ())
#endif /* _OPENMP */

      for (k = first; k < last; k++)
      {
        NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, k);
        guint j;

        for (j = 0; j < n_steps; j++)
          steps[j](self, mset, gal, (guint) k);
      }
    }

    self->force_data_prepare = FALSE;
  }

  /* The lens' 1/Sigma_cr table up to the largest node of the grid, read by the
   * CHEB_WEIGHTS evaluation at the nodes behind the lens */
  if ((self->cheb_grid != NULL) && (grid_changed || lens_geometry_changed))
  {
    if (grid_changed)
      self->grid_z_max = _cheb_grid_z_max (self);

    if (self->grid_z_max > self->z_cl)
      nc_wl_cluster_lens_prepare_sigma_crit_inv (nc_galaxy_halo_wl_peek_lens (self->halo_wl),
                                                 NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ())),
                                                 self->grid_z_max);

    _sc_inv_nodes_fill (self);
  }
}

/* 1/Sigma_cr at every node behind the lens (zero at the others), in the order of z_nodes */
static void
_sc_inv_nodes_fill (NcDataClusterWLFactorPrivate *self)
{
  const guint n_gal = self->z_nodes->len;
  guint n_all       = 0;
  guint i, j;

  g_array_set_size (self->sc_inv_off, n_gal);

  for (i = 0; i < n_gal; i++)
  {
    g_array_index (self->sc_inv_off, guint, i) = n_all;
    n_all                                     += ncm_vector_len (g_ptr_array_index (self->z_nodes, i));
  }

  g_array_set_size (self->sc_inv_nodes, n_all);

  {
    NcmSpectralPanels *sc_inv = (self->grid_z_max > self->z_cl) ? nc_wl_cluster_lens_peek_sigma_crit_inv (nc_galaxy_halo_wl_peek_lens (self->halo_wl)) : NULL;
    gdouble *out              = &g_array_index (self->sc_inv_nodes, gdouble, 0);

    for (i = 0; i < n_gal; i++)
    {
      NcmVector *z_nodes = g_ptr_array_index (self->z_nodes, i);
      gdouble *row       = out + g_array_index (self->sc_inv_off, guint, i);

      for (j = 0; j < ncm_vector_len (z_nodes); j++)
      {
        const gdouble z = ncm_vector_get (z_nodes, j);

        row[j] = ((sc_inv != NULL) && (z > self->z_cl)) ? ncm_spectral_panels_eval_row (sc_inv, 0, z) : 0.0;
      }
    }
  }
}

/* The largest redshift of the nodes of the grid */
static gdouble
_cheb_grid_z_max (NcDataClusterWLFactorPrivate *self)
{
  gdouble z_max = -GSL_POSINF;
  guint i, j;

  for (i = 0; i < self->z_nodes->len; i++)
  {
    NcmVector *z_nodes = g_ptr_array_index (self->z_nodes, i);

    for (j = 0; j < ncm_vector_len (z_nodes); j++)
      z_max = MAX (z_max, ncm_vector_get (z_nodes, j));
  }

  return z_max;
}

/* Combine two adaptive sub-integrals split at z_cl. Each panel returns
 * -2 ln I_panel; recombine in the linear domain I = I_lo + I_hi. */
static gdouble
_nc_data_cluster_wl_factor_integ_combine (gdouble m2_lo, gdouble m2_hi)
{
  if (!gsl_finite (m2_lo))
    return m2_hi;

  if (!gsl_finite (m2_hi))
    return m2_lo;

  {
    const gdouble a = -0.5 * m2_lo;
    const gdouble b = -0.5 * m2_hi;
    const gdouble m = MAX (a, b);

    return -2.0 * (m + log (exp (a - m) + exp (b - m)));
  }
}

static gdouble
_nc_data_cluster_wl_factor_integrate (NcDataClusterWLFactorPrivate * const self, gdouble zmin, gdouble zmax)
{
  gdouble err;

  return -2.0 * ncm_integral1d_eval_lnint (NCM_INTEGRAL1D (self->int1d), zmin, zmax, &err);
}

static gdouble
_nc_data_cluster_wl_factor_eval_m2lnP_lnint (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcmVector *m2lnP_gal)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  NcmData *data                             = NCM_DATA (dcwlf);
  const gboolean use_bootstrap              = ncm_data_bootstrap_enabled (data);
  NcmBootstrap *bstrap                      = use_bootstrap ? ncm_data_peek_bootstrap (data) : NULL;
  const guint n_iter                        = use_bootstrap ? ncm_bootstrap_get_bsize (bstrap) : self->galaxies->len;
  gdouble result                            = 0.0;
  guint i;

  /* LNINT never substitutes NC_GALAXY_LOW_PROB -- it skips a non-finite galaxy and
   * stores NaN -- so its count is zero. Reset it anyway, or get_low_prob_count() would
   * report a stale count from an earlier CHEB_WEIGHTS/CUBATURE evaluation on the same
   * object. */
  self->low_prob_count = 0;
  self->int_arg.cosmo  = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));

  if (m2lnP_gal != NULL)
    g_assert_cmpuint (ncm_vector_len (m2lnP_gal), ==, self->len);

  for (i = 0; i < n_iter; i++)
  {
    const guint gal_i                = use_bootstrap ? ncm_bootstrap_get (bstrap, i) : i;
    NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, gal_i);
    gdouble zpi, zpf, m2lnP_gal_i;

    self->int_arg.gal = gal;

    nc_galaxy_redshift_factor_get_integ_lim (self->redshift_factor, mset, gal->z_data, &zpi, &zpf);

    /* Split at z_cl when it falls strictly inside the support, since the
     * reduced shear has a kink there. */
    if ((self->z_cl > zpi) && (self->z_cl < zpf))
    {
      const gdouble m2_lo = _nc_data_cluster_wl_factor_integrate (self, zpi, self->z_cl);
      const gdouble m2_hi = _nc_data_cluster_wl_factor_integrate (self, self->z_cl, zpf);

      m2lnP_gal_i = _nc_data_cluster_wl_factor_integ_combine (m2_lo, m2_hi);
    }
    else
    {
      m2lnP_gal_i = _nc_data_cluster_wl_factor_integrate (self, zpi, zpf);
    }

    if (!gsl_finite (m2lnP_gal_i))
    {
      g_warning ("_nc_data_cluster_wl_factor_eval_m2lnP_lnint: galaxy %d has undefined likelihood [%g]. Skipping it.", gal_i, m2lnP_gal_i);

      if (m2lnP_gal != NULL)
        ncm_vector_set (m2lnP_gal, gal_i, GSL_NAN);

      continue;
    }

    if (m2lnP_gal != NULL)
      ncm_vector_set (m2lnP_gal, gal_i, m2lnP_gal_i);

    result += m2lnP_gal_i;
  }

  self->int_arg.cosmo = NULL;

  return result;
}

static void _nc_data_cluster_wl_factor_eval_nodes_range (NcDataClusterWLFactorPrivate * const self, gpointer workspace, const guint gal_i, const NcmVector *z_nodes,
                                                         const guint j0, const guint j1, NcmVector *out, const gboolean want_log);

/*
 * The numerator F_0 m_fg + B of a galaxy's marginal under CHEB_WEIGHTS, where B is the
 * background integral sum_j w_j F (z_j) of a level with the weights @w, F_0 the value at the
 * anchor and m_fg = @fg the foreground mass. The
 * first call evaluates the nodes of level L_0 = cheb_level_min, and the levels from 3 to L_0
 * are summed on those values; the result is B_{L_0} when |B_{L_0} - B_{L_0 - 1}| <=
 * cheb_tol |F_0 m_fg + B_{L_0}|, and otherwise the levels above L_0 are evaluated one call
 * each, through the range evaluation of the shape factor, until a level meets the same test
 * or level 7 is reached. With @want_log the shape factor gives ln F, and the values are taken
 * as exp (ln F - s), s the largest ln F of the first call, given in @s; the quadrature is
 * linear in them. Writes in @converged whether a level met the tolerance, in @relerr the
 * last relative difference and in @n_eval the number of nodes evaluated.
 */
static gdouble
_nc_data_cluster_wl_factor_cheb_levels (NcDataClusterWLFactorPrivate * const self, NcmMSet *mset, gpointer workspace, const guint gal_i, const gdouble *w,
                                        const gdouble fg, NcmVector *z_nodes, NcmVector *vals, const gboolean want_log, gdouble *s, gboolean *converged,
                                        gdouble *relerr, guint *n_eval)
{
  const guint L_0 = self->cheb_level_min;
  gdouble *f      = ncm_vector_data (vals);
  guint n_prev    = (1u << L_0) + 1;
  gdouble B_prev  = 0.0;
  gdouble num     = 0.0;
  guint L, k;

  if (want_log)
    _nc_data_cluster_wl_factor_eval_nodes_range (self, workspace, gal_i, z_nodes, 0, 1 + n_prev, vals, TRUE);
  else
    _nc_data_cluster_wl_factor_eval_nodes_range (self, workspace, gal_i, z_nodes, 0, 1 + n_prev, vals, FALSE);

  *s         = 0.0;
  *converged = FALSE;
  *relerr    = 0.0;

  if (want_log)
  {
    *s = GSL_NEGINF;

    for (k = 0; k < 1 + n_prev; k++)
      *s = MAX (*s, f[k]);

    for (k = 0; k < 1 + n_prev; k++)
      f[k] = exp (f[k] - *s);
  }

  for (L = NC_DATA_CLUSTER_WL_CHEB_LEVEL_MIN; L <= NC_DATA_CLUSTER_WL_CHEB_LEVEL_MAX; L++)
  {
    const guint n = (1u << L) + 1;
    gdouble B     = 0.0;

    /* Above L_0 the level's new nodes are evaluated now */
    if (L > L_0)
    {
      if (want_log)
      {
        _nc_data_cluster_wl_factor_eval_nodes_range (self, workspace, gal_i, z_nodes, 1 + n_prev, 1 + n, vals, TRUE);

        for (k = 1 + n_prev; k < 1 + n; k++)
          f[k] = exp (f[k] - *s);
      }
      else
      {
        _nc_data_cluster_wl_factor_eval_nodes_range (self, workspace, gal_i, z_nodes, 1 + n_prev, 1 + n, vals, FALSE);
      }

      n_prev = n;
    }

    for (k = 0; k < n; k++)
      B += w[_cheb_w_offset[L] + k] * f[1 + k];

    num = f[0] * fg + B;

    /* Levels below L_0 only lead to the comparison at L_0 */
    if ((L >= L_0) && (L > NC_DATA_CLUSTER_WL_CHEB_LEVEL_MIN))
    {
      const gdouble diff = fabs (B - B_prev);

      *relerr = (num != 0.0) ? diff / fabs (num) : ((diff == 0.0) ? 0.0 : GSL_POSINF);

      if (diff <= self->cheb_tol * fabs (num))
      {
        *converged = TRUE;
        *n_eval    = n_prev;

        return num;
      }
    }

    B_prev = B;
  }

  *n_eval = n_prev;

  return num;
}

/* Number of shears per nc_galaxy_shape_factor_intrinsic_eval_shear_nodes() call of _eval_nodes_range() */
#define NC_DATA_CLUSTER_WL_NODES_CHUNK (64)

/*
 * The shape factor (want_log FALSE) or its logarithm (want_log TRUE) of the galaxy gal_i at
 * its nodes j0 <= j < j1, written to out[j]. Every node at or in front of the lens has the
 * shear of the additive bias b alone, whose value is computed once. The nodes behind the
 * lens have the shears b + t_j u on one line, t_j = (1 + m) g_t (z_j) from the lens' table
 * of 1/Sigma_cr (nc_wl_cluster_lens_peek_sigma_crit_inv()) and u the rotation. When they
 * are consecutive and out is contiguous, the t_j are written to out and passed to
 * nc_galaxy_shape_factor_intrinsic_eval_shear_line(); when the nodes are not consecutive, out is
 * strided, or that function returns FALSE, the shears are passed to
 * nc_galaxy_shape_factor_intrinsic_eval_shear_nodes() in chunks of NC_DATA_CLUSTER_WL_NODES_CHUNK.
 */
static void
_nc_data_cluster_wl_factor_eval_nodes_range (NcDataClusterWLFactorPrivate * const self, gpointer workspace, const guint gal_i, const NcmVector *z_nodes,
                                             const guint j0, const guint j1, NcmVector *out, const gboolean want_log)
{
  NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, gal_i);
  NcGalaxyShapeFactorData *s_data  = gal->s_data;
  NcGalaxyHaloWLData *h_data       = _galaxy_at (self, gal_i)->h_data;
  const gdouble *sc_inv            = &g_array_index (self->sc_inv_nodes, gdouble, g_array_index (self->sc_inv_off, guint, gal_i));
  const gdouble b_1                = s_data->c1;
  const gdouble b_2                = s_data->c2;
  const gdouble m                  = s_data->m;
  gboolean have_gt0_val            = FALSE;
  gdouble gt0_val                  = 0.0;
  guint n_behind                   = 0;
  guint j_first                    = 0;
  guint j_last                     = 0;
  gdouble g_1[NC_DATA_CLUSTER_WL_NODES_CHUNK];
  gdouble g_2[NC_DATA_CLUSTER_WL_NODES_CHUNK];
  gdouble vals[NC_DATA_CLUSTER_WL_NODES_CHUNK];
  guint idx[NC_DATA_CLUSTER_WL_NODES_CHUNK];
  gdouble sigma, mean_sigma, rot_re, rot_im;
  guint j;

  nc_galaxy_halo_wl_data_get_sigma (h_data, &sigma, &mean_sigma);
  _nc_data_cluster_wl_factor_rotation (s_data, h_data, &rot_re, &rot_im);

  for (j = j0; j < j1; j++)
  {
    if (ncm_vector_get (z_nodes, j) > self->z_cl)
    {
      if (n_behind == 0)
        j_first = j;

      j_last = j;
      n_behind++;
    }
    else
    {
      if (!have_gt0_val)
      {
        gt0_val      = nc_galaxy_shape_factor_integrand_eval (self->integ_shape, s_data, b_1, b_2, rot_re, rot_im, want_log);
        have_gt0_val = TRUE;
      }

      ncm_vector_set (out, j, gt0_val);
    }
  }

  if (n_behind == 0)
    return;

  if ((j_last + 1 - j_first == n_behind) && (ncm_vector_stride (out) == 1))
  {
    gdouble *t = ncm_vector_data (out) + j_first;

    for (j = 0; j < n_behind; j++)
      t[j] = (1.0 + m) * nc_wl_cluster_lens_reduced_shear (sigma, mean_sigma, sc_inv[j_first + j]);

    if (nc_galaxy_shape_factor_integrand_eval_line (self->integ_shape, s_data, workspace, n_behind, t, rot_re, rot_im, b_1, b_2, want_log, t))
      return;
  }

  j = j0;

  while (j < j1)
  {
    guint c = 0;
    guint q;

    for ( ; (j < j1) && (c < NC_DATA_CLUSTER_WL_NODES_CHUNK); j++)
    {
      if (ncm_vector_get (z_nodes, j) > self->z_cl)
      {
        const gdouble t_j = (1.0 + m) * nc_wl_cluster_lens_reduced_shear (sigma, mean_sigma, sc_inv[j]);

        g_1[c] = b_1 + t_j * rot_re;
        g_2[c] = b_2 + t_j * rot_im;
        idx[c] = j;
        c++;
      }
    }

    if (c > 0)
    {
      nc_galaxy_shape_factor_integrand_eval_nodes (self->integ_shape, s_data, workspace, c, g_1, g_2, rot_re, rot_im, want_log, vals);

      for (q = 0; q < c; q++)
        ncm_vector_set (out, idx[q], vals[q]);
    }
  }
}

/*
 * The background integral of galaxy gal on the level-7 nodes with positive weights: the
 * Clenshaw-Curtis weights times p (z_k), scaled so that they integrate p to the background
 * mass @bg_mass, as the weights of the levels do. @f holds the values at the nodes, f[1 + k]
 * at node k.
 */
static gdouble
_nc_data_cluster_wl_factor_cheb_positive_bg (NcDataClusterWLFactorPrivate * const self, NcDataClusterWLFactorGalaxy *gal, NcmVector *z_nodes,
                                             const gdouble *f, const gdouble bg_mass)
{
  gdouble B = 0.0;
  gdouble P = 0.0;
  guint k;

  for (k = 0; k < NC_DATA_CLUSTER_WL_CHEB_N_NODES; k++)
  {
    const gdouble z  = ncm_vector_get (z_nodes, 1 + k);
    const gdouble wp = _cheb_cc_w[k] * nc_galaxy_redshift_factor_integrand_eval (self->integ_z_lin, z, gal->z_data);

    P += wp;
    B += wp * f[1 + k];
  }

  return (P > 0.0) ? B * bg_mass / P : 0.0;
}

/*
 * -2 ln P of galaxy gal by the adaptive cubature of the CUBATURE method, the integral split
 * at z_cl when z_cl falls inside the support; GSL_POSINF when the integral is not positive.
 * cub_arg->cosmo must be set.
 */
static gdouble
_nc_data_cluster_wl_factor_cheb_fallback (NcDataClusterWLFactorPrivate * const self, NcmMSet *mset, NcDataClusterWLFactorGalaxy *gal)
{
  gdouble zpi, zpf, P = 0.0;

  self->cub_arg->gal = gal;
  nc_galaxy_redshift_factor_get_integ_lim (self->redshift_factor, mset, gal->z_data, &zpi, &zpf);

  if ((self->z_cl > zpi) && (self->z_cl < zpf))
  {
    const gdouble edges[3] = {zpi, self->z_cl, zpf};
    guint k;

    for (k = 0; k < 2; k++)
    {
      ncm_vector_fast_set (self->cub_zpi, 0, edges[k]);
      ncm_vector_fast_set (self->cub_zpf, 0, edges[k + 1]);
      ncm_integral_nd_eval (self->cub_intnd, self->cub_zpi, self->cub_zpf, self->cub_res, self->cub_err);
      P += ncm_vector_fast_get (self->cub_res, 0);
    }
  }
  else
  {
    ncm_vector_fast_set (self->cub_zpi, 0, zpi);
    ncm_vector_fast_set (self->cub_zpf, 0, zpf);
    ncm_integral_nd_eval (self->cub_intnd, self->cub_zpi, self->cub_zpf, self->cub_res, self->cub_err);
    P = ncm_vector_fast_get (self->cub_res, 0);
  }

  return (P > 0.0) ? -2.0 * log (P) : GSL_POSINF;
}

/*
 * -2 ln P of galaxy gal_i under CHEB_WEIGHTS, with the scratch vals and the shape factor's
 * workspace of the calling thread; *behind tells whether the galaxy has nodes behind the lens.
 * The counters of self are updated atomically and the cubature fallback, which uses the
 * shared integrator of self, runs one thread at a time.
 */
static gdouble
_nc_data_cluster_wl_factor_eval_m2lnP_cheb_gal (NcDataClusterWLFactorPrivate * const self, NcmMSet *mset, gpointer workspace, NcmVector *vals,
                                                const guint gal_i, gboolean *behind)
{
  NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, gal_i);
  NcmVector *z_nodes               = g_ptr_array_index (self->z_nodes, gal_i);
  const gdouble int_pos            = nc_galaxy_position_factor_integrand_eval (self->integ_pos_lin, gal->pos_data);
  const gdouble *w, *z, *norms;
  const guint n_total = nc_galaxy_wl_obs_cheb_grid_peek_galaxy (self->cheb_grid, _nc_data_cluster_wl_factor_row (self, gal_i), &w, &z, &norms);
  const gdouble norm  = norms[0];
  const gdouble mass  = norms[1] + norms[2];
  gdouble m2lnP_gal_i = NC_GALAXY_LOW_PROB;

  if (n_total == 0)
  {
    /* Fully in front of the lens: the shape likelihood is the constant at the anchor */
    _nc_data_cluster_wl_factor_eval_nodes_range (self, workspace, gal_i, z_nodes, 0, 1, vals, FALSE);

    if (ncm_vector_get (vals, 0) * norm * int_pos > 0.0)
    {
      m2lnP_gal_i = -2.0 * log (ncm_vector_get (vals, 0) * norm * int_pos);
    }
    else
    {
      _nc_data_cluster_wl_factor_eval_nodes_range (self, workspace, gal_i, z_nodes, 0, 1, vals, TRUE);

      if (gsl_finite (ncm_vector_get (vals, 0)) && (norm * int_pos > 0.0))
      {
        m2lnP_gal_i = -2.0 * (log (norm * int_pos) + ncm_vector_get (vals, 0));
      }
      else
      {
#pragma omp atomic
        self->low_prob_count++;
      }
    }
  }
  else
  {
    gboolean converged;
    gdouble s, relerr, num;
    guint n_eval = 0;

    num = _nc_data_cluster_wl_factor_cheb_levels (self, mset, workspace, gal_i, w, norms[2], z_nodes, vals, FALSE, &s, &converged, &relerr, &n_eval);

    /* The shape likelihood underflows at every node: the same levels on ln F, rescaled */
    if (!((mass > 0.0) && (norm * num * int_pos / mass > 0.0)))
      num = _nc_data_cluster_wl_factor_cheb_levels (self, mset, workspace, gal_i, w, norms[2], z_nodes, vals, TRUE, &s, &converged, &relerr, &n_eval);

    if (!converged)
    {
#pragma omp critical (ncwlf_cnt)
      {
        self->cheb_unconverged++;
        self->cheb_worst_relerr = MAX (self->cheb_worst_relerr, relerr);
      }
    }

    {
      const gboolean levels_ok = (mass > 0.0) && gsl_finite (s) && (norm * num * int_pos / mass > 0.0);

      if (levels_ok && converged)
      {
        m2lnP_gal_i = -2.0 * (log (norm * num * int_pos / mass) + s);
      }
      else
      {
        /*
         * Unconverged levels, or no positive value: the positive weights on the nodes of
         * level 7, or, when the levels stopped below level 7, the adaptive cubature
         */
        gdouble m2lnP_fb = GSL_POSINF;

        if (n_eval == NC_DATA_CLUSTER_WL_CHEB_N_NODES)
        {
          const gdouble *f      = ncm_vector_data (vals);
          const gdouble num_pos = f[0] * norms[2] + _nc_data_cluster_wl_factor_cheb_positive_bg (self, gal, z_nodes, f, norms[1]);

          if ((mass > 0.0) && gsl_finite (s) && (norm * num_pos * int_pos / mass > 0.0))
            m2lnP_fb = -2.0 * (log (norm * num_pos * int_pos / mass) + s);
        }

        if (!gsl_finite (m2lnP_fb))
        {
#pragma omp critical (ncwlf_cub)
          m2lnP_fb = _nc_data_cluster_wl_factor_cheb_fallback (self, mset, gal);
        }

#pragma omp atomic
        self->cheb_fallback++;

        if (gsl_finite (m2lnP_fb))
        {
          m2lnP_gal_i = m2lnP_fb;
        }
        else if (levels_ok)
        {
          m2lnP_gal_i = -2.0 * (log (norm * num * int_pos / mass) + s);
        }
        else
        {
#pragma omp atomic
          self->low_prob_count++;
        }
      }
    }
  }

  *behind = (n_total > 0);

  return m2lnP_gal_i;
}

static gdouble
_nc_data_cluster_wl_factor_eval_m2lnP_cheb (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcmVector *m2lnP_gal)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  NcmData *data                             = NCM_DATA (dcwlf);
  const gboolean use_bootstrap              = ncm_data_bootstrap_enabled (data);
  NcmBootstrap *bstrap                      = use_bootstrap ? ncm_data_peek_bootstrap (data) : NULL;
  const guint n_iter                        = use_bootstrap ? ncm_bootstrap_get_bsize (bstrap) : self->galaxies->len;
  /* A bootstrap may repeat a galaxy, which two threads must not evaluate at once */
  const gboolean parallel = !use_bootstrap;
  gdouble *m2_buf         = g_new (gdouble, MAX (n_iter, 1));
  NcmVector *vals         = ncm_vector_new (NC_DATA_CLUSTER_WL_CHEB_N_NODES + 1);
  gpointer workspace      = nc_galaxy_shape_factor_workspace_get (self->shape_factor);
  gdouble result          = 0.0;
  guint i;

  self->low_prob_count    = 0;
  self->cheb_unconverged  = 0;
  self->cheb_worst_relerr = 0.0;
  self->cheb_fallback     = 0;

  if (m2lnP_gal != NULL)
    g_assert_cmpuint (ncm_vector_len (m2lnP_gal), ==, self->len);

  self->cub_arg->cosmo = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));

  /*
   * Serially up to the first galaxy with nodes behind the lens, which makes the lazy first
   * calls of the factors (as in nc_data_cluster_wl_factor_data_prepare()), then in
   * parallel, unless already inside a parallel region (the threads of a sampler). Each
   * galaxy's value goes to m2_buf and the sum is taken in index order below, so the result
   * does not depend on the threads.
   */
  for (i = 0; i < n_iter; i++)
  {
    const guint gal_i = use_bootstrap ? ncm_bootstrap_get (bstrap, i) : i;
    gboolean behind;

    m2_buf[i] = _nc_data_cluster_wl_factor_eval_m2lnP_cheb_gal (self, mset, workspace, vals, gal_i, &behind);

    if (parallel && behind)
    {
      i++;
      break;
    }
  }

  if (i < n_iter)
  {
    const gint first = (gint) i;
    const gint last  = (gint) n_iter;

#ifdef _OPENMP
    #pragma omp parallel if (!omp_in_parallel ())
#endif /* _OPENMP */
    {
      NcmVector *vals_t    = ncm_vector_new (NC_DATA_CLUSTER_WL_CHEB_N_NODES + 1);
      gpointer workspace_t = nc_galaxy_shape_factor_workspace_get (self->shape_factor);
      gint k;

#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 8)
#endif /* _OPENMP */

      for (k = first; k < last; k++)
      {
        gboolean behind;

        m2_buf[k] = _nc_data_cluster_wl_factor_eval_m2lnP_cheb_gal (self, mset, workspace_t, vals_t, (guint) k, &behind);
      }

      nc_galaxy_shape_factor_workspace_return (self->shape_factor, workspace_t);
      ncm_vector_free (vals_t);
    }
  }

  nc_galaxy_shape_factor_workspace_return (self->shape_factor, workspace);
  ncm_vector_free (vals);

  /* serial, in index order: the same sum as the serial loop */
  for (i = 0; i < n_iter; i++)
  {
    const guint gal_i         = use_bootstrap ? ncm_bootstrap_get (bstrap, i) : i;
    const gdouble m2lnP_gal_i = m2_buf[i];

    if (!gsl_finite (m2lnP_gal_i))
    {
      g_warning ("_nc_data_cluster_wl_factor_eval_m2lnP_cheb: galaxy %u has undefined likelihood [%g]. Skipping it.", gal_i, m2lnP_gal_i);

      if (m2lnP_gal != NULL)
        ncm_vector_set (m2lnP_gal, gal_i, GSL_NAN);

      continue;
    }

    if (m2lnP_gal != NULL)
      ncm_vector_set (m2lnP_gal, gal_i, m2lnP_gal_i);

    result += m2lnP_gal_i;
  }

  g_free (m2_buf);
  self->cub_arg->cosmo = NULL;

  return result;
}

/* One panel of the CUBATURE integral over [zmin, zmax], as -2lnP. */
static gdouble
_nc_data_cluster_wl_factor_cubature_integrate (NcDataClusterWLFactorPrivate * const self, gdouble zmin, gdouble zmax)
{
  gdouble P_gal;

  ncm_vector_fast_set (self->cub_zpi, 0, zmin);
  ncm_vector_fast_set (self->cub_zpf, 0, zmax);

  ncm_integral_nd_eval (self->cub_intnd, self->cub_zpi, self->cub_zpf, self->cub_res, self->cub_err);

  P_gal = ncm_vector_fast_get (self->cub_res, 0);

  if (P_gal > 0.0)
    return -2.0 * log (P_gal);

  self->low_prob_count++;

  return NC_GALAXY_LOW_PROB;
}

static gdouble
_nc_data_cluster_wl_factor_eval_m2lnP_cubature (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcmVector *m2lnP_gal)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  NcmData *data                             = NCM_DATA (dcwlf);
  const gboolean use_bootstrap              = ncm_data_bootstrap_enabled (data);
  NcmBootstrap *bstrap                      = use_bootstrap ? ncm_data_peek_bootstrap (data) : NULL;
  const guint n_iter                        = use_bootstrap ? ncm_bootstrap_get_bsize (bstrap) : self->galaxies->len;
  gdouble result                            = 0.0;
  guint gal_i, i;

  self->low_prob_count = 0;
  self->cub_arg->cosmo = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));

  if (m2lnP_gal != NULL)
    g_assert_cmpuint (ncm_vector_len (m2lnP_gal), ==, self->len);

  for (i = 0; i < n_iter; i++)
  {
    gal_i = use_bootstrap ? ncm_bootstrap_get (bstrap, i) : i;

    NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, gal_i);
    gdouble zpi, zpf, m2lnP_gal_i;

    self->cub_arg->gal = gal;

    nc_galaxy_redshift_factor_get_integ_lim (self->redshift_factor, mset, gal->z_data, &zpi, &zpf);

    /* Split at z_cl when it falls strictly inside the support, exactly like
     * the LNINT path above. */
    if ((self->z_cl > zpi) && (self->z_cl < zpf))
    {
      const gdouble m2_lo = _nc_data_cluster_wl_factor_cubature_integrate (self, zpi, self->z_cl);
      const gdouble m2_hi = _nc_data_cluster_wl_factor_cubature_integrate (self, self->z_cl, zpf);

      m2lnP_gal_i = _nc_data_cluster_wl_factor_integ_combine (m2_lo, m2_hi);
    }
    else
    {
      m2lnP_gal_i = _nc_data_cluster_wl_factor_cubature_integrate (self, zpi, zpf);
    }

    if (!gsl_finite (m2lnP_gal_i))
    {
      g_warning ("_nc_data_cluster_wl_factor_eval_m2lnP_cubature: galaxy %d has undefined likelihood [%g]. Skipping it.", gal_i, m2lnP_gal_i);

      if (m2lnP_gal != NULL)
        ncm_vector_set (m2lnP_gal, gal_i, GSL_NAN);

      continue;
    }

    if (m2lnP_gal != NULL)
      ncm_vector_set (m2lnP_gal, gal_i, m2lnP_gal_i);

    result += m2lnP_gal_i;
  }

  self->cub_arg->cosmo = NULL;

  return result;
}

/* Dispatch: decided once per call, not per galaxy -- mirrors the steps[]
 * "specialize and choose once" convention above. */
static gdouble
_nc_data_cluster_wl_factor_eval_m2lnP (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcmVector *m2lnP_gal)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  switch (self->integ_method)
  {
    case NC_DATA_CLUSTER_WL_INTEG_METHOD_LNINT:
      return _nc_data_cluster_wl_factor_eval_m2lnP_lnint (dcwlf, mset, m2lnP_gal);

    case NC_DATA_CLUSTER_WL_INTEG_METHOD_CUBATURE:
      return _nc_data_cluster_wl_factor_eval_m2lnP_cubature (dcwlf, mset, m2lnP_gal);

    case NC_DATA_CLUSTER_WL_INTEG_METHOD_CHEB_WEIGHTS:
      return _nc_data_cluster_wl_factor_eval_m2lnP_cheb (dcwlf, mset, m2lnP_gal);

    default: /* LCOV_EXCL_LINE */
      g_assert_not_reached (); /* LCOV_EXCL_LINE */

      return 0.0; /* LCOV_EXCL_LINE */
  }
}

static void
_nc_data_cluster_wl_factor_m2lnL_val (NcmData *data, NcmMSet *mset, gdouble *m2lnL)
{
  NcDataClusterWLFactor *dcwlf = NC_DATA_CLUSTER_WL_FACTOR (data);

  m2lnL[0] = _nc_data_cluster_wl_factor_eval_m2lnP (dcwlf, mset, NULL);
}

static void
_nc_data_cluster_wl_factor_resample (NcmData *data, NcmMSet *mset, NcmRNG *rng)
{
  NcDataClusterWLFactor *dcwlf              = NC_DATA_CLUSTER_WL_FACTOR (data);
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  NcHICosmo *cosmo                          = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));
  NcHaloPosition *hp                        = NC_HALO_POSITION (ncm_mset_peek (mset, nc_halo_position_id ()));
  NcHaloDensityProfile *dp                  = NC_HALO_DENSITY_PROFILE (ncm_mset_peek (mset, nc_halo_density_profile_id ()));
  guint gal_i;

  /* @obs is shared with the other duplicates: this realization goes to a catalog of its own */
  if (self->shared_duplicate && (self->galaxies->len > 0))
  {
    _obs_make_private (self);
    self->shared_duplicate = FALSE;
  }

  for (gal_i = 0; gal_i < self->galaxies->len; gal_i++)
  {
    NcDataClusterWLFactorGalaxy *gal     = _galaxy_at (self, gal_i);
    NcGalaxyShapeFactorData *s_data      = gal->s_data;
    NcGalaxyPositionFactorData *pos_data = gal->pos_data;
    NcGalaxyRedshiftFactorData *z_data   = gal->z_data;

    if (self->resample_flag & NC_DATA_CLUSTER_WL_RESAMPLE_FLAG_REDSHIFT)
      nc_galaxy_redshift_factor_gen (self->redshift_factor, mset, z_data, rng);

    if (self->resample_flag & NC_DATA_CLUSTER_WL_RESAMPLE_FLAG_POSITION)
    {
      /* Rejection sampling of the position inside [r_min, r_max]. The cap fails a support
       * that overlaps the window with acceptance 1e-4 with probability e^-100; reaching it
       * means the generator's support misses the window. */
      const guint max_attempts = 1000000;
      gdouble radius_lo        = GSL_POSINF;
      gdouble radius_hi        = GSL_NEGINF;
      gdouble radius;
      guint attempt = 0;

      do {
        if (attempt == max_attempts)
          g_error ("_nc_data_cluster_wl_factor_resample: galaxy %u: no position with projected radius in "
                   "[% 22.15g, % 22.15g] after %u draws, which ranged over [% 22.15g, % 22.15g].",
                   gal_i, self->r_min, self->r_max, max_attempts, radius_lo, radius_hi);

        nc_galaxy_position_factor_gen (self->position_factor, mset, pos_data, rng);
        radius    = nc_halo_position_projected_radius_from_ra_dec (hp, cosmo, pos_data->ra, pos_data->dec);
        radius_lo = GSL_MIN (radius_lo, radius);
        radius_hi = GSL_MAX (radius_hi, radius);
        attempt++;
      } while ((radius < self->r_min) || (radius > self->r_max));
    }

    {
      NcGalaxyHaloWLData *h_data = _galaxy_at (self, gal_i)->h_data;
      const gboolean lensed      = z_data->z > self->z_cl;
      gdouble g_1                = s_data->c1;
      gdouble g_2                = s_data->c2;
      gdouble rot_re, rot_im;

      nc_galaxy_halo_wl_update_data_radius (self->halo_wl, h_data, pos_data);
      _nc_data_cluster_wl_factor_rotation (s_data, h_data, &rot_re, &rot_im);

      if (lensed)
      {
        NcWLClusterLens *lens = nc_galaxy_halo_wl_peek_lens (self->halo_wl);
        gdouble sigma, mean_sigma;

        nc_galaxy_halo_wl_update_data_profile (self->halo_wl, dp, h_data);
        nc_galaxy_halo_wl_data_get_sigma (h_data, &sigma, &mean_sigma);

        {
          const gdouble gt       = nc_wl_cluster_lens_reduced_shear_at (lens, cosmo, sigma, mean_sigma, z_data->z);
          const complex double g = (1.0 + s_data->m) * gt * (rot_re + I * rot_im) + (s_data->c1 + I * s_data->c2);

          g_1 = creal (g);
          g_2 = cimag (g);
        }
      }

      nc_galaxy_shape_factor_gen_shear (self->shape_factor, mset, s_data, lensed, g_1, g_2, rot_re, rot_im, rng);
    }
    _galaxy_write_row (gal, self->obs, _nc_data_cluster_wl_factor_row (self, gal_i));
  }

  /* ncm_data_resample() calls prepare() *before* this function runs, using whatever
   * per-galaxy data was current at that point. This loop overwrote every galaxy's raw
   * data in place but touches none of the NcmModel-side hashes the change flags of
   * prepare() are keyed on, so every cache built from the pre-resample data, the
   * redshift grid included, would stay stale. Marking obs as changed makes the next
   * prepare() redo everything from the new rows, as after set_obs(). */
  self->obs_changed = TRUE;
}

static guint
_nc_data_cluster_wl_factor_get_len (NcmData *data)
{
  NcDataClusterWLFactor *dcwlf              = NC_DATA_CLUSTER_WL_FACTOR (data);
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return _nc_data_cluster_wl_factor_n_rows (self);
}

static void
_nc_data_cluster_wl_factor_notify_shared_duplicate (NcmData *data)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (NC_DATA_CLUSTER_WL_FACTOR (data));

  self->shared_duplicate = TRUE;
}

static void
_nc_data_cluster_wl_factor_register_shared (NcmData *data, NcmSerialize *ser)
{
  NcDataClusterWLFactor *dcwlf              = NC_DATA_CLUSTER_WL_FACTOR (data);
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  /* Registers @obs so that the duplicates share it read-only; a duplicate notified by
   * ncm_data_notify_shared_duplicate() writes its realization to a catalog of its own
   * (see _obs_make_private()), while this dataset resamples @obs in place. */
  if (self->obs != NULL)
  {
    gchar *name = g_strdup_printf ("dcwlfObs%p", (void *) dcwlf);

    ncm_serialize_set (ser, self->obs, name, FALSE);
    g_free (name);
  }

  /* Registers the tables of an #NcGalaxyShapeFactorMomentsTilt shape factor
   * as shared, as @obs is above, so that every worker's clone references
   * the built tables instead of serializing and rebuilding them (see
   * nc_galaxy_shape_factor_moments_tilt_register_shared()). The tables are
   * read-only, one Chebyshev table per distinct (population, shape
   * dispersion, panel count), and do not depend on the model parameters an
   * ESMCMC/MC worker samples. The other #NcGalaxyShapeFactor implementations
   * have no such cache and are deep-copied per clone. */
  if (NC_IS_GALAXY_SHAPE_FACTOR_MOMENTS_TILT (self->shape_factor))
    nc_galaxy_shape_factor_moments_tilt_register_shared (NC_GALAXY_SHAPE_FACTOR_MOMENTS_TILT (self->shape_factor), ser);
}

static void
nc_data_cluster_wl_factor_class_init (NcDataClusterWLFactorClass *klass)
{
  GObjectClass *object_class = G_OBJECT_CLASS (klass);
  NcmDataClass *data_class   = NCM_DATA_CLASS (klass);

  object_class->set_property = &_nc_data_cluster_wl_factor_set_property;
  object_class->get_property = &_nc_data_cluster_wl_factor_get_property;
  object_class->dispose      = &_nc_data_cluster_wl_factor_dispose;
  object_class->finalize     = &_nc_data_cluster_wl_factor_finalize;
  object_class->constructed  = &_nc_data_cluster_wl_factor_constructed;

  /**
   * NcDataClusterWLFactor:obs:
   *
   * Galaxy weak lensing observables.
   */
  g_object_class_install_property (object_class,
                                   PROP_OBS,
                                   g_param_spec_object ("obs",
                                                        NULL,
                                                        "Galaxy weak lensing observables",
                                                        NC_TYPE_GALAXY_WL_OBS,
                                                        G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:position-factor:
   *
   * The #NcGalaxyPositionFactor calculator, held and shared across
   * likelihoods -- construct-only, since this class tracks its identity as
   * fixed for the lifetime of the instance (see the class documentation).
   */
  g_object_class_install_property (object_class,
                                   PROP_POSITION_FACTOR,
                                   g_param_spec_object ("position-factor",
                                                        NULL,
                                                        "Galaxy position factor calculator",
                                                        NC_TYPE_GALAXY_POSITION_FACTOR,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:redshift-factor:
   *
   * The #NcGalaxyRedshiftFactor calculator, held and shared across
   * likelihoods -- construct-only (see :position-factor).
   */
  g_object_class_install_property (object_class,
                                   PROP_REDSHIFT_FACTOR,
                                   g_param_spec_object ("redshift-factor",
                                                        NULL,
                                                        "Galaxy redshift factor calculator",
                                                        NC_TYPE_GALAXY_REDSHIFT_FACTOR,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:shape-factor:
   *
   * The #NcGalaxyShapeFactor calculator, held and shared across
   * likelihoods -- construct-only (see :position-factor).
   */
  g_object_class_install_property (object_class,
                                   PROP_SHAPE_FACTOR,
                                   g_param_spec_object ("shape-factor",
                                                        NULL,
                                                        "Galaxy shape factor calculator",
                                                        NC_TYPE_GALAXY_SHAPE_FACTOR,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT_ONLY | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:r-min:
   *
   * Minimum radius of the weak lensing observables, enforced only in
   * resample()'s position rejection-sampling loop -- there is no fit-time
   * weighting.
   */
  g_object_class_install_property (object_class,
                                   PROP_R_MIN,
                                   g_param_spec_double ("r-min",
                                                        NULL,
                                                        "Minimum radius of the weak lensing observables",
                                                        0.0, G_MAXDOUBLE, 0.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:r-max:
   *
   * Maximum radius of the weak lensing observables (see :r-min).
   */
  g_object_class_install_property (object_class,
                                   PROP_R_MAX,
                                   g_param_spec_double ("r-max",
                                                        NULL,
                                                        "Maximum radius of the weak lensing observables",
                                                        0.0, G_MAXDOUBLE, 5.0,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:prec:
   *
   * Relative tolerance for the z-integral.
   */
  g_object_class_install_property (object_class,
                                   PROP_PREC,
                                   g_param_spec_double ("prec",
                                                        NULL,
                                                        "Precision for the z-integral",
                                                        0.0, 1.0, 1.0e-6,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:len:
   *
   * Number of galaxies in the catalog.
   */
  g_object_class_install_property (object_class,
                                   PROP_LEN,
                                   g_param_spec_uint ("len",
                                                      NULL,
                                                      "Number of galaxies",
                                                      0, G_MAXUINT, 0,
                                                      G_PARAM_READABLE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:resample-flag:
   *
   * Flags selecting which per-galaxy quantities resample() regenerates.
   */
  g_object_class_install_property (object_class,
                                   PROP_RESAMPLE_FLAG,
                                   g_param_spec_flags ("resample-flag",
                                                       NULL,
                                                       "Resample flag",
                                                       NC_TYPE_DATA_CLUSTER_WL_RESAMPLE_FLAG,
                                                       NC_DATA_CLUSTER_WL_RESAMPLE_FLAG_ALL,
                                                       G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:integ-method:
   *
   * Integration method for the redshift integral: `CHEB_WEIGHTS` (the default), `LNINT` or
   * `CUBATURE`.
   */
  g_object_class_install_property (object_class,
                                   PROP_INTEG_METHOD,
                                   g_param_spec_enum ("integ-method",
                                                      NULL,
                                                      "Integration method for the redshift integral",
                                                      NC_TYPE_DATA_CLUSTER_WL_INTEG_METHOD,
                                                      NC_DATA_CLUSTER_WL_INTEG_METHOD_CHEB_WEIGHTS,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:cheb-tol:
   *
   * The tolerance of the nested Chebyshev-Lobatto levels under `CHEB_WEIGHTS` (ignored
   * otherwise): a galaxy stops at the first level whose background integral differs from the
   * one of the level before by at most this value times the numerator of its marginal.
   */
  g_object_class_install_property (object_class,
                                   PROP_CHEB_TOL,
                                   g_param_spec_double ("cheb-tol",
                                                        NULL,
                                                        "Tolerance of the nested Chebyshev levels (CHEB_WEIGHTS only)",
                                                        GSL_DBL_EPSILON, 1.0, 1.0e-8,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:cheb-level-min:
   *
   * The level whose 2^L + 1 nodes `CHEB_WEIGHTS` evaluates in its first call to the shape
   * factor (ignored otherwise), from 2 to 7. The levels above it are evaluated one call each,
   * adaptively. A shape factor whose nodes each cost the same, interpolants or one integral
   * per node, runs fastest from 2, the default. With the line table of
   * #NcGalaxyShapeFactorSpectral:line-abstol a call costs about the same whatever its number
   * of nodes, as long as it has enough of them to build the table: 5 (33 nodes) is then about
   * three times faster than 2, and 7 slightly slower than 5.
   */
  g_object_class_install_property (object_class,
                                   PROP_CHEB_LEVEL_MIN,
                                   g_param_spec_uint ("cheb-level-min",
                                                      NULL,
                                                      "First level of the nested Chebyshev levels (CHEB_WEIGHTS only)",
                                                      2, 7, 2,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:mask:
   *
   * Whether the likelihood uses each row of #NcDataClusterWLFactor:obs, as an
   * array of booleans ("ab") with one entry per row, or %NULL for every row
   * (see nc_data_cluster_wl_factor_set_mask()).
   *
   */
  g_object_class_install_property (object_class,
                                   PROP_MASK,
                                   g_param_spec_variant ("mask",
                                                         NULL,
                                                         "Whether the likelihood uses each row of the catalog",
                                                         G_VARIANT_TYPE ("ab"), NULL,
                                                         G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:outer-mode:
   *
   * Which outer interpolants nc_data_cluster_wl_factor_write_shape_interp() and
   * nc_data_cluster_wl_factor_write_shape_interp_file() build after the interpolants of a
   * #NcGalaxyShapeFactorSpectral: none (%NC_DATA_CLUSTER_WL_OUTER_MODE_NONE), or, with
   * %NC_DATA_CLUSTER_WL_OUTER_MODE_BOX, for every galaxy whose shear can leave its
   * interpolant inside the box of #NcDataClusterWLFactor:outer-box, up to the largest
   * $t = \min(|g|, 1/|g|)$ it reaches there, at most #NcDataClusterWLFactor:outer-t-max.
   */
  g_object_class_install_property (object_class,
                                   PROP_OUTER_MODE,
                                   g_param_spec_enum ("outer-mode",
                                                      NULL,
                                                      "Outer interpolants built by the interpolant writers",
                                                      NC_TYPE_DATA_CLUSTER_WL_OUTER_MODE,
                                                      NC_DATA_CLUSTER_WL_OUTER_MODE_NONE,
                                                      G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:outer-t-max:
   *
   * The largest $t = \min(|g|, 1/|g|)$ an outer interpolant built by the writers may cover,
   * as @t_max of nc_data_cluster_wl_factor_build_shape_interp_outer(). The cost of an outer
   * interpolant grows as $t$ approaches 1.
   */
  g_object_class_install_property (object_class,
                                   PROP_OUTER_T_MAX,
                                   g_param_spec_double ("outer-t-max",
                                                        NULL,
                                                        "Largest folded shear of the outer interpolants of the writers",
                                                        0.0, 1.0, 0.99,
                                                        G_PARAM_READWRITE | G_PARAM_CONSTRUCT | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  /**
   * NcDataClusterWLFactor:outer-box:
   *
   * The box of the halo parameters over which #NcDataClusterWLFactor:outer-mode
   * %NC_DATA_CLUSTER_WL_OUTER_MODE_BOX builds the outer interpolants: for each parameter
   * name, its lower and upper limits, $-\infty$ or $+\infty$ for none. It is set with
   * nc_data_cluster_wl_factor_outer_box_set_desc(); see there for its meaning.
   */
  g_object_class_install_property (object_class,
                                   PROP_OUTER_BOX,
                                   g_param_spec_variant ("outer-box",
                                                         NULL,
                                                         "Box of the halo parameters of the outer interpolants",
                                                         G_VARIANT_TYPE ("a{s(dd)}"), NULL,
                                                         G_PARAM_READWRITE | G_PARAM_STATIC_NAME | G_PARAM_STATIC_BLURB));

  data_class->bootstrap               = TRUE;
  data_class->resample                = &_nc_data_cluster_wl_factor_resample;
  data_class->m2lnL_val               = &_nc_data_cluster_wl_factor_m2lnL_val;
  data_class->get_length              = &_nc_data_cluster_wl_factor_get_len;
  data_class->prepare                 = &_nc_data_cluster_wl_factor_prepare;
  data_class->register_shared         = &_nc_data_cluster_wl_factor_register_shared;
  data_class->notify_shared_duplicate = &_nc_data_cluster_wl_factor_notify_shared_duplicate;
}

/**
 * nc_data_cluster_wl_factor_new:
 * @position_factor: a #NcGalaxyPositionFactor
 * @redshift_factor: a #NcGalaxyRedshiftFactor
 * @shape_factor: a #NcGalaxyShapeFactor
 *
 * Creates a new #NcDataClusterWLFactor holding @position_factor,
 * @redshift_factor and @shape_factor (construct-only: these three
 * cannot be replaced after construction).
 *
 * Returns: (transfer full): a new #NcDataClusterWLFactor.
 */
NcDataClusterWLFactor *
nc_data_cluster_wl_factor_new (NcGalaxyPositionFactor *position_factor, NcGalaxyRedshiftFactor *redshift_factor, NcGalaxyShapeFactor *shape_factor)
{
  return g_object_new (NC_TYPE_DATA_CLUSTER_WL_FACTOR,
                       "position-factor", position_factor,
                       "redshift-factor", redshift_factor,
                       "shape-factor", shape_factor,
                       NULL);
}

/**
 * nc_data_cluster_wl_factor_ref:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Increases the reference count of @dcwlf by one.
 *
 * Returns: (transfer full): @dcwlf.
 */
NcDataClusterWLFactor *
nc_data_cluster_wl_factor_ref (NcDataClusterWLFactor *dcwlf)
{
  return g_object_ref (dcwlf);
}

/**
 * nc_data_cluster_wl_factor_free:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Decreases the reference count of @dcwlf by one.
 */
void
nc_data_cluster_wl_factor_free (NcDataClusterWLFactor *dcwlf)
{
  g_object_unref (dcwlf);
}

/**
 * nc_data_cluster_wl_factor_clear:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Decreases the reference count of *@dcwlf by one, and sets the pointer
 * *@dcwlf to NULL.
 */
void
nc_data_cluster_wl_factor_clear (NcDataClusterWLFactor **dcwlf)
{
  g_clear_object (dcwlf);
}

/* Builds NcmData's :desc from current config + each Factor's own get_desc();
 * refreshed by every setter below. */
static gchar *
_nc_data_cluster_wl_factor_build_desc (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  const GEnumValue *integ_val               = ncm_cfg_enum_get_value (NC_TYPE_DATA_CLUSTER_WL_INTEG_METHOD, self->integ_method);
  gchar *pos_desc                           = nc_galaxy_position_factor_get_desc (self->position_factor);
  gchar *z_desc                             = nc_galaxy_redshift_factor_get_desc (self->redshift_factor);
  gchar *shape_desc                         = nc_galaxy_shape_factor_get_desc (self->shape_factor);
  GString *str                              = g_string_new (NULL);

  g_string_append_printf (str,
                          "NcDataClusterWLFactor: %u galaxies, r in [%.4g, %.4g] Mpc, prec=%.2g. "
                          "position: %s. redshift: %s. shape: %s. integ_method=%s",
                          self->len, self->r_min, self->r_max, self->prec,
                          pos_desc, z_desc, shape_desc, integ_val->value_nick);

  if (self->integ_method == NC_DATA_CLUSTER_WL_INTEG_METHOD_CHEB_WEIGHTS)
    g_string_append_printf (str, " (cheb_tol=%.2g, cheb_level_min=%u)", self->cheb_tol, self->cheb_level_min);

  g_free (pos_desc);
  g_free (z_desc);
  g_free (shape_desc);

  return g_string_free (str, FALSE);
}

/**
 * nc_data_cluster_wl_factor_set_prec:
 * @dcwlf: a #NcDataClusterWLFactor
 * @prec: relative tolerance for the z-integral
 *
 * Sets the relative tolerance for the z-integral.
 */
void
nc_data_cluster_wl_factor_set_prec (NcDataClusterWLFactor *dcwlf, gdouble prec)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  self->prec = prec;
  ncm_data_take_desc (NCM_DATA (dcwlf), _nc_data_cluster_wl_factor_build_desc (dcwlf));
}

/**
 * nc_data_cluster_wl_factor_set_obs:
 * @dcwlf: a #NcDataClusterWLFactor
 * @obs: a #NcGalaxyWLObs
 *
 * Sets the observables catalog @obs, triggering a structural rebuild of the
 * per-galaxy data cache on the next prepare() call.
 *
 * ncm_data_resample() writes the realization into @obs, except in a duplicate notified by
 * ncm_data_notify_shared_duplicate(), as the clones #NcmFitMC makes of a dataset: then this
 * dataset first switches to a shallow copy of @obs with its own storage for the columns a
 * resample writes (ncm_catalog_shallow_dup()), and nc_data_cluster_wl_factor_peek_obs()
 * returns that copy.
 */
void
nc_data_cluster_wl_factor_set_obs (NcDataClusterWLFactor *dcwlf, NcGalaxyWLObs *obs)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  nc_galaxy_wl_obs_clear (&self->obs);
  self->obs         = nc_galaxy_wl_obs_ref (obs);
  self->len         = _nc_data_cluster_wl_factor_n_rows (self);
  self->obs_changed = TRUE;

  ncm_data_set_init (NCM_DATA (dcwlf), TRUE);
  ncm_data_take_desc (NCM_DATA (dcwlf), _nc_data_cluster_wl_factor_build_desc (dcwlf));
}

/**
 * nc_data_cluster_wl_factor_set_cut:
 * @dcwlf: a #NcDataClusterWLFactor
 * @r_min: minimum projected radius
 * @r_max: maximum projected radius
 *
 * Sets the radial cut enforced by resample()'s position rejection-sampling
 * loop (see the class documentation: there is no fit-time weighting).
 */
void
nc_data_cluster_wl_factor_set_cut (NcDataClusterWLFactor *dcwlf, const gdouble r_min, const gdouble r_max)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  g_assert_cmpfloat (r_min, <, r_max);

  self->r_min = r_min;
  self->r_max = r_max;
  ncm_data_take_desc (NCM_DATA (dcwlf), _nc_data_cluster_wl_factor_build_desc (dcwlf));
}

/**
 * nc_data_cluster_wl_factor_peek_obs:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Returns: (transfer none): the observables catalog.
 */
NcGalaxyWLObs *
nc_data_cluster_wl_factor_peek_obs (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->obs;
}

/**
 * nc_data_cluster_wl_factor_set_mask:
 * @dcwlf: a #NcDataClusterWLFactor
 * @keep: (element-type gboolean) (nullable): whether the likelihood uses each row of the catalog
 *
 * Restricts the likelihood to the rows of the catalog (#NcDataClusterWLFactor:obs)
 * whose entry of @keep is %TRUE: only those galaxies are loaded, evaluated,
 * bootstrapped and resampled, in the order of their rows. The other rows are
 * kept in the catalog, untouched, so that one catalog and the caches of its rows
 * serve several selections. %NULL uses every row.
 *
 * @keep is copied. It has one entry per row of the catalog, checked when the
 * catalog is loaded, at the next prepare; it must keep at least one row, so an
 * empty array aborts. Setting the
 * mask, like setting the catalog, makes the next prepare rebuild every galaxy.
 *
 * The likelihood of a mask equals, bit for bit, that of the catalog made of
 * its rows alone.
 */
void
nc_data_cluster_wl_factor_set_mask (NcDataClusterWLFactor *dcwlf, GArray *keep)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  guint i;

  g_clear_pointer (&self->keep, g_array_unref);
  g_clear_pointer (&self->mask, g_array_unref);

  if (keep != NULL)
  {
    const guint n_rows = keep->len;

    self->keep = g_array_sized_new (FALSE, FALSE, sizeof (gboolean), n_rows);
    self->mask = g_array_new (FALSE, FALSE, sizeof (guint));

    for (i = 0; i < n_rows; i++)
    {
      const gboolean keep_i = (g_array_index (keep, gboolean, i) != FALSE);

      g_array_append_val (self->keep, keep_i);

      if (keep_i)
        g_array_append_val (self->mask, i);
    }

    if (self->mask->len == 0)
      g_error ("nc_data_cluster_wl_factor_set_mask: the mask keeps none of the %u rows.", n_rows);
  }

  self->len = _nc_data_cluster_wl_factor_n_rows (self);

  /* As set_obs(): every galaxy is rebuilt */
  self->obs_changed = TRUE;

  if (self->obs != NULL)
  {
    ncm_data_set_init (NCM_DATA (dcwlf), TRUE);
    ncm_data_take_desc (NCM_DATA (dcwlf), _nc_data_cluster_wl_factor_build_desc (dcwlf));
  }
}

/**
 * nc_data_cluster_wl_factor_get_mask:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Gets whether the likelihood uses each row of the catalog
 * (nc_data_cluster_wl_factor_set_mask()).
 *
 * Without a mask the C function returns %NULL; the language bindings return an
 * empty list.
 *
 * Returns: (transfer full) (element-type gboolean) (nullable): a copy of the mask, one entry per row, or %NULL for every row
 */
GArray *
nc_data_cluster_wl_factor_get_mask (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  GArray *keep;

  if (self->keep == NULL)
    return NULL;

  keep = g_array_sized_new (FALSE, FALSE, sizeof (gboolean), self->keep->len);
  g_array_append_vals (keep, self->keep->data, self->keep->len);

  return keep;
}

/**
 * nc_data_cluster_wl_factor_set_resample_flag:
 * @dcwlf: a #NcDataClusterWLFactor
 * @resample_flag: a #NcDataClusterWLResampleFlag
 *
 * Sets which per-galaxy quantities resample() regenerates.
 */
void
nc_data_cluster_wl_factor_set_resample_flag (NcDataClusterWLFactor *dcwlf, NcDataClusterWLResampleFlag resample_flag)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  if (resample_flag & ~NC_DATA_CLUSTER_WL_RESAMPLE_FLAG_ALL)
    g_error ("nc_data_cluster_wl_factor_set_resample_flag: unknown resample flag %d.", resample_flag);

  self->resample_flag = resample_flag;
}

/**
 * nc_data_cluster_wl_factor_get_resample_flag:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Returns: the #NcDataClusterWLResampleFlag.
 */
NcDataClusterWLResampleFlag
nc_data_cluster_wl_factor_get_resample_flag (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->resample_flag;
}

/**
 * nc_data_cluster_wl_factor_set_integ_method:
 * @dcwlf: a #NcDataClusterWLFactor
 * @integ_method: a #NcDataClusterWLIntegMethod
 *
 * Sets the redshift-integral method.
 */
void
nc_data_cluster_wl_factor_set_integ_method (NcDataClusterWLFactor *dcwlf, NcDataClusterWLIntegMethod integ_method)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  /* The node caches of the galaxies are kept only under CHEB_WEIGHTS: a change of method
   * takes the grid again, with them */
  if (integ_method != self->integ_method)
    _cheb_grid_clear (self);

  self->integ_method = integ_method;
  ncm_data_take_desc (NCM_DATA (dcwlf), _nc_data_cluster_wl_factor_build_desc (dcwlf));
}

/**
 * nc_data_cluster_wl_factor_get_integ_method:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Returns: the #NcDataClusterWLIntegMethod.
 */
NcDataClusterWLIntegMethod
nc_data_cluster_wl_factor_get_integ_method (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->integ_method;
}

/**
 * nc_data_cluster_wl_factor_get_low_prob_count:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Number of galaxies whose marginal probability evaluated non-positive during
 * the most recent likelihood evaluation, and for which the flat
 * NC_GALAXY_LOW_PROB fallback was therefore substituted in place of
 * -2ln(P_gal).
 *
 * Under CHEB_WEIGHTS a galaxy whose shape likelihood underflows to zero is
 * evaluated again in log space and not counted; only a genuine zero is
 * counted, such as a grid with no P(z) mass. CUBATURE integrates in linear
 * space and substitutes the fallback on underflow.
 *
 * Reset to zero at the start of every evaluation, so it always describes the
 * last one.
 *
 * Returns: the number of low-probability substitutions in the last evaluation.
 */
guint
nc_data_cluster_wl_factor_get_low_prob_count (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->low_prob_count;
}

/**
 * nc_data_cluster_wl_factor_data_prepare:
 * @dcwlf: a #NcDataClusterWLFactor
 * @mset: a #NcmMSet
 *
 * Runs every per-galaxy precomputation of this dataset, whether or not the
 * staleness checks of prepare() would run it: the CHEB_WEIGHTS redshift grid, when the
 * catalog stores none, and what the shape factor builds per galaxy through
 * nc_galaxy_shape_factor_data_prepare(). A shape factor may store its results in
 * properties, as #NcGalaxyShapeFactorMomentsTilt:tables does, so serializing it afterwards
 * carries them.
 *
 * Galaxies are prepared in parallel with OpenMP for every position,
 * redshift and shape factor, with the thread count taken from
 * `OMP_NUM_THREADS`. The result does not depend on the thread count. Called
 * from inside an existing parallel region, it runs serially.
 *
 * Calling it is not required: everything it builds is also built on demand
 * by prepare(), with the same results.
 *
 */
void
nc_data_cluster_wl_factor_data_prepare (NcDataClusterWLFactor *dcwlf, NcmMSet *mset)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  self->force_data_prepare = TRUE;

  ncm_data_prepare (NCM_DATA (dcwlf), mset);
}

/*
 * nc_data_cluster_wl_factor_data_prepare() for the interpolant writers: the interpolants
 * need the redshift limits of each galaxy, not the CHEB_WEIGHTS grid, so no grid is built
 * (a grid already held is kept). The next prepare of a fit takes the grid.
 */
static void
_data_prepare_no_grid (NcDataClusterWLFactor *dcwlf, NcmMSet *mset)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  self->skip_cheb_grid = TRUE;
  nc_data_cluster_wl_factor_data_prepare (dcwlf, mset);
  self->skip_cheb_grid = FALSE;
}

/*
 * The box of NcDataClusterWLFactor:outer-box as bounds on a copy of @mset: each entry is
 * resolved to a free parameter of @mset by name, clipped to the bounds of the fit and set on
 * the copy. Aborts on an entry that is not one free parameter, on two entries of the same
 * parameter and on an empty entry.
 */
static NcmMSet *
_outer_box_mset (NcDataClusterWLFactorPrivate *self, NcmMSet *mset)
{
  NcmSerialize *ser = ncm_serialize_new (NCM_SERIALIZE_OPT_CLEAN_DUP);
  NcmMSet *box      = ncm_mset_dup (mset, ser);
  GArray *pis       = g_array_new (FALSE, FALSE, sizeof (NcmMSetPIndex));
  guint i;

  ncm_serialize_free (ser);
  ncm_mset_prepare_fparam_map (box);

  for (i = 0; i < self->outer_box_names->len; i++)
  {
    const gchar *name       = g_ptr_array_index (self->outer_box_names, i);
    GError *error           = NULL;
    const NcmMSetPIndex *pi = ncm_mset_fparam_get_pi_by_name (box, name, &error);
    NcmModel *model;
    gdouble lo, hi;
    guint j;

    if (error != NULL)
      g_error ("NcDataClusterWLFactor:outer-box: the parameter `%s': %s", name, error->message);

    if (pi == NULL)
      g_error ("NcDataClusterWLFactor:outer-box: `%s' is not a free parameter of the model set.", name);

    for (j = 0; j < pis->len; j++)
    {
      const NcmMSetPIndex *pj = &g_array_index (pis, NcmMSetPIndex, j);

      if ((pj->mid == pi->mid) && (pj->pid == pi->pid))
        g_error ("NcDataClusterWLFactor:outer-box: `%s' and `%s' are the same parameter.",
                 (const gchar *) g_ptr_array_index (self->outer_box_names, j), name);
    }

    g_array_append_val (pis, *pi);

    model = ncm_mset_peek (box, pi->mid);
    lo    = GSL_MAX (g_array_index (self->outer_box_lower, gdouble, i), ncm_model_param_get_lower_bound (model, pi->pid));
    hi    = GSL_MIN (g_array_index (self->outer_box_upper, gdouble, i), ncm_model_param_get_upper_bound (model, pi->pid));

    if (!(lo < hi))
      g_error ("NcDataClusterWLFactor:outer-box: the box of `%s' within the bounds of the fit is empty, [% 22.15g, % 22.15g].",
               name, lo, hi);

    ncm_model_param_set_lower_bound (model, pi->pid, lo);
    ncm_model_param_set_upper_bound (model, pi->pid, hi);
  }

  g_array_unref (pis);

  return box;
}

/* Sets the shear bound of every galaxy from the bound prepared last (_step_shape_data_prepare) */
static void
_set_shape_bounds (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, gdouble *t_end, NcGalaxyShapeFactorSpectral *gsfs, const gdouble t_max)
{
  NcHICosmo *cosmo            = NC_HICOSMO (ncm_mset_peek (mset, nc_hicosmo_id ()));
  NcWLSurfaceMassDensity *smd = NC_WL_SURFACE_MASS_DENSITY (ncm_mset_peek (mset, nc_wl_surface_mass_density_id ()));
  gint gal_s;

  #pragma omp parallel for schedule(dynamic, 64) if (!omp_in_parallel ())

  for (gal_s = 0; gal_s < (gint) self->galaxies->len; gal_s++)
  {
    NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, gal_s);
    gdouble z_lo, z_hi;

    nc_galaxy_redshift_factor_get_integ_lim (self->redshift_factor, mset, gal->z_data, &z_lo, &z_hi);
    nc_galaxy_halo_wl_set_shape_bound (self->halo_wl, smd, cosmo, gal->h_data, z_hi, gal->s_data);

    if (t_end != NULL)
      t_end[gal_s] = nc_galaxy_shape_factor_spectral_data_outer_reach (gsfs, gal->s_data, z_hi, t_max);
  }
}

/*
 * The reach of every galaxy over NcDataClusterWLFactor:outer-box, for the outer interpolants
 * of the writers, after a prepare with @mset: the bound is prepared on the box, each galaxy
 * gets its reach, and the bound of @mset is set back, so the interpolants and the next
 * prepare see the bound of the fit. NULL with NC_DATA_CLUSTER_WL_OUTER_MODE_NONE.
 */
static gdouble *
_outer_box_reach_any (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcGalaxyShapeFactorSpectral *gsfs)
{
  gdouble *t_end;
  NcmMSet *box;

  t_end = g_new0 (gdouble, self->galaxies->len);
  box   = _outer_box_mset (self, mset);

  nc_galaxy_halo_wl_prepare_bound (self->halo_wl, box);

  if (nc_galaxy_halo_wl_bound_ready (self->halo_wl) && nc_galaxy_halo_wl_bound_holds (self->halo_wl))
    _set_shape_bounds (self, mset, t_end, gsfs, self->outer_t_max);
  else
    g_warning ("NcDataClusterWLFactor:outer-mode: the shear bound of the halo model does not hold over the box "
               "(no surface mass density, or a profile or free parameter it does not support); "
               "no outer interpolants are built.");

  nc_galaxy_halo_wl_prepare_bound (self->halo_wl, mset);
  _set_shape_bounds (self, mset, NULL, gsfs, 0.0);

  ncm_mset_free (box);

  return t_end;
}

static gdouble *
_outer_box_reach (NcDataClusterWLFactorPrivate *self, NcmMSet *mset, NcGalaxyShapeFactorSpectral *gsfs)
{
  if (self->outer_mode == NC_DATA_CLUSTER_WL_OUTER_MODE_NONE)
    return NULL;

  return _outer_box_reach_any (self, mset, gsfs);
}

static guint _outer_write_catalog (NcDataClusterWLFactorPrivate *self, NcGalaxyWLObs *obs, GArray *built, const gboolean update_file);

/* An outer interpolant goes with the interpolant it is built on: the galaxy must hold that of its row of obs */
static void
_outer_check_catalog (NcDataClusterWLFactorPrivate *self, NcGalaxyWLObs *obs, const guint gal_i, const gchar *func)
{
  NcGalaxyShapeFactorData *s_data = _galaxy_at (self, gal_i)->s_data;
  const guint row                 = _nc_data_cluster_wl_factor_row (self, gal_i);

  if ((nc_galaxy_shape_factor_spectral_data_peek_interp (s_data) != NULL) &&
      (nc_galaxy_wl_obs_peek_shape_interp (obs, row) != nc_galaxy_shape_factor_spectral_data_peek_interp (s_data)))
    g_error ("%s: the interpolant of row %u of the catalog is not the one "
             "the galaxy holds; write the interpolants into the catalog of the dataset "
             "(nc_data_cluster_wl_factor_write_shape_interp()).", func, row);
}

/* The galaxies with a reach, the largest first: the cost of an outer interpolant grows with it */
static gint
_outer_cmp (gconstpointer a, gconstpointer b, gpointer user_data)
{
  const gdouble *t_end = user_data;
  const gdouble ta     = t_end[*(const guint *) a];
  const gdouble tb     = t_end[*(const guint *) b];

  return (ta < tb) - (ta > tb);
}

static GArray *
_outer_order (NcDataClusterWLFactorPrivate *self, const gdouble *t_end)
{
  GArray *order = g_array_new (FALSE, FALSE, sizeof (guint));
  guint i;

  for (i = 0; i < self->galaxies->len; i++)
    if ((t_end != NULL) && (t_end[i] > 0.0))
      g_array_append_val (order, i);

  g_array_sort_with_data (order, _outer_cmp, (gpointer) t_end);

  return order;
}

/**
 * nc_data_cluster_wl_factor_write_shape_interp:
 * @dcwlf: a #NcDataClusterWLFactor
 * @mset: a #NcmMSet
 * @obs: a #NcGalaxyWLObs with the rows of the catalog of @dcwlf
 *
 * Prepares the per-galaxy data as nc_data_cluster_wl_factor_data_prepare() does, without the
 * redshift grid of %NC_DATA_CLUSTER_WL_INTEG_METHOD_CHEB_WEIGHTS (the next prepare() builds
 * or takes it), builds the interpolant of every galaxy with nc_galaxy_shape_factor_spectral_build_interp(), in
 * parallel, writes them into @obs (#NcGalaxyWLObs:shape-interp) and records the shape factor
 * and the population of @mset that built them
 * (nc_galaxy_shape_factor_spectral_set_obs_source()). The columns of @obs are not written;
 * @obs may be the catalog of @dcwlf (nc_data_cluster_wl_factor_peek_obs()). A fit that reads
 * the rows of @obs uses the interpolants; it never builds them. The free parameters of the
 * population are variables of the interpolants, over their bounds.
 *
 * With #NcDataClusterWLFactor:outer-mode %NC_DATA_CLUSTER_WL_OUTER_MODE_BOX, each galaxy whose
 * shear can leave its interpolant for some halo parameters in #NcDataClusterWLFactor:outer-box
 * also gets an outer interpolant up to the largest $t = \min(|g|, 1/|g|)$ it reaches there
 * (nc_galaxy_shape_factor_spectral_data_outer_reach() and
 * nc_galaxy_shape_factor_spectral_build_interp_outer_to()), at most
 * #NcDataClusterWLFactor:outer-t-max, written with it;
 * nc_data_cluster_wl_factor_get_outer_built() gives their number. The interpolants themselves
 * still cover the whole prior; @mset is not changed.
 *
 * The shape factor must be a #NcGalaxyShapeFactorSpectral and @obs must have as many rows as
 * the catalog of @dcwlf; otherwise the call aborts.
 */
void
nc_data_cluster_wl_factor_write_shape_interp (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcGalaxyWLObs *obs)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  NcmModel *pop                             = ncm_mset_peek (mset, nc_galaxy_shape_pop_id ());
  NcGalaxyShapeFactorSpectral *gsfs;
  gdouble *t_end;
  gint gal_s;
  guint gal_i;

  if (!NC_IS_GALAXY_SHAPE_FACTOR_SPECTRAL (self->shape_factor))
    g_error ("nc_data_cluster_wl_factor_write_shape_interp: the shape factor %s is not a NcGalaxyShapeFactorSpectral.",
             G_OBJECT_TYPE_NAME (self->shape_factor));

  gsfs = NC_GALAXY_SHAPE_FACTOR_SPECTRAL (self->shape_factor);
  _data_prepare_no_grid (dcwlf, mset);

  if (ncm_catalog_len (NCM_CATALOG (obs)) != ncm_catalog_len (NCM_CATALOG (self->obs)))
    g_error ("nc_data_cluster_wl_factor_write_shape_interp: the catalog has %u rows, that of the dataset %u.",
             ncm_catalog_len (NCM_CATALOG (obs)), ncm_catalog_len (NCM_CATALOG (self->obs)));

  t_end = _outer_box_reach (self, mset, gsfs);

  #pragma omp parallel for schedule(dynamic, 1) if (!omp_in_parallel ())

  for (gal_s = 0; gal_s < (gint) self->galaxies->len; gal_s++)
  {
    NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, gal_s);
    NcGalaxyShapeFactorData *s_data  = gal->s_data;
    gdouble z_lo, z_hi;

    nc_galaxy_redshift_factor_get_integ_lim (self->redshift_factor, mset, gal->z_data, &z_lo, &z_hi);
    nc_galaxy_shape_factor_spectral_build_interp (gsfs, mset, s_data, z_hi);
  }

  /* The outer interpolants, the largest reach first */
  {
    GArray *order = _outer_order (self, t_end);
    guint n_built = 0;
    gint k;

    #pragma omp parallel for schedule(dynamic, 1) reduction(+:n_built) if (!omp_in_parallel ())

    for (k = 0; k < (gint) order->len; k++)
    {
      const guint i                   = g_array_index (order, guint, k);
      NcGalaxyShapeFactorData *s_data = _galaxy_at (self, i)->s_data;

      if ((nc_galaxy_shape_factor_spectral_data_peek_interp (s_data) != NULL) &&
          nc_galaxy_shape_factor_spectral_build_interp_outer_to (gsfs, mset, s_data, t_end[i], self->outer_t_max))
        n_built++;
    }

    self->outer_built = n_built;
    g_array_unref (order);
    g_free (t_end);
  }

  /* Each galaxy goes to its own row: with a mask the other rows are left as they are */
  for (gal_i = 0; gal_i < self->galaxies->len; gal_i++)
  {
    NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, gal_i);
    NcGalaxyShapeFactorData *s_data  = gal->s_data;

    s_data->ldata_write_row (s_data, obs, _nc_data_cluster_wl_factor_row (self, gal_i));
  }

  nc_galaxy_shape_factor_spectral_set_obs_source (gsfs, NC_GALAXY_SHAPE_POP (pop), obs);
}

/**
 * nc_data_cluster_wl_factor_build_shape_interp_outer:
 * @dcwlf: a #NcDataClusterWLFactor
 * @mset: a #NcmMSet
 * @t_max: the largest $t = \min(|g|, 1/|g|)$, the folded shear, an outer interpolant may cover
 * @update_file: whether a file that holds the interpolants of the catalog gets the outer ones
 *
 * Builds, in parallel, the outer interpolant of every galaxy some of whose shears took the
 * integral since its interpolant was built, or since the last call: the evaluations of the
 * likelihood before the call (a search of the maximum, say) select the galaxies and the range
 * (nc_galaxy_shape_factor_spectral_build_interp_outer()). The outer interpolants built go to
 * the catalog of @dcwlf (#NcGalaxyWLObs:shape-interp), so that the copies of the dataset made
 * afterwards (the threads of a sampler) load them; its record is kept. When the interpolants
 * of the catalog are in a file (nc_data_cluster_wl_factor_write_shape_interp_file()), with
 * @update_file the file is written again with the outer interpolants and stays the one the
 * catalog refers to (nc_galaxy_wl_obs_shape_interp_add_interp_outer()); without it the file
 * is left as it is and the catalog holds its interpolants, with the outer ones, in memory.
 *
 * The galaxies must hold the interpolants of the catalog of @dcwlf
 * (nc_data_cluster_wl_factor_write_shape_interp() into it, or loaded from it), checked before
 * any build for the galaxies that get one, and the shape factor must be a
 * #NcGalaxyShapeFactorSpectral; otherwise, or when the file cannot be written (as when it was
 * written again by another build since the catalog read it), the call aborts.
 *
 * Returns: the number of outer interpolants built.
 */
guint
nc_data_cluster_wl_factor_build_shape_interp_outer (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, const gdouble t_max, const gboolean update_file)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  NcGalaxyWLObs *obs                        = self->obs;
  NcGalaxyShapeFactorSpectral *gsfs;
  GArray *built;
  guint n_built = 0;
  gint gal_s;
  guint gal_i;

  if (!NC_IS_GALAXY_SHAPE_FACTOR_SPECTRAL (self->shape_factor))
    g_error ("nc_data_cluster_wl_factor_build_shape_interp_outer: the shape factor %s is not a NcGalaxyShapeFactorSpectral.",
             G_OBJECT_TYPE_NAME (self->shape_factor));

  gsfs = NC_GALAXY_SHAPE_FACTOR_SPECTRAL (self->shape_factor);
  _data_prepare_no_grid (dcwlf, mset);

  /* An outer interpolant goes with the interpolant it is built on: checked before any build */
  for (gal_i = 0; gal_i < self->galaxies->len; gal_i++)
    if (nc_galaxy_shape_factor_spectral_data_get_direct (_galaxy_at (self, gal_i)->s_data, NULL) > 0)
      _outer_check_catalog (self, obs, gal_i, "nc_data_cluster_wl_factor_build_shape_interp_outer");

  built = g_array_sized_new (FALSE, TRUE, sizeof (gboolean), self->galaxies->len);
  g_array_set_size (built, self->galaxies->len);

  #pragma omp parallel for schedule(dynamic, 1) if (!omp_in_parallel ())

  for (gal_s = 0; gal_s < (gint) self->galaxies->len; gal_s++)
  {
    NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, gal_s);

    g_array_index (built, gboolean, gal_s) = nc_galaxy_shape_factor_spectral_build_interp_outer (gsfs, mset, gal->s_data, t_max);
  }

  n_built = _outer_write_catalog (self, obs, built, update_file);
  g_array_unref (built);

  return n_built;
}

/**
 * nc_data_cluster_wl_factor_build_shape_interp_outer_box:
 * @dcwlf: a #NcDataClusterWLFactor
 * @mset: a #NcmMSet
 * @update_file: whether a file that holds the interpolants of the catalog gets the outer ones
 *
 * Builds, in parallel, the outer interpolants that nc_data_cluster_wl_factor_write_shape_interp()
 * builds with #NcDataClusterWLFactor:outer-mode %NC_DATA_CLUSTER_WL_OUTER_MODE_BOX, over
 * #NcDataClusterWLFactor:outer-box up to #NcDataClusterWLFactor:outer-t-max, for galaxies that
 * already hold the interpolants of the catalog of @dcwlf, whatever the outer-mode: the
 * interpolants are not built again. It is the way to add the outer interpolants of a box known
 * only after the interpolants were written, such as one around the maximum of the likelihood.
 * An outer interpolant a galaxy holds that covers its reach is kept. The outer interpolants
 * go to the catalog as in nc_data_cluster_wl_factor_build_shape_interp_outer(), with the same
 * meaning of @update_file, and the same conditions abort the call; the box is resolved as in
 * the writers (nc_data_cluster_wl_factor_outer_box_set_desc()).
 *
 * Returns: the number of outer interpolants built, also given by
 *   nc_data_cluster_wl_factor_get_outer_built().
 */
guint
nc_data_cluster_wl_factor_build_shape_interp_outer_box (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, const gboolean update_file)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  NcGalaxyShapeFactorSpectral *gsfs;
  GArray *built, *order;
  gdouble *t_end;
  guint n_built;
  gint k;

  if (!NC_IS_GALAXY_SHAPE_FACTOR_SPECTRAL (self->shape_factor))
    g_error ("nc_data_cluster_wl_factor_build_shape_interp_outer_box: the shape factor %s is not a NcGalaxyShapeFactorSpectral.",
             G_OBJECT_TYPE_NAME (self->shape_factor));

  gsfs = NC_GALAXY_SHAPE_FACTOR_SPECTRAL (self->shape_factor);
  _data_prepare_no_grid (dcwlf, mset);

  t_end = _outer_box_reach_any (self, mset, gsfs);
  order = _outer_order (self, t_end);

  for (k = 0; k < (gint) order->len; k++)
    _outer_check_catalog (self, self->obs, g_array_index (order, guint, k), "nc_data_cluster_wl_factor_build_shape_interp_outer_box");

  built = g_array_sized_new (FALSE, TRUE, sizeof (gboolean), self->galaxies->len);
  g_array_set_size (built, self->galaxies->len);

  #pragma omp parallel for schedule(dynamic, 1) if (!omp_in_parallel ())

  for (k = 0; k < (gint) order->len; k++)
  {
    const guint i                   = g_array_index (order, guint, k);
    NcGalaxyShapeFactorData *s_data = _galaxy_at (self, i)->s_data;

    if (nc_galaxy_shape_factor_spectral_data_peek_interp (s_data) != NULL)
      g_array_index (built, gboolean, i) = nc_galaxy_shape_factor_spectral_build_interp_outer_to (gsfs, mset, s_data, t_end[i], self->outer_t_max);
  }

  n_built           = _outer_write_catalog (self, self->obs, built, update_file);
  self->outer_built = n_built;

  g_array_unref (built);
  g_array_unref (order);
  g_free (t_end);

  return n_built;
}

/*
 * The outer interpolants of the galaxies marked in built go to the rows of obs (see
 * nc_data_cluster_wl_factor_build_shape_interp_outer()). Returns their number.
 */
static guint
_outer_write_catalog (NcDataClusterWLFactorPrivate *self, NcGalaxyWLObs *obs, GArray *built, const gboolean update_file)
{
  guint n_built = 0;
  guint gal_i;

  {
    GArray *rows   = g_array_new (FALSE, FALSE, sizeof (guint));
    GPtrArray *sts = g_ptr_array_new ();
    NcGalaxyWLObsShapeInterp *si;

    for (gal_i = 0; gal_i < self->galaxies->len; gal_i++)
    {
      if (g_array_index (built, gboolean, gal_i))
      {
        const guint row = _nc_data_cluster_wl_factor_row (self, gal_i);

        g_array_append_val (rows, row);
        g_ptr_array_add (sts, nc_galaxy_shape_factor_spectral_data_peek_interp_outer (_galaxy_at (self, gal_i)->s_data));
        n_built++;
      }
    }

    g_object_get (obs, "shape-interp", &si, NULL);

    if ((si != NULL) && update_file && (nc_galaxy_wl_obs_shape_interp_peek_filename (si) != NULL))
    {
      if (n_built > 0)
        nc_galaxy_wl_obs_shape_interp_add_interp_outer (si, rows, sts, NULL);
    }
    else
    {
      /* In memory: a catalog backed by a file reads it and keeps its interpolants in memory */
      for (gal_i = 0; gal_i < rows->len; gal_i++)
        nc_galaxy_wl_obs_set_shape_interp_outer (obs, g_array_index (rows, guint, gal_i), g_ptr_array_index (sts, gal_i));
    }

    if (si != NULL)
      nc_galaxy_wl_obs_shape_interp_free (si);

    g_array_unref (rows);
    g_ptr_array_unref (sts);
  }

  return n_built;
}

/**
 * nc_data_cluster_wl_factor_write_cheb_grid:
 * @dcwlf: a #NcDataClusterWLFactor
 * @mset: a #NcmMSet
 * @obs: a #NcGalaxyWLObs with the rows of the catalog of @dcwlf
 *
 * Builds the CHEB_WEIGHTS redshift grid of every galaxy with
 * nc_data_cluster_wl_factor_data_prepare(), in parallel, and stores it in @obs
 * (#NcGalaxyWLObs:cheb-grid) with the cluster redshift of @mset, the type of the redshift
 * factor and the data hash of the rows of @obs. A dataset on @obs under CHEB_WEIGHTS then
 * takes the grid from the catalog instead of building it. A grid already stored in @obs is
 * removed first; @obs may be the catalog of @dcwlf (nc_data_cluster_wl_factor_peek_obs()).
 *
 * The integration method of @dcwlf must be %NC_DATA_CLUSTER_WL_INTEG_METHOD_CHEB_WEIGHTS, its
 * redshift factor must not depend on the model, it must have no mask
 * (#NcDataClusterWLFactor:mask), and @obs must have as many rows as the catalog of @dcwlf;
 * otherwise the call aborts. A dataset with a mask takes the rows of the stored grid it keeps.
 */
void
nc_data_cluster_wl_factor_write_cheb_grid (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcGalaxyWLObs *obs)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  if (self->integ_method != NC_DATA_CLUSTER_WL_INTEG_METHOD_CHEB_WEIGHTS)
    g_error ("nc_data_cluster_wl_factor_write_cheb_grid: the integration method is not CHEB_WEIGHTS.");

  if (nc_galaxy_redshift_factor_get_hash (self->redshift_factor) != 0)
    g_error ("nc_data_cluster_wl_factor_write_cheb_grid: the redshift factor %s depends on the model.",
             G_OBJECT_TYPE_NAME (self->redshift_factor));

  if (self->keep != NULL)
    g_error ("nc_data_cluster_wl_factor_write_cheb_grid: the dataset has a mask; the grid of a catalog "
             "covers every row, so write it from a dataset without one.");

  nc_galaxy_wl_obs_set_cheb_grid (obs, NULL);
  _cheb_grid_clear (self);
  nc_data_cluster_wl_factor_data_prepare (dcwlf, mset);

  if (ncm_catalog_len (NCM_CATALOG (obs)) != self->galaxies->len)
    g_error ("nc_data_cluster_wl_factor_write_cheb_grid: the catalog has %u rows, the dataset %u galaxies.",
             ncm_catalog_len (NCM_CATALOG (obs)), self->galaxies->len);

  nc_galaxy_wl_obs_set_cheb_grid (obs, self->cheb_grid);
}

/**
 * nc_data_cluster_wl_factor_write_shape_interp_file:
 * @dcwlf: a #NcDataClusterWLFactor
 * @mset: a #NcmMSet
 * @obs: a #NcGalaxyWLObs with the rows of the catalog of @dcwlf
 * @filename: the file of the interpolants
 *
 * For a catalog whose interpolants should not be held in memory together, writes to
 * @filename the interpolant of every galaxy, the record of the shape factor and of the
 * population of @mset that built them, and the data hash of the rows of @obs, through a
 * #NcGalaxyWLObsShapeInterp created by nc_galaxy_wl_obs_shape_interp_create_empty(), and sets
 * that object, then backed by @filename, as #NcGalaxyWLObs:shape-interp of @obs. Serializing
 * @obs then writes the name of @filename and the record, not the interpolants. The galaxies
 * are built in parallel and each interpolant is freed once it is appended to the records
 * file, so the call keeps in memory only the interpolants being built, one per thread.
 * The per-galaxy data are prepared without the redshift grid of
 * %NC_DATA_CLUSTER_WL_INTEG_METHOD_CHEB_WEIGHTS, which the interpolants do not use; the
 * next prepare() builds or takes it.
 *
 * #NcDataClusterWLFactor:outer-mode applies as in nc_data_cluster_wl_factor_write_shape_interp():
 * the outer interpolant of a galaxy is built and written to @filename with its interpolant.
 *
 * The shape factor must be a #NcGalaxyShapeFactorSpectral, @dcwlf must have no mask
 * (nc_data_cluster_wl_factor_set_mask()) and @obs must have as many rows as the catalog of
 * @dcwlf; otherwise, or when a file cannot be written, the call aborts. A dataset with a mask
 * uses the interpolants of the rows it keeps from a file written for the whole catalog.
 */
void
nc_data_cluster_wl_factor_write_shape_interp_file (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcGalaxyWLObs *obs, const gchar *filename)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  NcmModel *pop                             = ncm_mset_peek (mset, nc_galaxy_shape_pop_id ());
  NcGalaxyShapeFactorSpectral *gsfs;
  NcGalaxyWLObsShapeInterp *si;
  gdouble *t_end;

  /* The file holds one interpolant per row of the catalog */
  if (self->mask != NULL)
    g_error ("nc_data_cluster_wl_factor_write_shape_interp_file: the dataset has a mask; the interpolants file "
             "is written from a dataset that uses every row of the catalog.");

  if (!NC_IS_GALAXY_SHAPE_FACTOR_SPECTRAL (self->shape_factor))
    g_error ("nc_data_cluster_wl_factor_write_shape_interp_file: the shape factor %s is not a NcGalaxyShapeFactorSpectral.",
             G_OBJECT_TYPE_NAME (self->shape_factor));

  gsfs = NC_GALAXY_SHAPE_FACTOR_SPECTRAL (self->shape_factor);
  _data_prepare_no_grid (dcwlf, mset);

  if (ncm_catalog_len (NCM_CATALOG (obs)) != self->galaxies->len)
    g_error ("nc_data_cluster_wl_factor_write_shape_interp_file: the catalog has %u rows, the dataset %u galaxies.",
             ncm_catalog_len (NCM_CATALOG (obs)), self->galaxies->len);

  t_end = _outer_box_reach (self, mset, gsfs);
  si    = nc_galaxy_wl_obs_shape_interp_create_empty (filename, NULL);

  /* The galaxies with an outer interpolant first, the largest reach first, then the others */
  {
    GArray *order = _outer_order (self, t_end);
    GArray *seen  = g_array_sized_new (FALSE, TRUE, sizeof (gboolean), self->galaxies->len);
    guint n_built = 0;
    guint i;
    gint k;

    g_array_set_size (seen, self->galaxies->len);

    for (i = 0; i < order->len; i++)
      g_array_index (seen, gboolean, g_array_index (order, guint, i)) = TRUE;

    for (i = 0; i < self->galaxies->len; i++)
      if (!g_array_index (seen, gboolean, i))
        g_array_append_val (order, i);

    g_array_unref (seen);

    #pragma omp parallel for schedule(dynamic, 1) reduction(+:n_built) if (!omp_in_parallel ())

    for (k = 0; k < (gint) order->len; k++)
    {
      const guint gal_s                = g_array_index (order, guint, k);
      NcDataClusterWLFactorGalaxy *gal = _galaxy_at (self, gal_s);
      NcGalaxyShapeFactorData *s_data  = gal->s_data;
      NcmSpectralTensor *st_outer      = NULL;
      NcmSpectralTensor *st;
      gdouble z_lo, z_hi;

      nc_galaxy_redshift_factor_get_integ_lim (self->redshift_factor, mset, gal->z_data, &z_lo, &z_hi);
      nc_galaxy_shape_factor_spectral_build_interp (gsfs, mset, s_data, z_hi);

      if ((t_end != NULL) && (t_end[gal_s] > 0.0) && (nc_galaxy_shape_factor_spectral_data_peek_interp (s_data) != NULL) &&
          nc_galaxy_shape_factor_spectral_build_interp_outer_to (gsfs, mset, s_data, t_end[gal_s], self->outer_t_max))
        n_built++;

      /* Taking the interpolant drops the outer one: kept first */
      if (nc_galaxy_shape_factor_spectral_data_peek_interp_outer (s_data) != NULL)
        st_outer = ncm_spectral_tensor_ref (nc_galaxy_shape_factor_spectral_data_peek_interp_outer (s_data));

      st = nc_galaxy_shape_factor_spectral_data_take_interp (s_data);

      if (st != NULL)
      {
        nc_galaxy_wl_obs_shape_interp_set_interp (si, gal_s, st, NULL);
        ncm_spectral_tensor_free (st);

        if (st_outer != NULL)
          nc_galaxy_wl_obs_shape_interp_set_interp_outer (si, gal_s, st_outer, NULL);
      }

      if (st_outer != NULL)
        ncm_spectral_tensor_free (st_outer);
    }

    self->outer_built = n_built;
    g_array_unref (order);
    g_free (t_end);
  }

  /* The record and the data hash are set on si by the shape factor, through obs */
  g_object_set (obs, "shape-interp", si, NULL);
  nc_galaxy_shape_factor_spectral_set_obs_source (gsfs, NC_GALAXY_SHAPE_POP (pop), obs);
  nc_galaxy_wl_obs_shape_interp_close (si, NULL);
  nc_galaxy_wl_obs_shape_interp_free (si);
}

/**
 * nc_data_cluster_wl_factor_is_data_prepared:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Whether the per-galaxy state is present: a prepare() has built the
 * per-galaxy data.
 *
 * Returns: %TRUE when the per-galaxy state is present
 */
gboolean
nc_data_cluster_wl_factor_is_data_prepared (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->galaxies->len > 0;
}

/**
 * nc_data_cluster_wl_factor_required_columns:
 * @dcwlf: a #NcDataClusterWLFactor
 * @mset: a #NcmMSet with the population models of the factors of @dcwlf
 *
 * Lists the catalog columns of one galaxy of @dcwlf: those of the shape, position and
 * redshift fragments, in this order. The population models in @mset determine the
 * columns of the fragments that read per-galaxy population parameters.
 *
 * Returns: (element-type utf8) (transfer full): the column names.
 */
GList *
nc_data_cluster_wl_factor_required_columns (NcDataClusterWLFactor *dcwlf, NcmMSet *mset)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  NcDataClusterWLFactorGalaxy gal;
  GList *columns;

  _galaxy_init (self, mset, &gal);
  columns = _galaxy_required_columns (&gal);
  _galaxy_clear (&gal);

  return columns;
}

/**
 * nc_data_cluster_wl_factor_eval_m2lnP_gal:
 * @dcwlf: a #NcDataClusterWLFactor
 * @mset: a #NcmMSet
 * @m2lnP_gal: a #NcmVector of length equal to the number of galaxies, filled in place
 *
 * Computes the per-galaxy $-2\ln P_i$ and stores them in @m2lnP_gal -- the
 * per-galaxy breakdown of the total $-2\ln L$ returned by
 * ncm_data_m2lnL_val(), primarily a parity-debugging diagnostic (see the
 * class documentation). Galaxies whose likelihood is not finite (and are
 * therefore skipped in the total) are left as NAN.
 */
void
nc_data_cluster_wl_factor_eval_m2lnP_gal (NcDataClusterWLFactor *dcwlf, NcmMSet *mset, NcmVector *m2lnP_gal)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  g_assert_nonnull (m2lnP_gal);

  ncm_data_prepare (NCM_DATA (dcwlf), mset);

  g_assert_cmpuint (ncm_vector_len (m2lnP_gal), ==, self->len);

  ncm_vector_set_all (m2lnP_gal, GSL_NAN);

  _nc_data_cluster_wl_factor_eval_m2lnP (dcwlf, mset, m2lnP_gal);
}

/**
 * nc_data_cluster_wl_factor_set_cheb_tol:
 * @dcwlf: a #NcDataClusterWLFactor
 * @cheb_tol: the tolerance
 *
 * Sets #NcDataClusterWLFactor:cheb-tol.
 */
void
nc_data_cluster_wl_factor_set_cheb_tol (NcDataClusterWLFactor *dcwlf, const gdouble cheb_tol)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  self->cheb_tol = cheb_tol;
  ncm_data_take_desc (NCM_DATA (dcwlf), _nc_data_cluster_wl_factor_build_desc (dcwlf));
}

/**
 * nc_data_cluster_wl_factor_get_cheb_tol:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Returns: #NcDataClusterWLFactor:cheb-tol.
 */
gdouble
nc_data_cluster_wl_factor_get_cheb_tol (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->cheb_tol;
}

/**
 * nc_data_cluster_wl_factor_get_cheb_unconverged_count:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Under `CHEB_WEIGHTS`, the number of galaxies of the last evaluation that reached level 7
 * (129 nodes) without meeting #NcDataClusterWLFactor:cheb-tol; their marginal is the one of
 * the positive weights on the nodes of level 7 (see
 * nc_data_cluster_wl_factor_get_cheb_fallback_count()). Reset to zero at the start of every
 * evaluation.
 *
 * Returns: the number of galaxies not converged in the last evaluation.
 */
guint
nc_data_cluster_wl_factor_get_cheb_unconverged_count (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->cheb_unconverged;
}

/**
 * nc_data_cluster_wl_factor_get_cheb_fallback_count:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Under `CHEB_WEIGHTS`, the number of galaxies of the last evaluation whose levels did not
 * converge or gave no positive marginal. Their background integral takes, on the nodes of
 * level 7, the Clenshaw-Curtis weights times p(z), which are positive, scaled to the
 * background mass; when the levels stopped below level 7, or that integral is not positive
 * either, the adaptive cubature of the `CUBATURE` method. A galaxy keeps the positive
 * marginal of its levels, if any, or the low-probability value only when neither gives a
 * positive marginal. Reset to zero at the start of every evaluation.
 *
 * Returns: the number of galaxies evaluated by a fallback in the last evaluation.
 */
guint
nc_data_cluster_wl_factor_get_cheb_fallback_count (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->cheb_fallback;
}

/**
 * nc_data_cluster_wl_factor_get_cheb_worst_relerr:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Under `CHEB_WEIGHTS`, the largest relative difference between levels 6 and 7 among the
 * galaxies of nc_data_cluster_wl_factor_get_cheb_unconverged_count(), relative to the
 * numerator of their marginal; zero when every galaxy converged.
 *
 * Returns: the worst relative difference of the last evaluation.
 */
gdouble
nc_data_cluster_wl_factor_get_cheb_worst_relerr (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->cheb_worst_relerr;
}

/**
 * nc_data_cluster_wl_factor_set_cheb_level_min:
 * @dcwlf: a #NcDataClusterWLFactor
 * @cheb_level_min: the first level, 2 to 7
 *
 * Sets #NcDataClusterWLFactor:cheb-level-min. A level outside 2 to 7 aborts.
 */
void
nc_data_cluster_wl_factor_set_cheb_level_min (NcDataClusterWLFactor *dcwlf, const guint cheb_level_min)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  if ((cheb_level_min < 2) || (cheb_level_min > 7))
    g_error ("nc_data_cluster_wl_factor_set_cheb_level_min: the level %u is outside 2 to 7.", cheb_level_min);

  self->cheb_level_min = cheb_level_min;
  ncm_data_take_desc (NCM_DATA (dcwlf), _nc_data_cluster_wl_factor_build_desc (dcwlf));
}

/**
 * nc_data_cluster_wl_factor_get_cheb_level_min:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Returns: #NcDataClusterWLFactor:cheb-level-min.
 */
guint
nc_data_cluster_wl_factor_get_cheb_level_min (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->cheb_level_min;
}


/**
 * nc_data_cluster_wl_factor_set_outer_mode:
 * @dcwlf: a #NcDataClusterWLFactor
 * @outer_mode: a #NcDataClusterWLOuterMode
 *
 * Sets #NcDataClusterWLFactor:outer-mode.
 */
void
nc_data_cluster_wl_factor_set_outer_mode (NcDataClusterWLFactor *dcwlf, NcDataClusterWLOuterMode outer_mode)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  self->outer_mode = outer_mode;
}

/**
 * nc_data_cluster_wl_factor_get_outer_mode:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Returns: #NcDataClusterWLFactor:outer-mode.
 */
NcDataClusterWLOuterMode
nc_data_cluster_wl_factor_get_outer_mode (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->outer_mode;
}

/**
 * nc_data_cluster_wl_factor_set_outer_t_max:
 * @dcwlf: a #NcDataClusterWLFactor
 * @t_max: the largest folded shear of an outer interpolant, in $[0, 1]$
 *
 * Sets #NcDataClusterWLFactor:outer-t-max.
 */
void
nc_data_cluster_wl_factor_set_outer_t_max (NcDataClusterWLFactor *dcwlf, const gdouble t_max)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  g_return_if_fail ((t_max >= 0.0) && (t_max <= 1.0));

  self->outer_t_max = t_max;
}

/**
 * nc_data_cluster_wl_factor_get_outer_t_max:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Returns: #NcDataClusterWLFactor:outer-t-max.
 */
gdouble
nc_data_cluster_wl_factor_get_outer_t_max (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->outer_t_max;
}

static gint
_outer_box_find (NcDataClusterWLFactorPrivate *self, const gchar *param)
{
  guint i;

  for (i = 0; i < self->outer_box_names->len; i++)
    if (g_strcmp0 (g_ptr_array_index (self->outer_box_names, i), param) == 0)
      return i;

  return -1;
}

/**
 * nc_data_cluster_wl_factor_outer_box_set_desc:
 * @dcwlf: a #NcDataClusterWLFactor
 * @param: a parameter name
 * @desc: (element-type utf8 GValue): the limits of @param in the box
 * @error: a #GError
 *
 * Sets the limits of @param in the box of #NcDataClusterWLFactor:outer-box, as
 * ncm_model_param_set_desc() sets the bounds of a parameter of a model: @desc may hold
 * "lower-bound" and "upper-bound", doubles; a limit not given is left as it was, none at
 * first ($\mp\infty$), and a second call for @param changes only the limits it gives.
 * Another key, or a value that is not a double, sets @error and leaves the box as it was.
 *
 * @param is kept as given and resolved by the writers
 * (nc_data_cluster_wl_factor_write_shape_interp(),
 * nc_data_cluster_wl_factor_write_shape_interp_file()) as a free parameter of their
 * #NcmMSet, by its name or its full name (ncm_mset_fparam_get_pi_by_name()). There each
 * limit is clipped to the bounds of the parameter, and a free parameter not in the box
 * keeps its bounds: the box is never larger than the prior. The writers abort when a name
 * is not that of exactly one free parameter, when two names are the same parameter, or when
 * a clipped box is empty. Only the parameters of the shear bound change the outer
 * interpolants: the center, the mass and the concentration of the halo.
 */
void
nc_data_cluster_wl_factor_outer_box_set_desc (NcDataClusterWLFactor *dcwlf, const gchar *param, GHashTable *desc, GError **error)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  GHashTableIter iter;
  gpointer key, value;
  gint i;

  g_return_if_fail (error == NULL || *error == NULL);
  g_return_if_fail (param != NULL);

  /* Checked first: a descriptor in error changes nothing */
  g_hash_table_iter_init (&iter, desc);

  while (g_hash_table_iter_next (&iter, &key, &value))
  {
    const gchar *k = key;

    if ((g_strcmp0 (k, "lower-bound") != 0) && (g_strcmp0 (k, "upper-bound") != 0))
    {
      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_KEY,
                                  "nc_data_cluster_wl_factor_outer_box_set_desc: invalid key `%s' for `%s'; "
                                  "the box takes only lower-bound and upper-bound.", k, param);

      return;
    }

    if (!G_VALUE_HOLDS_DOUBLE (value))
    {
      ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_INVALID_TYPE,
                                  "nc_data_cluster_wl_factor_outer_box_set_desc: %s must be a double.", k);

      return;
    }
  }

  i = _outer_box_find (self, param);

  if (i < 0)
  {
    const gdouble lo = -GSL_POSINF;
    const gdouble hi = GSL_POSINF;

    g_ptr_array_add (self->outer_box_names, g_strdup (param));
    g_array_append_val (self->outer_box_lower, lo);
    g_array_append_val (self->outer_box_upper, hi);
    i = self->outer_box_names->len - 1;
  }

  g_hash_table_iter_init (&iter, desc);

  while (g_hash_table_iter_next (&iter, &key, &value))
  {
    GArray *limit = (g_strcmp0 (key, "lower-bound") == 0) ? self->outer_box_lower : self->outer_box_upper;

    g_array_index (limit, gdouble, i) = g_value_get_double (value);
  }
}

static void
_outer_box_gvalue_free (gpointer data)
{
  GValue *value = data;

  g_value_unset (value);
  g_free (value);
}

/**
 * nc_data_cluster_wl_factor_outer_box_get_desc:
 * @dcwlf: a #NcDataClusterWLFactor
 * @param: a parameter name, as given to nc_data_cluster_wl_factor_outer_box_set_desc()
 * @error: a #GError
 *
 * Gets the limits of @param in the box of #NcDataClusterWLFactor:outer-box, "lower-bound"
 * and "upper-bound", $\mp\infty$ for none. A @param not in the box sets @error.
 *
 * Returns: (transfer full) (element-type utf8 GValue) (nullable): the limits of @param.
 */
GHashTable *
nc_data_cluster_wl_factor_outer_box_get_desc (NcDataClusterWLFactor *dcwlf, const gchar *param, GError **error)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  const gint i                              = _outer_box_find (self, param);
  GHashTable *desc;
  GValue *value;

  g_return_val_if_fail (error == NULL || *error == NULL, NULL);

  if (i < 0)
  {
    ncm_util_set_or_call_error (error, NCM_MODEL_ERROR, NCM_MODEL_ERROR_PARAM_NAME_NOT_FOUND,
                                "nc_data_cluster_wl_factor_outer_box_get_desc: `%s' is not in the box.", param);

    return NULL;
  }

  desc  = g_hash_table_new_full (g_str_hash, g_str_equal, g_free, _outer_box_gvalue_free);
  value = g_new0 (GValue, 1);
  g_value_init (value, G_TYPE_DOUBLE);
  g_value_set_double (value, g_array_index (self->outer_box_lower, gdouble, i));
  g_hash_table_insert (desc, g_strdup ("lower-bound"), value);

  value = g_new0 (GValue, 1);
  g_value_init (value, G_TYPE_DOUBLE);
  g_value_set_double (value, g_array_index (self->outer_box_upper, gdouble, i));
  g_hash_table_insert (desc, g_strdup ("upper-bound"), value);

  return desc;
}

/**
 * nc_data_cluster_wl_factor_outer_box_clear:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Removes every parameter from the box of #NcDataClusterWLFactor:outer-box: the box is then
 * the bounds of the free parameters.
 */
void
nc_data_cluster_wl_factor_outer_box_clear (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  g_ptr_array_set_size (self->outer_box_names, 0);
  g_array_set_size (self->outer_box_lower, 0);
  g_array_set_size (self->outer_box_upper, 0);
}

/**
 * nc_data_cluster_wl_factor_outer_box_list:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Returns: (transfer full) (array zero-terminated=1): the names of the parameters in the box of
 *   #NcDataClusterWLFactor:outer-box, in the order they were set.
 */
GStrv
nc_data_cluster_wl_factor_outer_box_list (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);
  GStrv names                               = g_new0 (gchar *, self->outer_box_names->len + 1);
  guint i;

  for (i = 0; i < self->outer_box_names->len; i++)
    names[i] = g_strdup (g_ptr_array_index (self->outer_box_names, i));

  return names;
}

/**
 * nc_data_cluster_wl_factor_get_outer_built:
 * @dcwlf: a #NcDataClusterWLFactor
 *
 * Returns: the number of outer interpolants the last call of
 *   nc_data_cluster_wl_factor_write_shape_interp() or
 *   nc_data_cluster_wl_factor_write_shape_interp_file() built.
 */
guint
nc_data_cluster_wl_factor_get_outer_built (NcDataClusterWLFactor *dcwlf)
{
  NcDataClusterWLFactorPrivate * const self = nc_data_cluster_wl_factor_get_instance_private (dcwlf);

  return self->outer_built;
}
