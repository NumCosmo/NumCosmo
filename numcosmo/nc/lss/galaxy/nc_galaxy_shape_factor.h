/***************************************************************************
 *            nc_galaxy_shape_factor.h
 *
 *  Thu Jul 2 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 *  Copyright  2026  Caio Lima de Oliveira
 *  <caiolimadeoliveira@pm.me>
 ****************************************************************************/
/*
 * nc_galaxy_shape_factor.h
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
#ifndef _NC_GALAXY_SHAPE_FACTOR_H_
#define _NC_GALAXY_SHAPE_FACTOR_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>
#include <numcosmo/ncm/core/ncm_rng.h>
#include <numcosmo/ncm/core/ncm_util.h>
#include <numcosmo/ncm/algebra/ncm_complex.h>
#include <numcosmo/ncm/model/ncm_mset.h>
#include <numcosmo/ncm/algebra/ncm_vector.h>
#include <numcosmo/nc/lss/galaxy/nc_galaxy_wl_obs.h>
#include <numcosmo/nc/lss/wl/nc_wl_ellipticity.h>

G_BEGIN_DECLS

#define NC_TYPE_GALAXY_SHAPE_FACTOR       (nc_galaxy_shape_factor_get_type ())
#define NC_TYPE_GALAXY_SHAPE_FACTOR_DATA  (nc_galaxy_shape_factor_data_get_type ())
#define NC_GALAXY_SHAPE_FACTOR_ERROR      (nc_galaxy_shape_factor_error_quark ())

G_DECLARE_DERIVABLE_TYPE (NcGalaxyShapeFactor, nc_galaxy_shape_factor, NC, GALAXY_SHAPE_FACTOR, GObject)

/**
 * NcGalaxyShapeFactorError:
 * @NC_GALAXY_SHAPE_FACTOR_ERROR_ELLIP_CONV_MISMATCH: the observation's ellipticity convention does not match the factor's.
 *
 * Error codes returned by #NcGalaxyShapeFactor methods.
 */
typedef enum _NcGalaxyShapeFactorError /*< prefix=NC_GALAXY_SHAPE_FACTOR_ERROR_ELLIP_CONV >*/
{
  NC_GALAXY_SHAPE_FACTOR_ERROR_ELLIP_CONV_MISMATCH,
} NcGalaxyShapeFactorError;

GQuark nc_galaxy_shape_factor_error_quark (void);

typedef struct _NcGalaxyShapeFactorData NcGalaxyShapeFactorData;

#define NC_GALAXY_SHAPE_FACTOR_DATA(obj) ((NcGalaxyShapeFactorData *) (obj))

/*
 * Evaluation closure of a shape factor: the factor bound to the models of one model set,
 * created by nc_galaxy_shape_factor_integ() and refreshed by
 * nc_galaxy_shape_factor_integrand_prepare(). Its three functions evaluate the shape factor
 * of one galaxy at one shear, at n shears and along a line of shears (eval_line may report
 * that it does not apply). Each receives the tangential direction u = e^{2 i phi} of the
 * galaxy in the frame of its ellipticity; in eval_line, u is also the direction of the
 * line. The layout follows NCM_UTIL_DECLARE_CALLBACK, which declares closures of one
 * function.
 */
#define NC_TYPE_GALAXY_SHAPE_FACTOR_INTEGRAND (nc_galaxy_shape_factor_integrand_get_type ())

typedef struct _NcGalaxyShapeFactorIntegrand NcGalaxyShapeFactorIntegrand;

typedef gdouble (*NcGalaxyShapeFactorIntegrandEval) (gpointer callback_data, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, const gboolean want_log);
typedef void (*NcGalaxyShapeFactorIntegrandEvalNodes) (gpointer callback_data, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *g_1, const gdouble *g_2, const gdouble u_1, const gdouble u_2, const gboolean want_log, gdouble *out);
typedef gboolean (*NcGalaxyShapeFactorIntegrandEvalLine) (gpointer callback_data, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *t, const gdouble u_1, const gdouble u_2, const gdouble b_1, const gdouble b_2, const gboolean want_log, gdouble *out);
typedef gpointer (*NcGalaxyShapeFactorIntegrandCopyData) (gpointer callback_data);
typedef void (*NcGalaxyShapeFactorIntegrandFreeData) (gpointer callback_data);
typedef void (*NcGalaxyShapeFactorIntegrandPrepareData) (gpointer callback_data, NcmMSet *mset);

struct _NcGalaxyShapeFactorIntegrand
{
  /*< private >*/
  NcGalaxyShapeFactorIntegrandEval eval;
  NcGalaxyShapeFactorIntegrandEvalNodes eval_nodes;
  NcGalaxyShapeFactorIntegrandEvalLine eval_line;
  NcGalaxyShapeFactorIntegrandFreeData callback_data_free;
  NcGalaxyShapeFactorIntegrandCopyData callback_data_copy;
  NcGalaxyShapeFactorIntegrandPrepareData callback_data_prepare;
  gpointer callback_data;
};

GType nc_galaxy_shape_factor_integrand_get_type (void) G_GNUC_CONST;

NcGalaxyShapeFactorIntegrand *nc_galaxy_shape_factor_integrand_new (NcGalaxyShapeFactorIntegrandEval eval, NcGalaxyShapeFactorIntegrandEvalNodes eval_nodes, NcGalaxyShapeFactorIntegrandEvalLine eval_line, NcGalaxyShapeFactorIntegrandFreeData callback_data_free, NcGalaxyShapeFactorIntegrandCopyData callback_data_copy, NcGalaxyShapeFactorIntegrandPrepareData callback_data_prepare, gpointer callback_data);
NcGalaxyShapeFactorIntegrand *nc_galaxy_shape_factor_integrand_copy (NcGalaxyShapeFactorIntegrand *integ);
void nc_galaxy_shape_factor_integrand_free (NcGalaxyShapeFactorIntegrand *integ);
void nc_galaxy_shape_factor_integrand_prepare (NcGalaxyShapeFactorIntegrand *integ, NcmMSet *mset);
gdouble nc_galaxy_shape_factor_integrand_eval (NcGalaxyShapeFactorIntegrand *integ, NcGalaxyShapeFactorData *data, const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, const gboolean want_log);
void nc_galaxy_shape_factor_integrand_eval_nodes (NcGalaxyShapeFactorIntegrand *integ, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *g_1, const gdouble *g_2, const gdouble u_1, const gdouble u_2, const gboolean want_log, gdouble *out);
gboolean nc_galaxy_shape_factor_integrand_eval_line (NcGalaxyShapeFactorIntegrand *integ, NcGalaxyShapeFactorData *data, gpointer workspace, const guint n, const gdouble *t, const gdouble u_1, const gdouble u_2, const gdouble b_1, const gdouble b_2, const gboolean want_log, gdouble *out);

/*
 * NcGalaxyShapeFactor is the factor of a galaxy's shape measurement at a given reduced
 * shear g, the shape term of the per-galaxy likelihood of #NcDataClusterWLFactor. The
 * caller passes g with the calibration bias (1+m) g + c applied, in the frame of the
 * galaxy's ellipticity. Subclasses supply the evaluation closure (integ), the models they
 * use (get_model_ids), the per-galaxy update (update_data) and the draw (gen_shear);
 * #NcGalaxyShapeFactorIntrinsic implements them for the factors that marginalize over the
 * intrinsic ellipticity.
 */
struct _NcGalaxyShapeFactorClass
{
  /*< private >*/
  GObjectClass parent_class;

  void (*data_init) (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data);
  void (*prepare) (NcGalaxyShapeFactor *gsf, NcmMSet *mset);

  /* One-line config description (default: type name + ellip-conv); override
   * to append and chain to the parent. */
  gchar *(*get_desc) (NcGalaxyShapeFactor *gsf);

  /*
   * Per-galaxy precomputation, called once per galaxy by #NcDataClusterWLFactor
   * after the population update and the bound fields, and before any redshift
   * quadrature evaluates the marginal of the galaxy. @z_max bounds the
   * galaxy's redshift support. The default does nothing: a subclass needs
   * this only when it caches something that depends on the galaxy and on
   * the models in @mset, which neither eval_marginal (no mset) nor prepare
   * (no data) can compute. What it builds must also be built lazily from
   * eval_marginal, since nothing guarantees this ran. */
  void (*data_prepare) (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gdouble z_max);

  /* Prefetch hint for the subclass-owned per-galaxy state (@data->ldata and
   * what it points to), called by nc_galaxy_shape_factor_data_prefetch()
   * one stage at a time; see there for what each stage may assume is
   * already cached. It issues prefetches only, reads only pointers the
   * previous stage fetched, and changes no state. NULL (the default)
   * prefetches nothing. */
  void (*data_prefetch) (NcGalaxyShapeFactor *gsf, NcGalaxyShapeFactorData *data, const guint stage);

  /*
   * The scratch space of the evaluations, taken once by a caller that evaluates many
   * galaxies and used by one thread at a time; workspace_return gives it back. The
   * default returns NULL and does nothing.
   */
  gpointer (*workspace_get) (NcGalaxyShapeFactor *gsf);
  void (*workspace_return) (NcGalaxyShapeFactor *gsf, gpointer workspace);

  /*
   * The evaluation closure of the factor bound to the models of @mset. No default.
   */
  NcGalaxyShapeFactorIntegrand *(*integ) (NcGalaxyShapeFactor *gsf, NcmMSet *mset);

  /*
   * Appends to @model_ids the #NcmModelID of each model the factor uses, the models whose
   * changes nc_galaxy_shape_factor_prepare() counts. The default appends none.
   */
  void (*get_model_ids) (NcGalaxyShapeFactor *gsf, GArray *model_ids);

  /*
   * Updates the per-galaxy state of @data that depends on the models of @mset, when the
   * model counter changed. The default does nothing.
   */
  void (*update_data) (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data);

  /*
   * Draws the observed ellipticity of the galaxy of @data at the reduced shear (@g_1, @g_2),
   * (1 + m) g + c in the frame of @data when @lensed and c otherwise, with the models of
   * @mset; (@u_1, @u_2) is the tangential direction of the galaxy. No default.
   */
  void (*gen_shear) (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gboolean lensed, const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, NcmRNG *rng);

  /*
   * Whether the factor can evaluate with @model. The default accepts a model whose id is
   * one of get_model_ids; a subclass that needs more of the model chains up and adds its
   * condition.
   */
  gboolean (*is_compatible) (NcGalaxyShapeFactor *gsf, NcmModel *model);

  /* Padding to allow 18 virtual functions without breaking ABI. */
  gpointer padding[6];
};

/*
 * Per-galaxy shape data: the observation of the galaxy (frame, ellipticities, noise and
 * calibration), the state of the intermediate class of the factor in @pdata (for
 * #NcGalaxyShapeFactorIntrinsic, the #NcGalaxyShapePopData of the population) and the
 * state of the concrete class in @ldata. Each state comes with its destroy, row and
 * column hooks, set by the data_init of its class; @pdata and its hooks are NULL when the
 * factor has no intermediate class. The position and redshift of the galaxy are in the
 * fragments of the position and redshift factors, held beside this one by
 * #NcDataClusterWLFactor.
 */
struct _NcGalaxyShapeFactorData
{
  /* Handedness frame in which this galaxy's ellipticity components are
   * expressed (see #NcWLEllipticityFrame). Sky positions are always RA/Dec, so
   * only the ellipticity basis is selected by this field. */
  NcWLEllipticityFrame coord;
  gdouble epsilon_int_1;
  gdouble epsilon_int_2;
  gdouble epsilon_obs_1;
  gdouble epsilon_obs_2;
  gdouble std_noise;
  gdouble c1;
  gdouble c2;
  gdouble m;

  /*
   * The bound of the reduced shear of the galaxy over the prior box, set by
   * nc_galaxy_halo_wl_set_shape_bound() before nc_galaxy_shape_factor_data_prepare():
   * bound_ready, the corner of the box is set; bound_holds, only the halo center,
   * log10MDelta and shape-population parameters are free; bound_z_cl, the cluster
   * redshift; bound_R_min, the smallest projected radius of the galaxy over the center's
   * prior; bound_kappa and bound_g_t, the convergence and |g_t| at the corner
   * (bound_R_min, z_max), NaN when not evaluated. A galaxy whose bound was not set has
   * bound_ready FALSE.
   */
  gboolean bound_ready;
  gboolean bound_holds;
  gdouble bound_z_cl;
  gdouble bound_R_min;
  gdouble bound_kappa;
  gdouble bound_g_t;
  gpointer pdata;
  GDestroyNotify pdata_destroy;
  void (*pdata_read_row) (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i);
  void (*pdata_write_row) (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i);
  void (*pdata_required_columns) (NcGalaxyShapeFactorData *data, GList **columns);
  gpointer ldata;
  GDestroyNotify ldata_destroy;
  void (*ldata_read_row) (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i);
  void (*ldata_write_row) (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i);
  void (*ldata_required_columns) (NcGalaxyShapeFactorData *data, GList **columns);
  gatomicrefcount ref_count;
};

GType nc_galaxy_shape_factor_data_get_type (void) G_GNUC_CONST;

NcGalaxyShapeFactorData *nc_galaxy_shape_factor_data_ref (NcGalaxyShapeFactorData *data);
void nc_galaxy_shape_factor_data_unref (NcGalaxyShapeFactorData *data);
void nc_galaxy_shape_factor_data_read_row (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i);
void nc_galaxy_shape_factor_data_write_row (NcGalaxyShapeFactorData *data, NcGalaxyWLObs *obs, const guint i);
GList *nc_galaxy_shape_factor_data_required_columns (NcGalaxyShapeFactorData *data);

NcGalaxyShapeFactor *nc_galaxy_shape_factor_ref (NcGalaxyShapeFactor *gsf);
void nc_galaxy_shape_factor_free (NcGalaxyShapeFactor *gsf);
void nc_galaxy_shape_factor_clear (NcGalaxyShapeFactor **gsf);

NcGalaxyWLObsEllipConv nc_galaxy_shape_factor_get_ellip_conv (NcGalaxyShapeFactor *gsf);

gboolean nc_galaxy_shape_factor_check_obs (NcGalaxyShapeFactor *gsf, NcGalaxyWLObs *obs, GError **error);

gchar *nc_galaxy_shape_factor_get_desc (NcGalaxyShapeFactor *gsf);

void nc_galaxy_shape_factor_prepare (NcGalaxyShapeFactor *gsf, NcmMSet *mset);
NcGalaxyShapeFactorIntegrand *nc_galaxy_shape_factor_integ (NcGalaxyShapeFactor *gsf, NcmMSet *mset);
void nc_galaxy_shape_factor_data_prepare (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gdouble z_max);
void nc_galaxy_shape_factor_data_prefetch (NcGalaxyShapeFactor *gsf, NcGalaxyShapeFactorData *data, const guint stage);
guint64 nc_galaxy_shape_factor_get_model_hash (NcGalaxyShapeFactor *gsf);
gboolean nc_galaxy_shape_factor_is_compatible (NcGalaxyShapeFactor *gsf, NcmModel *model);
void nc_galaxy_shape_factor_update_data (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data);

void nc_galaxy_shape_factor_apply_shear (NcGalaxyShapeFactor *gsf, const NcmComplex *g, const NcmComplex *E, NcmComplex *E_obs);
void nc_galaxy_shape_factor_apply_shear_inv (NcGalaxyShapeFactor *gsf, const NcmComplex *g, const NcmComplex *E_obs, NcmComplex *E);
gdouble nc_galaxy_shape_factor_lndet_jac (NcGalaxyShapeFactor *gsf, const NcmComplex *g, const NcmComplex *E_obs);

NcGalaxyShapeFactorData *nc_galaxy_shape_factor_data_new (NcGalaxyShapeFactor *gsf, NcmMSet *mset);
void nc_galaxy_shape_factor_data_set (NcGalaxyShapeFactor *gsf, NcGalaxyShapeFactorData *data, const gdouble epsilon_obs_1, const gdouble epsilon_obs_2, const gdouble std_noise, const gdouble c1, const gdouble c2, const gdouble m, NcWLEllipticityFrame coord);
void nc_galaxy_shape_factor_data_get (NcGalaxyShapeFactor *gsf, NcGalaxyShapeFactorData *data, gdouble *epsilon_obs_1, gdouble *epsilon_obs_2, gdouble *std_noise, gdouble *c1, gdouble *c2, gdouble *m);

gboolean nc_galaxy_shape_factor_prepare_data_array (NcGalaxyShapeFactor *gsf, NcmMSet *mset, GPtrArray *data_array);
gpointer nc_galaxy_shape_factor_workspace_get (NcGalaxyShapeFactor *gsf);
void nc_galaxy_shape_factor_workspace_return (NcGalaxyShapeFactor *gsf, gpointer workspace);
void nc_galaxy_shape_factor_gen_shear (NcGalaxyShapeFactor *gsf, NcmMSet *mset, NcGalaxyShapeFactorData *data, const gboolean lensed, const gdouble g_1, const gdouble g_2, const gdouble u_1, const gdouble u_2, NcmRNG *rng);


#define NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_INT_1 "epsilon_int_1"
#define NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_INT_2 "epsilon_int_2"
#define NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_OBS_1 "epsilon_obs_1"
#define NC_GALAXY_SHAPE_FACTOR_COL_EPSILON_OBS_2 "epsilon_obs_2"
#define NC_GALAXY_SHAPE_FACTOR_COL_STD_NOISE "std_noise"
#define NC_GALAXY_SHAPE_FACTOR_COL_C1 "c1"
#define NC_GALAXY_SHAPE_FACTOR_COL_C2 "c2"
#define NC_GALAXY_SHAPE_FACTOR_COL_M "m"

G_END_DECLS

#endif /* _NC_GALAXY_SHAPE_FACTOR_H_ */

