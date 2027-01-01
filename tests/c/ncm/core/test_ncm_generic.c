/***************************************************************************
 *            test_ncm_generic.c
 *
 *  Wed July 26 12:04:44 2017
 *  Copyright  2017  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_ncm_generic.c
 *
 * Copyright (C) 2017 - Sandro Dias Pinto Vitenti
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>

/* Every column of these catalogs is DOUBLE (NCM_CATALOG_COL_TYPE_DOUBLE is zero) */
static const NcmCatalogColType test_double_cols[64] = {NCM_CATALOG_COL_TYPE_DOUBLE};

void test_ncm_data_basic (void);
void test_ncm_data_funnel_basic (void);
void test_ncm_data_gaussmix2d_basic (void);
void test_ncm_data_rosenbrock_basic (void);
void test_ncm_dataset_basic (void);
void test_ncm_fftlog_basic (void);
void test_ncm_stats_rows_basic (void);
void test_ncm_mset_catalog_desc_basic (void);
void test_ncm_mset_catalog_storage_memory_basic (void);
void test_ncm_mset_catalog_storage_fits_basic (void);
void test_ncm_mset_preset_basic (void);
void test_ncm_sphere_nn (void);
void test_ncm_sphere_xi (void);
void test_ncm_timer_basic (void);
void test_ncm_stamp_basic (void);
void test_ncm_sbessel_ode_solver_basic (void);
void test_ncm_sbessel_integrator_gl_basic (void);
void test_ncm_sbessel_integrator_levin_basic (void);
void test_ncm_fftlog_sbessel_j_basic (void);
void test_ncm_bootstrap_basic (void);
void test_ncm_stats_dist2d_spline_basic (void);
void test_ncm_stats_vec_basic (void);
void test_ncm_stats_acorr_basic (void);
void test_ncm_mpi_job_basic (void);
void test_ncm_mpi_job_test_basic (void);
void test_ncm_mpi_job_fit_basic (void);
void test_ncm_mpi_job_mcmc_basic (void);
void test_ncm_mpi_job_feval_basic (void);
void test_ncm_spline_bspline_basic (void);
void test_ncm_bspline_basic (void);
void test_ncm_spline_hermite_basic (void);
void test_ncm_powspec_spline2d_basic (void);
void test_ncm_powspec_analytic_basic (void);
void test_ncm_pln1d_basic (void);
void test_ncm_function_cache_basic (void);
void test_ncm_iset_basic (void);
void test_ncm_spectral_panels_basic (void);
void test_ncm_spectral_panels_builder_basic (void);
void test_ncm_spectral_panels_product_basic (void);
void test_ncm_spectral_polar_basic (void);
void test_ncm_spectral_tensor_basic (void);
void test_ncm_spectral_tensor_builder_basic (void);
void test_ncm_spectral_diff2d_basic (void);

void test_nc_data_cluster_mass_rich_basic (void);
void test_nc_data_cluster_mass_rich_count_basic (void);
void test_nc_de_cont_basic (void);
void test_nc_distance_basic (void);
void test_nc_growth_func_basic (void);
void test_nc_transfer_func_basic (void);
void test_nc_galaxy_sd_z_proxy_basic (void);
void test_nc_galaxy_sd_z_proxy_dirac_basic (void);
void test_nc_galaxy_sd_z_proxy_gauss_basic (void);
void test_nc_galaxy_wl_obs_basic (void);
void test_nc_halo_position_basic (void);
void test_nc_wl_cluster_lens_basic (void);
void test_nc_galaxy_halo_wl_basic (void);
void test_nc_hicosmo_qgw_basic (void);
void test_nc_hcosmo_bi_basic (void);
void test_nc_hcosmo_bi_dist_basic (void);
void test_nc_data_hcosmo_bi_dist_mu_basic (void);
void test_nc_dist_mu_obs_basic (void);
void test_nc_dist_mu_nuisance_basic (void);
void test_nc_observer_velocity_basic (void);
void test_nc_hipert_adiab_basic (void);
void test_nc_hipert_em_basic (void);
void test_nc_hipert_gw_basic (void);
void test_nc_hipert_two_fluids_basic (void);
void test_nc_hiprim_two_fluids_basic (void);
void test_nc_halo_mass_summary_basic (void);
void test_nc_halo_cm_param_basic (void);
void test_nc_halo_cm_klypin11_basic (void);
void test_nc_halo_cm_duffy08_basic (void);
void test_nc_halo_cm_bhattacharya13_basic (void);
void test_nc_halo_cm_ludlow16_basic (void);
void test_nc_halo_cm_diemer15_basic (void);
void test_nc_halo_cm_prada12_basic (void);
void test_nc_halo_cm_dutton14_basic (void);
void test_nc_halo_model_integrator_basic (void);
void test_nc_halo_bias_despali_basic (void);
void test_nc_halo_bias_castro_basic (void);
void test_nc_multiplicity_func_bhattacharya_basic (void);
void test_nc_multiplicity_func_castro_basic (void);
void test_nc_multiplicity_func_bhattacharya_convention (void);
void test_nc_multiplicity_func_bhattacharya_mean_mdef (void);
void test_nc_multiplicity_func_bhattacharya_critical_mdef (void);
void test_nc_multiplicity_func_bhattacharya_virial_mdef (void);
void test_nc_cluster_mass_ascaso_basic (void);
void test_nc_cluster_mass_selection_basic (void);
void test_nc_cluster_photoz_gauss_basic (void);
void test_nc_xcor_basic (void);
void test_nc_xcor_solver_basic (void);
void test_nc_xcor_cov_gauss_basic (void);
void test_nc_xcor_kernel_radial_kdep_growth_basic (void);
void test_nc_xcor_kernel_table_basic (void);
void test_nc_xcor_component_table_basic (void);

void test_nc_galaxy_position_factor_flat_basic (void);
void test_nc_galaxy_redshift_factor_composed_basic (void);
void test_nc_galaxy_pz_bspline_sqrt_basic (void);
void test_nc_galaxy_redshift_factor_spline_basic (void);
void test_nc_galaxy_redshift_binning_basic (void);
void test_nc_galaxy_redshift_pop_basic (void);
void test_nc_galaxy_shape_factor_basic (void);
void test_nc_galaxy_shape_interp_basic (void);
void test_nc_galaxy_shape_interp_range_basic (void);
void test_nc_galaxy_shape_factor_intrinsic_basic (void);
void test_nc_galaxy_shear_scatter_basic (void);
void test_nc_galaxy_shape_factor_wtg_basic (void);
void test_nc_galaxy_shape_factor_spectral_basic (void);
void test_nc_galaxy_shape_factor_moments_gauss_basic (void);
void test_nc_galaxy_shape_pop_gauss_basic (void);
void test_nc_data_cluster_wl_factor_basic (void);

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_set_nonfatal_assertions ();

  g_test_add_func ("/ncm/data/basic", test_ncm_data_basic);
  g_test_add_func ("/ncm/data_funnel/basic", test_ncm_data_funnel_basic);
  g_test_add_func ("/ncm/data_gaussmix2d/basic", test_ncm_data_gaussmix2d_basic);
  g_test_add_func ("/ncm/data_rosenbrock/basic", test_ncm_data_rosenbrock_basic);
  g_test_add_func ("/ncm/dataset/basic", test_ncm_dataset_basic);
  g_test_add_func ("/ncm/fftlog/basic", test_ncm_fftlog_basic);
  g_test_add_func ("/ncm/stats_rows/basic", test_ncm_stats_rows_basic);
  g_test_add_func ("/ncm/mset_catalog_desc/basic", test_ncm_mset_catalog_desc_basic);
  g_test_add_func ("/ncm/mset_catalog_storage_memory/basic", test_ncm_mset_catalog_storage_memory_basic);
  g_test_add_func ("/ncm/mset_catalog_storage_fits/basic", test_ncm_mset_catalog_storage_fits_basic);
  g_test_add_func ("/ncm/mset_preset/basic", test_ncm_mset_preset_basic);
  g_test_add_func ("/ncm/sphere/nn", test_ncm_sphere_nn);
  g_test_add_func ("/ncm/sphere/xi", test_ncm_sphere_xi);
  g_test_add_func ("/ncm/timer/basic", test_ncm_timer_basic);
  g_test_add_func ("/ncm/stamp/basic", test_ncm_stamp_basic);
  g_test_add_func ("/ncm/sbessel_ode_solver/basic", test_ncm_sbessel_ode_solver_basic);
  g_test_add_func ("/ncm/sbessel_integrator_gl/basic", test_ncm_sbessel_integrator_gl_basic);
  g_test_add_func ("/ncm/sbessel_integrator_levin/basic", test_ncm_sbessel_integrator_levin_basic);
  g_test_add_func ("/ncm/fftlog_sbessel_j/basic", test_ncm_fftlog_sbessel_j_basic);
  g_test_add_func ("/ncm/bootstrap/basic", test_ncm_bootstrap_basic);
  g_test_add_func ("/ncm/stats_dist2d_spline/basic", test_ncm_stats_dist2d_spline_basic);
  g_test_add_func ("/ncm/stats_vec/basic", test_ncm_stats_vec_basic);
  g_test_add_func ("/ncm/stats_acorr/basic", test_ncm_stats_acorr_basic);
  g_test_add_func ("/ncm/mpi_job/basic", test_ncm_mpi_job_basic);
  g_test_add_func ("/ncm/mpi_job_test/basic", test_ncm_mpi_job_test_basic);
  g_test_add_func ("/ncm/mpi_job_fit/basic", test_ncm_mpi_job_fit_basic);
  g_test_add_func ("/ncm/mpi_job_mcmc/basic", test_ncm_mpi_job_mcmc_basic);
  g_test_add_func ("/ncm/mpi_job_feval/basic", test_ncm_mpi_job_feval_basic);
  g_test_add_func ("/ncm/spline_bspline/basic", test_ncm_spline_bspline_basic);
  g_test_add_func ("/ncm/bspline/basic", test_ncm_bspline_basic);
  g_test_add_func ("/ncm/spline_hermite/basic", test_ncm_spline_hermite_basic);
  g_test_add_func ("/ncm/powspec_spline2d/basic", test_ncm_powspec_spline2d_basic);
  g_test_add_func ("/ncm/powspec_analytic/basic", test_ncm_powspec_analytic_basic);
  g_test_add_func ("/ncm/pln1d/basic", test_ncm_pln1d_basic);
  g_test_add_func ("/ncm/function_cache/basic", test_ncm_function_cache_basic);
  g_test_add_func ("/ncm/iset/basic", test_ncm_iset_basic);
  g_test_add_func ("/ncm/spectral_panels/basic", test_ncm_spectral_panels_basic);
  g_test_add_func ("/ncm/spectral_panels_builder/basic", test_ncm_spectral_panels_builder_basic);
  g_test_add_func ("/ncm/spectral_panels_product/basic", test_ncm_spectral_panels_product_basic);
  g_test_add_func ("/ncm/spectral_polar/basic", test_ncm_spectral_polar_basic);
  g_test_add_func ("/ncm/spectral_tensor/basic", test_ncm_spectral_tensor_basic);
  g_test_add_func ("/ncm/spectral_tensor_builder/basic", test_ncm_spectral_tensor_builder_basic);
  g_test_add_func ("/ncm/spectral_diff2d/basic", test_ncm_spectral_diff2d_basic);

  g_test_add_func ("/nc/data/cluster_mass_rich/basic", test_nc_data_cluster_mass_rich_basic);
  g_test_add_func ("/nc/data/cluster_mass_rich_count/basic", test_nc_data_cluster_mass_rich_count_basic);
  g_test_add_func ("/nc/de_cont/basic", test_nc_de_cont_basic);
  g_test_add_func ("/nc/distance/basic", test_nc_distance_basic);
  g_test_add_func ("/nc/growth_func/basic", test_nc_growth_func_basic);
  g_test_add_func ("/nc/transfer_func/basic", test_nc_transfer_func_basic);
  g_test_add_func ("/nc/galaxy/wl_obs/basic", test_nc_galaxy_wl_obs_basic);
  g_test_add_func ("/nc/halo_position/basic", test_nc_halo_position_basic);
  g_test_add_func ("/nc/wl_cluster_lens/basic", test_nc_wl_cluster_lens_basic);
  g_test_add_func ("/nc/galaxy/halo_wl/basic", test_nc_galaxy_halo_wl_basic);
  g_test_add_func ("/nc/hicosmo/qgw/basic", test_nc_hicosmo_qgw_basic);
  g_test_add_func ("/nc/hcosmo_bi/basic", test_nc_hcosmo_bi_basic);
  g_test_add_func ("/nc/hcosmo_bi_dist/basic", test_nc_hcosmo_bi_dist_basic);
  g_test_add_func ("/nc/data/hcosmo_bi_dist_mu/basic", test_nc_data_hcosmo_bi_dist_mu_basic);
  g_test_add_func ("/nc/dist_mu_obs/basic", test_nc_dist_mu_obs_basic);
  g_test_add_func ("/nc/dist_mu_nuisance/basic", test_nc_dist_mu_nuisance_basic);
  g_test_add_func ("/nc/observer_velocity/basic", test_nc_observer_velocity_basic);

  g_test_add_func ("/nc/hipert/adiab/basic", test_nc_hipert_adiab_basic);
  g_test_add_func ("/nc/hipert/em/basic", test_nc_hipert_em_basic);
  g_test_add_func ("/nc/hipert/gw/basic", test_nc_hipert_gw_basic);
  g_test_add_func ("/nc/hipert/two_fluids/basic", test_nc_hipert_two_fluids_basic);
  g_test_add_func ("/nc/hiprim/two_fluids/basic", test_nc_hiprim_two_fluids_basic);

  g_test_add_func ("/nc/halo_mass_summary/basic", test_nc_halo_mass_summary_basic);
  g_test_add_func ("/nc/halo_cm_param/basic", test_nc_halo_cm_param_basic);
  g_test_add_func ("/nc/halo_cm_klypin11/basic", test_nc_halo_cm_klypin11_basic);
  g_test_add_func ("/nc/halo_cm_duffy08/basic", test_nc_halo_cm_duffy08_basic);
  g_test_add_func ("/nc/halo_cm_bhattacharya13/basic", test_nc_halo_cm_bhattacharya13_basic);
  g_test_add_func ("/nc/halo_cm_ludlow16/basic", test_nc_halo_cm_ludlow16_basic);
  g_test_add_func ("/nc/halo_cm_diemer15/basic", test_nc_halo_cm_diemer15_basic);
  g_test_add_func ("/nc/halo_cm_prada12/basic", test_nc_halo_cm_prada12_basic);
  g_test_add_func ("/nc/halo_cm_dutton14/basic", test_nc_halo_cm_dutton14_basic);
  g_test_add_func ("/nc/halo_model_integrator/basic", test_nc_halo_model_integrator_basic);

  g_test_add_func ("/nc/halo_bias_despali/basic", test_nc_halo_bias_despali_basic);
  g_test_add_func ("/nc/halo_bias_castro/basic", test_nc_halo_bias_castro_basic);

  g_test_add_func ("/nc/multiplicity_func_castro/basic", test_nc_multiplicity_func_castro_basic);
  g_test_add_func ("/nc/multiplicity_func_bhattacharya/basic", test_nc_multiplicity_func_bhattacharya_basic);
  g_test_add_func ("/nc/multiplicity_func_bhattacharya/convention", test_nc_multiplicity_func_bhattacharya_convention);
  g_test_add_func ("/nc/multiplicity_func_bhattacharya/mean_mdef", test_nc_multiplicity_func_bhattacharya_mean_mdef);
  g_test_add_func ("/nc/multiplicity_func_bhattacharya/critical_mdef", test_nc_multiplicity_func_bhattacharya_critical_mdef);
  g_test_add_func ("/nc/multiplicity_func_bhattacharya/virial_mdef", test_nc_multiplicity_func_bhattacharya_virial_mdef);

  g_test_add_func ("/nc/cluster_mass_ascaso/basic", test_nc_cluster_mass_ascaso_basic);
  g_test_add_func ("/nc/cluster_mass_selection/basic", test_nc_cluster_mass_selection_basic);
  g_test_add_func ("/nc/cluster_photoz_gauss/basic", test_nc_cluster_photoz_gauss_basic);

  g_test_add_func ("/nc/xcor/basic", test_nc_xcor_basic);
  g_test_add_func ("/nc/xcor/solver/basic", test_nc_xcor_solver_basic);
  g_test_add_func ("/nc/xcor/cov_gauss/basic", test_nc_xcor_cov_gauss_basic);
  g_test_add_func ("/nc/xcor/kernel_radial_kdep_growth/basic", test_nc_xcor_kernel_radial_kdep_growth_basic);
  g_test_add_func ("/nc/xcor/kernel_table/basic", test_nc_xcor_kernel_table_basic);
  g_test_add_func ("/nc/xcor/component_table/basic", test_nc_xcor_component_table_basic);

  g_test_add_func ("/nc/galaxy/position_factor_flat/basic", test_nc_galaxy_position_factor_flat_basic);
  g_test_add_func ("/nc/galaxy/redshift_factor_composed/basic", test_nc_galaxy_redshift_factor_composed_basic);
  g_test_add_func ("/nc/galaxy/pz_bspline_sqrt/basic", test_nc_galaxy_pz_bspline_sqrt_basic);
  g_test_add_func ("/nc/galaxy/redshift_factor_spline/basic", test_nc_galaxy_redshift_factor_spline_basic);
  g_test_add_func ("/nc/galaxy/redshift_binning/basic", test_nc_galaxy_redshift_binning_basic);
  g_test_add_func ("/nc/galaxy/redshift_pop/basic", test_nc_galaxy_redshift_pop_basic);
  g_test_add_func ("/nc/galaxy/shape_factor/basic", test_nc_galaxy_shape_factor_basic);
  g_test_add_func ("/nc/galaxy/shape_interp/basic", test_nc_galaxy_shape_interp_basic);
  g_test_add_func ("/nc/galaxy/shape_interp_range/basic", test_nc_galaxy_shape_interp_range_basic);
  g_test_add_func ("/nc/galaxy/shape_factor_intrinsic/basic", test_nc_galaxy_shape_factor_intrinsic_basic);
  g_test_add_func ("/nc/galaxy/shear_scatter/basic", test_nc_galaxy_shear_scatter_basic);
  g_test_add_func ("/nc/galaxy/shape_factor_wtg/basic", test_nc_galaxy_shape_factor_wtg_basic);
  g_test_add_func ("/nc/galaxy/shape_factor_spectral/basic", test_nc_galaxy_shape_factor_spectral_basic);
  g_test_add_func ("/nc/galaxy/shape_factor_moments_gauss/basic", test_nc_galaxy_shape_factor_moments_gauss_basic);
  g_test_add_func ("/nc/galaxy/shape_pop_gauss/basic", test_nc_galaxy_shape_pop_gauss_basic);
  g_test_add_func ("/nc/data/cluster_wl_factor/basic", test_nc_data_cluster_wl_factor_basic);

  g_test_run ();
}

void
test_ncm_timer_basic (void)
{
  NcmTimer *nt = ncm_timer_new ();
  NcmTimer *nt2;

  g_assert_true (nt != NULL);
  g_assert_true (NCM_IS_TIMER (nt));

  nt2 = ncm_timer_ref (nt);
  ncm_timer_clear (&nt2);
  g_assert_true (nt2 == NULL);

  g_assert_true (NCM_IS_TIMER (nt));

  NCM_TEST_FREE (ncm_timer_free, nt);
}

void
test_ncm_stamp_basic (void)
{
  NcmStamp *stamp = ncm_stamp_new ();
  NcmStamp *stamp2;

  g_assert_true (stamp != NULL);
  g_assert_true (NCM_IS_STAMP (stamp));

  stamp2 = ncm_stamp_ref (stamp);
  ncm_stamp_clear (&stamp2);
  g_assert_true (stamp2 == NULL);

  g_assert_true (NCM_IS_STAMP (stamp));

  NCM_TEST_FREE (ncm_stamp_free, stamp);
}

void
test_ncm_sbessel_ode_solver_basic (void)
{
  NcmSBesselOdeSolver *solver = ncm_sbessel_ode_solver_new ();
  NcmSBesselOdeSolver *solver2;

  g_assert_true (solver != NULL);
  g_assert_true (NCM_IS_SBESSEL_ODE_SOLVER (solver));

  solver2 = ncm_sbessel_ode_solver_ref (solver);
  ncm_sbessel_ode_solver_clear (&solver2);
  g_assert_true (solver2 == NULL);

  g_assert_true (NCM_IS_SBESSEL_ODE_SOLVER (solver));

  NCM_TEST_FREE (ncm_sbessel_ode_solver_free, solver);
}

void
test_ncm_sbessel_integrator_gl_basic (void)
{
  NcmSBesselIntegratorGL *sbigl = ncm_sbessel_integrator_gl_new (0, 10);
  NcmSBesselIntegratorGL *sbigl2;

  g_assert_true (sbigl != NULL);
  g_assert_true (NCM_IS_SBESSEL_INTEGRATOR_GL (sbigl));

  sbigl2 = ncm_sbessel_integrator_gl_ref (sbigl);
  ncm_sbessel_integrator_gl_clear (&sbigl2);
  g_assert_true (sbigl2 == NULL);

  g_assert_true (NCM_IS_SBESSEL_INTEGRATOR_GL (sbigl));

  NCM_TEST_FREE (ncm_sbessel_integrator_gl_free, sbigl);
}

void
test_ncm_sbessel_integrator_levin_basic (void)
{
  NcmSBesselIntegratorLevin *sbilv = ncm_sbessel_integrator_levin_new (0, 10);
  NcmSBesselIntegratorLevin *sbilv2;

  g_assert_true (sbilv != NULL);
  g_assert_true (NCM_IS_SBESSEL_INTEGRATOR_LEVIN (sbilv));

  sbilv2 = ncm_sbessel_integrator_levin_ref (sbilv);
  ncm_sbessel_integrator_levin_clear (&sbilv2);
  g_assert_true (sbilv2 == NULL);

  g_assert_true (NCM_IS_SBESSEL_INTEGRATOR_LEVIN (sbilv));

  NCM_TEST_FREE (ncm_sbessel_integrator_levin_free, sbilv);
}

void
test_ncm_fftlog_sbessel_j_basic (void)
{
  NcmFftlogSBesselJ *fftlog_jl = ncm_fftlog_sbessel_j_new (2, 0.0, 0.0, 1.0, 128);
  NcmFftlog *fftlog_jl2;

  g_assert_true (fftlog_jl != NULL);
  g_assert_true (NCM_IS_FFTLOG_SBESSEL_J (fftlog_jl));

  fftlog_jl2 = ncm_fftlog_ref (NCM_FFTLOG (fftlog_jl));
  ncm_fftlog_clear (&fftlog_jl2);
  g_assert_true (fftlog_jl2 == NULL);

  g_assert_true (NCM_IS_FFTLOG_SBESSEL_J (fftlog_jl));

  NCM_TEST_FREE (ncm_fftlog_free, NCM_FFTLOG (fftlog_jl));
}

void
test_ncm_bootstrap_basic (void)
{
  NcmBootstrap *bstrap = ncm_bootstrap_new ();
  NcmBootstrap *bstrap2;

  g_assert_true (bstrap != NULL);
  g_assert_true (NCM_IS_BOOTSTRAP (bstrap));

  bstrap2 = ncm_bootstrap_ref (bstrap);
  ncm_bootstrap_clear (&bstrap2);
  g_assert_true (bstrap2 == NULL);

  g_assert_true (NCM_IS_BOOTSTRAP (bstrap));

  NCM_TEST_FREE (ncm_bootstrap_free, bstrap);
}

void
test_ncm_stats_dist2d_spline_basic (void)
{
  NcmSpline2d *m2lnp  = ncm_spline2d_bicubic_notaknot_new ();
  NcmStatsDist2d *sd2 = NCM_STATS_DIST2D (ncm_stats_dist2d_spline_new (m2lnp));
  NcmStatsDist2d *sd2_2;

  g_assert_true (NCM_IS_STATS_DIST2D_SPLINE (sd2));

  sd2_2 = ncm_stats_dist2d_ref (sd2);
  ncm_stats_dist2d_clear (&sd2_2);
  g_assert_true (sd2_2 == NULL);

  ncm_spline2d_free (m2lnp);
  NCM_TEST_FREE (ncm_stats_dist2d_free, sd2);
}

void
test_ncm_stats_vec_basic (void)
{
  NcmStatsVec *svec = ncm_stats_vec_new (3, NCM_STATS_VEC_MEAN, FALSE);
  NcmStatsVec *svec2;

  g_assert_true (svec != NULL);
  g_assert_true (NCM_IS_STATS_VEC (svec));

  svec2 = ncm_stats_vec_ref (svec);
  ncm_stats_vec_clear (&svec2);
  g_assert_true (svec2 == NULL);

  g_assert_true (NCM_IS_STATS_VEC (svec));

  NCM_TEST_FREE (ncm_stats_vec_free, svec);
}

void
test_ncm_stats_acorr_basic (void)
{
  NcmStatsAcorr *acorr = ncm_stats_acorr_new (3);
  NcmStatsAcorr *acorr2;

  g_assert_true (acorr != NULL);
  g_assert_true (NCM_IS_STATS_ACORR (acorr));

  acorr2 = ncm_stats_acorr_ref (acorr);
  ncm_stats_acorr_clear (&acorr2);
  g_assert_true (acorr2 == NULL);

  g_assert_true (NCM_IS_STATS_ACORR (acorr));

  NCM_TEST_FREE (ncm_stats_acorr_free, acorr);
}

void
test_ncm_data_basic (void)
{
  NcmData *data = NCM_DATA (ncm_data_funnel_new ());
  NcmData *data2;

  g_assert_true (data != NULL);
  g_assert_true (NCM_IS_DATA (data));

  data2 = ncm_data_ref (data);
  ncm_data_clear (&data2);
  g_assert_true (data2 == NULL);

  g_assert_true (NCM_IS_DATA (data));

  NCM_TEST_FREE (ncm_data_free, data);
}

void
test_ncm_data_funnel_basic (void)
{
  NcmDataFunnel *funnel = ncm_data_funnel_new ();
  NcmDataFunnel *funnel2;

  g_assert_true (funnel != NULL);
  g_assert_true (NCM_IS_DATA_FUNNEL (funnel));

  funnel2 = ncm_data_funnel_ref (funnel);
  ncm_data_funnel_clear (&funnel2);
  g_assert_true (funnel2 == NULL);

  g_assert_true (NCM_IS_DATA_FUNNEL (funnel));

  NCM_TEST_FREE (ncm_data_funnel_free, funnel);
}

void
test_ncm_data_gaussmix2d_basic (void)
{
  NcmDataGaussMix2D *gm2d = ncm_data_gaussmix2d_new ();
  NcmDataGaussMix2D *gm2d2;

  g_assert_true (gm2d != NULL);
  g_assert_true (NCM_IS_DATA_GAUSSMIX2D (gm2d));

  gm2d2 = ncm_data_gaussmix2d_ref (gm2d);
  ncm_data_gaussmix2d_clear (&gm2d2);
  g_assert_true (gm2d2 == NULL);

  g_assert_true (NCM_IS_DATA_GAUSSMIX2D (gm2d));

  NCM_TEST_FREE (ncm_data_gaussmix2d_free, gm2d);
}

void
test_ncm_data_rosenbrock_basic (void)
{
  NcmDataRosenbrock *rosenbrock = ncm_data_rosenbrock_new ();
  NcmDataRosenbrock *rosenbrock2;

  g_assert_true (rosenbrock != NULL);
  g_assert_true (NCM_IS_DATA_ROSENBROCK (rosenbrock));

  rosenbrock2 = ncm_data_rosenbrock_ref (rosenbrock);
  ncm_data_rosenbrock_clear (&rosenbrock2);
  g_assert_true (rosenbrock2 == NULL);

  g_assert_true (NCM_IS_DATA_ROSENBROCK (rosenbrock));

  NCM_TEST_FREE (ncm_data_rosenbrock_free, rosenbrock);
}

void
test_ncm_dataset_basic (void)
{
  NcmDataset *dset = ncm_dataset_new ();
  NcmDataset *dset2;

  g_assert_true (dset != NULL);
  g_assert_true (NCM_IS_DATASET (dset));

  dset2 = ncm_dataset_ref (dset);
  ncm_dataset_clear (&dset2);
  g_assert_true (dset2 == NULL);

  g_assert_true (NCM_IS_DATASET (dset));

  NCM_TEST_FREE (ncm_dataset_free, dset);
}

void
test_ncm_fftlog_basic (void)
{
  NcmFftlog *fftlog = NCM_FFTLOG (ncm_fftlog_gausswin2_new (0.0, 0.0, 20.0, 1000));
  NcmFftlog *fftlog2;

  g_assert_true (fftlog != NULL);
  g_assert_true (NCM_IS_FFTLOG (fftlog));

  fftlog2 = ncm_fftlog_ref (fftlog);
  ncm_fftlog_clear (&fftlog2);
  g_assert_true (fftlog2 == NULL);

  g_assert_true (NCM_IS_FFTLOG (fftlog));

  NCM_TEST_FREE (ncm_fftlog_free, fftlog);
}

void
test_ncm_stats_rows_basic (void)
{
  NcmStatsRows *rows = ncm_stats_rows_new (2);
  NcmStatsRows *rows2;

  g_assert_true (rows != NULL);
  g_assert_true (NCM_IS_STATS_ROWS (rows));
  g_assert_cmpuint (ncm_stats_rows_get_ncols (rows), ==, 2);
  g_assert_cmpuint (ncm_stats_rows_get_nrows (rows), ==, 0);

  rows2 = ncm_stats_rows_ref (rows);
  ncm_stats_rows_clear (&rows2);
  g_assert_true (rows2 == NULL);

  g_assert_true (NCM_IS_STATS_ROWS (rows));

  NCM_TEST_FREE (ncm_stats_rows_free, rows);
}

void
test_ncm_mset_catalog_desc_basic (void)
{
  NcmModelMVND *model_mvnd = ncm_model_mvnd_new (2);
  NcmMSet *mset            = ncm_mset_new (NCM_MODEL (model_mvnd), NULL, NULL);
  NcmMSetCatalogDesc *desc;
  NcmMSetCatalogDesc *desc2;

  ncm_mset_param_set_all_ftype (mset, NCM_PARAM_TYPE_FREE);
  ncm_mset_prepare_fparam_map (mset);

  desc = ncm_mset_catalog_desc_new (mset, 1, FALSE, NULL, NULL, -1, NULL, NULL);

  g_assert_true (desc != NULL);
  g_assert_true (NCM_IS_MSET_CATALOG_DESC (desc));
  g_assert_cmpuint (ncm_mset_catalog_desc_ncols (desc), ==, 2);

  desc2 = ncm_mset_catalog_desc_ref (desc);
  ncm_mset_catalog_desc_clear (&desc2);
  g_assert_true (desc2 == NULL);

  g_assert_true (NCM_IS_MSET_CATALOG_DESC (desc));

  NCM_TEST_FREE (ncm_mset_catalog_desc_free, desc);
  ncm_mset_clear (&mset);
  ncm_model_mvnd_clear (&model_mvnd);
}

void
test_ncm_mset_catalog_storage_memory_basic (void)
{
  NcmMSetCatalogStorageMemory *storage_mem = ncm_mset_catalog_storage_memory_new ();
  NcmMSetCatalogStorage *storage           = NCM_MSET_CATALOG_STORAGE (storage_mem);
  NcmMSetCatalogStorageMemory *storage_mem2;
  NcmMSetCatalogStorage *storage2;

  g_assert_true (NCM_IS_MSET_CATALOG_STORAGE_MEMORY (storage_mem));
  g_assert_null (ncm_mset_catalog_storage_peek_desc (storage, NULL));

  storage_mem2 = ncm_mset_catalog_storage_memory_ref (storage_mem);
  ncm_mset_catalog_storage_memory_clear (&storage_mem2);
  g_assert_null (storage_mem2);

  storage2 = ncm_mset_catalog_storage_ref (storage);
  ncm_mset_catalog_storage_clear (&storage2);
  g_assert_null (storage2);

  ncm_mset_catalog_storage_free (ncm_mset_catalog_storage_ref (storage));

  g_assert_true (NCM_IS_MSET_CATALOG_STORAGE_MEMORY (storage_mem));

  NCM_TEST_FREE (ncm_mset_catalog_storage_memory_free, storage_mem);
}

void
test_ncm_mset_catalog_storage_fits_basic (void)
{
  gchar *tmpdir                           = g_dir_make_tmp ("test_ncm_generic_fits_XXXXXX", NULL);
  gchar *filename                         = g_build_filename (tmpdir, "catalog.fits", NULL);
  GError *error                           = NULL;
  NcmMSetCatalogStorageFits *storage_fits = ncm_mset_catalog_storage_fits_new (filename, FALSE, &error);
  NcmMSetCatalogStorage *storage          = NCM_MSET_CATALOG_STORAGE (storage_fits);
  NcmMSetCatalogStorageFits *storage_fits2;
  NcmMSetCatalogStorage *storage2;

  g_assert_no_error (error);
  g_assert_true (NCM_IS_MSET_CATALOG_STORAGE_FITS (storage_fits));
  g_assert_null (ncm_mset_catalog_storage_peek_desc (storage, &error));
  g_assert_no_error (error);
  g_assert_cmpstr (ncm_mset_catalog_storage_fits_peek_filename (storage_fits), ==, filename);
  g_assert_false (ncm_mset_catalog_storage_get_read_only (storage));

  storage_fits2 = ncm_mset_catalog_storage_fits_ref (storage_fits);
  ncm_mset_catalog_storage_fits_clear (&storage_fits2);
  g_assert_null (storage_fits2);

  storage2 = ncm_mset_catalog_storage_ref (storage);
  ncm_mset_catalog_storage_clear (&storage2);
  g_assert_null (storage2);

  ncm_mset_catalog_storage_free (ncm_mset_catalog_storage_ref (storage));

  g_assert_true (NCM_IS_MSET_CATALOG_STORAGE_FITS (storage_fits));

  NCM_TEST_FREE (ncm_mset_catalog_storage_fits_free, storage_fits);

  g_rmdir (tmpdir);
  g_free (filename);
  g_free (tmpdir);
}

void
test_ncm_sphere_nn (void)
{
  NcmSphereNN *snn = ncm_sphere_nn_new ();
  NcmSphereNN *snn2;

  g_assert_true (snn != NULL);
  g_assert_true (NCM_IS_SPHERE_NN (snn));

  snn2 = ncm_sphere_nn_ref (snn);
  ncm_sphere_nn_clear (&snn2);
  g_assert_true (snn2 == NULL);

  g_assert_true (NCM_IS_SPHERE_NN (snn));

  NCM_TEST_FREE (ncm_sphere_nn_free, snn);
}

void
test_ncm_sphere_xi (void)
{
  NcmSphereXi *sxi = ncm_sphere_xi_new (NULL, 10);
  NcmSphereXi *sxi2;

  g_assert_true (sxi != NULL);
  g_assert_true (NCM_IS_SPHERE_XI (sxi));

  sxi2 = ncm_sphere_xi_ref (sxi);
  ncm_sphere_xi_clear (&sxi2);
  g_assert_true (sxi2 == NULL);

  g_assert_true (NCM_IS_SPHERE_XI (sxi));

  NCM_TEST_FREE (ncm_sphere_xi_free, sxi);
}

void
test_ncm_mpi_job_basic (void)
{
  NcmMPIJob *mpi_job = NCM_MPI_JOB (ncm_mpi_job_test_new ());
  NcmMPIJob *mpi_job2;

  g_assert_true (mpi_job != NULL);
  g_assert_true (NCM_IS_MPI_JOB (mpi_job));

  mpi_job2 = ncm_mpi_job_ref (mpi_job);
  ncm_mpi_job_clear (&mpi_job2);
  g_assert_true (mpi_job2 == NULL);

  g_assert_true (NCM_IS_MPI_JOB (mpi_job));

  NCM_TEST_FREE (ncm_mpi_job_free, mpi_job);
}

void
test_ncm_mpi_job_test_basic (void)
{
  NcmMPIJobTest *mpi_job = ncm_mpi_job_test_new ();
  NcmMPIJobTest *mpi_job2;

  g_assert_true (mpi_job != NULL);
  g_assert_true (NCM_IS_MPI_JOB_TEST (mpi_job));

  mpi_job2 = ncm_mpi_job_test_ref (mpi_job);
  ncm_mpi_job_test_clear (&mpi_job2);
  g_assert_true (mpi_job2 == NULL);

  g_assert_true (NCM_IS_MPI_JOB_TEST (mpi_job));

  NCM_TEST_FREE (ncm_mpi_job_test_free, mpi_job);
}

void
test_ncm_mpi_job_fit_basic (void)
{
  NcmMSet *mset             = ncm_mset_empty_new ();
  NcmData *data             = NCM_DATA (ncm_data_funnel_new ());
  NcmDataset *dset          = ncm_dataset_new_list (data, NULL);
  NcmLikelihood *likelihood = ncm_likelihood_new (dset);
  NcmFit *fit               = ncm_fit_factory (NCM_FIT_TYPE_GSL_MMS, NULL, likelihood, mset, NCM_FIT_GRAD_NUMDIFF_FORWARD);
  NcmMPIJobFit *mpi_job     = ncm_mpi_job_fit_new (fit, NULL);
  NcmMPIJobFit *mpi_job2;

  g_assert_true (mpi_job != NULL);
  g_assert_true (NCM_IS_MPI_JOB_FIT (mpi_job));

  mpi_job2 = ncm_mpi_job_fit_ref (mpi_job);
  ncm_mpi_job_fit_clear (&mpi_job2);
  g_assert_true (mpi_job2 == NULL);

  g_assert_true (NCM_IS_MPI_JOB_FIT (mpi_job));

  NCM_TEST_FREE (ncm_mpi_job_fit_free, mpi_job);

  NCM_TEST_FREE (ncm_fit_free, fit);
  NCM_TEST_FREE (ncm_likelihood_free, likelihood);
  NCM_TEST_FREE (ncm_dataset_free, dset);
  NCM_TEST_FREE (ncm_data_free, data);
  NCM_TEST_FREE (ncm_mset_free, mset);
}

void
test_ncm_mpi_job_mcmc_basic (void)
{
  NcmMSet *mset             = ncm_mset_empty_new ();
  NcmData *data             = NCM_DATA (ncm_data_funnel_new ());
  NcmDataset *dset          = ncm_dataset_new_list (data, NULL);
  NcmLikelihood *likelihood = ncm_likelihood_new (dset);
  NcmFit *fit               = ncm_fit_factory (NCM_FIT_TYPE_GSL_MMS, NULL, likelihood, mset, NCM_FIT_GRAD_NUMDIFF_FORWARD);
  NcmMPIJobMCMC *mpi_job    = ncm_mpi_job_mcmc_new (fit, NULL);
  NcmMPIJobMCMC *mpi_job2;

  g_assert_true (mpi_job != NULL);
  g_assert_true (NCM_IS_MPI_JOB_MCMC (mpi_job));

  mpi_job2 = ncm_mpi_job_mcmc_ref (mpi_job);
  ncm_mpi_job_mcmc_clear (&mpi_job2);
  g_assert_true (mpi_job2 == NULL);

  g_assert_true (NCM_IS_MPI_JOB_MCMC (mpi_job));

  NCM_TEST_FREE (ncm_mpi_job_mcmc_free, mpi_job);

  NCM_TEST_FREE (ncm_fit_free, fit);
  NCM_TEST_FREE (ncm_likelihood_free, likelihood);
  NCM_TEST_FREE (ncm_dataset_free, dset);
  NCM_TEST_FREE (ncm_data_free, data);
  NCM_TEST_FREE (ncm_mset_free, mset);
}

void
test_ncm_mpi_job_feval_basic (void)
{
  NcmMSet *mset             = ncm_mset_empty_new ();
  NcmData *data             = NCM_DATA (ncm_data_funnel_new ());
  NcmDataset *dset          = ncm_dataset_new_list (data, NULL);
  NcmLikelihood *likelihood = ncm_likelihood_new (dset);
  NcmFit *fit               = ncm_fit_factory (NCM_FIT_TYPE_GSL_MMS, NULL, likelihood, mset, NCM_FIT_GRAD_NUMDIFF_FORWARD);
  NcmMPIJobFEval *mpi_job   = ncm_mpi_job_feval_new (fit, NULL);
  NcmMPIJobFEval *mpi_job2;

  g_assert_true (mpi_job != NULL);
  g_assert_true (NCM_IS_MPI_JOB_FEVAL (mpi_job));

  mpi_job2 = ncm_mpi_job_feval_ref (mpi_job);
  ncm_mpi_job_feval_clear (&mpi_job2);
  g_assert_true (mpi_job2 == NULL);

  g_assert_true (NCM_IS_MPI_JOB_FEVAL (mpi_job));

  NCM_TEST_FREE (ncm_mpi_job_feval_free, mpi_job);

  NCM_TEST_FREE (ncm_fit_free, fit);
  NCM_TEST_FREE (ncm_likelihood_free, likelihood);
  NCM_TEST_FREE (ncm_dataset_free, dset);
  NCM_TEST_FREE (ncm_data_free, data);
  NCM_TEST_FREE (ncm_mset_free, mset);
}

void
test_ncm_spline_bspline_basic (void)
{
  NcmSplineBSpline *sbs = ncm_spline_bspline_new (NCM_SPLINE_BSPLINE_DEFAULT_ORDER);
  NcmSplineBSpline *sbs2;

  g_assert_true (sbs != NULL);
  g_assert_true (NCM_IS_SPLINE_BSPLINE (sbs));
  g_assert_cmpuint (ncm_spline_bspline_get_order (sbs), ==, NCM_SPLINE_BSPLINE_DEFAULT_ORDER);

  ncm_spline_bspline_set_order (sbs, 6);
  g_assert_cmpuint (ncm_spline_bspline_get_order (sbs), ==, 6);

  sbs2 = NCM_SPLINE_BSPLINE (ncm_spline_ref (NCM_SPLINE (sbs)));
  ncm_spline_clear ((NcmSpline **) &sbs2);
  g_assert_true (sbs2 == NULL);

  g_assert_true (NCM_IS_SPLINE_BSPLINE (sbs));

  NCM_TEST_FREE (ncm_spline_free, NCM_SPLINE (sbs));
}

void
test_ncm_bspline_basic (void)
{
  NcmVector *knots          = ncm_vector_new (5);
  NcmVector *control_points = ncm_vector_new (3);
  NcmBSpline *bs, *bs2;

  ncm_vector_set (knots, 0, 0.0);
  ncm_vector_set (knots, 1, 0.0);
  ncm_vector_set (knots, 2, 1.0);
  ncm_vector_set (knots, 3, 2.0);
  ncm_vector_set (knots, 4, 2.0);
  ncm_vector_set_all (control_points, 1.0);

  bs = ncm_bspline_new (2, knots, control_points);

  ncm_vector_free (knots);
  ncm_vector_free (control_points);

  g_assert_true (bs != NULL);
  g_assert_true (NCM_IS_BSPLINE (bs));
  g_assert_cmpuint (ncm_bspline_get_order (bs), ==, 2);

  bs2 = ncm_bspline_ref (bs);
  ncm_bspline_clear (&bs2);
  g_assert_true (bs2 == NULL);

  g_assert_true (NCM_IS_BSPLINE (bs));

  NCM_TEST_FREE (ncm_bspline_free, bs);
}

void
test_ncm_spline_hermite_basic (void)
{
  NcmSplineHermite *sh = ncm_spline_hermite_new ();
  NcmSplineHermite *sh2;

  g_assert_true (sh != NULL);
  g_assert_true (NCM_IS_SPLINE_HERMITE (sh));
  g_assert_null (ncm_spline_hermite_peek_d1v (sh));
  g_assert_null (ncm_spline_hermite_peek_d2v (sh));

  sh2 = NCM_SPLINE_HERMITE (ncm_spline_ref (NCM_SPLINE (sh)));
  ncm_spline_clear ((NcmSpline **) &sh2);
  g_assert_true (sh2 == NULL);

  g_assert_true (NCM_IS_SPLINE_HERMITE (sh));

  NCM_TEST_FREE (ncm_spline_free, NCM_SPLINE (sh));
}

void
test_ncm_powspec_analytic_basic (void)
{
  NcmPowspecAnalytic *psa = ncm_powspec_analytic_new (NCM_POWSPEC_ANALYTIC_SHAPE_BBKS,
                                                      NCM_POWSPEC_ANALYTIC_GROWTH_LCDM);
  NcmPowspecAnalytic *psa2;

  g_assert_true (psa != NULL);
  g_assert_true (NCM_IS_POWSPEC_ANALYTIC (psa));

  psa2 = ncm_powspec_analytic_ref (psa);
  ncm_powspec_analytic_clear (&psa2);
  g_assert_true (psa2 == NULL);

  g_assert_true (NCM_IS_POWSPEC_ANALYTIC (psa));

  ncm_powspec_analytic_free (psa);

  {
    NcmPowspecAnalytic *full = ncm_powspec_analytic_new_full (NCM_POWSPEC_ANALYTIC_SHAPE_RATIONAL,
                                                              NCM_POWSPEC_ANALYTIC_GROWTH_RATIONAL,
                                                              1.0e7, 0.96, 0.1, 0.3);

    g_assert_true (NCM_IS_POWSPEC_ANALYTIC (full));
    ncm_powspec_analytic_free (full);
  }
}

void
test_ncm_powspec_spline2d_basic (void)
{
  gdouble x[6]      = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0};
  gdouble y[7]      = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
  gdouble z[42]     = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, };
  NcmVector *xv     = ncm_vector_new_data_static (x, 6, 1);
  NcmVector *yv     = ncm_vector_new_data_static (y, 7, 1);
  NcmMatrix *zm     = ncm_matrix_new_data_static (z, 7, 6);
  NcmSpline *sc     = NCM_SPLINE (ncm_spline_cubic_notaknot_new ());
  NcmSpline2d *sb2d = ncm_spline2d_bicubic_new (sc);

  ncm_spline2d_set (NCM_SPLINE2D (sb2d), xv, yv, zm, FALSE);

  {
    NcmPowspecSpline2d *ps_s2d = ncm_powspec_spline2d_new (NCM_SPLINE2D (sb2d));
    NcmPowspecSpline2d *ps_s2d2;

    g_assert_true (ps_s2d != NULL);
    g_assert_true (NCM_IS_POWSPEC_SPLINE2D (ps_s2d));

    ps_s2d2 = ncm_powspec_spline2d_ref (ps_s2d);
    ncm_powspec_spline2d_clear (&ps_s2d2);
    g_assert_true (ps_s2d2 == NULL);

    g_assert_true (NCM_IS_POWSPEC_SPLINE2D (ps_s2d));

    ncm_vector_free (xv);
    ncm_vector_free (yv);
    ncm_matrix_free (zm);
    ncm_spline_free (NCM_SPLINE (sc));

    NCM_TEST_FREE (ncm_powspec_spline2d_free, ps_s2d);
    NCM_TEST_FREE (ncm_spline2d_free, NCM_SPLINE2D (sb2d));
  }
}

void
test_ncm_pln1d_basic (void)
{
  NcmPLN1D *pln1d = ncm_pln1d_new (60);
  NcmPLN1D *pln1d2;

  g_assert_true (pln1d != NULL);
  g_assert_true (NCM_IS_PLN1D (pln1d));

  pln1d2 = ncm_pln1d_ref (pln1d);
  ncm_pln1d_clear (&pln1d2);
  g_assert_true (pln1d2 == NULL);

  g_assert_true (NCM_IS_PLN1D (pln1d));

  NCM_TEST_FREE (ncm_pln1d_free, pln1d);
}

void
test_ncm_function_cache_basic (void)
{
  NcmFunctionCache *cache = ncm_function_cache_new (1, 0.0, 1.0e-7);
  NcmFunctionCache *cache2;

  g_assert_true (NCM_IS_FUNCTION_CACHE (cache));

  cache2 = ncm_function_cache_ref (cache);
  ncm_function_cache_clear (&cache2);
  g_assert_true (cache2 == NULL);

  g_assert_true (NCM_IS_FUNCTION_CACHE (cache));

  NCM_TEST_FREE (ncm_function_cache_free, cache);
}

void
test_ncm_iset_basic (void)
{
  NcmISet *iset = ncm_iset_new (5);
  NcmISet *iset2;

  g_assert_true (NCM_IS_ISET (iset));

  iset2 = ncm_iset_ref (iset);
  ncm_iset_clear (&iset2);
  g_assert_true (iset2 == NULL);

  g_assert_true (NCM_IS_ISET (iset));

  NCM_TEST_FREE (ncm_iset_free, iset);
}

void
test_nc_halo_position_basic (void)
{
  NcHaloPosition *hp;
  NcHaloPosition *hp2;
  NcDistance *dist = nc_distance_new (1100.0);
  NcHICosmo *cosmo = NC_HICOSMO (nc_hicosmo_de_xcdm_new ());

  nc_distance_prepare (dist, cosmo);

  hp = nc_halo_position_new (dist);

  g_assert_true (hp != NULL);
  g_assert_true (NC_IS_HALO_POSITION (hp));

  hp2 = nc_halo_position_ref (hp);
  nc_halo_position_clear (&hp2);
  g_assert_true (hp2 == NULL);

  g_assert_true (NC_IS_HALO_POSITION (hp));

  nc_distance_clear (&dist);
  nc_hicosmo_clear (&cosmo);
  NCM_TEST_FREE (nc_halo_position_free, hp);
}

void
test_nc_wl_cluster_lens_basic (void)
{
  NcDistance *dist = nc_distance_new (3.0);
  NcWLClusterLens *lens;
  NcWLClusterLens *lens2;

  lens = nc_wl_cluster_lens_new (dist);

  g_assert_true (lens != NULL);
  g_assert_true (NC_IS_WL_CLUSTER_LENS (lens));
  g_assert_true (nc_wl_cluster_lens_peek_distance (lens) == dist);

  lens2 = nc_wl_cluster_lens_ref (lens);
  nc_wl_cluster_lens_clear (&lens2);
  g_assert_true (lens2 == NULL);

  g_assert_true (NC_IS_WL_CLUSTER_LENS (lens));

  nc_distance_clear (&dist);
  NCM_TEST_FREE (nc_wl_cluster_lens_free, lens);
}

void
test_nc_galaxy_halo_wl_basic (void)
{
  NcDistance *dist      = nc_distance_new (3.0);
  NcWLClusterLens *lens = nc_wl_cluster_lens_new (dist);
  NcGalaxyHaloWLData *data;
  NcGalaxyHaloWL *hwl;
  NcGalaxyHaloWL *hwl2;

  hwl = nc_galaxy_halo_wl_new (lens);

  g_assert_true (hwl != NULL);
  g_assert_true (NC_IS_GALAXY_HALO_WL (hwl));
  g_assert_true (nc_galaxy_halo_wl_peek_lens (hwl) == lens);

  hwl2 = nc_galaxy_halo_wl_ref (hwl);
  nc_galaxy_halo_wl_clear (&hwl2);
  g_assert_true (hwl2 == NULL);

  g_assert_true (NC_IS_GALAXY_HALO_WL (hwl));

  data = nc_galaxy_halo_wl_data_new ();
  g_assert_true (nc_galaxy_halo_wl_data_ref (data) == data);
  nc_galaxy_halo_wl_data_unref (data);
  nc_galaxy_halo_wl_data_unref (data);

  nc_wl_cluster_lens_free (lens);
  nc_distance_clear (&dist);
  NCM_TEST_FREE (nc_galaxy_halo_wl_free, hwl);
}

void
test_nc_hicosmo_qgw_basic (void)
{
  NcHICosmoQGW *qgw = nc_hicosmo_qgw_new ();

  g_assert_true (qgw != NULL);
  g_assert_true (NC_IS_HICOSMO_QGW (qgw));

  NCM_TEST_FREE (nc_hicosmo_free, NC_HICOSMO (qgw));
}

void
test_nc_hcosmo_bi_basic (void)
{
  NcHCosmoBI *cosmo = nc_hcosmo_bi_new ();
  NcHCosmoBI *cosmo2;

  g_assert_true (NC_IS_HCOSMO_BI (cosmo));

  cosmo2 = nc_hcosmo_bi_ref (cosmo);
  nc_hcosmo_bi_clear (&cosmo2);
  g_assert_true (cosmo2 == NULL);

  g_assert_true (NC_IS_HCOSMO_BI (cosmo));

  NCM_TEST_FREE (nc_hcosmo_bi_free, cosmo);
}

void
test_nc_hcosmo_bi_dist_basic (void)
{
  NcHCosmoBIDist *dist = nc_hcosmo_bi_dist_new (0.1);
  NcHCosmoBIDist *dist2;

  g_assert_true (NC_IS_HCOSMO_BI_DIST (dist));

  dist2 = nc_hcosmo_bi_dist_ref (dist);
  nc_hcosmo_bi_dist_clear (&dist2);
  g_assert_true (dist2 == NULL);

  g_assert_true (NC_IS_HCOSMO_BI_DIST (dist));

  NCM_TEST_FREE (nc_hcosmo_bi_dist_free, dist);
}

void
test_nc_data_hcosmo_bi_dist_mu_basic (void)
{
  NcHCosmoBIDist *dist      = nc_hcosmo_bi_dist_new (0.1);
  NcDataHCosmoBIDistMu *dmu = nc_data_hcosmo_bi_dist_mu_new (dist);
  NcDataHCosmoBIDistMu *dmu2;

  g_assert_true (NC_IS_DATA_HCOSMO_BI_DIST_MU (dmu));

  dmu2 = nc_data_hcosmo_bi_dist_mu_ref (dmu);
  nc_data_hcosmo_bi_dist_mu_clear (&dmu2);
  g_assert_true (dmu2 == NULL);

  g_assert_true (NC_IS_DATA_HCOSMO_BI_DIST_MU (dmu));

  nc_hcosmo_bi_dist_free (dist);
  NCM_TEST_FREE (nc_data_hcosmo_bi_dist_mu_free, dmu);
}

void
test_nc_dist_mu_obs_basic (void)
{
  NcDistMuObs *obs = nc_dist_mu_obs_new (3, NULL);
  NcDistMuObs *obs2;

  g_assert_true (NC_IS_DIST_MU_OBS (obs));

  obs2 = nc_dist_mu_obs_ref (obs);
  nc_dist_mu_obs_clear (&obs2);
  g_assert_true (obs2 == NULL);

  g_assert_true (NC_IS_DIST_MU_OBS (obs));

  NCM_TEST_FREE (nc_dist_mu_obs_free, obs);
}

void
test_nc_dist_mu_nuisance_basic (void)
{
  NcDistMuNuisance *nuisance = nc_dist_mu_nuisance_new (2);
  NcDistMuNuisance *nuisance2;

  g_assert_true (NC_IS_DIST_MU_NUISANCE (nuisance));

  nuisance2 = nc_dist_mu_nuisance_ref (nuisance);
  nc_dist_mu_nuisance_clear (&nuisance2);
  g_assert_true (nuisance2 == NULL);

  g_assert_true (NC_IS_DIST_MU_NUISANCE (nuisance));

  NCM_TEST_FREE (nc_dist_mu_nuisance_free, nuisance);
}

void
test_nc_observer_velocity_basic (void)
{
  NcObserverVelocity *ov = nc_observer_velocity_new ();
  NcObserverVelocity *ov2;

  g_assert_true (NC_IS_OBSERVER_VELOCITY (ov));

  ov2 = nc_observer_velocity_ref (ov);
  nc_observer_velocity_clear (&ov2);
  g_assert_true (ov2 == NULL);

  g_assert_true (NC_IS_OBSERVER_VELOCITY (ov));

  NCM_TEST_FREE (nc_observer_velocity_free, ov);
}

void
test_nc_data_cluster_mass_rich_basic (void)
{
  NcDataClusterMassRich *dcmr = nc_data_cluster_mass_rich_new ();
  NcDataClusterMassRich *dcmr2;

  g_assert_true (dcmr != NULL);
  g_assert_true (NC_IS_DATA_CLUSTER_MASS_RICH (dcmr));

  dcmr2 = nc_data_cluster_mass_rich_ref (dcmr);
  nc_data_cluster_mass_rich_clear (&dcmr2);
  g_assert_true (dcmr2 == NULL);

  g_assert_true (NC_IS_DATA_CLUSTER_MASS_RICH (dcmr));

  NCM_TEST_FREE (nc_data_cluster_mass_rich_free, dcmr);
}

void
test_nc_data_cluster_mass_rich_count_basic (void)
{
  NcDataClusterMassRichCount *dmrc = nc_data_cluster_mass_rich_count_new ();
  NcDataClusterMassRichCount *dmrc2;

  g_assert_true (dmrc != NULL);
  g_assert_true (NC_IS_DATA_CLUSTER_MASS_RICH_COUNT (dmrc));

  dmrc2 = nc_data_cluster_mass_rich_count_ref (dmrc);
  nc_data_cluster_mass_rich_count_clear (&dmrc2);
  g_assert_true (dmrc2 == NULL);

  g_assert_true (NC_IS_DATA_CLUSTER_MASS_RICH_COUNT (dmrc));

  NCM_TEST_FREE (nc_data_cluster_mass_rich_count_free, dmrc);
}

void
test_nc_distance_basic (void)
{
  NcDistance *dist = nc_distance_new (6.0);
  NcDistance *dist2;

  g_assert_true (dist != NULL);
  g_assert_true (NC_IS_DISTANCE (dist));

  dist2 = nc_distance_ref (dist);
  nc_distance_clear (&dist2);
  g_assert_true (dist2 == NULL);

  g_assert_true (NC_IS_DISTANCE (dist));

  NCM_TEST_FREE (nc_distance_free, dist);
}

void
test_nc_growth_func_basic (void)
{
  NcGrowthFunc *gf = nc_growth_func_new ();
  NcGrowthFunc *gf2;

  g_assert_true (gf != NULL);
  g_assert_true (NC_IS_GROWTH_FUNC (gf));

  gf2 = nc_growth_func_ref (gf);
  nc_growth_func_clear (&gf2);
  g_assert_true (gf2 == NULL);

  g_assert_true (NC_IS_GROWTH_FUNC (gf));

  NCM_TEST_FREE (nc_growth_func_free, gf);
}

void
test_nc_transfer_func_basic (void)
{
  NcTransferFunc *tf = NC_TRANSFER_FUNC (nc_transfer_func_eh_new ());
  NcTransferFunc *tf2;

  g_assert_true (tf != NULL);
  g_assert_true (NC_IS_TRANSFER_FUNC (tf));

  tf2 = nc_transfer_func_ref (tf);
  nc_transfer_func_clear (&tf2);
  g_assert_true (tf2 == NULL);

  g_assert_true (NC_IS_TRANSFER_FUNC (tf));

  NCM_TEST_FREE (nc_transfer_func_free, tf);
}

void
test_nc_de_cont_basic (void)
{
  NcDECont *dec = nc_de_cont_new (0.3, 0.7, 0.01, 0.01);
  NcDECont *dec2;

  g_assert_true (dec != NULL);
  g_assert_true (NC_IS_DE_CONT (dec));

  dec2 = nc_de_cont_ref (dec);
  nc_de_cont_clear (&dec2);
  g_assert_true (dec2 == NULL);

  g_assert_true (NC_IS_DE_CONT (dec));

  nc_de_cont_set_k (dec, 0.1);
  g_assert_cmpfloat (nc_de_cont_get_k (dec), ==, 0.1);

  NCM_TEST_FREE (nc_de_cont_free, dec);
}

void
test_nc_galaxy_wl_obs_basic (void)
{
  GStrv names        = g_strsplit ("e1 e2 ra dec z sz", " ", -1);
  NcGalaxyWLObs *gwl = nc_galaxy_wl_obs_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET, NC_GALAXY_WL_OBS_COORD_CELESTIAL, 100, names, test_double_cols, g_strv_length (names));
  NcGalaxyWLObs *gwl2;

  g_assert_true (gwl != NULL);
  g_assert_true (NC_IS_GALAXY_WL_OBS (gwl));

  gwl2 = nc_galaxy_wl_obs_ref (gwl);
  nc_galaxy_wl_obs_clear (&gwl2);
  g_assert_true (gwl2 == NULL);

  g_assert_true (NC_IS_GALAXY_WL_OBS (gwl));

  NCM_TEST_FREE (nc_galaxy_wl_obs_free, gwl);
  g_strfreev (names);
}

void
test_nc_hipert_adiab_basic (void)
{
  NcHIPertAdiab *adiab = nc_hipert_adiab_new ();
  NcHIPertAdiab *adiab2;

  g_assert_true (adiab != NULL);
  g_assert_true (NC_IS_HIPERT_ADIAB (adiab));

  adiab2 = nc_hipert_adiab_ref (adiab);
  nc_hipert_adiab_clear (&adiab2);
  g_assert_true (adiab2 == NULL);

  g_assert_true (NC_IS_HIPERT_ADIAB (adiab));

  nc_hipert_adiab_set_k (adiab, 0.1);
  g_assert_cmpfloat (nc_hipert_adiab_get_k (adiab), ==, 0.1);

  NCM_TEST_FREE (nc_hipert_adiab_free, adiab);
}

void
test_nc_hipert_em_basic (void)
{
  NcHIPertEM *em = nc_hipert_em_new ();
  NcHIPertEM *em2;

  g_assert_true (em != NULL);
  g_assert_true (NC_IS_HIPERT_EM (em));

  em2 = nc_hipert_em_ref (em);
  nc_hipert_em_clear (&em2);
  g_assert_true (em2 == NULL);

  g_assert_true (NC_IS_HIPERT_EM (em));

  nc_hipert_em_set_k (em, 0.1);
  g_assert_cmpfloat (nc_hipert_em_get_k (em), ==, 0.1);

  NCM_TEST_FREE (nc_hipert_em_free, em);
}

void
test_nc_hipert_gw_basic (void)
{
  NcHIPertGW *gw = nc_hipert_gw_new ();
  NcHIPertGW *gw2;

  g_assert_true (gw != NULL);
  g_assert_true (NC_IS_HIPERT_GW (gw));

  gw2 = nc_hipert_gw_ref (gw);
  nc_hipert_gw_clear (&gw2);
  g_assert_true (gw2 == NULL);

  g_assert_true (NC_IS_HIPERT_GW (gw));

  nc_hipert_gw_set_k (gw, 0.1);
  g_assert_cmpfloat (nc_hipert_gw_get_k (gw), ==, 0.1);

  NCM_TEST_FREE (nc_hipert_gw_free, gw);
}

void
test_nc_hipert_two_fluids_basic (void)
{
  NcHIPertTwoFluids *tf = nc_hipert_two_fluids_new ();
  NcHIPertTwoFluids *tf2;

  g_assert_true (tf != NULL);
  g_assert_true (NC_IS_HIPERT_TWO_FLUIDS (tf));

  tf2 = nc_hipert_two_fluids_ref (tf);
  nc_hipert_two_fluids_clear (&tf2);
  g_assert_true (tf2 == NULL);

  g_assert_true (NC_IS_HIPERT_TWO_FLUIDS (tf));

  NCM_TEST_FREE (nc_hipert_two_fluids_free, tf);
}

void
test_nc_hiprim_two_fluids_basic (void)
{
  NcHIPrimTwoFluids *tf = nc_hiprim_two_fluids_new ();
  NcHIPrimTwoFluids *tf2;

  g_assert_true (tf != NULL);
  g_assert_true (NC_IS_HIPRIM_TWO_FLUIDS (tf));

  tf2 = nc_hiprim_two_fluids_ref (tf);
  nc_hiprim_two_fluids_clear (&tf2);
  g_assert_true (tf2 == NULL);

  g_assert_true (NC_IS_HIPRIM_TWO_FLUIDS (tf));

  NCM_TEST_FREE (nc_hiprim_two_fluids_free, tf);
}

void
test_nc_halo_mass_summary_basic (void)
{
  NcHaloMassSummary *hms = NC_HALO_MASS_SUMMARY (nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0));
  NcHaloMassSummary *hms2;

  g_assert_true (hms != NULL);
  g_assert_true (NC_IS_HALO_MASS_SUMMARY (hms));

  hms2 = nc_halo_mass_summary_ref (hms);
  nc_halo_mass_summary_clear (&hms2);
  g_assert_true (hms2 == NULL);

  g_assert_true (NC_IS_HALO_MASS_SUMMARY (hms));

  NCM_TEST_FREE (nc_halo_mass_summary_free, hms);
}

void
test_nc_halo_cm_param_basic (void)
{
  NcHaloCMParam *hmp = nc_halo_cm_param_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0);
  NcHaloCMParam *hmp2;

  g_assert_true (hmp != NULL);
  g_assert_true (NC_IS_HALO_CM_PARAM (hmp));

  hmp2 = nc_halo_cm_param_ref (hmp);
  nc_halo_cm_param_clear (&hmp2);
  g_assert_true (hmp2 == NULL);

  g_assert_true (NC_IS_HALO_CM_PARAM (hmp));

  NCM_TEST_FREE (nc_halo_cm_param_free, hmp);
}

void
test_nc_halo_cm_klypin11_basic (void)
{
  NcHaloCMKlypin11 *hcmk = nc_halo_cm_klypin11_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0);
  NcHaloCMKlypin11 *hcmk2;

  g_assert_true (hcmk != NULL);
  g_assert_true (NC_IS_HALO_CM_KLYPIN11 (hcmk));

  hcmk2 = nc_halo_cm_klypin11_ref (hcmk);
  nc_halo_cm_klypin11_clear (&hcmk2);
  g_assert_true (hcmk2 == NULL);

  g_assert_true (NC_IS_HALO_CM_KLYPIN11 (hcmk));

  NCM_TEST_FREE (nc_halo_cm_klypin11_free, hcmk);
}

void
test_nc_halo_cm_duffy08_basic (void)
{
  NcHaloCMDuffy08 *hcmd = nc_halo_cm_duffy08_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0);
  NcHaloCMDuffy08 *hcmd2;

  g_assert_true (hcmd != NULL);
  g_assert_true (NC_IS_HALO_CM_DUFFY08 (hcmd));

  hcmd2 = nc_halo_cm_duffy08_ref (hcmd);
  nc_halo_cm_duffy08_clear (&hcmd2);
  g_assert_true (hcmd2 == NULL);

  g_assert_true (NC_IS_HALO_CM_DUFFY08 (hcmd));

  NCM_TEST_FREE (nc_halo_cm_duffy08_free, hcmd);
}

void
test_nc_halo_cm_bhattacharya13_basic (void)
{
  NcDistance *dist        = nc_distance_new (1100.0);
  NcTransferFunc *tf      = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml      = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));
  NcmPowspecFilter *psf   = ncm_powspec_filter_new (NCM_POWSPEC (ps_ml), NCM_POWSPEC_FILTER_TYPE_TOPHAT);
  NcMultiplicityFunc *mf  = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new ());
  NcHaloMassFunction *hmf = nc_halo_mass_function_new (dist, psf, mf);
  NcGrowthFunc *gf        = nc_growth_func_new ();
  NcHaloCMBhattacharya13 *hcmb;
  NcHaloCMBhattacharya13 *hcmb2;

  nc_multiplicity_func_set_mdef (mf, NC_MULTIPLICITY_FUNC_MASS_DEF_CRITICAL);
  nc_multiplicity_func_set_Delta (mf, 200.0);

  hcmb = nc_halo_cm_bhattacharya13_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0, hmf, gf);

  g_assert_true (hcmb != NULL);
  g_assert_true (NC_IS_HALO_CM_BHATTACHARYA13 (hcmb));

  hcmb2 = nc_halo_cm_bhattacharya13_ref (hcmb);
  nc_halo_cm_bhattacharya13_clear (&hcmb2);
  g_assert_true (hcmb2 == NULL);

  g_assert_true (NC_IS_HALO_CM_BHATTACHARYA13 (hcmb));

  nc_distance_clear (&dist);
  nc_transfer_func_clear (&tf);
  nc_powspec_ml_clear (&ps_ml);
  ncm_powspec_filter_clear (&psf);
  nc_multiplicity_func_clear (&mf);
  nc_halo_mass_function_clear (&hmf);
  nc_growth_func_clear (&gf);

  NCM_TEST_FREE (nc_halo_cm_bhattacharya13_free, hcmb);
}

void
test_nc_halo_cm_ludlow16_basic (void)
{
  NcDistance *dist        = nc_distance_new (1100.0);
  NcTransferFunc *tf      = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml      = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));
  NcmPowspecFilter *psf   = ncm_powspec_filter_new (NCM_POWSPEC (ps_ml), NCM_POWSPEC_FILTER_TYPE_TOPHAT);
  NcMultiplicityFunc *mf  = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new_full (NC_MULTIPLICITY_FUNC_MASS_DEF_CRITICAL, 200.0));
  NcHaloMassFunction *hmf = nc_halo_mass_function_new (dist, psf, mf);
  NcGrowthFunc *gf        = nc_growth_func_new ();
  NcHaloCMLudlow16 *hcml  = nc_halo_cm_ludlow16_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0, hmf, gf);
  NcHaloCMLudlow16 *hcml2;

  g_assert_true (hcml != NULL);
  g_assert_true (NC_IS_HALO_CM_LUDLOW16 (hcml));

  hcml2 = nc_halo_cm_ludlow16_ref (hcml);
  nc_halo_cm_ludlow16_clear (&hcml2);
  g_assert_true (hcml2 == NULL);

  g_assert_true (NC_IS_HALO_CM_LUDLOW16 (hcml));

  nc_distance_clear (&dist);
  nc_transfer_func_clear (&tf);
  nc_powspec_ml_clear (&ps_ml);
  ncm_powspec_filter_clear (&psf);
  nc_multiplicity_func_clear (&mf);
  nc_halo_mass_function_clear (&hmf);
  nc_growth_func_clear (&gf);

  NCM_TEST_FREE (nc_halo_cm_ludlow16_free, hcml);
}

void
test_nc_halo_cm_diemer15_basic (void)
{
  NcDistance *dist        = nc_distance_new (1100.0);
  NcTransferFunc *tf      = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml      = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));
  NcmPowspecFilter *psf   = ncm_powspec_filter_new (NCM_POWSPEC (ps_ml), NCM_POWSPEC_FILTER_TYPE_TOPHAT);
  NcMultiplicityFunc *mf  = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new ());
  NcHaloMassFunction *hmf = nc_halo_mass_function_new (dist, psf, mf);
  NcHaloCMDiemer15 *hcmd;
  NcHaloCMDiemer15 *hcmd2;

  hcmd = nc_halo_cm_diemer15_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0, hmf);

  g_assert_true (hcmd != NULL);
  g_assert_true (NC_IS_HALO_CM_DIEMER15 (hcmd));

  hcmd2 = nc_halo_cm_diemer15_ref (hcmd);
  nc_halo_cm_diemer15_clear (&hcmd2);
  g_assert_true (hcmd2 == NULL);

  g_assert_true (NC_IS_HALO_CM_DIEMER15 (hcmd));

  nc_distance_clear (&dist);
  nc_transfer_func_clear (&tf);
  nc_powspec_ml_clear (&ps_ml);
  ncm_powspec_filter_clear (&psf);
  nc_multiplicity_func_clear (&mf);
  nc_halo_mass_function_clear (&hmf);

  NCM_TEST_FREE (nc_halo_cm_diemer15_free, hcmd);
}

void
test_nc_halo_cm_prada12_basic (void)
{
  NcDistance *dist        = nc_distance_new (1100.0);
  NcTransferFunc *tf      = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml      = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));
  NcmPowspecFilter *psf   = ncm_powspec_filter_new (NCM_POWSPEC (ps_ml), NCM_POWSPEC_FILTER_TYPE_TOPHAT);
  NcMultiplicityFunc *mf  = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new ());
  NcHaloMassFunction *hmf = nc_halo_mass_function_new (dist, psf, mf);
  NcHaloCMPrada12 *hcmp;
  NcHaloCMPrada12 *hcmp2;

  hcmp = nc_halo_cm_prada12_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0, hmf);

  g_assert_true (hcmp != NULL);
  g_assert_true (NC_IS_HALO_CM_PRADA12 (hcmp));

  hcmp2 = nc_halo_cm_prada12_ref (hcmp);
  nc_halo_cm_prada12_clear (&hcmp2);
  g_assert_true (hcmp2 == NULL);

  g_assert_true (NC_IS_HALO_CM_PRADA12 (hcmp));

  nc_distance_clear (&dist);
  nc_transfer_func_clear (&tf);
  nc_powspec_ml_clear (&ps_ml);
  ncm_powspec_filter_clear (&psf);
  nc_multiplicity_func_clear (&mf);
  nc_halo_mass_function_clear (&hmf);

  NCM_TEST_FREE (nc_halo_cm_prada12_free, hcmp);
}

void
test_nc_halo_cm_dutton14_basic (void)
{
  NcHaloCMDutton14 *hcmd = nc_halo_cm_dutton14_new (NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL, 200.0);
  NcHaloCMDutton14 *hcmd2;

  g_assert_true (hcmd != NULL);
  g_assert_true (NC_IS_HALO_CM_DUTTON14 (hcmd));

  hcmd2 = nc_halo_cm_dutton14_ref (hcmd);
  nc_halo_cm_dutton14_clear (&hcmd2);
  g_assert_true (hcmd2 == NULL);

  g_assert_true (NC_IS_HALO_CM_DUTTON14 (hcmd));

  NCM_TEST_FREE (nc_halo_cm_dutton14_free, hcmd);
}

void
test_nc_halo_model_integrator_basic (void)
{
  NcDistance *dist           = nc_distance_new (1100.0);
  NcTransferFunc *tf         = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml         = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));
  NcmPowspecFilter *psf      = ncm_powspec_filter_new (NCM_POWSPEC (ps_ml), NCM_POWSPEC_FILTER_TYPE_TOPHAT);
  NcMultiplicityFunc *mf     = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_tinker_new ());
  NcHaloMassFunction *hmf    = nc_halo_mass_function_new (dist, psf, mf);
  NcHaloBias *bias           = NC_HALO_BIAS (nc_halo_bias_tinker_new (hmf));
  NcHaloModelIntegrator *hmi = nc_halo_model_integrator_new (NCM_POWSPEC (ps_ml), hmf, bias);
  NcHaloModelIntegrator *hmi2;

  g_assert_true (hmi != NULL);
  g_assert_true (NC_IS_HALO_MODEL_INTEGRATOR (hmi));

  hmi2 = nc_halo_model_integrator_ref (hmi);
  nc_halo_model_integrator_clear (&hmi2);
  g_assert_true (hmi2 == NULL);

  g_assert_true (NC_IS_HALO_MODEL_INTEGRATOR (hmi));

  nc_distance_clear (&dist);
  nc_transfer_func_clear (&tf);
  nc_powspec_ml_clear (&ps_ml);
  ncm_powspec_filter_clear (&psf);
  nc_multiplicity_func_clear (&mf);
  nc_halo_mass_function_clear (&hmf);
  nc_halo_bias_clear (&bias);

  NCM_TEST_FREE (nc_halo_model_integrator_free, hmi);
}

void
test_nc_xcor_basic (void)
{
  NcmPowspec *ps   = NCM_POWSPEC (nc_powspec_ml_cbe_new ());
  NcDistance *dist = nc_distance_new (1100.0);
  NcXcor *xc       = nc_xcor_new (dist, ps, NC_XCOR_METHOD_LIMBER_Z_GSL);
  NcXcor *xc2;

  g_assert_true (xc != NULL);
  g_assert_true (NC_IS_XCOR (xc));

  xc2 = nc_xcor_ref (xc);
  nc_xcor_clear (&xc2);
  g_assert_true (xc2 == NULL);

  g_assert_true (NC_IS_XCOR (xc));

  ncm_powspec_clear (&ps);
  nc_distance_clear (&dist);

  NCM_TEST_FREE (nc_xcor_free, xc);
}

void
test_nc_xcor_solver_basic (void)
{
  NcXcorSolver *solver = nc_xcor_solver_new ();
  NcXcorSolver *solver2;

  g_assert_true (solver != NULL);
  g_assert_true (NC_IS_XCOR_SOLVER (solver));

  solver2 = nc_xcor_solver_ref (solver);
  nc_xcor_solver_clear (&solver2);
  g_assert_true (solver2 == NULL);

  g_assert_true (NC_IS_XCOR_SOLVER (solver));

  g_assert_cmpuint (nc_xcor_solver_get_n_kernels (solver), ==, 0);
  g_assert_cmpuint (nc_xcor_solver_get_n_requests (solver), ==, 0);
  g_assert_null (nc_xcor_solver_peek_block_integrator (solver, 0));

  NCM_TEST_FREE (nc_xcor_solver_free, solver);
}

void
test_nc_xcor_cov_gauss_basic (void)
{
  NcXcorCovGauss *cov   = nc_xcor_cov_gauss_new (2, 2, 10, 0.5);
  NcXcorCovGauss *empty = g_object_new (NC_TYPE_XCOR_COV_GAUSS, NULL);
  NcXcorCovGauss *cov2;
  GVariant *spectra;

  g_assert_true (cov != NULL);
  g_assert_true (NC_IS_XCOR_COV_GAUSS (cov));

  cov2 = nc_xcor_cov_gauss_ref (cov);
  nc_xcor_cov_gauss_clear (&cov2);
  g_assert_true (cov2 == NULL);

  g_assert_true (NC_IS_XCOR_COV_GAUSS (cov));
  g_assert_cmpuint (nc_xcor_cov_gauss_get_n_pairs (cov), ==, 3);
  g_assert_cmpuint (nc_xcor_cov_gauss_get_n_spectra (cov), ==, 0);
  g_assert_cmpuint (nc_xcor_cov_gauss_get_n_data (cov), ==, 0);

  g_assert_cmpuint (nc_xcor_cov_gauss_get_n_tracers (empty), ==, 0);
  g_assert_cmpuint (nc_xcor_cov_gauss_get_n_spectra (empty), ==, 0);
  g_object_get (empty, "spectra", &spectra, NULL);
  g_assert_cmpuint (g_variant_n_children (spectra), ==, 0);
  g_variant_unref (spectra);

  NCM_TEST_FREE (nc_xcor_cov_gauss_free, empty);
  NCM_TEST_FREE (nc_xcor_cov_gauss_free, cov);
}

void
test_nc_xcor_kernel_radial_kdep_growth_basic (void)
{
  NcXcorKernelRadialKDepGrowth *kdepg = nc_xcor_kernel_radial_kdep_growth_new (0.3, 0.05, 1500.0);
  NcXcorKernelRadialKDep *kdep        = NC_XCOR_KERNEL_RADIAL_KDEP (kdepg);
  NcXcorKernelRadialKDep *kdep2;

  g_assert_true (kdep != NULL);
  g_assert_true (NC_IS_XCOR_KERNEL_RADIAL_KDEP_GROWTH (kdep));

  kdep2 = nc_xcor_kernel_radial_kdep_ref (kdep);
  nc_xcor_kernel_radial_kdep_clear (&kdep2);
  g_assert_true (kdep2 == NULL);

  g_assert_true (NC_IS_XCOR_KERNEL_RADIAL_KDEP (kdep));

  NCM_TEST_FREE (nc_xcor_kernel_radial_kdep_free, kdep);
}

void
test_nc_xcor_kernel_table_basic (void)
{
  NcDistance *dist = nc_distance_new (5.0);
  NcmPowspec *ps   = NCM_POWSPEC (ncm_powspec_analytic_new (NCM_POWSPEC_ANALYTIC_SHAPE_BBKS, NCM_POWSPEC_ANALYTIC_GROWTH_LCDM));
  NcmVector *chi   = ncm_vector_new (64);
  NcmVector *W     = ncm_vector_new (64);
  NcXcorKernelTable *xckt;
  NcXcorKernel *xclk, *xclk2;
  guint i;

  for (i = 0; i < 64; i++)
  {
    const gdouble chi_i = 1000.0 + 20.0 * i;
    const gdouble t     = (chi_i - 1630.0) / 300.0;

    ncm_vector_set (chi, i, chi_i);
    ncm_vector_set (W, i, exp (-0.5 * t * t));
  }

  xckt = nc_xcor_kernel_table_new (dist, ps, chi, W);
  xclk = NC_XCOR_KERNEL (xckt);

  g_assert_true (xclk != NULL);
  g_assert_true (NC_IS_XCOR_KERNEL_TABLE (xclk));
  g_assert_true (NC_IS_XCOR_KERNEL_RADIAL (xclk));
  g_assert_cmpuint (nc_xcor_kernel_table_get_order (xckt), ==, NCM_SPLINE_BSPLINE_DEFAULT_ORDER);
  g_assert_cmpuint (nc_xcor_kernel_table_get_kind (xckt), ==, NC_XCOR_KERNEL_TABLE_KIND_DENSITY);
  g_assert_true (nc_xcor_kernel_table_peek_spline (xckt) != NULL);
  g_assert_true (nc_xcor_kernel_table_peek_knots (xckt) != NULL);
  g_assert_true (gsl_finite (nc_xcor_kernel_table_get_norm (xckt)));

  xclk2 = nc_xcor_kernel_ref (xclk);
  nc_xcor_kernel_clear (&xclk2);
  g_assert_true (xclk2 == NULL);

  ncm_vector_free (chi);
  ncm_vector_free (W);
  ncm_powspec_free (ps);
  nc_distance_free (dist);

  NCM_TEST_FREE (nc_xcor_kernel_free, xclk);
}

void
test_nc_halo_bias_despali_basic (void)
{
  NcDistance *dist        = nc_distance_new (1100.0);
  NcTransferFunc *tf      = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml      = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));
  NcmPowspecFilter *psf   = ncm_powspec_filter_new (NCM_POWSPEC (ps_ml), NCM_POWSPEC_FILTER_TYPE_TOPHAT);
  NcMultiplicityFunc *mf  = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_despali_new ());
  NcHaloMassFunction *hmf = nc_halo_mass_function_new (dist, psf, mf);
  NcHaloBiasDespali *hbd  = nc_halo_bias_despali_new (hmf);
  NcHaloBiasDespali *hbd2;

  g_assert_true (hbd != NULL);
  g_assert_true (NC_IS_HALO_BIAS_DESPALI (hbd));

  hbd2 = nc_halo_bias_despali_ref (hbd);
  nc_halo_bias_despali_clear (&hbd2);
  g_assert_true (hbd2 == NULL);

  g_assert_true (NC_IS_HALO_BIAS_DESPALI (hbd));

  nc_distance_clear (&dist);
  nc_transfer_func_clear (&tf);
  nc_powspec_ml_clear (&ps_ml);
  ncm_powspec_filter_clear (&psf);
  nc_multiplicity_func_clear (&mf);
  nc_halo_mass_function_clear (&hmf);

  NCM_TEST_FREE (nc_halo_bias_despali_free, hbd);
}

void
test_nc_halo_bias_castro_basic (void)
{
  NcDistance *dist        = nc_distance_new (1100.0);
  NcTransferFunc *tf      = nc_transfer_func_eh_new ();
  NcPowspecML *ps_ml      = NC_POWSPEC_ML (nc_powspec_ml_transfer_new (tf));
  NcmPowspecFilter *psf   = ncm_powspec_filter_new (NCM_POWSPEC (ps_ml), NCM_POWSPEC_FILTER_TYPE_TOPHAT);
  NcMultiplicityFunc *mf  = NC_MULTIPLICITY_FUNC (nc_multiplicity_func_castro_new ());
  NcHaloMassFunction *hmf = nc_halo_mass_function_new (dist, psf, mf);
  NcHaloBiasCastro *hbc   = nc_halo_bias_castro_new (hmf);
  NcHaloBiasCastro *hbc2;

  g_assert_true (hbc != NULL);
  g_assert_true (NC_IS_HALO_BIAS_CASTRO (hbc));

  hbc2 = nc_halo_bias_castro_ref (hbc);
  nc_halo_bias_castro_clear (&hbc2);
  g_assert_true (hbc2 == NULL);

  g_assert_true (NC_IS_HALO_BIAS_CASTRO (hbc));

  /* The mass function is the one it was built on, and the slope-running term of
   * the total derivative raised the filter to second order at construction. */
  g_assert_true (nc_halo_bias_peek_mass_function (NC_HALO_BIAS (hbc)) == hmf);
  g_assert_cmpuint (ncm_powspec_filter_get_nderivs (psf), >=, 2);

  nc_halo_bias_castro_set_A0 (hbc, 1.1);
  nc_halo_bias_castro_set_a1 (hbc, 0.09);
  nc_halo_bias_castro_set_b1 (hbc, 0.25);
  nc_halo_bias_castro_set_b2 (hbc, 0.17);
  nc_halo_bias_castro_set_c1 (hbc, -0.03);

  g_assert_cmpfloat (nc_halo_bias_castro_get_A0 (hbc), ==, 1.1);
  g_assert_cmpfloat (nc_halo_bias_castro_get_a1 (hbc), ==, 0.09);
  g_assert_cmpfloat (nc_halo_bias_castro_get_b1 (hbc), ==, 0.25);
  g_assert_cmpfloat (nc_halo_bias_castro_get_b2 (hbc), ==, 0.17);
  g_assert_cmpfloat (nc_halo_bias_castro_get_c1 (hbc), ==, -0.03);

  nc_distance_clear (&dist);
  nc_transfer_func_clear (&tf);
  nc_powspec_ml_clear (&ps_ml);
  ncm_powspec_filter_clear (&psf);
  nc_multiplicity_func_clear (&mf);
  nc_halo_mass_function_clear (&hmf);

  NCM_TEST_FREE (nc_halo_bias_castro_free, hbc);
}

void
test_nc_multiplicity_func_castro_basic (void)
{
  NcMultiplicityFuncCastro *mc = nc_multiplicity_func_castro_new ();
  NcMultiplicityFunc *mulf     = NC_MULTIPLICITY_FUNC (mc);
  NcMultiplicityFuncCastro *mc2;

  g_assert_true (mc != NULL);
  g_assert_true (NC_IS_MULTIPLICITY_FUNC_CASTRO (mc));

  mc2 = nc_multiplicity_func_castro_ref (mc);
  nc_multiplicity_func_castro_clear (&mc2);
  g_assert_true (mc2 == NULL);

  g_assert_true (NC_IS_MULTIPLICITY_FUNC_CASTRO (mc));

  /* Castro is calibrated on virial masses only. */
  g_assert_cmpint (nc_multiplicity_func_get_mdef (mulf), ==, NC_MULTIPLICITY_FUNC_MASS_DEF_VIRIAL);
  g_assert_cmpint (nc_multiplicity_func_castro_get_model (mc), ==, NC_MULTIPLICITY_FUNC_CASTRO_MODEL_C23);
  g_assert_cmpint (nc_multiplicity_func_castro_get_halo_finder (mc), ==, NC_MULTIPLICITY_FUNC_CASTRO_HALO_FINDER_ROCKSTAR);

  /* Universal models leave it unset; Castro gets one from a NcHaloMassFunction. */
  g_assert_null (nc_multiplicity_func_peek_psf (mulf));

  nc_multiplicity_func_castro_set_model (mc, NC_MULTIPLICITY_FUNC_CASTRO_MODEL_C25);
  nc_multiplicity_func_castro_set_halo_finder (mc, NC_MULTIPLICITY_FUNC_CASTRO_HALO_FINDER_SUBFIND);

  g_assert_cmpint (nc_multiplicity_func_castro_get_model (mc), ==, NC_MULTIPLICITY_FUNC_CASTRO_MODEL_C25);
  g_assert_cmpint (nc_multiplicity_func_castro_get_halo_finder (mc), ==, NC_MULTIPLICITY_FUNC_CASTRO_HALO_FINDER_SUBFIND);

  NCM_TEST_FREE (nc_multiplicity_func_castro_free, mc);
}

void
test_nc_multiplicity_func_bhattacharya_basic (void)
{
  NcMultiplicityFuncBhattacharya *mbt = nc_multiplicity_func_bhattacharya_new ();
  NcMultiplicityFunc *mulf            = NC_MULTIPLICITY_FUNC (mbt);
  NcHICosmo *cosmo                    = NC_HICOSMO (nc_hicosmo_lcdm_new ());
  NcMultiplicityFuncBhattacharya *mbt2;

  g_assert_true (mbt != NULL);
  g_assert_true (NC_IS_MULTIPLICITY_FUNC_BHATTACHARYA (mbt));
  g_assert_cmpint (nc_multiplicity_func_get_mdef (mulf), ==, NC_MULTIPLICITY_FUNC_MASS_DEF_FOF);
  g_assert_cmpint (nc_multiplicity_func_bhattacharya_get_convention (mbt), ==, NC_MULTIPLICITY_FUNC_BHATTACHARYA_CONVENTION_BHATTACHARYA2011);

  mbt2 = nc_multiplicity_func_bhattacharya_ref (mbt);
  nc_multiplicity_func_bhattacharya_clear (&mbt2);
  g_assert_true (mbt2 == NULL);

  g_assert_true (NC_IS_MULTIPLICITY_FUNC_BHATTACHARYA (mbt));

  nc_multiplicity_func_bhattacharya_set_A (mbt, 0.35);
  nc_multiplicity_func_bhattacharya_set_a (mbt, 0.8);
  nc_multiplicity_func_bhattacharya_set_p (mbt, 0.9);
  nc_multiplicity_func_bhattacharya_set_q (mbt, 1.7);
  nc_multiplicity_func_bhattacharya_set_delta_c (mbt, 1.686);

  g_assert_cmpfloat (nc_multiplicity_func_bhattacharya_get_A (mbt), ==, 0.35);
  g_assert_cmpfloat (nc_multiplicity_func_bhattacharya_get_a (mbt), ==, 0.8);
  g_assert_cmpfloat (nc_multiplicity_func_bhattacharya_get_p (mbt), ==, 0.9);
  g_assert_cmpfloat (nc_multiplicity_func_bhattacharya_get_q (mbt), ==, 1.7);
  g_assert_cmpfloat (nc_multiplicity_func_bhattacharya_get_delta_c (mbt), ==, 1.686);

  g_assert_cmpfloat (nc_multiplicity_func_eval (mulf, cosmo, 1.0, 0.0, 0.5), >, 0.0);

  nc_hicosmo_clear (&cosmo);

  NCM_TEST_FREE (nc_multiplicity_func_bhattacharya_free, mbt);
}

void
test_nc_multiplicity_func_bhattacharya_convention (void)
{
  NcMultiplicityFuncBhattacharya *mbt_b = nc_multiplicity_func_bhattacharya_new_full (NC_MULTIPLICITY_FUNC_BHATTACHARYA_CONVENTION_BHATTACHARYA2011);
  NcMultiplicityFuncBhattacharya *mbt_h = nc_multiplicity_func_bhattacharya_new_full (NC_MULTIPLICITY_FUNC_BHATTACHARYA_CONVENTION_HEITMANN2019);
  NcMultiplicityFunc *mulf_b            = NC_MULTIPLICITY_FUNC (mbt_b);
  NcMultiplicityFunc *mulf_h            = NC_MULTIPLICITY_FUNC (mbt_h);
  NcHICosmo *cosmo                      = NC_HICOSMO (nc_hicosmo_lcdm_new ());

  g_assert_cmpint (nc_multiplicity_func_bhattacharya_get_convention (mbt_b), ==, NC_MULTIPLICITY_FUNC_BHATTACHARYA_CONVENTION_BHATTACHARYA2011);
  g_assert_cmpint (nc_multiplicity_func_bhattacharya_get_convention (mbt_h), ==, NC_MULTIPLICITY_FUNC_BHATTACHARYA_CONVENTION_HEITMANN2019);

  /* The two conventions agree at z = 0 and differ for z > 0. */
  ncm_assert_cmpdouble_e (nc_multiplicity_func_eval (mulf_b, cosmo, 1.0, 0.0, 0.0), ==,
                          nc_multiplicity_func_eval (mulf_h, cosmo, 1.0, 0.0, 0.0), 1.0e-15, 0.0);
  g_assert_cmpfloat (nc_multiplicity_func_eval (mulf_b, cosmo, 1.0, 0.0, 1.0), !=,
                     nc_multiplicity_func_eval (mulf_h, cosmo, 1.0, 0.0, 1.0));

  nc_multiplicity_func_bhattacharya_set_convention (mbt_h, NC_MULTIPLICITY_FUNC_BHATTACHARYA_CONVENTION_BHATTACHARYA2011);
  ncm_assert_cmpdouble_e (nc_multiplicity_func_eval (mulf_b, cosmo, 1.0, 0.0, 1.0), ==,
                          nc_multiplicity_func_eval (mulf_h, cosmo, 1.0, 0.0, 1.0), 1.0e-15, 0.0);

  nc_hicosmo_clear (&cosmo);
  nc_multiplicity_func_bhattacharya_free (mbt_b);
  NCM_TEST_FREE (nc_multiplicity_func_bhattacharya_free, mbt_h);
}

void
test_nc_multiplicity_func_bhattacharya_mean_mdef (void)
{
  if (g_test_subprocess ())
  {
    NcMultiplicityFuncBhattacharya *mbt = nc_multiplicity_func_bhattacharya_new ();

    nc_multiplicity_func_set_mdef (NC_MULTIPLICITY_FUNC (mbt), NC_MULTIPLICITY_FUNC_MASS_DEF_MEAN);

    return; /* LCOV_EXCL_LINE */
  }

  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*does not support mean mass def*");
}

void
test_nc_multiplicity_func_bhattacharya_critical_mdef (void)
{
  if (g_test_subprocess ())
  {
    NcMultiplicityFuncBhattacharya *mbt = nc_multiplicity_func_bhattacharya_new ();

    nc_multiplicity_func_set_mdef (NC_MULTIPLICITY_FUNC (mbt), NC_MULTIPLICITY_FUNC_MASS_DEF_CRITICAL);

    return; /* LCOV_EXCL_LINE */
  }

  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*does not support critical mass def*");
}

void
test_nc_multiplicity_func_bhattacharya_virial_mdef (void)
{
  if (g_test_subprocess ())
  {
    NcMultiplicityFuncBhattacharya *mbt = nc_multiplicity_func_bhattacharya_new ();

    nc_multiplicity_func_set_mdef (NC_MULTIPLICITY_FUNC (mbt), NC_MULTIPLICITY_FUNC_MASS_DEF_VIRIAL);

    return; /* LCOV_EXCL_LINE */
  }

  g_test_trap_subprocess (NULL, 0, 0);
  g_test_trap_assert_failed ();
  g_test_trap_assert_stderr ("*does not support virial mass def*");
}

void
test_nc_cluster_mass_ascaso_basic (void)
{
  NcClusterMassAscaso *cluster_m = g_object_new (NC_TYPE_CLUSTER_MASS_ASCASO, NULL);
  NcClusterMassAscaso *cluster_m2;

  g_assert_true (cluster_m != NULL);
  g_assert_true (NC_IS_CLUSTER_MASS_ASCASO (cluster_m));

  cluster_m2 = g_object_ref (cluster_m);
  g_clear_object (&cluster_m2);
  g_assert_true (cluster_m2 == NULL);

  g_assert_true (NC_IS_CLUSTER_MASS_ASCASO (cluster_m));

  NCM_TEST_FREE (g_object_unref, cluster_m);
}

void
test_nc_cluster_mass_selection_basic (void)
{
  NcClusterMassSelection *cluster_m = g_object_new (NC_TYPE_CLUSTER_MASS_SELECTION, NULL);
  NcClusterMassSelection *cluster_m2;

  g_assert_true (cluster_m != NULL);
  g_assert_true (NC_IS_CLUSTER_MASS_SELECTION (cluster_m));

  cluster_m2 = g_object_ref (cluster_m);
  g_clear_object (&cluster_m2);
  g_assert_true (cluster_m2 == NULL);

  g_assert_true (NC_IS_CLUSTER_MASS_SELECTION (cluster_m));

  NCM_TEST_FREE (g_object_unref, cluster_m);
}

void
test_nc_cluster_photoz_gauss_basic (void)
{
  NcClusterPhotozGauss *cluster_z = nc_cluster_photoz_gauss_new ();
  NcClusterPhotozGauss *cluster_z2;

  g_assert_true (cluster_z != NULL);
  g_assert_true (NC_IS_CLUSTER_PHOTOZ_GAUSS (cluster_z));
  cluster_z2 = g_object_ref (cluster_z);
  g_clear_object (&cluster_z2);
  g_assert_true (cluster_z2 == NULL);
  g_assert_true (NC_IS_CLUSTER_PHOTOZ_GAUSS (cluster_z));
  NCM_TEST_FREE (g_object_unref, cluster_z);
}

void
test_nc_galaxy_position_factor_flat_basic (void)
{
  NcGalaxyPositionFactorFlat *gpff = nc_galaxy_position_factor_flat_new (0.0, 2.0, -0.5, 0.5);
  NcGalaxyPositionFactorFlat *gpff2;

  g_assert_true (gpff != NULL);
  g_assert_true (NC_IS_GALAXY_POSITION_FACTOR_FLAT (gpff));

  gpff2 = nc_galaxy_position_factor_flat_ref (gpff);
  nc_galaxy_position_factor_flat_clear (&gpff2);
  g_assert_true (gpff2 == NULL);

  g_assert_true (NC_IS_GALAXY_POSITION_FACTOR_FLAT (gpff));

  NCM_TEST_FREE (nc_galaxy_position_factor_flat_free, gpff);
}

void
test_nc_galaxy_redshift_factor_composed_basic (void)
{
  NcGalaxyRedshiftFactorComposed *gsdrc = nc_galaxy_redshift_factor_composed_new (0.0, 5.0);
  NcGalaxyRedshiftFactorComposed *gsdrc2;

  g_assert_true (gsdrc != NULL);
  g_assert_true (NC_IS_GALAXY_REDSHIFT_FACTOR_COMPOSED (gsdrc));

  gsdrc2 = nc_galaxy_redshift_factor_composed_ref (gsdrc);
  nc_galaxy_redshift_factor_composed_clear (&gsdrc2);
  g_assert_true (gsdrc2 == NULL);

  g_assert_true (NC_IS_GALAXY_REDSHIFT_FACTOR_COMPOSED (gsdrc));

  NCM_TEST_FREE (nc_galaxy_redshift_factor_composed_free, gsdrc);
}

void
test_nc_galaxy_pz_bspline_sqrt_basic (void)
{
  NcmVector *zv = ncm_vector_new (8);
  NcmVector *pv = ncm_vector_new (8);
  NcGalaxyPzBSplineSqrt *gpzs;
  NcGalaxyPz *gpz2;
  guint i;

  for (i = 0; i < 8; i++)
  {
    ncm_vector_set (zv, i, 0.1 * i);
    ncm_vector_set (pv, i, 1.0 + i);
  }

  gpzs = nc_galaxy_pz_bspline_sqrt_new_from_table (zv, pv);

  ncm_vector_free (zv);
  ncm_vector_free (pv);

  g_assert_true (gpzs != NULL);
  g_assert_true (NC_IS_GALAXY_PZ_BSPLINE_SQRT (gpzs));
  g_assert_true (NC_IS_GALAXY_PZ (gpzs));

  gpz2 = nc_galaxy_pz_ref (NC_GALAXY_PZ (gpzs));
  nc_galaxy_pz_clear (&gpz2);
  g_assert_true (gpz2 == NULL);

  g_assert_true (NC_IS_GALAXY_PZ_BSPLINE_SQRT (gpzs));

  NCM_TEST_FREE (nc_galaxy_pz_free, NC_GALAXY_PZ (gpzs));
}

void
test_nc_galaxy_redshift_factor_spline_basic (void)
{
  NcGalaxyRedshiftFactorSpline *gsdrs = nc_galaxy_redshift_factor_spline_new ();
  NcGalaxyRedshiftFactorSpline *gsdrs2;

  g_assert_true (gsdrs != NULL);
  g_assert_true (NC_IS_GALAXY_REDSHIFT_FACTOR_SPLINE (gsdrs));

  gsdrs2 = nc_galaxy_redshift_factor_spline_ref (gsdrs);
  nc_galaxy_redshift_factor_spline_clear (&gsdrs2);
  g_assert_true (gsdrs2 == NULL);

  g_assert_true (NC_IS_GALAXY_REDSHIFT_FACTOR_SPLINE (gsdrs));

  NCM_TEST_FREE (nc_galaxy_redshift_factor_spline_free, gsdrs);
}

void
test_nc_galaxy_redshift_binning_basic (void)
{
  NcGalaxyRedshiftBinning *gsdrb = nc_galaxy_redshift_binning_new ();
  NcGalaxyRedshiftBinning *gsdrb2;

  g_assert_true (gsdrb != NULL);
  g_assert_true (NC_IS_GALAXY_REDSHIFT_BINNING (gsdrb));

  gsdrb2 = nc_galaxy_redshift_binning_ref (gsdrb);
  nc_galaxy_redshift_binning_clear (&gsdrb2);
  g_assert_true (gsdrb2 == NULL);

  g_assert_true (NC_IS_GALAXY_REDSHIFT_BINNING (gsdrb));

  NCM_TEST_FREE (nc_galaxy_redshift_binning_free, gsdrb);
}

void
test_nc_galaxy_redshift_pop_basic (void)
{
  /* NcGalaxyRedshiftPop is abstract: use a concrete subclass instance, but
   * exercise the base class's own ref/free/clear directly (every concrete
   * subclass conventionally shadows these with its own same-named wrapper,
   * so a subclass-specific _basic test would never reach the base's). */
  NcGalaxyRedshiftPop *gsdrp = NC_GALAXY_REDSHIFT_POP (nc_galaxy_redshift_pop_lsst_srd_new_y1_source ());
  NcGalaxyRedshiftPop *gsdrp2;

  g_assert_true (gsdrp != NULL);
  g_assert_true (NC_IS_GALAXY_REDSHIFT_POP (gsdrp));

  gsdrp2 = nc_galaxy_redshift_pop_ref (gsdrp);
  nc_galaxy_redshift_pop_clear (&gsdrp2);
  g_assert_true (gsdrp2 == NULL);

  g_assert_true (NC_IS_GALAXY_REDSHIFT_POP (gsdrp));

  NCM_TEST_FREE (nc_galaxy_redshift_pop_free, gsdrp);
}

void
test_nc_galaxy_shape_factor_basic (void)
{
  /* NcGalaxyShapeFactor is abstract: same rationale as
   * test_nc_galaxy_redshift_pop_basic above. */
  NcGalaxyShapeFactor *gsf = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_spectral_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET));
  NcGalaxyShapeFactor *gsf2;

  g_assert_true (gsf != NULL);
  g_assert_true (NC_IS_GALAXY_SHAPE_FACTOR (gsf));

  gsf2 = nc_galaxy_shape_factor_ref (gsf);
  nc_galaxy_shape_factor_clear (&gsf2);
  g_assert_true (gsf2 == NULL);

  g_assert_true (NC_IS_GALAXY_SHAPE_FACTOR (gsf));

  NCM_TEST_FREE (nc_galaxy_shape_factor_free, gsf);
}

void
test_nc_galaxy_shape_interp_basic (void)
{
  const gdouble lower[2]    = {0.0, 0.0};
  const gdouble upper[2]    = {0.5, M_PI};
  NcmSpectralTensor *tensor = ncm_spectral_tensor_new (2);
  NcGalaxyShapeInterp *gsi;
  NcGalaxyShapeInterp *gsi2;

  ncm_spectral_tensor_set_domain (tensor, 2, lower, 2, upper);
  gsi = nc_galaxy_shape_interp_new (tensor, 0.1, 1.0, 0.0);

  g_assert_true (gsi != NULL);
  g_assert_true (NC_IS_GALAXY_SHAPE_INTERP (gsi));
  g_assert_true (nc_galaxy_shape_interp_peek_tensor (gsi) == tensor);

  gsi2 = nc_galaxy_shape_interp_ref (gsi);
  nc_galaxy_shape_interp_clear (&gsi2);
  g_assert_true (gsi2 == NULL);

  g_assert_true (NC_IS_GALAXY_SHAPE_INTERP (gsi));

  NCM_TEST_FREE (nc_galaxy_shape_interp_free, gsi);
  NCM_TEST_FREE (ncm_spectral_tensor_free, tensor);
}

void
test_nc_galaxy_shape_interp_range_basic (void)
{
  /* NcGalaxyShapeInterpRange is abstract: same rationale as
   * test_nc_galaxy_redshift_pop_basic above. */
  NcGalaxyShapeInterpRange *range = NC_GALAXY_SHAPE_INTERP_RANGE (nc_galaxy_shape_interp_range_const_new (0.1));
  NcGalaxyShapeInterpRange *range2;

  g_assert_true (range != NULL);
  g_assert_true (NC_IS_GALAXY_SHAPE_INTERP_RANGE (range));

  range2 = nc_galaxy_shape_interp_range_ref (range);
  nc_galaxy_shape_interp_range_clear (&range2);
  g_assert_true (range2 == NULL);

  g_assert_true (NC_IS_GALAXY_SHAPE_INTERP_RANGE (range));

  NCM_TEST_FREE (nc_galaxy_shape_interp_range_free, range);
}

void
test_nc_galaxy_shape_factor_intrinsic_basic (void)
{
  /* NcGalaxyShapeFactorIntrinsic is abstract: same rationale as
   * test_nc_galaxy_redshift_pop_basic above. */
  NcGalaxyShapeFactorIntrinsic *gsfi = NC_GALAXY_SHAPE_FACTOR_INTRINSIC (nc_galaxy_shape_factor_spectral_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET));
  NcGalaxyShapeFactorIntrinsic *gsfi2;

  g_assert_true (gsfi != NULL);
  g_assert_true (NC_IS_GALAXY_SHAPE_FACTOR_INTRINSIC (gsfi));

  gsfi2 = nc_galaxy_shape_factor_intrinsic_ref (gsfi);
  nc_galaxy_shape_factor_intrinsic_clear (&gsfi2);
  g_assert_true (gsfi2 == NULL);

  g_assert_true (NC_IS_GALAXY_SHAPE_FACTOR_INTRINSIC (gsfi));

  NCM_TEST_FREE (nc_galaxy_shape_factor_intrinsic_free, gsfi);
}

void
test_nc_galaxy_shear_scatter_basic (void)
{
  NcGalaxyShearScatter *gss = nc_galaxy_shear_scatter_new ();
  NcGalaxyShearScatter *gss2;

  g_assert_true (gss != NULL);
  g_assert_true (NC_IS_GALAXY_SHEAR_SCATTER (gss));

  gss2 = nc_galaxy_shear_scatter_ref (gss);
  nc_galaxy_shear_scatter_clear (&gss2);
  g_assert_true (gss2 == NULL);

  g_assert_true (NC_IS_GALAXY_SHEAR_SCATTER (gss));

  NCM_TEST_FREE (nc_galaxy_shear_scatter_free, gss);
}

void
test_nc_galaxy_shape_factor_wtg_basic (void)
{
  NcGalaxyShapeFactorWtG *gsfwtg = nc_galaxy_shape_factor_wtg_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET, FALSE);
  NcGalaxyShapeFactorWtG *gsfwtg2;

  g_assert_true (gsfwtg != NULL);
  g_assert_true (NC_IS_GALAXY_SHAPE_FACTOR_WTG (gsfwtg));

  gsfwtg2 = nc_galaxy_shape_factor_wtg_ref (gsfwtg);
  nc_galaxy_shape_factor_wtg_clear (&gsfwtg2);
  g_assert_true (gsfwtg2 == NULL);

  g_assert_true (NC_IS_GALAXY_SHAPE_FACTOR_WTG (gsfwtg));

  NCM_TEST_FREE (nc_galaxy_shape_factor_wtg_free, gsfwtg);
}

void
test_nc_galaxy_shape_factor_spectral_basic (void)
{
  NcGalaxyShapeFactorSpectral *gsfs = nc_galaxy_shape_factor_spectral_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET);
  NcGalaxyShapeFactorSpectral *gsfs2;

  g_assert_true (gsfs != NULL);
  g_assert_true (NC_IS_GALAXY_SHAPE_FACTOR_SPECTRAL (gsfs));

  gsfs2 = nc_galaxy_shape_factor_spectral_ref (gsfs);
  nc_galaxy_shape_factor_spectral_clear (&gsfs2);
  g_assert_true (gsfs2 == NULL);

  g_assert_true (NC_IS_GALAXY_SHAPE_FACTOR_SPECTRAL (gsfs));

  NCM_TEST_FREE (nc_galaxy_shape_factor_spectral_free, gsfs);
}

void
test_nc_galaxy_shape_factor_moments_gauss_basic (void)
{
  NcGalaxyShapeFactorMomentsGauss *gsfm = nc_galaxy_shape_factor_moments_gauss_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET);
  NcGalaxyShapeFactorMomentsGauss *gsfm2;

  g_assert_true (gsfm != NULL);
  g_assert_true (NC_IS_GALAXY_SHAPE_FACTOR_MOMENTS_GAUSS (gsfm));

  gsfm2 = nc_galaxy_shape_factor_moments_gauss_ref (gsfm);
  nc_galaxy_shape_factor_moments_gauss_clear (&gsfm2);
  g_assert_true (gsfm2 == NULL);

  g_assert_true (NC_IS_GALAXY_SHAPE_FACTOR_MOMENTS_GAUSS (gsfm));

  NCM_TEST_FREE (nc_galaxy_shape_factor_moments_gauss_free, gsfm);
}

void
test_nc_galaxy_shape_pop_gauss_basic (void)
{
  NcGalaxyShapePopGauss *gspg = nc_galaxy_shape_pop_gauss_new ();
  NcGalaxyShapePopGauss *gspg2;

  g_assert_true (gspg != NULL);
  g_assert_true (NC_IS_GALAXY_SHAPE_POP_GAUSS (gspg));

  gspg2 = nc_galaxy_shape_pop_gauss_ref (gspg);
  nc_galaxy_shape_pop_gauss_clear (&gspg2);
  g_assert_true (gspg2 == NULL);

  g_assert_true (NC_IS_GALAXY_SHAPE_POP_GAUSS (gspg));

  NCM_TEST_FREE (nc_galaxy_shape_pop_gauss_free, gspg);
}

void
test_nc_data_cluster_wl_factor_basic (void)
{
  NcGalaxyPositionFactor *position_factor = NC_GALAXY_POSITION_FACTOR (nc_galaxy_position_factor_flat_new (0.0, 2.0, -0.5, 0.5));
  NcGalaxyRedshiftFactor *redshift_factor = NC_GALAXY_REDSHIFT_FACTOR (nc_galaxy_redshift_factor_composed_new (0.0, 5.0));
  NcGalaxyShapeFactor *shape_factor       = NC_GALAXY_SHAPE_FACTOR (nc_galaxy_shape_factor_spectral_new (NC_GALAXY_WL_OBS_ELLIP_CONV_TRACE_DET));
  NcDataClusterWLFactor *dcwlf            = nc_data_cluster_wl_factor_new (position_factor, redshift_factor, shape_factor);
  NcDataClusterWLFactor *dcwlf2;

  g_assert_true (dcwlf != NULL);
  g_assert_true (NC_IS_DATA_CLUSTER_WL_FACTOR (dcwlf));

  dcwlf2 = nc_data_cluster_wl_factor_ref (dcwlf);
  nc_data_cluster_wl_factor_clear (&dcwlf2);
  g_assert_true (dcwlf2 == NULL);

  g_assert_true (NC_IS_DATA_CLUSTER_WL_FACTOR (dcwlf));

  /* new() dups its own refs via the construct properties. */
  nc_galaxy_position_factor_clear (&position_factor);
  nc_galaxy_redshift_factor_clear (&redshift_factor);
  nc_galaxy_shape_factor_clear (&shape_factor);

  NCM_TEST_FREE (nc_data_cluster_wl_factor_free, dcwlf);
}

void
test_nc_xcor_component_table_basic (void)
{
  NcmVector *chi = ncm_vector_new (64);
  NcmVector *W   = ncm_vector_new (64);
  NcXcorComponentTable *xcct, *xcct2;
  gdouble chi_min, chi_max;
  guint i;

  for (i = 0; i < 64; i++)
  {
    const gdouble chi_i = 1000.0 + 20.0 * i;
    const gdouble t     = (chi_i - 1630.0) / 300.0;

    ncm_vector_set (chi, i, chi_i);
    ncm_vector_set (W, i, exp (-0.5 * t * t));
  }

  xcct = nc_xcor_component_table_new (chi, W);

  g_assert_true (xcct != NULL);
  g_assert_true (NC_IS_XCOR_COMPONENT_TABLE (xcct));
  g_assert_cmpuint (nc_xcor_component_table_get_kind (xcct), ==, NC_XCOR_KERNEL_TABLE_KIND_DENSITY);
  g_assert_cmpuint (nc_xcor_component_table_get_order (xcct), ==, NCM_SPLINE_BSPLINE_DEFAULT_ORDER);
  g_assert_true (nc_xcor_component_table_get_normalize (xcct));
  g_assert_true (gsl_finite (nc_xcor_component_table_get_norm (xcct)));
  g_assert_true (nc_xcor_component_table_peek_spline (xcct) != NULL);
  g_assert_true (nc_xcor_component_table_peek_knots (xcct) != NULL);
  g_assert_cmpuint (nc_xcor_component_table_get_bessel_deriv (xcct), ==, 0);
  g_assert_cmpfloat (nc_xcor_component_table_eval_kernel_factor (xcct, 1500.0, 0.1), ==, 1.0);
  g_assert_cmpfloat (nc_xcor_component_table_eval_prefactor (xcct, 8), ==, 1.0);

  nc_xcor_component_table_get_support (xcct, &chi_min, &chi_max);
  g_assert_cmpfloat (chi_min, ==, 1000.0);
  g_assert_cmpfloat (chi_max, ==, 1000.0 + 20.0 * 63);
  g_assert_true (gsl_finite (nc_xcor_component_table_eval_W (xcct, 1630.0)));

  xcct2 = nc_xcor_component_table_ref (xcct);
  nc_xcor_component_table_clear (&xcct2);
  g_assert_true (xcct2 == NULL);

  ncm_vector_free (chi);
  ncm_vector_free (W);

  NCM_TEST_FREE (nc_xcor_component_table_free, xcct);
}

void
test_ncm_spectral_panels_basic (void)
{
  NcmSpectralPanels *sp = ncm_spectral_panels_new (2);
  NcmSpectralPanels *sp2;

  g_assert_true (NCM_IS_SPECTRAL_PANELS (sp));

  sp2 = ncm_spectral_panels_ref (sp);
  ncm_spectral_panels_clear (&sp2);
  g_assert_true (sp2 == NULL);

  g_assert_true (NCM_IS_SPECTRAL_PANELS (sp));

  NCM_TEST_FREE (ncm_spectral_panels_free, sp);
}

void
test_ncm_spectral_panels_builder_basic (void)
{
  NcmSpectralPanelsBuilder *builder = ncm_spectral_panels_builder_new ();
  NcmSpectralPanelsBuilder *builder2;

  g_assert_true (NCM_IS_SPECTRAL_PANELS_BUILDER (builder));

  builder2 = ncm_spectral_panels_builder_ref (builder);
  ncm_spectral_panels_builder_clear (&builder2);
  g_assert_true (builder2 == NULL);

  g_assert_true (NCM_IS_SPECTRAL_PANELS_BUILDER (builder));

  NCM_TEST_FREE (ncm_spectral_panels_builder_free, builder);
}

void
test_ncm_spectral_panels_product_basic (void)
{
  NcmSpectralPanelsProduct *prod = ncm_spectral_panels_product_new (2);
  NcmSpectralPanelsProduct *prod2;

  g_assert_true (NCM_IS_SPECTRAL_PANELS_PRODUCT (prod));

  prod2 = ncm_spectral_panels_product_ref (prod);
  ncm_spectral_panels_product_clear (&prod2);
  g_assert_true (prod2 == NULL);

  g_assert_true (NCM_IS_SPECTRAL_PANELS_PRODUCT (prod));

  NCM_TEST_FREE (ncm_spectral_panels_product_free, prod);
}

void
test_ncm_spectral_polar_basic (void)
{
  NcmSpectralPolar *sp = ncm_spectral_polar_new ();
  NcmSpectralPolar *sp2;

  g_assert_true (NCM_IS_SPECTRAL_POLAR (sp));

  sp2 = ncm_spectral_polar_ref (sp);
  ncm_spectral_polar_clear (&sp2);
  g_assert_true (sp2 == NULL);

  g_assert_true (NCM_IS_SPECTRAL_POLAR (sp));

  NCM_TEST_FREE (ncm_spectral_polar_free, sp);
}

void
test_ncm_mset_preset_basic (void)
{
  NcmMSetPreset *preset = ncm_mset_preset_new (NULL);
  NcmMSetPreset *preset2;

  g_assert_true (preset != NULL);
  g_assert_true (NCM_IS_MSET_PRESET (preset));

  preset2 = ncm_mset_preset_ref (preset);
  ncm_mset_preset_clear (&preset2);
  g_assert_true (preset2 == NULL);

  g_assert_true (NCM_IS_MSET_PRESET (preset));

  NCM_TEST_FREE (ncm_mset_preset_free, preset);
}

void
test_ncm_spectral_tensor_basic (void)
{
  NcmSpectralTensor *st = ncm_spectral_tensor_new (3);
  NcmSpectralTensor *st2;

  g_assert_true (NCM_IS_SPECTRAL_TENSOR (st));

  st2 = ncm_spectral_tensor_ref (st);
  ncm_spectral_tensor_clear (&st2);
  g_assert_true (st2 == NULL);

  g_assert_true (NCM_IS_SPECTRAL_TENSOR (st));

  NCM_TEST_FREE (ncm_spectral_tensor_free, st);
}

void
test_ncm_spectral_tensor_builder_basic (void)
{
  NcmSpectralTensorBuilder *builder = ncm_spectral_tensor_builder_new ();
  NcmSpectralTensorBuilder *builder2;

  g_assert_true (NCM_IS_SPECTRAL_TENSOR_BUILDER (builder));

  builder2 = ncm_spectral_tensor_builder_ref (builder);
  ncm_spectral_tensor_builder_clear (&builder2);
  g_assert_true (builder2 == NULL);

  g_assert_true (NCM_IS_SPECTRAL_TENSOR_BUILDER (builder));

  NCM_TEST_FREE (ncm_spectral_tensor_builder_free, builder);
}

void
test_ncm_spectral_diff2d_basic (void)
{
  NcmSpectralDiff2D *sd = ncm_spectral_diff2d_new ();
  NcmSpectralDiff2D *sd2;

  g_assert_true (NCM_IS_SPECTRAL_DIFF2D (sd));

  sd2 = ncm_spectral_diff2d_ref (sd);
  ncm_spectral_diff2d_clear (&sd2);
  g_assert_true (sd2 == NULL);

  g_assert_true (NCM_IS_SPECTRAL_DIFF2D (sd));

  NCM_TEST_FREE (ncm_spectral_diff2d_free, sd);
}

