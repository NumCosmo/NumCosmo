#
# test_comparison_halo_model.py
#
# Thu Dec 10 14:40:00 2026
# Copyright  2026  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# test_comparison_halo_model.py
# Copyright (C) 2026 Sandro Dias Pinto Vitenti <vitenti@uel.br>
#
# numcosmo is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# numcosmo is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
# See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program.  If not, see <http://www.gnu.org/licenses/>.

"""Tests of numcosmo_py.ccl.comparison.compare_halo_model_power_spectrum.

The halo-model matter power spectrum of Nc.HaloModelIntegrator is compared with CCL's
halomod_power_spectrum for one model: Tinker (2008) mass function, Tinker et al. (2010)
bias, Duffy et al. (2008) concentration and the truncated NFW profile, at 200 times the
mean density, with the Eisenstein-Hu linear spectrum on both sides.
"""

from collections.abc import Iterator
from typing import NamedTuple

import numpy as np
import pytest
from numpy.testing import assert_allclose

pytest.importorskip("pyccl")
# flake8: noqa: E402
import pyccl

import numcosmo_py.ccl.comparison as nc_cmp
from numcosmo_py import Nc, Ncm
from numcosmo_py.ccl.halo_bias_pairing import tinker10_pair
from numcosmo_py.ccl.multiplicity_func_pairing import tinker08_pair
from numcosmo_py.ccl.nc_ccl import CCLParams, create_nc_obj
from numcosmo_py.cosmology import Cosmology

pytestmark = pytest.mark.ccl
Ncm.cfg_init()

MDef = Nc.MultiplicityFuncMassDef

# Comoving wavenumbers in 1/Mpc and redshifts of the comparisons.
K = np.geomspace(1.0e-2, 2.0, 12)
REDSHIFTS = (0.0, 1.0)

# Bound on |P_NumCosmo / P_CCL - 1| for each term with CCL's mass grid refined to 4096
# points between 10^6.5 and 10^16.5 solar masses: the smallest power of ten at least
# twice the largest difference measured over K and REDSHIFTS.
# Measured: one-halo 7.6e-8 and 6.8e-7, two-halo 1.1e-6 and 2.2e-6, total 3.6e-8 and
# 4.3e-7, at z = 0 and 1.
FINE_GRID_RELTOL = {"one-halo": 1.0e-5, "two-halo": 1.0e-5, "total": 1.0e-6}
# The same bound for the total with CCL's default mass grid, 128 points between 10^8
# and 10^16 solar masses. Measured: 6.1e-5 and 2.0e-5.
DEFAULT_GRID_RELTOL = 1.0e-3


class HaloModelSetup(NamedTuple):
    """The two sides of one halo model."""

    ccl_cosmo: pyccl.Cosmology
    cosmology: Cosmology
    ccl_hmc_default: pyccl.halos.HMCalculator
    ccl_hmc_fine: pyccl.halos.HMCalculator
    ccl_prof: pyccl.halos.HaloProfile
    nc_hmi: Nc.HaloModelIntegrator
    nc_dp: Nc.HaloDensityProfile


@pytest.fixture(name="setup", scope="module")
def fixture_setup() -> Iterator[HaloModelSetup]:
    """Build the paired CCL and NumCosmo halo models with CCL's high-precision preset."""
    CCLParams.set_high_prec_params()

    ccl_cosmo = pyccl.Cosmology(
        Omega_c=0.266,
        Omega_b=0.049,
        h=0.673,
        sigma8=0.83,
        n_s=0.96,
        transfer_function="eisenstein_hu",
        matter_power_spectrum="linear",
    )
    cosmology = create_nc_obj(ccl_cosmo)
    psf = cosmology.psf_tophat
    assert psf is not None
    psf.set_zf(2.0)
    psf.prepare(cosmology.cosmo)

    ccl_hmf, _ = tinker08_pair("matter", MDef.MEAN, 200)
    bias_pair = tinker10_pair("matter", MDef.MEAN, 200)
    nc_hmf = Nc.HaloMassFunction.new(cosmology.dist, psf, bias_pair.nc_mulf)
    nc_hmi = Nc.HaloModelIntegrator.new(bias_pair.nc_bias_new(nc_hmf))
    nc_dp = Nc.HaloDensityProfileNFW.new(
        Nc.HaloCMDuffy08.new(Nc.HaloMassSummaryMassDef.MEAN, 200.0)
    )

    mass_def = pyccl.halos.MassDef(200, "matter")
    ccl_prof = pyccl.halos.HaloProfileNFW(
        mass_def=mass_def,
        concentration=pyccl.halos.ConcentrationDuffy08(mass_def=mass_def),
    )
    ccl_hmc_default = pyccl.halos.HMCalculator(
        mass_function=ccl_hmf, halo_bias=bias_pair.ccl_bias, mass_def=mass_def
    )
    ccl_hmc_fine = pyccl.halos.HMCalculator(
        mass_function=ccl_hmf,
        halo_bias=bias_pair.ccl_bias,
        mass_def=mass_def,
        log10M_min=6.5,
        log10M_max=16.5,
        nM=4096,
    )

    yield HaloModelSetup(
        ccl_cosmo, cosmology, ccl_hmc_default, ccl_hmc_fine, ccl_prof, nc_hmi, nc_dp
    )

    CCLParams.set_default_params()


def _compare(
    setup: HaloModelSetup, hmc: pyccl.halos.HMCalculator, z: float, term: str
) -> nc_cmp.CompareFunc1d:
    """Call compare_halo_model_power_spectrum on the setup with one CCL mass grid."""
    return nc_cmp.compare_halo_model_power_spectrum(
        setup.ccl_cosmo,
        setup.cosmology,
        hmc,
        setup.ccl_prof,
        setup.nc_hmi,
        setup.nc_dp,
        K,
        z,
        term=term,
        model="Tinker08 200m, Duffy08, NFW",
    )


def _max_rel_diff(cmp: nc_cmp.CompareFunc1d) -> float:
    """Return the largest |y2 / y1 - 1| of a comparison."""
    return float(np.max(np.abs(cmp.y2 / cmp.y1 - 1.0)))


@pytest.mark.parametrize("term", ["one-halo", "two-halo", "total"])
@pytest.mark.parametrize("z", REDSHIFTS)
def test_compare_halo_model_fine_grid(
    setup: HaloModelSetup, z: float, term: str
) -> None:
    """Each term agrees with CCL's when CCL's mass grid is refined."""
    cmp = _compare(setup, setup.ccl_hmc_fine, z, term)

    assert _max_rel_diff(cmp) <= FINE_GRID_RELTOL[term]


@pytest.mark.parametrize("z", REDSHIFTS)
def test_compare_halo_model_default_grid(setup: HaloModelSetup, z: float) -> None:
    """The total spectrum agrees with CCL's default mass grid to that grid's accuracy."""
    cmp = _compare(setup, setup.ccl_hmc_default, z, "total")

    assert _max_rel_diff(cmp) <= DEFAULT_GRID_RELTOL


def test_compare_halo_model_terms_add(setup: HaloModelSetup) -> None:
    """The total is the sum of the one-halo and two-halo terms, for both codes."""
    one = _compare(setup, setup.ccl_hmc_default, 0.0, "one-halo")
    two = _compare(setup, setup.ccl_hmc_default, 0.0, "two-halo")
    total = _compare(setup, setup.ccl_hmc_default, 0.0, "total")

    assert_allclose(total.y1, one.y1 + two.y1, rtol=1.0e-13)
    assert_allclose(total.y2, one.y2 + two.y2, rtol=1.0e-13)


def test_compare_halo_model_reporting(setup: HaloModelSetup) -> None:
    """Check that compare_halo_model_power_spectrum reports through CompareFunc1d."""
    cmp = _compare(setup, setup.ccl_hmc_default, 0.0, "total")

    assert isinstance(cmp, nc_cmp.CompareFunc1d)
    assert_allclose(cmp.x, K, rtol=0.0, atol=0.0)
    assert cmp.y1.shape == K.shape
    assert cmp.y2.shape == K.shape
    assert np.all(cmp.y1 > 0.0)
    assert np.all(cmp.y2 > 0.0)
    assert cmp.model == "Tinker08 200m, Duffy08, NFW"
    assert cmp.rel_diff_max >= cmp.rel_diff_min
    assert len(cmp.summary_row()) == len(nc_cmp.CompareFunc1d.table_header())


def test_compare_halo_model_rejects_unknown_term(setup: HaloModelSetup) -> None:
    """A term other than the three named ones is an error."""
    with pytest.raises(ValueError, match="term = 'three-halo'"):
        _compare(setup, setup.ccl_hmc_default, 0.0, "three-halo")


def test_compare_halo_model_rejects_redshift_outside_filter(
    setup: HaloModelSetup,
) -> None:
    """A redshift above the range of the variance filter is an error."""
    with pytest.raises(ValueError, match="outside the filter's redshift range"):
        _compare(setup, setup.ccl_hmc_default, 5.0, "total")


def test_compare_halo_model_needs_linear_spectrum(setup: HaloModelSetup) -> None:
    """A cosmology without a linear power spectrum is an error."""
    cosmology = Cosmology(
        cosmo=setup.cosmology.cosmo,
        dist=setup.cosmology.dist,
        psf_tophat=setup.cosmology.psf_tophat,
    )

    with pytest.raises(AttributeError, match="Linear matter power spectrum not set"):
        nc_cmp.compare_halo_model_power_spectrum(
            setup.ccl_cosmo,
            cosmology,
            setup.ccl_hmc_default,
            setup.ccl_prof,
            setup.nc_hmi,
            setup.nc_dp,
            K,
            0.0,
        )
