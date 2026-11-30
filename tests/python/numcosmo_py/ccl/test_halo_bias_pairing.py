#
# test_halo_bias_pairing.py
#
# Mon Nov 16 2026
# Copyright  2026  Disrael Camargo
# <disrael.camargo@gmail.com>
#
# test_halo_bias_pairing.py
# Copyright (C) 2026 Disrael Camargo <disrael.camargo@gmail.com>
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

"""Unit tests for the CCL/NumCosmo halo bias pairings.

Each constructor must return a CCL halo bias, the NumCosmo multiplicity function its
mass function is built on, and a function building the NumCosmo halo bias. Both sides
must carry the configuration's mass definition, and every parameter of the NumCosmo
bias must equal the one CCL's object uses, with delta_c also read from CCL's
get_delta_c. The NumCosmo side is built on a mass function that is constructed but
never prepared, so no cosmology is computed.
"""

import pytest

pytest.importorskip("pyccl")
import pyccl
from pyccl.halos.halo_model_base import get_delta_c

import numcosmo_py.ccl.halo_bias_pairing as hbp
from numcosmo_py import Nc, Ncm

pytestmark = pytest.mark.ccl
Ncm.cfg_init()

MDef = Nc.MultiplicityFuncMassDef


def _build_nc_bias(pair: hbp.HaloBiasPair) -> tuple[Nc.HaloMassFunction, Nc.HaloBias]:
    """Build the NumCosmo side of a pair on an unprepared mass function."""
    dist = Nc.Distance.new(2.0)
    ps = Nc.PowspecMLTransfer.new(Nc.TransferFuncEH.new())
    psf = Ncm.PowspecFilter.new(ps, Ncm.PowspecFilterType.TOPHAT)
    hmf = Nc.HaloMassFunction.new(dist, psf, pair.nc_mulf)

    return hmf, pair.nc_bias_new(hmf)


def _ccl_delta_c() -> float:
    """Return the delta_c CCL's three bias models use."""
    return get_delta_c(None, None, kind="EdS")


def test_sheth99_pair() -> None:
    """Check the Sheth & Tormen (1999) pair and its parameters."""
    pair = hbp.sheth99_pair()
    ccl_bias, nc_mulf, _ = pair
    hmf, nc_bias = _build_nc_bias(pair)

    assert isinstance(ccl_bias, pyccl.halos.HaloBiasSheth99)
    assert isinstance(nc_mulf, Nc.MultiplicityFuncST)
    assert isinstance(nc_bias, Nc.HaloBiasSTSpher)
    assert ccl_bias.mass_def.Delta == "fof"
    assert nc_mulf.get_mdef() == MDef.MEAN
    assert nc_bias.peek_mass_function() is hmf

    assert ccl_bias.use_delta_c_fit is False
    assert nc_bias.get_delta_c() == _ccl_delta_c()
    assert nc_bias.get_delta_c() == hbp.DELTA_C_EDS
    assert nc_bias.get_a() == ccl_bias.a
    assert nc_bias.get_p() == ccl_bias.p


def test_sheth01_pair() -> None:
    """Check the Sheth, Mo & Tormen (2001) pair and its parameters."""
    pair = hbp.sheth01_pair()
    ccl_bias, nc_mulf, _ = pair
    hmf, nc_bias = _build_nc_bias(pair)

    assert isinstance(ccl_bias, pyccl.halos.HaloBiasSheth01)
    assert isinstance(nc_mulf, Nc.MultiplicityFuncST)
    assert isinstance(nc_bias, Nc.HaloBiasSTEllip)
    assert ccl_bias.mass_def.Delta == "fof"
    assert nc_mulf.get_mdef() == MDef.MEAN
    assert nc_bias.peek_mass_function() is hmf

    assert nc_bias.get_delta_c() == _ccl_delta_c()
    assert nc_bias.get_delta_c() == ccl_bias.dc
    assert nc_bias.get_a() == ccl_bias.a
    assert nc_bias.get_b() == ccl_bias.b
    assert nc_bias.get_c() == ccl_bias.c


@pytest.mark.parametrize("rho_type, nc_mdef, Delta", hbp.TINKER10_BIAS_MDEFS)
def test_tinker10_pair(
    rho_type: str, nc_mdef: Nc.MultiplicityFuncMassDef, Delta: int
) -> None:
    """Check the Tinker et al. (2010) pair, its mass definition and parameters."""
    pair = hbp.tinker10_pair(rho_type, nc_mdef, Delta)
    ccl_bias, nc_mulf, _ = pair
    hmf, nc_bias = _build_nc_bias(pair)

    assert isinstance(ccl_bias, pyccl.halos.HaloBiasTinker10)
    assert isinstance(nc_mulf, Nc.MultiplicityFuncTinker)
    assert isinstance(nc_bias, Nc.HaloBiasTinker)
    assert ccl_bias.mass_def.rho_type == rho_type
    assert ccl_bias.mass_def.Delta == Delta
    assert nc_mulf.get_mdef() == nc_mdef
    assert nc_mulf.get_Delta() == float(Delta)
    assert nc_mulf.get_property("linear-interp") is True
    assert nc_bias.peek_mass_function() is hmf

    assert nc_bias.get_delta_c() == _ccl_delta_c()
    assert nc_bias.get_delta_c() == ccl_bias.dc
    assert nc_bias.get_B() == ccl_bias.B
    assert nc_bias.get_b() == ccl_bias.b
    assert nc_bias.get_c() == ccl_bias.c


def test_unaligned_parameters_are_numcosmo_defaults() -> None:
    """Check that the parameters other than delta_c are NumCosmo's defaults.

    The pairs set NumCosmo's delta_c to CCL's value; every other parameter equals that
    of the object NumCosmo's plain constructor builds.
    """
    hmf, st_spher = _build_nc_bias(hbp.sheth99_pair())
    default_spher = Nc.HaloBiasSTSpher.new(hmf)
    assert isinstance(st_spher, Nc.HaloBiasSTSpher)
    assert st_spher.get_a() == default_spher.get_a()
    assert st_spher.get_p() == default_spher.get_p()

    hmf, st_ellip = _build_nc_bias(hbp.sheth01_pair())
    default_ellip = Nc.HaloBiasSTEllip.new(hmf)
    assert isinstance(st_ellip, Nc.HaloBiasSTEllip)
    assert st_ellip.get_a() == default_ellip.get_a()
    assert st_ellip.get_b() == default_ellip.get_b()
    assert st_ellip.get_c() == default_ellip.get_c()

    hmf, tinker = _build_nc_bias(hbp.tinker10_pair("critical", MDef.CRITICAL, 200))
    default_tinker = Nc.HaloBiasTinker.new(hmf)
    assert isinstance(tinker, Nc.HaloBiasTinker)
    assert tinker.get_B() == default_tinker.get_B()
    assert tinker.get_b() == default_tinker.get_b()
    assert tinker.get_c() == default_tinker.get_c()


def test_tinker10_pair_rejects_unpaired_rho_type() -> None:
    """Check that tinker10_pair raises ValueError for a rho_type it does not pair."""
    with pytest.raises(ValueError, match="only mean-density and critical"):
        hbp.tinker10_pair("virial", MDef.VIRIAL, 200)


def test_tinker10_pair_rejects_mismatched_mdef() -> None:
    """Check that tinker10_pair raises ValueError when nc_mdef does not match."""
    with pytest.raises(ValueError, match="does not match rho_type"):
        hbp.tinker10_pair("matter", MDef.CRITICAL, 200)
