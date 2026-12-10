#
# _powspec.py
#
# Wed Feb 8 10:00:00 2023
# Copyright  2023  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# _powspec.py
# Copyright (C) 2023 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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

"""Compare CCL and NumCosmo power spectra and their filtered variance."""

import numpy as np
import pyccl

import numcosmo_py.cosmology as ncc
from numcosmo_py.ccl.comparison._core import CompareFunc1d
from numcosmo_py.plotting.tools import latex_float


def compare_power_spectrum_linear(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    k: np.ndarray,
    z: float,
    *,
    model: str = "unnamed",
) -> CompareFunc1d:
    """Compare power spectrum from CCL and NumCosmo."""
    cosmo = cosmology.cosmo
    ps_lin = cosmology.ps_ml

    a = 1.0 / (1.0 + z)
    ccl_pk = pyccl.linear_matter_power(ccl_cosmo, k, a)
    nc_pk = np.array([ps_lin.eval(cosmo, z, k_i) for k_i in k])

    return CompareFunc1d(
        x=k,
        y1=ccl_pk,
        y2=nc_pk,
        model=model,
        x_symbol="k",
        y_symbol=r"{P_{k,z={" + latex_float(z) + r"}}^\mathrm{lin}}",
        x_unit="Mpc${}^{-1}$",
        y_unit="Mpc${}^3$",
        xscale="log",
        yscale="log",
    )


def compare_power_spectrum_nonlinear(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    k: np.ndarray,
    z: float,
    *,
    model: str = "unnamed",
) -> CompareFunc1d:
    """Compare power spectrum from CCL and NumCosmo."""
    cosmo = cosmology.cosmo
    ps_nln = cosmology.ps_mnl

    a = 1.0 / (1.0 + z)
    ccl_pk = pyccl.power.nonlin_matter_power(ccl_cosmo, k, a)
    nc_pk = np.array([ps_nln.eval(cosmo, z, k_i) for k_i in k])

    return CompareFunc1d(
        x=k,
        y1=ccl_pk,
        y2=nc_pk,
        model=model,
        x_symbol="k",
        y_symbol=r"{P_{k,z={" + latex_float(z) + r"}}^\mathrm{nln}}",
        x_unit="Mpc${}^{-1}$",
        y_unit="Mpc${}^3$",
        xscale="log",
        yscale="log",
    )


def compare_sigma_r(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    r: np.ndarray,
    z: float,
    *,
    model: str = "unnamed",
) -> CompareFunc1d:
    """Compare sigma r from CCL and NumCosmo."""
    psf = cosmology.psf_tophat

    a = 1.0 / (1.0 + z)
    ccl_sigma = pyccl.sigmaR(ccl_cosmo, r, a)
    nc_sigma = np.array([psf.eval_sigma(z, r_i) for r_i in r])

    return CompareFunc1d(
        x=r,
        y1=ccl_sigma,
        y2=nc_sigma,
        model=model,
        x_symbol="r",
        y_symbol=r"\sigma_R",
        x_unit="Mpc",
        y_unit="Mpc",
        xscale="log",
        yscale="log",
    )


# Two-point correlation functions
# CMB lensing
