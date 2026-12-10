#
# _halo.py
#
# Wed Feb 8 10:00:00 2023
# Copyright  2023  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# _halo.py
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

"""Compare CCL and NumCosmo halo mass functions and halo biases."""

from collections.abc import Callable

import numpy as np
import numpy.typing as npt
import pyccl

import numcosmo_py.cosmology as ncc
from numcosmo_py import Nc, Ncm
from numcosmo_py.ccl.comparison._core import CompareFunc1d
from numcosmo_py.plotting.tools import latex_float


def compare_mass_function(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ccl_hmf: pyccl.halos.MassFunc,
    nc_mulf: Nc.MultiplicityFunc,
    m: npt.NDArray[np.float64],
    z: float,
    *,
    model: str = "unnamed",
) -> CompareFunc1d:
    r"""Compare the halo mass function from CCL and NumCosmo.

    Returns a :class:`CompareFunc1d` with
    :math:`M \, \mathrm{d}n/\mathrm{d}\log_{10}M`, in
    :math:`M_\odot \, \mathrm{Mpc}^{-3}`, for CCL (``y1``) and NumCosmo (``y2``) at
    each mass in ``m``, in solar masses, and at redshift ``z``. CCL's mass function
    returns :math:`\mathrm{d}n/\mathrm{d}\log_{10}M`; NumCosmo's
    :meth:`Nc.HaloMassFunction.dn_dlnM` is multiplied by :math:`\ln 10`. Both are
    then multiplied by :math:`M`. ``model`` labels the comparison.

    The caller supplies ``ccl_hmf`` and ``nc_mulf`` for the same mass definition, for
    example from :mod:`numcosmo_py.ccl.multiplicity_func_pairing`; this function
    does not check that they match.

    NumCosmo's mass function is built from ``cosmology.dist``, the power-spectrum
    filter ``cosmology.psf_tophat`` and ``nc_mulf``; building it sets that filter on
    ``nc_mulf``. The filter tabulates :math:`\sigma(R, z)` and its derivative for
    :math:`z` between its ``zi`` and ``zf`` properties and extrapolates them outside
    that range. If ``z`` is outside that range, :class:`ValueError` is raised before
    either code is evaluated.
    """
    cosmo = cosmology.cosmo
    psf = cosmology.psf_tophat
    _check_filter_redshift(psf, z)
    a = 1.0 / (1.0 + z)

    nc_hmf = Nc.HaloMassFunction.new(cosmology.dist, psf, nc_mulf)

    ccl_nm = m * np.asarray(ccl_hmf(ccl_cosmo, m, a), dtype=np.float64)
    nc_nm = m * np.array(
        [nc_hmf.dn_dlnM(cosmo, lnm, z) * np.log(10.0) for lnm in np.log(m)],
        dtype=np.float64,
    )

    return CompareFunc1d(
        x=m,
        y1=ccl_nm,
        y2=nc_nm,
        model=model,
        x_symbol="M",
        y_symbol=(
            r"{\left[M\frac{\mathrm{d}n}{\mathrm{d}\log_{10}M}\right]_{z="
            + latex_float(z)
            + r"}}"
        ),
        x_unit=r"$M_\odot$",
        y_unit=r"$M_\odot\,$Mpc${}^{-3}$",
        xscale="log",
        yscale="log",
    )


def compare_multiplicity_function(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ccl_hmf: pyccl.halos.MassFunc,
    nc_mulf: Nc.MultiplicityFunc,
    m: npt.NDArray[np.float64],
    z: float,
    *,
    model: str = "unnamed",
) -> CompareFunc1d:
    r"""Compare the multiplicity function f(sigma) from CCL and NumCosmo.

    Returns a :class:`CompareFunc1d` with :math:`f(\sigma)` for CCL (``y1``) and
    NumCosmo (``y2``) as a function of :math:`\sigma` (``x``), for the masses in
    ``m``, in solar masses, at redshift ``z``. Both codes evaluate :math:`f` at the
    same :math:`\sigma`, NumCosmo's :math:`\sigma(M, z)`, so differences in
    :math:`\sigma(M, z)` do not enter. The caller supplies a matched pair, as for
    :func:`compare_mass_function`.

    For each mass, :meth:`Nc.HaloMassFunction.lnM_to_lnR` converts :math:`\ln M`
    to :math:`\ln R`, and :meth:`Nc.HaloMassFunction.sigma_lnR` reads
    :math:`\sigma` at that radius and ``z`` from ``cosmology.psf_tophat``; ``z``
    must lie in the filter's redshift range, and the filter is set on ``nc_mulf``, as
    for :func:`compare_mass_function`. CCL then receives :math:`\sigma`,
    :math:`\ln M` and :math:`a = 1/(1 + z)`.
    NumCosmo's side is :meth:`Nc.HaloMassFunction.f_lnR` at :math:`\ln R` and ``z``,
    which reads the same :math:`\sigma` from the filter.

    At 200c and 500c, Bocquet (2016) multiplies :math:`f` by a mass-dependent
    correction factor. CCL's ``_get_fsigma`` includes it, and so does
    :meth:`Nc.HaloMassFunction.f_lnR`, the :math:`f` that
    :meth:`Nc.HaloMassFunction.dn_dlnR` uses. Where the family uses them, each code
    computes its own :math:`\delta_c`, :math:`\Omega_m(z)` and :math:`\Delta`;
    their differences are part of the comparison.

    CCL's side is the private method ``_get_fsigma`` of
    :class:`pyccl.halos.MassFunc`;
    ``tests/python/numcosmo_py/ccl/test_comparison.py`` checks its signature.
    """
    cosmo = cosmology.cosmo
    psf = cosmology.psf_tophat
    _check_filter_redshift(psf, z)
    a = 1.0 / (1.0 + z)

    nc_hmf = Nc.HaloMassFunction.new(cosmology.dist, psf, nc_mulf)

    lnM = np.log(m)
    lnR = np.array([nc_hmf.lnM_to_lnR(cosmo, lnM_i) for lnM_i in lnM], dtype=np.float64)
    sigma = np.array(
        [nc_hmf.sigma_lnR(cosmo, lnR_i, z) for lnR_i in lnR], dtype=np.float64
    )

    ccl_f = np.asarray(ccl_hmf._get_fsigma(ccl_cosmo, sigma, a, lnM), dtype=np.float64)

    nc_f = np.array([nc_hmf.f_lnR(cosmo, lnR_i, z) for lnR_i in lnR], dtype=np.float64)

    return CompareFunc1d(
        x=sigma,
        y1=ccl_f,
        y2=nc_f,
        model=model,
        x_symbol=r"\sigma",
        y_symbol=r"{\left[f(\sigma)\right]_{z=" + latex_float(z) + r"}}",
        xscale="log",
        yscale="log",
    )


# Halo bias


def _nc_halo_bias_at_sigma(
    cosmology: ncc.Cosmology,
    nc_mulf: Nc.MultiplicityFunc,
    nc_bias_new: Callable[[Nc.HaloMassFunction], Nc.HaloBias],
    m: npt.NDArray[np.float64],
    z: float,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Return NumCosmo's sigma(M, z) and halo bias at the masses m and redshift z."""
    cosmo = cosmology.cosmo
    nc_hmf = Nc.HaloMassFunction.new(cosmology.dist, cosmology.psf_tophat, nc_mulf)
    nc_bias = nc_bias_new(nc_hmf)

    lnM = np.log(m)
    lnR = np.array([nc_hmf.lnM_to_lnR(cosmo, lnM_i) for lnM_i in lnM], dtype=np.float64)
    sigma = np.array(
        [nc_hmf.sigma_lnR(cosmo, lnR_i, z) for lnR_i in lnR], dtype=np.float64
    )
    nc_b = np.array(
        [
            nc_bias.eval(cosmo, sigma_i, lnM_i, z)
            for sigma_i, lnM_i in zip(sigma, lnM, strict=True)
        ],
        dtype=np.float64,
    )

    return sigma, nc_b


def compare_halo_bias(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ccl_bias: pyccl.halos.HaloBias,
    nc_mulf: Nc.MultiplicityFunc,
    nc_bias_new: Callable[[Nc.HaloMassFunction], Nc.HaloBias],
    m: npt.NDArray[np.float64],
    z: float,
    *,
    model: str = "unnamed",
) -> CompareFunc1d:
    r"""Compare the halo bias b(M, z) from CCL and NumCosmo.

    Returns a :class:`CompareFunc1d` with the halo bias :math:`b` for CCL (``y1``)
    and NumCosmo (``y2``) at each mass in ``m``, in solar masses, and at redshift
    ``z``. Each code evaluates :math:`b` at its own :math:`\sigma(M, z)`, so their
    differences in :math:`\sigma(M, z)` are part of the comparison. ``model`` labels
    the comparison.

    The caller supplies ``ccl_bias``, ``nc_mulf`` and ``nc_bias_new`` for the same
    model and mass definition, for example from
    :mod:`numcosmo_py.ccl.halo_bias_pairing`, whose pairs unpack into these three
    arguments; this function does not check that they match.

    NumCosmo's mass function is built from ``cosmology.dist``, the power-spectrum
    filter ``cosmology.psf_tophat`` and ``nc_mulf``; building it sets that filter on
    ``nc_mulf``. ``nc_bias_new`` builds NumCosmo's bias object on that mass function.
    For each mass, :meth:`Nc.HaloMassFunction.lnM_to_lnR` and
    :meth:`Nc.HaloMassFunction.sigma_lnR` give :math:`\sigma`, and
    :meth:`Nc.HaloBias.eval` gives :math:`b`. CCL's side is the bias object's
    ``__call__`` at :math:`a = 1/(1 + z)`. The filter tabulates
    :math:`\sigma(R, z)` for :math:`z` between its ``zi`` and ``zf`` properties and
    extrapolates it outside that range. If ``z`` is outside that range,
    :class:`ValueError` is raised before either code is evaluated.
    """
    _check_filter_redshift(cosmology.psf_tophat, z)
    a = 1.0 / (1.0 + z)

    _, nc_b = _nc_halo_bias_at_sigma(cosmology, nc_mulf, nc_bias_new, m, z)
    ccl_b = np.asarray(ccl_bias(ccl_cosmo, m, a), dtype=np.float64)

    return CompareFunc1d(
        x=m,
        y1=ccl_b,
        y2=nc_b,
        model=model,
        x_symbol="M",
        y_symbol=r"{\left[b(M)\right]_{z=" + latex_float(z) + r"}}",
        x_unit=r"$M_\odot$",
        xscale="log",
        yscale="linear",
    )


def compare_halo_bias_sigma(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ccl_bias: pyccl.halos.HaloBias,
    nc_mulf: Nc.MultiplicityFunc,
    nc_bias_new: Callable[[Nc.HaloMassFunction], Nc.HaloBias],
    m: npt.NDArray[np.float64],
    z: float,
    *,
    model: str = "unnamed",
) -> CompareFunc1d:
    r"""Compare the halo bias b(sigma) from CCL and NumCosmo.

    Returns a :class:`CompareFunc1d` with the halo bias :math:`b` for CCL (``y1``)
    and NumCosmo (``y2``) as a function of :math:`\sigma` (``x``), for the masses in
    ``m``, in solar masses, at redshift ``z``. Both codes evaluate :math:`b` at the
    same :math:`\sigma`, NumCosmo's :math:`\sigma(M, z)`, so differences in
    :math:`\sigma(M, z)` do not enter. The caller supplies a matched pair, as for
    :func:`compare_halo_bias`.

    NumCosmo's :math:`\sigma` and :math:`b` are computed as in
    :func:`compare_halo_bias`; ``z`` must lie in the redshift range of
    ``cosmology.psf_tophat``, else :class:`ValueError` is raised before either code
    is evaluated. CCL then receives :math:`\sigma` and :math:`a = 1/(1 + z)`. For
    Tinker et al. (2010), each code computes its own :math:`\Omega_m(z)` and
    :math:`\Delta_m`; their differences are part of the comparison.

    CCL's side is the private method ``_get_bsigma`` of
    :class:`pyccl.halos.HaloBias`;
    ``tests/python/numcosmo_py/ccl/test_comparison.py`` checks its signature.
    """
    _check_filter_redshift(cosmology.psf_tophat, z)
    a = 1.0 / (1.0 + z)

    sigma, nc_b = _nc_halo_bias_at_sigma(cosmology, nc_mulf, nc_bias_new, m, z)
    ccl_b = np.asarray(ccl_bias._get_bsigma(ccl_cosmo, sigma, a), dtype=np.float64)

    return CompareFunc1d(
        x=sigma,
        y1=ccl_b,
        y2=nc_b,
        model=model,
        x_symbol=r"\sigma",
        y_symbol=r"{\left[b(\sigma)\right]_{z=" + latex_float(z) + r"}}",
        xscale="log",
        yscale="linear",
    )


def _check_filter_redshift(psf: Ncm.PowspecFilter, z: float) -> None:
    """Raise ValueError if z is outside the redshift range of the filter psf."""
    zi = psf.props.zi
    zf = psf.props.zf
    if not zi <= z <= zf:
        raise ValueError(
            f"z = {z:g} is outside the filter's redshift range [{zi:g}, {zf:g}]."
        )
