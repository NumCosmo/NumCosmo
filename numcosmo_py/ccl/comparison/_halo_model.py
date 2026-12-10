#
# _halo_model.py
#
# Thu Dec 10 14:30:00 2026
# Copyright  2026  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# _halo_model.py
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

"""Compare the CCL and NumCosmo halo models of the matter power spectrum."""

import numpy as np
import numpy.typing as npt
import pyccl

import numcosmo_py.cosmology as ncc
from numcosmo_py import Nc
from numcosmo_py.ccl.comparison._core import CompareFunc1d
from numcosmo_py.ccl.comparison._halo import _check_filter_redshift
from numcosmo_py.plotting.tools import latex_float

HALO_MODEL_TERMS: dict[str, str] = {
    "one-halo": r"P_\mathrm{1h}",
    "two-halo": r"P_\mathrm{2h}",
    "total": r"P_\mathrm{hm}",
}


def compare_halo_model_power_spectrum(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ccl_hmc: pyccl.halos.HMCalculator,
    ccl_prof: pyccl.halos.HaloProfile,
    nc_hmi: Nc.HaloModelIntegrator,
    nc_dp: Nc.HaloDensityProfile,
    k: npt.NDArray[np.float64],
    z: float,
    *,
    term: str = "total",
    model: str = "unnamed",
) -> CompareFunc1d:
    r"""Compare the halo-model matter power spectrum from CCL and NumCosmo.

    Returns a :class:`CompareFunc1d` with one term of the spectrum, in
    :math:`\mathrm{Mpc}^3`, for CCL (``y1``) and NumCosmo (``y2``) at each comoving
    wavenumber of ``k``, in :math:`\mathrm{Mpc}^{-1}`, and at redshift ``z``. ``term``
    is ``"one-halo"``, ``"two-halo"`` or ``"total"``, their sum; any other value raises
    :class:`ValueError`. ``model`` labels the comparison.

    CCL's terms are :func:`pyccl.halos.halomod_power_spectrum` with ``get_2h=False``
    and with ``get_1h=False``, for the mass grid of ``ccl_hmc``. NumCosmo's are
    :math:`I_2^0` and :math:`P_\mathrm{lin} (I_1^1)^2`, with the two integrals from
    :meth:`Nc.HaloModelIntegrator.eval` and the linear spectrum from
    ``cosmology.ps_ml``, which raises :class:`AttributeError` if ``cosmology`` has
    none.

    The caller supplies the two sides for the same model: the mass function and the
    bias of ``ccl_hmc`` paired with those of ``nc_hmi``, for example from
    :mod:`numcosmo_py.ccl.multiplicity_func_pairing` and
    :mod:`numcosmo_py.ccl.halo_bias_pairing`, and ``ccl_prof`` with the profile, the
    concentration relation and the mass definition of ``nc_dp``. This function does
    not check that they match. CCL integrates on a fixed mass grid and places the mass
    below it at the lowest mass of the grid, while NumCosmo chooses the mass range
    from its tolerance, so the agreement is limited by the grid of ``ccl_hmc``.

    The mass function of ``nc_hmi`` reads the filter ``cosmology.psf_tophat``, which
    tabulates :math:`\sigma(R, z)` for :math:`z` between its ``zi`` and ``zf``
    properties. If ``z`` is outside that range, :class:`ValueError` is raised before
    either code is evaluated.
    """
    if term not in HALO_MODEL_TERMS:
        raise ValueError(
            f"term = {term!r}: expected one of {', '.join(map(repr, HALO_MODEL_TERMS))}."
        )
    ps_ml = cosmology.ps_ml
    _check_filter_redshift(cosmology.psf_tophat, z)

    cosmo = cosmology.cosmo
    a = 1.0 / (1.0 + z)
    k = np.asarray(k, dtype=np.float64)

    ccl_1h = np.zeros_like(k)
    ccl_2h = np.zeros_like(k)
    nc_1h = np.zeros_like(k)
    nc_2h = np.zeros_like(k)

    if term != "two-halo":
        ccl_1h = np.asarray(
            pyccl.halos.halomod_power_spectrum(
                ccl_cosmo, ccl_hmc, k, a, ccl_prof, get_2h=False
            ),
            dtype=np.float64,
        )
    if term != "one-halo":
        ccl_2h = np.asarray(
            pyccl.halos.halomod_power_spectrum(
                ccl_cosmo, ccl_hmc, k, a, ccl_prof, get_1h=False
            ),
            dtype=np.float64,
        )

    I_1_1, I_2_0, _, _, _ = nc_hmi.eval(cosmo, nc_dp, z, k.tolist())
    if term != "two-halo":
        nc_1h = np.array(I_2_0, dtype=np.float64)
    if term != "one-halo":
        p_lin = np.array([ps_ml.eval(cosmo, z, ki) for ki in k])
        nc_2h = p_lin * np.array(I_1_1, dtype=np.float64) ** 2

    return CompareFunc1d(
        x=k,
        y1=ccl_1h + ccl_2h,
        y2=nc_1h + nc_2h,
        model=model,
        x_symbol="k",
        y_symbol=(
            r"{\left["
            + HALO_MODEL_TERMS[term]
            + r"\right]_{z="
            + latex_float(z)
            + r"}}"
        ),
        x_unit=r"Mpc${}^{-1}$",
        y_unit=r"Mpc${}^3$",
        xscale="log",
        yscale="log",
    )
