#
# _two_point.py
#
# Wed Feb 8 10:00:00 2023
# Copyright  2023  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# _two_point.py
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

"""Compare CCL and NumCosmo two-point kernels and angular power spectra."""

import numpy as np
import numpy.typing as npt
import pyccl

import numcosmo_py.ccl.two_point as tp
import numcosmo_py.cosmology as ncc
from numcosmo_py import Nc, Ncm
from numcosmo_py.ccl.comparison._core import CompareFunc1d


def compare_cmb_lens_kernel(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ell: int,
    *,
    model: str = "unnamed",
    n_samples: int | None = None,
) -> CompareFunc1d:
    """Compare CMB lensing kernel from CCL and NumCosmo."""
    cosmo = cosmology.cosmo
    dist = cosmology.dist
    ps_ml = cosmology.ps_ml
    z_lss = cosmology.dist.decoupling_redshift(cosmo)
    lmax = 3000

    noise = Ncm.Vector.new(lmax + 1)
    noise.set_zero()

    if n_samples is not None:
        ccl_cmb_lens = pyccl.CMBLensingTracer(
            ccl_cosmo, z_source=z_lss, n_samples=n_samples
        )
    else:
        ccl_cmb_lens = pyccl.CMBLensingTracer(ccl_cosmo, z_source=z_lss)
    nc_cmb_lens = Nc.XcorKernelCMBLensing.new(dist, ps_ml, cosmology.recomb, noise)
    nc_cmb_lens.set_l_limber(0)
    nc_cmb_lens.prepare(cosmo)

    z_a, _, ccl_Wchi_a = tp.compute_kernel(ccl_cmb_lens, cosmology, ell)
    nc_Wchi_a = (
        np.array(
            [nc_cmb_lens.eval_limber_z_full(cosmo, z, dist, int(ell)) for z in z_a]
        )
        / cosmo.RH_Mpc()
    )

    return CompareFunc1d(
        x=z_a,
        y1=ccl_Wchi_a,
        y2=nc_Wchi_a,
        model=model,
        x_symbol="z",
        y_symbol=r"{W_{\ell={" + str(ell) + r"}}^\kappa}",
        xscale="log",
        yscale="log",
    )


def compare_cmb_len_auto(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ells: np.ndarray,
    *,
    model: str = "unnamed",
    n_samples: int | None = None,
):
    """Compare CMB lensing auto correlation from CCL and NumCosmo."""
    z_lss = cosmology.dist.decoupling_redshift(cosmology.cosmo)
    if n_samples is not None:
        ccl_cmb_lens = pyccl.CMBLensingTracer(
            ccl_cosmo, z_source=z_lss, n_samples=n_samples
        )
    else:
        ccl_cmb_lens = pyccl.CMBLensingTracer(ccl_cosmo, z_source=z_lss)

    lmax = ells[-1]

    noise = Ncm.Vector.new(len(ells))
    noise.set_zero()
    nc_cmb_lens = Nc.XcorKernelCMBLensing.new(
        cosmology.dist, cosmology.ps_ml, cosmology.recomb, noise
    )
    nc_cmb_lens.set_l_limber(0)

    psp = ccl_cosmo.get_linear_power()
    ccl_cmb_lens_auto = pyccl.angular_cl(
        ccl_cosmo, ccl_cmb_lens, ccl_cmb_lens, ells, p_of_k_a_lin=psp, p_of_k_a=psp
    )

    xcor = Nc.Xcor.new(cosmology.dist, cosmology.ps_ml, Nc.XcorMethod.LIMBER_Z_CUBATURE)
    nc_cmb_lens_auto_v = Ncm.Vector.new(lmax + 1 - 2)
    xcor.prepare(cosmology.cosmo)
    nc_cmb_lens.prepare(cosmology.cosmo)

    xcor.compute(nc_cmb_lens, nc_cmb_lens, cosmology.cosmo, 2, lmax, nc_cmb_lens_auto_v)
    nc_cmb_lens_auto = np.array(nc_cmb_lens_auto_v.dup_array())

    return CompareFunc1d(
        ells,
        ccl_cmb_lens_auto,
        nc_cmb_lens_auto,
        model=model,
        x_symbol=r"\ell",
        y_symbol=r"{C_\ell^{\kappa\kappa}}",
        xscale="log",
    )


# CMB ISW


def compare_cmb_isw_kernel(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ell: int,
    *,
    model: str = "unnamed",
    n_chi: int | None = None,
) -> CompareFunc1d:
    """Compare CMB lensing kernel from CCL and NumCosmo."""
    cosmo = cosmology.cosmo
    dist = cosmology.dist
    ps_ml = cosmology.ps_ml
    lmax = 3000
    z_lss = cosmology.dist.decoupling_redshift(cosmology.cosmo)

    noise = Ncm.Vector.new(lmax + 1)
    noise.set_zero()

    if n_chi is not None:
        ccl_cmb_isw = pyccl.ISWTracer(ccl_cosmo, z_max=z_lss, n_chi=n_chi)
    else:
        ccl_cmb_isw = pyccl.ISWTracer(ccl_cosmo, z_max=z_lss)
    nc_cmb_isw = Nc.XcorKernelCMBISW.new(dist, ps_ml, cosmology.recomb, noise)
    nc_cmb_isw.set_l_limber(0)
    nc_cmb_isw.prepare(cosmo)

    z_a, _, ccl_Wchi_a = tp.compute_kernel(ccl_cmb_isw, cosmology, ell)
    nc_Wchi_a = (
        np.array([nc_cmb_isw.eval_limber_z_full(cosmo, z, dist, int(ell)) for z in z_a])
        / cosmo.RH_Mpc()
    )

    return CompareFunc1d(
        x=z_a,
        y1=ccl_Wchi_a,
        y2=nc_Wchi_a,
        model=model,
        x_symbol="z",
        y_symbol=r"{W_{\ell={" + str(ell) + r"}}^\mathrm{ISW}}",
        xscale="log",
        yscale="log",
    )


def compare_cmb_isw_auto(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ells: np.ndarray,
    *,
    model: str = "unnamed",
    n_chi: int | None = None,
):
    """Compare ISW auto correlation from CCL and NumCosmo."""
    z_lss = cosmology.dist.decoupling_redshift(cosmology.cosmo)
    if n_chi is not None:
        ccl_isw = pyccl.ISWTracer(ccl_cosmo, z_max=z_lss, n_chi=n_chi)
    else:
        ccl_isw = pyccl.ISWTracer(ccl_cosmo, z_max=z_lss)
    lmax = ells[-1]

    noise = Ncm.Vector.new(lmax + 1)
    noise.set_zero()

    nc_isw = Nc.XcorKernelCMBISW.new(
        cosmology.dist, cosmology.ps_ml, cosmology.recomb, noise
    )
    nc_isw.set_l_limber(0)
    nc_isw.prepare(cosmology.cosmo)

    psp = ccl_cosmo.get_linear_power()
    ccl_isw_auto = pyccl.angular_cl(
        ccl_cosmo, ccl_isw, ccl_isw, ells, p_of_k_a_lin=psp, p_of_k_a=psp
    )

    xcor = Nc.Xcor.new(cosmology.dist, cosmology.ps_ml, Nc.XcorMethod.LIMBER_Z_CUBATURE)
    nc_isw_auto_v = Ncm.Vector.new(ells[-1] + 1 - 2)
    xcor.prepare(cosmology.cosmo)
    nc_isw.prepare(cosmology.cosmo)

    xcor.compute(nc_isw, nc_isw, cosmology.cosmo, 2, lmax, nc_isw_auto_v)
    nc_isw_auto = np.array(nc_isw_auto_v.dup_array())

    return CompareFunc1d(
        ells,
        ccl_isw_auto,
        nc_isw_auto,
        model=model,
        x_symbol=r"\ell",
        y_symbol=r"{C_\ell^{\mathrm{ISW}\mathrm{ISW}}}",
        xscale="log",
    )


# tSZ


def compare_tsz_kernel(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ell: int,
    *,
    model: str = "unnamed",
    n_chi: int | None = None,
):
    """Compare tSZ lensing kernel from CCL and NumCosmo."""
    cosmo = cosmology.cosmo
    z_max = 6.0
    if n_chi is not None:
        ccl_tsz = pyccl.tSZTracer(ccl_cosmo, z_max=z_max, n_chi=n_chi)
    else:
        ccl_tsz = pyccl.tSZTracer(ccl_cosmo, z_max=z_max)
    z_a, _, ccl_Wchi_a = tp.compute_kernel(ccl_tsz, cosmology, ell)

    nc_tsz = Nc.XcorKerneltSZ.new(cosmology.dist, cosmology.ps_ml, z_max)
    nc_tsz.set_l_limber(0)
    nc_tsz.prepare(cosmology.cosmo)

    nc_Wchi_a = (
        np.array(
            [
                nc_tsz.eval_limber_z_full(cosmology.cosmo, z, cosmology.dist, int(ell))
                for z in z_a
            ]
        )
        / cosmo.RH_Mpc()
    )

    return CompareFunc1d(
        x=z_a,
        y1=ccl_Wchi_a,
        y2=nc_Wchi_a,
        model=model,
        x_symbol="z",
        y_symbol=r"{W_{\ell={" + str(ell) + r"}}^\mathrm{tSZ}}",
        xscale="log",
        yscale="log",
    )


def compare_tsz_auto(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ells: np.ndarray,
    *,
    model: str = "unnamed",
    n_chi: int | None = None,
):
    """Compare tSZ auto correlation from CCL and NumCosmo."""
    z_max = 6.0
    if n_chi is not None:
        ccl_tsz = pyccl.tSZTracer(ccl_cosmo, z_max=z_max, n_chi=n_chi)
    else:
        ccl_tsz = pyccl.tSZTracer(ccl_cosmo, z_max=z_max)
    lmax = ells[-1]

    nc_tsz = Nc.XcorKerneltSZ.new(cosmology.dist, cosmology.ps_ml, z_max)
    nc_tsz.set_l_limber(0)
    psp = ccl_cosmo.get_linear_power()
    ccl_tsz_auto = pyccl.angular_cl(
        ccl_cosmo, ccl_tsz, ccl_tsz, ells, p_of_k_a_lin=psp, p_of_k_a=psp
    )

    xcor = Nc.Xcor.new(cosmology.dist, cosmology.ps_ml, Nc.XcorMethod.LIMBER_Z_CUBATURE)
    nc_tsz_auto_v = Ncm.Vector.new(ells[-1] + 1 - 2)
    xcor.prepare(cosmology.cosmo)
    nc_tsz.prepare(cosmology.cosmo)

    xcor.compute(nc_tsz, nc_tsz, cosmology.cosmo, 2, lmax, nc_tsz_auto_v)
    nc_tsz_auto = np.array(nc_tsz_auto_v.dup_array())

    return CompareFunc1d(
        ells,
        ccl_tsz_auto,
        nc_tsz_auto,
        model=model,
        x_symbol=r"\ell",
        y_symbol=r"{C_\ell^{\mathrm{tSZ}\mathrm{tSZ}}}",
        xscale="log",
    )


# Weak lensing


def prepare_dndz(
    mu: float,
    sigma: float,
    z_len: int,
) -> Ncm.Spline:
    """Prepare dndz for weak lensing tracer."""
    z_low = mu - 10.0 * sigma
    z_low = max(z_low, 0.0)
    z_high = mu + 10.0 * sigma
    z_a: npt.NDArray[np.float64] = np.linspace(z_low, z_high, z_len, dtype=np.float64)
    nz_a = np.exp(-((z_a - mu) ** 2) / sigma**2 / 2.0) / np.sqrt(2.0 * np.pi * sigma**2)

    z_v = Ncm.Vector.new_array(z_a)
    nz_v = Ncm.Vector.new_array(nz_a)
    return Ncm.SplineCubicNotaknot.new_full(z_v, nz_v, True)


def compare_galaxy_weak_lensing_kernel(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ell: int,
    *,
    model: str = "unnamed",
    n_samples: int | None = None,
    mu: float = 0.5,
    sigma: float = 0.1,
    z_len: int = 1000,
):
    """Compare weak lensing kernel from CCL and NumCosmo."""
    cosmo = cosmology.cosmo
    dndz = prepare_dndz(mu, sigma, z_len)
    nc_wl = Nc.XcorKernelWeakLensing.new(
        cosmology.dist, cosmology.ps_ml, dndz, 3.0, 7.0
    )
    nc_wl.set_l_limber(0)
    nc_wl.prepare(cosmology.cosmo)
    z_a = np.array(dndz.peek_xv().dup_array())
    nz_a = np.array(dndz.peek_yv().dup_array())

    if n_samples is not None:
        ccl_wl = pyccl.WeakLensingTracer(
            ccl_cosmo, dndz=(z_a, nz_a), n_samples=n_samples
        )
    else:
        ccl_wl = pyccl.WeakLensingTracer(ccl_cosmo, dndz=(z_a, nz_a))

    z_a, _, ccl_Wchi_a = tp.compute_kernel(ccl_wl, cosmology, ell)

    nc_Wchi_a = (
        np.array(
            [
                nc_wl.eval_limber_z_full(cosmology.cosmo, z, cosmology.dist, int(ell))
                for z in z_a
            ]
        )
        / cosmo.RH_Mpc()
    )

    return CompareFunc1d(
        x=z_a,
        y1=ccl_Wchi_a,
        y2=nc_Wchi_a,
        model=model,
        x_symbol="z",
        y_symbol=r"{W_{\ell={" + str(ell) + r"}}^\mathrm{WL}}",
        xscale="log",
        yscale="log",
    )


def compare_galaxy_weak_lensing_auto(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ells: np.ndarray,
    *,
    model: str = "unnamed",
    n_samples: int | None = None,
    mu: float = 0.5,
    sigma: float = 0.1,
    z_len: int = 1000,
):
    """Compare weak lensing auto from CCL and NumCosmo."""
    dndz = prepare_dndz(mu, sigma, z_len)
    nc_wl = Nc.XcorKernelWeakLensing.new(
        cosmology.dist, cosmology.ps_ml, dndz, 3.0, 7.0
    )
    nc_wl.set_l_limber(0)
    nc_wl.prepare(cosmology.cosmo)
    z_a = np.array(dndz.peek_xv().dup_array())
    nz_a = np.array(dndz.peek_yv().dup_array())
    lmax = ells[-1]

    if n_samples is not None:
        ccl_wl = pyccl.WeakLensingTracer(
            ccl_cosmo, dndz=(z_a, nz_a), n_samples=n_samples
        )
    else:
        ccl_wl = pyccl.WeakLensingTracer(ccl_cosmo, dndz=(z_a, nz_a))

    psp = ccl_cosmo.get_linear_power()
    ccl_wl_auto = pyccl.angular_cl(
        ccl_cosmo, ccl_wl, ccl_wl, ells, p_of_k_a_lin=psp, p_of_k_a=psp
    )

    xcor = Nc.Xcor.new(cosmology.dist, cosmology.ps_ml, Nc.XcorMethod.LIMBER_Z_CUBATURE)
    nc_wl_auto_v = Ncm.Vector.new(lmax + 1 - 2)
    xcor.prepare(cosmology.cosmo)
    nc_wl.prepare(cosmology.cosmo)

    xcor.compute(nc_wl, nc_wl, cosmology.cosmo, 2, lmax, nc_wl_auto_v)
    nc_wl_auto = np.array(nc_wl_auto_v.dup_array())

    return CompareFunc1d(
        x=ells,
        y1=ccl_wl_auto,
        y2=nc_wl_auto,
        model=model,
        x_symbol=r"\ell",
        y_symbol=r"{C_\ell^{\mathrm{WL}\mathrm{WL}}}",
        xscale="log",
    )


# Galaxy Count


def compare_galaxy_number_count_kernel(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ell: int,
    *,
    model: str = "unnamed",
    mu: float = 0.5,
    sigma: float = 0.1,
    z_len: int = 1000,
    bias: float = 3.0,
    mbias: float = Nc.XCOR_KERNEL_GAL_DEFAULT_MAG_BIAS,
):
    """Compare galaxy count kernel from CCL and NumCosmo."""
    cosmo = cosmology.cosmo
    dndz = prepare_dndz(mu, sigma, z_len)
    nc_gal = Nc.XcorKernelGal.new(cosmology.dist, cosmology.ps_ml, 1, 3.0, dndz, True)
    nc_gal.set_l_limber(0)
    nc_gal["mag_bias"] = mbias
    nc_gal["bparam_0"] = bias
    nc_gal.prepare(cosmology.cosmo)
    z_a = np.array(dndz.peek_xv().dup_array())
    nz_a = np.array(dndz.peek_yv().dup_array())

    ccl_gal = pyccl.NumberCountsTracer(
        ccl_cosmo,
        has_rsd=False,
        dndz=(z_a, nz_a),
        bias=(z_a, np.ones_like(z_a) * bias),
        mag_bias=(z_a, np.ones_like(z_a) * mbias),
        n_samples=z_len,
    )
    z_a, _, ccl_Wchi_a = tp.compute_kernel(ccl_gal, cosmology, ell)

    nc_Wchi_a = (
        np.array(
            [
                nc_gal.eval_limber_z_full(cosmology.cosmo, z, cosmology.dist, int(ell))
                for z in z_a
            ]
        )
        / cosmo.RH_Mpc()
    )

    return CompareFunc1d(
        x=z_a,
        y1=ccl_Wchi_a,
        y2=nc_Wchi_a,
        model=model,
        x_symbol="z",
        y_symbol=r"{W_{\ell={" + str(ell) + r"}}^\mathrm{GC}}",
        xscale="log",
        yscale="log",
    )


def compare_galaxy_number_count_auto(
    ccl_cosmo: pyccl.Cosmology,
    cosmology: ncc.Cosmology,
    ells: np.ndarray,
    *,
    model: str = "unnamed",
    mu: float = 0.5,
    sigma: float = 0.1,
    z_len: int = 1000,
    bias: float = 3.0,
    mbias: float = Nc.XCOR_KERNEL_GAL_DEFAULT_MAG_BIAS,
):
    """Compare galaxy count kernel from CCL and NumCosmo."""
    dndz = prepare_dndz(mu, sigma, z_len)
    nc_gal = Nc.XcorKernelGal.new(cosmology.dist, cosmology.ps_ml, 1, 3.0, dndz, True)
    nc_gal.set_l_limber(0)
    nc_gal["mag_bias"] = mbias
    nc_gal["bparam_0"] = bias
    nc_gal.prepare(cosmology.cosmo)
    z_a = np.array(dndz.peek_xv().dup_array())
    nz_a = np.array(dndz.peek_yv().dup_array())
    lmax = ells[-1]

    ccl_gal = pyccl.NumberCountsTracer(
        ccl_cosmo,
        has_rsd=False,
        dndz=(z_a, nz_a),
        bias=(z_a, np.ones_like(z_a) * bias),
        mag_bias=(z_a, np.ones_like(z_a) * mbias),
        n_samples=z_len,
    )

    psp = ccl_cosmo.get_linear_power()
    ccl_gal_auto = pyccl.angular_cl(
        ccl_cosmo, ccl_gal, ccl_gal, ells, p_of_k_a_lin=psp, p_of_k_a=psp
    )

    nc_gal_auto_v = Ncm.Vector.new(lmax + 1 - 2)
    xcor = Nc.Xcor.new(cosmology.dist, cosmology.ps_ml, Nc.XcorMethod.LIMBER_Z_CUBATURE)
    xcor.prepare(cosmology.cosmo)
    xcor.compute(nc_gal, nc_gal, cosmology.cosmo, 2, lmax, nc_gal_auto_v)
    nc_gal_auto = np.array(nc_gal_auto_v.dup_array())

    return CompareFunc1d(
        x=ells,
        y1=ccl_gal_auto,
        y2=nc_gal_auto,
        model=model,
        x_symbol=r"\ell",
        y_symbol=r"{C_{\ell}^{\mathrm{GC}\mathrm{GC}}}",
        xscale="log",
        yscale="log",
    )


# Halo mass function
