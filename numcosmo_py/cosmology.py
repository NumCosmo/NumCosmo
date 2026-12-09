#
# cosmology.py
#
# Tue Aug 6 16:11:50 2024
# Copyright  2024  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# cosmology.py
# Copyright (C) 2024 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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

"""NumCosmo cosmology class."""

from enum import StrEnum
from typing import TypedDict

from . import Nc, Ncm

# The keys accepted by Ncm.Model.param_set_desc(); the bounds need the functional syntax.
ParameterDesc = TypedDict(
    "ParameterDesc",
    {
        "scale": float,
        "lower-bound": float,
        "upper-bound": float,
        "abstol": float,
        "fit": bool,
        "value": float,
    },
    total=False,
)


class HIPrimModel(StrEnum):
    """Planck 18 primordial model."""

    ATAN = "atan"
    BPL = "broken-power-law"
    EXPC = "exponential-c"
    POWER_LAW = "power-law"
    SBPL = "smooth-broken-power-law"
    TWO_FLUIDS = "two-fluids"


class HIReionModel(StrEnum):
    """Reionization history of the cosmology for CMB experiments."""

    CAMB = "camb"
    POWER_LAW = "power-law"


class Cosmology:
    """NumCosmo cosmology class.

    Class to handle cosmological calculations using NumCosmo. The class is a wrapper
    around the NumCosmo cosmology, distance, and power-spectrum classes.
    """

    def __init__(
        self,
        *,
        cosmo: Nc.HICosmo,
        dist: Nc.Distance,
        ps_ml: Nc.PowspecML | None = None,
        ps_mnl: Nc.PowspecMNL | None = None,
        psf_tophat: Ncm.PowspecFilter | None = None,
        compute_inv_comoving: bool = True,
    ) -> None:
        """Initialize the NumCosmo cosmology class."""
        self.cosmo = cosmo
        self._dist = dist
        self._ps_ml = ps_ml
        self._ps_mnl = ps_mnl
        self._psf_tophat = psf_tophat
        self._dist.compute_inv_comoving(compute_inv_comoving)
        self.recomb = Nc.RecombSeager()

        self._mset = Ncm.MSet.new_array([cosmo])

        self.prepare()

    # Here we set a constructor that will be used to create a default cosmology
    @classmethod
    def default(
        cls,
        dist_max_z: float = 10.0,
        halofit_max_z: float = 5.0,
        halofit_reltol: float = 1.0e-7,
    ) -> "Cosmology":
        """Create a default cosmology."""
        cosmo = Nc.HICosmoDEXcdm(
            prim=Nc.HIPrimPowerLaw.new(), reion=Nc.HIReionCamb.new()
        )
        cosmo.omega_x2omega_k()
        cosmo["Omegak"] = 0.0
        dist = Nc.Distance.new(dist_max_z)
        ps_ml = Nc.PowspecMLTransfer.new(Nc.TransferFuncEH())
        ps_mnl = Nc.PowspecMNLHaloFit.new(ps_ml, halofit_max_z, halofit_reltol)
        psf = Ncm.PowspecFilter.new(ps_ml, Ncm.PowspecFilterType.TOPHAT)
        return cls(cosmo=cosmo, dist=dist, ps_ml=ps_ml, ps_mnl=ps_mnl, psf_tophat=psf)

    @classmethod
    def from_preset(
        cls,
        preset: str,
        dist_max_z: float = 10.0,
        halofit_max_z: float = 5.0,
        halofit_reltol: float = 1.0e-7,
    ) -> "Cosmology":
        """Create the cosmology of the distributed Ncm.MSetPreset `preset`.

        The cosmology is create_cosmo(preset=preset): the CMB parametrization of
        Nc.HICosmoDEXcdm with one massive neutrino, a power-law primordial spectrum and
        CAMB reionization. Distances and power spectra are those of default().
        """
        cosmo = create_cosmo(preset=preset)
        dist = Nc.Distance.new(dist_max_z)
        ps_ml = Nc.PowspecMLTransfer.new(Nc.TransferFuncEH())
        ps_mnl = Nc.PowspecMNLHaloFit.new(ps_ml, halofit_max_z, halofit_reltol)
        psf = Ncm.PowspecFilter.new(ps_ml, Ncm.PowspecFilterType.TOPHAT)
        return cls(cosmo=cosmo, dist=dist, ps_ml=ps_ml, ps_mnl=ps_mnl, psf_tophat=psf)

    @classmethod
    def default_minimal(cls, dist_max_z: float = 10.0) -> "Cosmology":
        """Create a minimal default cosmology."""
        cosmo = Nc.HICosmoDEXcdm(
            prim=Nc.HIPrimPowerLaw.new(), reion=Nc.HIReionCamb.new()
        )
        cosmo.omega_x2omega_k()
        cosmo["Omegak"] = 0.0
        dist = Nc.Distance.new(dist_max_z)
        return cls(cosmo=cosmo, dist=dist)

    @property
    def dist(self) -> Nc.Distance:
        """Return the distance object."""
        if self._dist is None:
            raise AttributeError("Distance not set.")
        self._dist.prepare_if_needed(self.cosmo)
        return self._dist

    @property
    def ps_ml(self) -> Nc.PowspecML:
        """Return the linear matter power spectrum."""
        if self._ps_ml is None:
            raise AttributeError("Linear matter power spectrum not set.")
        self._ps_ml.prepare_if_needed(self.cosmo)
        return self._ps_ml

    @property
    def ps_mnl(self) -> Nc.PowspecMNL:
        """Return the non-linear matter power spectrum."""
        if self._ps_mnl is None:
            raise AttributeError("Non-linear matter power spectrum not set.")
        self._ps_mnl.prepare_if_needed(self.cosmo)
        return self._ps_mnl

    @property
    def psf_tophat(self) -> Ncm.PowspecFilter:
        """Return the top-hat power spectrum filter."""
        if self._psf_tophat is None:
            raise AttributeError("Top-hat power spectrum filter not set.")
        self._psf_tophat.prepare_if_needed(self.cosmo)
        return self._psf_tophat

    @property
    def mset(self) -> Ncm.MSet:
        """Return the NumCosmo model set."""
        return self._mset

    def prepare(self) -> None:
        """Prepare the cosmology for calculations."""


def _create_reion(reion_model: HIReionModel) -> Nc.HIReion:
    """Create the reionization model of `reion_model` with its free parameters."""
    reion: Nc.HIReion
    match reion_model:
        case HIReionModel.CAMB:
            reion = Nc.HIReionCamb.new()
            reion.param_set_desc("z_re", {"fit": True})
        case HIReionModel.POWER_LAW:
            reion = Nc.HIReionPowerLaw.new()
            reion.param_set_desc("z_end", {"fit": True})
            reion.param_set_desc("alpha", {"fit": True})
        case _:
            raise ValueError(f"Invalid reionization model: {reion_model}")

    return reion


def create_cosmo(
    massive_nu: bool = True,
    fit_nu_mass: bool = False,
    prim_model: HIPrimModel = HIPrimModel.POWER_LAW,
    preset: str | None = None,
    n_run_length: int = 0,
    reion_model: HIReionModel = HIReionModel.CAMB,
) -> Nc.HICosmo:
    """Create a cosmology for CMB experiments.

    The default matches the Planck 2018 baseline: N_eff = 3.046 as 2.0328 massless
    species plus one neutrino of 0.06 eV with its mass fixed, and T_CMB = 2.7255 K. `massive_nu=False` drops
    the massive neutrino (3.046 massless, not the baseline); `fit_nu_mass=True` frees
    the mass, which is the LCDM + sum m_nu extension, not the baseline either.

    `preset` names a distributed Ncm.MSetPreset (see Ncm.MSetPreset.list_names()),
    applied last to the cosmology and its submodels: its values, scales and fit flags
    replace the defaults above. The distributed cosmology presets fix the neutrino
    mass, so `preset` with `fit_nu_mass=True` raises ValueError; a preset for another
    model (for example `massive_nu=False`, or a primordial model without its
    parameters) raises GLib.Error.

    `n_run_length` is the number of running coefficients of the power-law primordial
    spectrum (NcHIPrimPowerLaw:n-run-length), each free with value 0: 1 adds the running
    n_run_0, 2 also the running of the running n_run_1. A negative value, or a positive
    value with another primordial model, raises ValueError.

    `reion_model` selects the reionization history: the hyperbolic tangent of
    Nc.HIReionCamb with z_re free, or the power law of Nc.HIReionPowerLaw with z_end and
    alpha free. The distributed cosmology presets set z_re, so `preset` with the power
    law raises GLib.Error.
    """
    if preset is not None and fit_nu_mass:
        raise ValueError("create_cosmo: preset and fit_nu_mass both set the fit flags.")
    if n_run_length < 0:
        raise ValueError(
            f"create_cosmo: n_run_length must be >= 0, got {n_run_length}."
        )
    if n_run_length > 0 and prim_model != HIPrimModel.POWER_LAW:
        raise ValueError(
            f"create_cosmo: running requires the power-law primordial model, "
            f"got {prim_model}."
        )

    prim: Nc.HIPrim
    match prim_model:
        case HIPrimModel.ATAN:
            prim = Nc.HIPrimAtan.new()
        case HIPrimModel.BPL:
            prim = Nc.HIPrimBPL.new()
        case HIPrimModel.EXPC:
            prim = Nc.HIPrimExpc.new()
        case HIPrimModel.POWER_LAW:
            prim = Nc.HIPrimPowerLaw(n_run_length=n_run_length)
            prim.param_set_desc("ln10e10ASA", {"fit": True})
            prim.param_set_desc("n_SA", {"fit": True})
            for j in range(n_run_length):
                prim.param_set_desc(f"n_run_{j}", {"fit": True})
        case HIPrimModel.SBPL:
            prim = Nc.HIPrimSBPL.new()
        case HIPrimModel.TWO_FLUIDS:
            prim = Nc.HIPrimTwoFluids(use_default_calib=True)
            prim.param_set_desc("ln10e10ASA", {"fit": True})
            prim.param_set_desc("lnk0", {"fit": True})
            prim.param_set_desc("lnw", {"fit": True})
        case _:
            raise ValueError(f"Invalid primordial model: {prim_model}")

    reion = _create_reion(reion_model)

    if massive_nu:
        cosmo = Nc.HICosmoDEXcdm(massnu_length=1, prim=prim, reion=reion)
    else:
        cosmo = Nc.HICosmoDEXcdm(prim=prim, reion=reion)

    cosmo.params_set_default_ftype()
    cosmo.cmb_params()
    cosmo["Tgamma0"] = (
        2.7255  # Planck 2018 baseline (Fixsen 2009), also the CLASS default
    )
    cosmo["H0"] = 70.0
    cosmo["omegab"] = 0.022
    cosmo["omegac"] = 0.12

    if massive_nu:
        cosmo["ENnu"] = 2.0328
        cosmo["massnu_0"] = 0.06
        cosmo.param_set_desc("massnu_0", {"fit": fit_nu_mass})

    cosmo.param_set_desc("H0", {"fit": True})
    cosmo.param_set_desc("omegac", {"fit": True})
    cosmo.param_set_desc("omegab", {"fit": True})
    cosmo.param_set_desc("Omegak", {"fit": False})
    cosmo.param_set_desc("w", {"fit": False})

    if preset is not None:
        apply_preset(Ncm.MSet.new_array([cosmo]), preset)

    return cosmo


def apply_preset(mset: Ncm.MSet, preset: str) -> None:
    """Apply the distributed Ncm.MSetPreset named `preset` to the models of `mset`.

    The preset sets values, scales and fit flags and checks the parametrization (see
    Ncm.MSetPreset.apply()); on error it raises GLib.Error and leaves `mset` unchanged.
    """
    mset_preset = Ncm.MSetPreset.new_from_name(preset)
    assert mset_preset is not None  # a failed lookup raises GLib.Error
    mset_preset.apply(mset)
