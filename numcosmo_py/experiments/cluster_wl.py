#
# cluster_wl.py
#
# Tue Oct 22 12:50:10 2024
# Copyright  2024  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# cluster_wl.py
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

"""Factory functions for cluster Weak Lensing experiments.

This module builds ``NcDataClusterWLFactor`` experiments, on the
``NcGalaxy*Factor`` pipeline, in two ways:

- ``generate_lsst_cluster_wl``: a mock, following the LSST-SRD redshift
  distribution, with galaxy shapes and positions resampled from the chosen
  ``z_dist``/``shape_dist`` schemes.
- ``load_cluster_wl``: from a real ``NcGalaxyWLObs`` catalog (e.g. the
  curated Subaru HSC-SSP PDR1 catalogs shipped in the NumCosmo data file
  release, see ``NcGalaxyWLObsCatalogId``), pairing the observed galaxies
  (including their per-galaxy photometric redshift ``NcmSpline``) with a
  ``NcGalaxyRedshiftFactorSpline`` and the chosen ``shape_dist`` scheme.

Both can instead build a classic binned likelihood (``NcDataClusterWLBinned``) from
the same galaxies, with ``binned_gen`` (``BinnedGenDeltaSigma``, ``BinnedGenGt``).
"""

from collections.abc import Sequence
from dataclasses import dataclass
from enum import StrEnum, auto
from itertools import pairwise
from typing import Annotated, Any, Self, cast

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, PrivateAttr, field_validator
from pydantic_core import core_schema
from rich.console import Console
from rich.table import Table
from tabulate import tabulate

from numcosmo_py import GEnum, Nc, Ncm, parse_options_strict
from numcosmo_py.experiments.wl_row_selection import (
    RowSelectionContext,
    RowSelector,
    row_selection_mask,
)
from numcosmo_py.helper import catalog_column

DEFAULT_TABLE_FMT = "rounded_grid"

# Keys used in a real NcGalaxyWLObs catalog's inherited NcmCatalog metadata
# (see ncm_catalog_peek_meta()) to carry the lensing cluster's own position,
# redshift and concentration -- information the galaxy catalog itself cannot
# provide, since it only describes the observed background galaxies.
CATALOG_META_CLUSTER_RA = "cluster_ra"
CATALOG_META_CLUSTER_DEC = "cluster_dec"
CATALOG_META_CLUSTER_Z = "cluster_z"
CATALOG_META_CLUSTER_C = "cluster_c"

# Outward padding (degrees) on the position_factor footprint built from the
# catalog's own ra/dec extrema in load_cluster_wl(). ~3.6 uas: far above any
# floating-point round-trip noise between this bound and the raw ra/dec
# NcGalaxyPositionFactorFlat reads back per-galaxy at eval time, far below
# real astrometric precision, so it can never admit a genuinely out-of-field
# galaxy.
FOOTPRINT_PAD_DEG = 1.0e-9


class EllipConv(GEnum):
    """Ellipticity convention."""

    TRACE = Nc.GalaxyWLObsEllipConv.TRACE
    TRACE_DET = Nc.GalaxyWLObsEllipConv.TRACE_DET

    @classmethod
    def __get_pydantic_core_schema__(
        cls, _source_type: Any, _handler: Any
    ) -> core_schema.CoreSchema:
        """Get the Pydantic core schema for the TypeSource class."""
        return core_schema.no_info_before_validator_function(
            lambda v: cls(v) if isinstance(v, str) else v,
            core_schema.enum_schema(cls, list(cls), sub_type="str"),
            serialization=core_schema.plain_serializer_function_ser_schema(
                lambda v: str(v.value)
            ),
        )


class EllipCoord(GEnum):
    """Ellipticity coordinate system."""

    CARTESIAN = Nc.WLEllipticityFrame.CARTESIAN
    CELESTIAL = Nc.WLEllipticityFrame.CELESTIAL

    @classmethod
    def __get_pydantic_core_schema__(
        cls, _source_type: Any, _handler: Any
    ) -> core_schema.CoreSchema:
        """Get the Pydantic core schema for the TypeSource class."""
        return core_schema.no_info_before_validator_function(
            lambda v: cls(v) if isinstance(v, str) else v,
            core_schema.enum_schema(cls, list(cls), sub_type="str"),
            serialization=core_schema.plain_serializer_function_ser_schema(
                lambda v: str(v.value)
            ),
        )


class MassDef(GEnum):
    """Mass definition for the halo mass summary."""

    CRITICAL = Nc.HaloMassSummaryMassDef.CRITICAL
    MEAN = Nc.HaloMassSummaryMassDef.MEAN
    VIRIAL = Nc.HaloMassSummaryMassDef.VIRIAL

    @classmethod
    def __get_pydantic_core_schema__(
        cls, _source_type: Any, _handler: Any
    ) -> core_schema.CoreSchema:
        """Get the Pydantic core schema for the TypeSource class."""
        return core_schema.no_info_before_validator_function(
            lambda v: cls(v) if isinstance(v, str) else v,
            core_schema.enum_schema(cls, list(cls), sub_type="str"),
            serialization=core_schema.plain_serializer_function_ser_schema(
                lambda v: str(v.value)
            ),
        )


class LSSTVariant(GEnum):
    """LSST-SRD redshift-distribution variant."""

    Y1_SOURCE = Nc.GalaxyRedshiftPopLSSTSRDType.Y1_SOURCE
    Y1_LENS = Nc.GalaxyRedshiftPopLSSTSRDType.Y1_LENS
    Y10_SOURCE = Nc.GalaxyRedshiftPopLSSTSRDType.Y10_SOURCE
    Y10_LENS = Nc.GalaxyRedshiftPopLSSTSRDType.Y10_LENS

    @classmethod
    def __get_pydantic_core_schema__(
        cls, _source_type: Any, _handler: Any
    ) -> core_schema.CoreSchema:
        """Get the Pydantic core schema for the TypeSource class."""
        return core_schema.no_info_before_validator_function(
            lambda v: cls(v) if isinstance(v, str) else v,
            core_schema.enum_schema(cls, list(cls), sub_type="str"),
            serialization=core_schema.plain_serializer_function_ser_schema(
                lambda v: str(v.value)
            ),
        )


class WLCatalogID(GEnum):
    """A curated weak lensing catalog from the NumCosmo data release.

    Presently all Subaru HSC-SSP PDR1 cluster fields; the identifiers carry the
    survey and data release so that catalogs from elsewhere can join them.
    """

    HSC_PDR1_HWL16A_002 = Nc.GalaxyWLObsCatalogId.HSC_PDR1_HWL16A_002
    HSC_PDR1_HWL16A_007 = Nc.GalaxyWLObsCatalogId.HSC_PDR1_HWL16A_007
    HSC_PDR1_HWL16A_060 = Nc.GalaxyWLObsCatalogId.HSC_PDR1_HWL16A_060
    HSC_PDR1_HWL16A_064 = Nc.GalaxyWLObsCatalogId.HSC_PDR1_HWL16A_064
    HSC_PDR1_HWL16A_094 = Nc.GalaxyWLObsCatalogId.HSC_PDR1_HWL16A_094

    @classmethod
    def __get_pydantic_core_schema__(
        cls, _source_type: Any, _handler: Any
    ) -> core_schema.CoreSchema:
        """Get the Pydantic core schema for the TypeSource class."""
        return core_schema.no_info_before_validator_function(
            lambda v: cls(v) if isinstance(v, str) else v,
            core_schema.enum_schema(cls, list(cls), sub_type="str"),
            serialization=core_schema.plain_serializer_function_ser_schema(
                lambda v: str(v.value)
            ),
        )


DEFAULT_COMPOSED_ZP_MIN = 0.0
DEFAULT_COMPOSED_ZP_MAX = 5.0
DEFAULT_COMPOSED_SIGMA0 = 0.03


class GalaxyZGenComposed(BaseModel):
    """Galaxy redshift source distribution parameters.

    Builds a ``NcGalaxyRedshiftFactorComposed`` scheme: an LSST-SRD true-z
    population (``NcGalaxyRedshiftPopLSSTSRD``) observed through a Gaussian
    photo-z error kernel (``NcGalaxyRedshiftObsGauss``), parameterized by a
    per-galaxy ``sigma0`` (the photo-z error scales as ``sigma0*(1+z)``).
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    variant: Annotated[LSSTVariant, Field()] = LSSTVariant.Y1_SOURCE
    zp_min: Annotated[float, Field(ge=0.0)] = DEFAULT_COMPOSED_ZP_MIN
    zp_max: Annotated[float, Field(gt=0.0)] = DEFAULT_COMPOSED_ZP_MAX
    sigma0: Annotated[float, Field(gt=0.0)] = DEFAULT_COMPOSED_SIGMA0

    _pop: Nc.GalaxyRedshiftPopLSSTSRD = PrivateAttr()
    _obs_sel: Nc.GalaxyRedshiftObsGauss = PrivateAttr()
    _factor: Nc.GalaxyRedshiftFactorComposed = PrivateAttr()

    @classmethod
    def from_args(cls, args: list[str]) -> "GalaxyZGenComposed":
        """Create a GalaxyZGenComposed from command line arguments."""
        opts = parse_options_strict(args)
        return cls.model_validate(opts)

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for the galaxy redshift source distribution."""
        return [
            "GalaxyZGenComposed",
            (
                f"variant={LSSTVariant.Y1_SOURCE.value}, "
                f"zp_min={DEFAULT_COMPOSED_ZP_MIN}, "
                f"zp_max={DEFAULT_COMPOSED_ZP_MAX}, "
                f"sigma0={DEFAULT_COMPOSED_SIGMA0}"
            ),
        ]

    def model_post_init(self, _: Any, /) -> None:
        """Check that zp_min is less than zp_max and build the models."""
        if self.zp_min > self.zp_max:
            raise ValueError(
                f"zp_min {self.zp_min} must be less than zp_max {self.zp_max}"
            )

        self._pop = Nc.GalaxyRedshiftPopLSSTSRD.new_from_type(self.variant.genum)
        self._obs_sel = Nc.GalaxyRedshiftObsGauss.new()
        self._factor = Nc.GalaxyRedshiftFactorComposed.new(self.zp_min, self.zp_max)

    def register_models(self, mset: Ncm.MSet) -> None:
        """Register this scheme's population/observable models into mset."""
        mset.set(self._pop)
        mset.set(self._obs_sel)

    def get_redshift_factor(self) -> Nc.GalaxyRedshiftFactor:
        """Return the redshift factor for the Data orchestrator."""
        return self._factor

    def write_calib(self, obs: Nc.GalaxyWLObs, i: int) -> None:
        """Write this galaxy's fixed calibration input (sigma0) into obs."""
        obs.set(Nc.GALAXY_REDSHIFT_OBS_GAUSS_COL_SIGMA0, i, self.sigma0)

    def __repr__(self):
        """Return a string representation of the model."""
        args = ", ".join(f"{k}={v!r}" for k, v in self.model_dump().items())
        return f"{self.__class__.__name__}({args})"


GalaxyZGenTypes = GalaxyZGenComposed


class GalaxyZGen(StrEnum):
    """Galaxy redshift source distribution types."""

    COMPOSED = (auto(), GalaxyZGenComposed)

    def __new__(cls, value: str, _model_cls: type[GalaxyZGenTypes]) -> Self:
        """Create a new instance of the enum.

        Initialize the enum including help text and model class.
        """
        obj = str.__new__(cls, value)
        obj._value_ = value
        return obj

    def __init__(self, _value: str, model_cls: type[GalaxyZGenTypes]) -> None:
        """Initialize the enum."""
        self.model_cls = model_cls

    @classmethod
    def get_help_text(cls) -> str:
        """Return the help text for the galaxy redshift source distribution."""
        headers = ["Enum", "Model", "Params"]
        rows = []

        for value in cls:
            rows.append([value] + value.model_cls.help_text())

        return "\b" + tabulate(rows, headers=headers, tablefmt=DEFAULT_TABLE_FMT)

    @classmethod
    def get_help_metavar(cls) -> str:
        """Return the help metavar for the galaxy redshift source distribution."""
        metavar = "[" + "|".join([value.value for value in cls]) + "]"
        return metavar


DEFAULT_SHAPE_STD_NOISE = 0.1
DEFAULT_SHAPE_STD_SIGMA = 0.01
DEFAULT_SHAPE_C1_SIGMA = 0.01
DEFAULT_SHAPE_C2_SIGMA = 0.01
DEFAULT_SHAPE_M_SIGMA = 0.08


DEFAULT_SHAPE_MOMENTS_GAUSS_MOMENT_TOL = 1.0e-10
DEFAULT_SHAPE_MOMENTS_TILT_ACCURACY_GATE = 1.0e-3


class GalaxyShapeFactorGenBase(BaseModel):
    """Shared measurement-noise/calibration parameters for every
    ``NcGalaxyShapeFactor*`` marginalization scheme.

    Per-galaxy measurement noise and additive/multiplicative calibration
    biases are drawn once (Gamma-distributed noise around a target mean,
    Gaussian calibration biases), then written as fixed per-galaxy inputs
    ahead of ``NcDataClusterWLFactor.resample()``. The shape distribution is a
    separate choice (``--shape-dist``/``GalaxyShapeDistGen``);
    ``check_shape_dist_compat()`` checks that the factor can evaluate with it.

    Each concrete scheme is its own subclass (own ``--shape-factor`` tag, own
    ``help_text()``) so a scheme-specific option (e.g. Spectral's
    ``interp_g_max``) is only ever shown/accepted for that scheme --
    not a dead option under every other one.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    ellip_conv: Annotated[EllipConv, Field()] = EllipConv.TRACE_DET
    ellip_coord: Annotated[EllipCoord, Field()] = EllipCoord.CELESTIAL
    std_noise: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_STD_NOISE
    std_sigma: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_STD_SIGMA
    c1_sigma: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_C1_SIGMA
    c2_sigma: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_C2_SIGMA
    m_sigma: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_M_SIGMA

    _factor: Nc.GalaxyShapeFactor = PrivateAttr()
    _k_noise: float = PrivateAttr()
    _theta_noise: float = PrivateAttr()

    @classmethod
    def from_args(cls, args: list[str]) -> "GalaxyShapeFactorGenBase":
        """Create this shape factor scheme from command line arguments."""
        opts = parse_options_strict(args)
        return cls.model_validate(opts)

    def _build_shape_factor(self) -> Nc.GalaxyShapeFactor:
        """Build the concrete NcGalaxyShapeFactor*. Overridden by each scheme."""
        raise NotImplementedError  # pragma: no cover

    def model_post_init(self, _: Any, /) -> None:
        """Build the shape-marginalization factor."""
        self._factor = self._build_shape_factor()
        self._k_noise = ((self.std_noise**2) / self.std_sigma) ** 2
        self._theta_noise = self.std_sigma**2 / self.std_noise**2

    def get_shape_factor(self) -> Nc.GalaxyShapeFactor:
        """Return the shape factor for the Data orchestrator."""
        return self._factor

    def check_free_params(self, mset: Ncm.MSet) -> None:
        """Raise ValueError when mset frees a parameter the shape factor refuses.

        Only ``NcGalaxyShapeFactorWtG`` refuses free parameters; without this
        check its prepare aborts the process.
        """

    def write_calib(self, obs: Nc.GalaxyWLObs, i: int, rng: Ncm.RNG) -> None:
        """Write calibration inputs to the Data orchestrator.

        Draw and write this galaxy's fixed measurement-calibration inputs into obs."""
        std_noise = min(np.sqrt(rng.gamma_gen(self._k_noise, self._theta_noise)), 0.5)
        c1 = rng.gaussian_gen(0.0, self.c1_sigma)
        c2 = rng.gaussian_gen(0.0, self.c2_sigma)
        m = np.exp(rng.gaussian_gen(0.0, self.m_sigma))

        obs.set("std_noise", i, std_noise)
        obs.set("c1", i, c1)
        obs.set("c2", i, c2)
        obs.set("m", i, m)

    def __repr__(self):
        """Return a string representation of the model."""
        args = ", ".join(f"{k}={v!r}" for k, v in self.model_dump().items())
        return f"{self.__class__.__name__}({args})"


_SHARED_SHAPE_FACTOR_HELP = (
    f"ellip_conv={EllipConv.TRACE_DET.value}, "
    f"ellip_coord={EllipCoord.CELESTIAL.value}, "
    f"std_noise={DEFAULT_SHAPE_STD_NOISE}, "
    f"std_sigma={DEFAULT_SHAPE_STD_SIGMA}, \n"
    f"c1_sigma={DEFAULT_SHAPE_C1_SIGMA}, "
    f"c2_sigma={DEFAULT_SHAPE_C2_SIGMA}, "
    f"m_sigma={DEFAULT_SHAPE_M_SIGMA}"
)


class GalaxyShapeFactorGenVarAdd(GalaxyShapeFactorGenBase):
    """Variance-add linearization (``NcGalaxyShapeFactorVarAdd``)."""

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for this scheme."""
        return ["GalaxyShapeFactorGenVarAdd", _SHARED_SHAPE_FACTOR_HELP]

    def _build_shape_factor(self) -> Nc.GalaxyShapeFactor:
        return Nc.GalaxyShapeFactorVarAdd.new(self.ellip_conv.genum)


DEFAULT_SHAPE_SPECTRAL_RELTOL = 1.0e-5
DEFAULT_SHAPE_SPECTRAL_INTERP_G_MAX = 0.3
DEFAULT_SHAPE_SPECTRAL_INTERP_ABSTOL = 1.0e-5
DEFAULT_SHAPE_SPECTRAL_INTERP_MIN_RADIAL_PANELS = 2
DEFAULT_SHAPE_SPECTRAL_INTERP_TRIM_FRAC = 1.0e-4
DEFAULT_SHAPE_SPECTRAL_INTERP_COMPRESS_FRAC = 1.0e-2
DEFAULT_SHAPE_SPECTRAL_INTERP_POP_LEVEL_MIN = 2
DEFAULT_SHAPE_SPECTRAL_INTERP_POP_LEVEL_CAP = 5
DEFAULT_SHAPE_SPECTRAL_INTERP_POP_ONE_INTEGRAL = True
DEFAULT_SHAPE_SPECTRAL_LINE_ABSTOL = 0.0
DEFAULT_SHAPE_SPECTRAL_RESTRICT_RANGE = False


class GalaxyShapeFactorGenSpectral(GalaxyShapeFactorGenBase):
    """Adaptive Chebyshev panels in polar coordinates (``NcGalaxyShapeFactorSpectral``)."""

    reltol: Annotated[float, Field(gt=0.0, le=1.0)] = DEFAULT_SHAPE_SPECTRAL_RELTOL
    interp_g_max: Annotated[float, Field(ge=1.0e-3, le=0.33)] = (
        DEFAULT_SHAPE_SPECTRAL_INTERP_G_MAX
    )
    interp_abstol: Annotated[float, Field(gt=0.0, le=1.0)] = (
        DEFAULT_SHAPE_SPECTRAL_INTERP_ABSTOL
    )
    interp_min_radial_panels: Annotated[int, Field(ge=1)] = (
        DEFAULT_SHAPE_SPECTRAL_INTERP_MIN_RADIAL_PANELS
    )
    interp_trim_frac: Annotated[float, Field(ge=0.0, lt=1.0)] = (
        DEFAULT_SHAPE_SPECTRAL_INTERP_TRIM_FRAC
    )
    interp_compress_frac: Annotated[float, Field(ge=0.0, le=1.0)] = (
        DEFAULT_SHAPE_SPECTRAL_INTERP_COMPRESS_FRAC
    )
    interp_pop_level_min: Annotated[int, Field(ge=1, le=10)] = (
        DEFAULT_SHAPE_SPECTRAL_INTERP_POP_LEVEL_MIN
    )
    interp_pop_level_cap: Annotated[int, Field(ge=1, le=10)] = (
        DEFAULT_SHAPE_SPECTRAL_INTERP_POP_LEVEL_CAP
    )
    interp_pop_one_integral: bool = DEFAULT_SHAPE_SPECTRAL_INTERP_POP_ONE_INTEGRAL
    line_abstol: Annotated[float, Field(ge=0.0, le=1.0)] = (
        DEFAULT_SHAPE_SPECTRAL_LINE_ABSTOL
    )
    restrict_range: bool = DEFAULT_SHAPE_SPECTRAL_RESTRICT_RANGE

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for this scheme."""
        return [
            "GalaxyShapeFactorGenSpectral",
            (
                f"{_SHARED_SHAPE_FACTOR_HELP}, \n"
                f"reltol={DEFAULT_SHAPE_SPECTRAL_RELTOL}, "
                f"interp_g_max={DEFAULT_SHAPE_SPECTRAL_INTERP_G_MAX}, "
                f"interp_abstol={DEFAULT_SHAPE_SPECTRAL_INTERP_ABSTOL}, "
                "interp_min_radial_panels="
                f"{DEFAULT_SHAPE_SPECTRAL_INTERP_MIN_RADIAL_PANELS}, "
                f"interp_trim_frac={DEFAULT_SHAPE_SPECTRAL_INTERP_TRIM_FRAC}, "
                "interp_compress_frac="
                f"{DEFAULT_SHAPE_SPECTRAL_INTERP_COMPRESS_FRAC}, "
                "interp_pop_level_min="
                f"{DEFAULT_SHAPE_SPECTRAL_INTERP_POP_LEVEL_MIN}, "
                "interp_pop_level_cap="
                f"{DEFAULT_SHAPE_SPECTRAL_INTERP_POP_LEVEL_CAP}, "
                "interp_pop_one_integral="
                f"{DEFAULT_SHAPE_SPECTRAL_INTERP_POP_ONE_INTEGRAL}, "
                f"line_abstol={DEFAULT_SHAPE_SPECTRAL_LINE_ABSTOL}, "
                f"restrict_range={DEFAULT_SHAPE_SPECTRAL_RESTRICT_RANGE}"
            ),
        ]

    def _build_shape_factor(self) -> Nc.GalaxyShapeFactor:
        return Nc.GalaxyShapeFactorSpectral(
            ellip_conv=self.ellip_conv.genum,
            reltol=self.reltol,
            interp_g_max=self.interp_g_max,
            interp_abstol=self.interp_abstol,
            interp_min_radial_panels=self.interp_min_radial_panels,
            interp_trim_frac=self.interp_trim_frac,
            interp_compress_frac=self.interp_compress_frac,
            interp_pop_level_min=self.interp_pop_level_min,
            interp_pop_level_cap=self.interp_pop_level_cap,
            interp_pop_one_integral=self.interp_pop_one_integral,
            line_abstol=self.line_abstol,
            restrict_range=self.restrict_range,
        )


class GalaxyShapeFactorGenMomentsGauss(GalaxyShapeFactorGenBase):
    """Gaussian matched to the exact moments (``NcGalaxyShapeFactorMomentsGauss``)."""

    moment_tol: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_MOMENTS_GAUSS_MOMENT_TOL

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for this scheme."""
        return [
            "GalaxyShapeFactorGenMomentsGauss",
            (
                f"{_SHARED_SHAPE_FACTOR_HELP}, \n"
                f"moment_tol={DEFAULT_SHAPE_MOMENTS_GAUSS_MOMENT_TOL}"
            ),
        ]

    def _build_shape_factor(self) -> Nc.GalaxyShapeFactor:
        return Nc.GalaxyShapeFactorMomentsGauss(
            ellip_conv=self.ellip_conv.genum, moment_tol=self.moment_tol
        )


class GalaxyShapeFactorGenMomentsTilt(GalaxyShapeFactorGenBase):
    """Exact exponential tilt (``NcGalaxyShapeFactorMomentsTilt``)."""

    accuracy_gate: Annotated[float, Field(gt=0.0)] = (
        DEFAULT_SHAPE_MOMENTS_TILT_ACCURACY_GATE
    )

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for this scheme."""
        return [
            "GalaxyShapeFactorGenMomentsTilt",
            (
                f"{_SHARED_SHAPE_FACTOR_HELP}, \n"
                f"accuracy_gate={DEFAULT_SHAPE_MOMENTS_TILT_ACCURACY_GATE}"
            ),
        ]

    def _build_shape_factor(self) -> Nc.GalaxyShapeFactor:
        return Nc.GalaxyShapeFactorMomentsTilt(
            ellip_conv=self.ellip_conv.genum, accuracy_gate=self.accuracy_gate
        )


DEFAULT_SHAPE_WTG_RESPONSIVITY = 1.0
DEFAULT_SHAPE_WTG_E_RMS = 0.36
DEFAULT_SHAPE_WTG_STD_E_RMS = 0.01


class GalaxyShapeFactorGenWtG(GalaxyShapeFactorGenBase):
    """Tangential shear-estimator likelihood of Applegate et al. (2014)
    (``NcGalaxyShapeFactorWtG``).

    Needs the shear scatter ``--shape-dist shear_scatter``. ``responsivity`` is
    written to the ``responsivity`` column of every mock galaxy. With
    ``sigma_from_catalog`` the width of the Gaussian core is the per-galaxy
    ``e_rms`` column; the mock ``e_rms`` values are drawn as the ``e_rms`` of
    ``gauss_local``, around ``e_rms`` with spread ``std_e_rms``. A real catalog
    must carry these columns itself.
    """

    responsivity: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_WTG_RESPONSIVITY
    sigma_from_catalog: bool = False
    e_rms: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_WTG_E_RMS
    std_e_rms: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_WTG_STD_E_RMS

    _k_e_rms: float = PrivateAttr()
    _theta_e_rms: float = PrivateAttr()

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for this scheme."""
        return [
            "GalaxyShapeFactorGenWtG",
            (
                f"{_SHARED_SHAPE_FACTOR_HELP}, \n"
                f"responsivity={DEFAULT_SHAPE_WTG_RESPONSIVITY}, "
                "sigma_from_catalog=False, "
                f"e_rms={DEFAULT_SHAPE_WTG_E_RMS}, "
                f"std_e_rms={DEFAULT_SHAPE_WTG_STD_E_RMS}"
            ),
        ]

    def model_post_init(self, _: Any, /) -> None:
        """Build the shape factor and the mock e_rms sampling distribution."""
        super().model_post_init(_)
        self._k_e_rms = ((self.e_rms**2) / self.std_e_rms) ** 2
        self._theta_e_rms = self.std_e_rms**2 / self.e_rms**2

    def _build_shape_factor(self) -> Nc.GalaxyShapeFactor:
        return Nc.GalaxyShapeFactorWtG.new(
            self.ellip_conv.genum, self.sigma_from_catalog
        )

    def check_free_params(self, mset: Ncm.MSet) -> None:
        """Raise ValueError on a free halo center, or a free sigma with sigma_from_catalog.

        Raises:
            ValueError: The right ascension or the declination of the halo is
                free, or NcGalaxyShearScatter:sigma is free while
                sigma_from_catalog is set.
        """
        hp = mset.peek(Nc.HaloPosition.id())
        if hp is not None and any(
            hp.param_get_ftype(p) == Ncm.ParamType.FREE
            for p in (Nc.HaloPositionSParams.RA, Nc.HaloPositionSParams.DEC)
        ):
            raise ValueError(
                "--shape-factor wtg projects on the direction of the halo center, "
                "so NcHaloPosition:ra and NcHaloPosition:dec must not be free; "
                "the default --parameter-list frees them."
            )
        gss = mset.peek(Nc.GalaxyShearScatter.id())
        if (
            self.sigma_from_catalog
            and gss is not None
            and gss.param_get_ftype(Nc.GalaxyShearScatterParams.SIGMA)
            == Ncm.ParamType.FREE
        ):
            raise ValueError(
                "--shape-factor wtg with sigma_from_catalog takes the width from the "
                "catalog, so NcGalaxyShearScatter:sigma must not be free."
            )

    def write_calib(self, obs: Nc.GalaxyWLObs, i: int, rng: Ncm.RNG) -> None:
        """Write the shared calibration inputs, the responsivity and the e_rms."""
        super().write_calib(obs, i, rng)
        obs.set(Nc.GALAXY_SHAPE_FACTOR_WTG_COL_RESPONSIVITY, i, self.responsivity)
        if self.sigma_from_catalog:
            e_rms = np.sqrt(rng.gamma_gen(self._k_e_rms, self._theta_e_rms))
            obs.set(Nc.GALAXY_SHAPE_FACTOR_WTG_COL_E_RMS, i, e_rms)


GalaxyShapeFactorGenTypes = (
    GalaxyShapeFactorGenVarAdd
    | GalaxyShapeFactorGenSpectral
    | GalaxyShapeFactorGenMomentsGauss
    | GalaxyShapeFactorGenMomentsTilt
    | GalaxyShapeFactorGenWtG
)


class ShapeFactorGen(StrEnum):
    """Galaxy shape-marginalization factor types (``NcGalaxyShapeFactor*``)."""

    VAR_ADD = (auto(), GalaxyShapeFactorGenVarAdd)
    SPECTRAL = (auto(), GalaxyShapeFactorGenSpectral)
    MOMENTS_GAUSS = (auto(), GalaxyShapeFactorGenMomentsGauss)
    MOMENTS_TILT = (auto(), GalaxyShapeFactorGenMomentsTilt)
    WTG = (auto(), GalaxyShapeFactorGenWtG)

    def __new__(cls, value: str, _model_cls: type[GalaxyShapeFactorGenTypes]) -> Self:
        """Create a new instance of the enum.

        Initialize the enum including help text and model class.
        """
        obj = str.__new__(cls, value)
        obj._value_ = value
        return obj

    def __init__(self, _value: str, model_cls: type[GalaxyShapeFactorGenTypes]) -> None:
        """Initialize the enum."""
        self.model_cls = model_cls

    @classmethod
    def get_help_text(cls) -> str:
        """Return the help text for the galaxy shape-marginalization factor."""
        headers = ["Enum", "Model", "Params"]
        rows = []

        for value in cls:
            rows.append([value] + value.model_cls.help_text())

        return "\b" + tabulate(rows, headers=headers, tablefmt=DEFAULT_TABLE_FMT)

    @classmethod
    def get_help_metavar(cls) -> str:
        """Return the help metavar for the galaxy shape-marginalization factor."""
        metavar = "[" + "|".join([value.value for value in cls]) + "]"
        return metavar


DEFAULT_SHAPE_DIST_SIGMA = 0.3
DEFAULT_SHAPE_DIST_STD_SIGMA = 0.01
DEFAULT_SHAPE_DIST_BETA_ALPHA = Nc.GALAXY_SHAPE_POP_BETA_DEFAULT_ALPHA
DEFAULT_SHAPE_DIST_BETA_BETA = Nc.GALAXY_SHAPE_POP_BETA_DEFAULT_BETA


class GalaxyShapeDistGenGauss(BaseModel):
    """Global Gaussian intrinsic-ellipticity population (``NcGalaxyShapePopGauss``)."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    sigma: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_DIST_SIGMA

    _pop: Nc.GalaxyShapePopGauss = PrivateAttr()

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for the Gaussian population."""
        return ["GalaxyShapeDistGenGauss", f"sigma={DEFAULT_SHAPE_DIST_SIGMA}"]

    @classmethod
    def from_args(cls, args: list[str]) -> "GalaxyShapeDistGenGauss":
        """Create a GalaxyShapeDistGenGauss from command line arguments."""
        opts = parse_options_strict(args)
        return cls.model_validate(opts)

    def model_post_init(self, _: Any, /) -> None:
        """Build the population model."""
        self._pop = Nc.GalaxyShapePopGauss.new()
        self._pop["sigma"] = self.sigma

    def register_models(self, mset: Ncm.MSet) -> None:
        """Register this population model into mset."""
        mset.set(self._pop)

    def get_model(self) -> Ncm.Model:
        """Return the model of the distribution."""
        return self._pop

    def get_mfuncs(self) -> list[Ncm.MSetFuncList]:
        """Derived NcmMSetFuncList entries worth recording in an MC/MCMC catalog.

        None here: sigma is already a directly fitted model parameter, so
        there is nothing else meaningful to derive from it.
        """
        return []

    def write_calib(self, obs: Nc.GalaxyWLObs, i: int, rng: Ncm.RNG) -> None:
        """No per-galaxy calibration input: sigma is a single global parameter."""

    def __repr__(self):
        """Return a string representation of the model."""
        args = ", ".join(f"{k}={v!r}" for k, v in self.model_dump().items())
        return f"{self.__class__.__name__}({args})"


class GalaxyShapeDistGenGaussLocal(BaseModel):
    """Per-galaxy Gaussian population (``NcGalaxyShapePopGaussLocal``).

    Reads a per-galaxy ``e_rms`` catalog column instead of a global model
    parameter. For mock generation, ``e_rms`` is drawn the same way
    ``GalaxyShapeFactorGenBase``'s own ``std_noise`` is (Gamma-distributed
    around ``sigma`` with spread ``std_sigma``, both here); for real
    catalogs the catalog itself must carry an ``e_rms`` column, or loading
    fails with a clear error.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    sigma: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_DIST_SIGMA
    std_sigma: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_DIST_STD_SIGMA

    _pop: Nc.GalaxyShapePopGaussLocal = PrivateAttr()
    _k_e_rms: float = PrivateAttr()
    _theta_e_rms: float = PrivateAttr()

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for the per-galaxy Gaussian population."""
        return [
            "GalaxyShapeDistGenGaussLocal",
            f"sigma={DEFAULT_SHAPE_DIST_SIGMA}, std_sigma={DEFAULT_SHAPE_DIST_STD_SIGMA}",
        ]

    @classmethod
    def from_args(cls, args: list[str]) -> "GalaxyShapeDistGenGaussLocal":
        """Create a GalaxyShapeDistGenGaussLocal from command line arguments."""
        opts = parse_options_strict(args)
        return cls.model_validate(opts)

    def model_post_init(self, _: Any, /) -> None:
        """Build the population model and the mock e_rms sampling distribution."""
        self._pop = Nc.GalaxyShapePopGaussLocal.new()
        # Gamma-on-variance reparametrization, same as GalaxyShapeFactorGenBase's
        # own std_noise: mean sigma**2, spread controlled by std_sigma.
        self._k_e_rms = ((self.sigma**2) / self.std_sigma) ** 2
        self._theta_e_rms = self.std_sigma**2 / self.sigma**2

    def register_models(self, mset: Ncm.MSet) -> None:
        """Register this population model into mset."""
        mset.set(self._pop)

    def get_model(self) -> Ncm.Model:
        """Return the model of the distribution."""
        return self._pop

    def get_mfuncs(self) -> list[Ncm.MSetFuncList]:
        """Derived NcmMSetFuncList entries worth recording in an MC/MCMC catalog.

        None here: this population has no global model parameters at all
        (e_rms is a fixed per-galaxy catalog input), so there is nothing to
        derive.
        """
        return []

    def write_calib(self, obs: Nc.GalaxyWLObs, i: int, rng: Ncm.RNG) -> None:
        """Draw and write this galaxy's fixed e_rms input into obs."""
        # e_rms saturates at 0.5 (not 1.0) as sigma->inf; clip below 0.5 or
        # _sigma_from_e_rms() aborts / bisection gets fragile.
        e_rms = min(np.sqrt(rng.gamma_gen(self._k_e_rms, self._theta_e_rms)), 0.49)
        obs.set(Nc.GALAXY_SHAPE_POP_GAUSS_LOCAL_COL_E_RMS, i, e_rms)

    def __repr__(self):
        """Return a string representation of the model."""
        args = ", ".join(f"{k}={v!r}" for k, v in self.model_dump().items())
        return f"{self.__class__.__name__}({args})"


class GalaxyShapeDistGenBeta(BaseModel):
    """Beta intrinsic-ellipticity population (``NcGalaxyShapePopBeta``).

    Global model over the ellipticity MODULUS $r=|\\chi_I|$ (not its
    square), parameterized directly by the Beta distribution's own shape
    parameters ``alpha``/``beta``. ``alpha>=1``, ``beta>=1`` -- see
    ``NcGalaxyShapePopBeta``'s class documentation. Incompatible with shape
    schemes that linearize around a Gaussian (see
    ``check_shape_dist_compat()``).

    ``e_rms``/``mode`` (of $x=|\\chi_I|^2$) are reporting quantities, not
    fields here -- read them off a built instance via
    ``get_shape_pop().get_e_rms()``/``.get_mode()``, or from an
    ``NcmMSetFuncList`` entry (``NcGalaxyShapePopBeta:e_rms``/``:mode``) once
    the population is registered into an ``NcmMSet``.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    # Lower-bound sanity checks only, intentionally looser than the C
    # model's advisory fit-bounds; must track nc_galaxy_shape_pop_beta.c's
    # alpha/beta floors.
    alpha: Annotated[float, Field(ge=1.0)] = DEFAULT_SHAPE_DIST_BETA_ALPHA
    beta: Annotated[float, Field(ge=1.0)] = DEFAULT_SHAPE_DIST_BETA_BETA

    _pop: Nc.GalaxyShapePopBeta = PrivateAttr()

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for the Beta population."""
        return [
            "GalaxyShapeDistGenBeta",
            f"alpha={DEFAULT_SHAPE_DIST_BETA_ALPHA}, beta={DEFAULT_SHAPE_DIST_BETA_BETA}",
        ]

    @classmethod
    def from_args(cls, args: list[str]) -> "GalaxyShapeDistGenBeta":
        """Create a GalaxyShapeDistGenBeta from command line arguments."""
        opts = parse_options_strict(args)
        return cls.model_validate(opts)

    def model_post_init(self, _: Any, /) -> None:
        """Build the population model."""
        self._pop = Nc.GalaxyShapePopBeta.new()
        self._pop["alpha"] = self.alpha
        self._pop["beta"] = self.beta

    def get_shape_pop(self) -> Nc.GalaxyShapePopBeta:
        """Return the built NcGalaxyShapePopBeta.

        e.g. for get_e_rms()/get_mode().
        """
        return self._pop

    def register_models(self, mset: Ncm.MSet) -> None:
        """Register this population model into mset."""
        mset.set(self._pop)

    def get_model(self) -> Ncm.Model:
        """Return the model of the distribution."""
        return self._pop

    def get_mfuncs(self) -> list[Ncm.MSetFuncList]:
        """Derived NcmMSetFuncList entries worth recording in an MC/MCMC catalog.

        alpha/beta are the fitted parameters, but the mean, the standard
        deviation and the mode of r = |chi_I| and e_rms are the physically
        meaningful reported quantities: alpha and beta are strongly correlated
        in a fit, the mean and the standard deviation are not --
        recorded as catalog columns via NcmFitESMCMC.new_funcs_array()/an MC
        run's own equivalent, the same convention every other generate
        command in this CLI uses for its own derived quantities (see e.g.
        GenerateQSpline's mean_kappa/q_transition).

        Called after --parameter-list has been applied to the registered
        NcGalaxyShapePopBeta (see ClusterWL.__post_init__), so self._pop's
        own fit-type flags reflect it: skipped entirely when both alpha and
        beta are fixed, since e_rms/mode would then just be the same
        constant repeated on every catalog row.
        """
        alpha_beta_free = any(
            self._pop.param_get_ftype(pid) == Ncm.ParamType.FREE
            for pid in range(self._pop.len())
        )

        if not alpha_beta_free:
            return []

        return [
            Ncm.MSetFuncList.new("NcGalaxyShapePopBeta:e_rms", None),
            Ncm.MSetFuncList.new("NcGalaxyShapePopBeta:mode", None),
            Ncm.MSetFuncList.new("NcGalaxyShapePopBeta:mean", None),
            Ncm.MSetFuncList.new("NcGalaxyShapePopBeta:std", None),
        ]

    def write_calib(self, obs: Nc.GalaxyWLObs, i: int, rng: Ncm.RNG) -> None:
        """No per-galaxy calibration input: alpha/beta are single global parameters."""

    def __repr__(self):
        """Return a string representation of the model."""
        args = ", ".join(f"{k}={v!r}" for k, v in self.model_dump().items())
        return f"{self.__class__.__name__}({args})"


DEFAULT_SHAPE_DIST_SHEAR_SIGMA = 0.25
DEFAULT_SHAPE_DIST_SHEAR_GAMMA = 0.0


class GalaxyShapeDistGenShearScatter(BaseModel):
    """Scatter of a linear shear estimate (``NcGalaxyShearScatter``), for
    ``--shape-factor wtg``.

    The density is a Voigt profile of Gaussian width ``sigma`` and Lorentzian
    half width ``gamma``, both in reduced-shear units; ``gamma=0`` is the
    Gaussian. ``include_noise`` adds the measurement noise of each galaxy, in
    shear units, to the Gaussian core.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    sigma: Annotated[float, Field(gt=0.0)] = DEFAULT_SHAPE_DIST_SHEAR_SIGMA
    gamma: Annotated[float, Field(ge=0.0)] = DEFAULT_SHAPE_DIST_SHEAR_GAMMA
    include_noise: bool = True

    _gss: Nc.GalaxyShearScatter = PrivateAttr()

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for the shear scatter."""
        return [
            "GalaxyShapeDistGenShearScatter",
            (
                f"sigma={DEFAULT_SHAPE_DIST_SHEAR_SIGMA}, "
                f"gamma={DEFAULT_SHAPE_DIST_SHEAR_GAMMA}, include_noise=True"
            ),
        ]

    @classmethod
    def from_args(cls, args: list[str]) -> "GalaxyShapeDistGenShearScatter":
        """Create a GalaxyShapeDistGenShearScatter from command line arguments."""
        opts = parse_options_strict(args)
        return cls.model_validate(opts)

    def model_post_init(self, _: Any, /) -> None:
        """Build the shear-scatter model."""
        self._gss = Nc.GalaxyShearScatter.new()
        self._gss["sigma"] = self.sigma
        self._gss["gamma"] = self.gamma
        self._gss.set_include_noise(self.include_noise)

    def register_models(self, mset: Ncm.MSet) -> None:
        """Register this shear-scatter model into mset."""
        mset.set(self._gss)

    def get_model(self) -> Ncm.Model:
        """Return the model of the distribution."""
        return self._gss

    def get_mfuncs(self) -> list[Ncm.MSetFuncList]:
        """No derived quantities: sigma and gamma are the fitted parameters."""
        return []

    def write_calib(self, obs: Nc.GalaxyWLObs, i: int, rng: Ncm.RNG) -> None:
        """No per-galaxy input: sigma and gamma are global parameters."""

    def __repr__(self):
        """Return a string representation of the model."""
        args = ", ".join(f"{k}={v!r}" for k, v in self.model_dump().items())
        return f"{self.__class__.__name__}({args})"


GalaxyShapeDistGenTypes = (
    GalaxyShapeDistGenGauss
    | GalaxyShapeDistGenGaussLocal
    | GalaxyShapeDistGenBeta
    | GalaxyShapeDistGenShearScatter
)


def check_shape_dist_compat(
    shape_gen: GalaxyShapeFactorGenTypes, shape_dist_gen: GalaxyShapeDistGenTypes
) -> None:
    """Check that a shape factor can evaluate with a shape distribution.

    The check is nc_galaxy_shape_factor_is_compatible(); an incompatible pair
    reaching nc_galaxy_shape_factor_prepare() aborts the process.

    Raises:
        ValueError: The shape factor cannot evaluate with the distribution
            (e.g. --shape-factor var_add with --shape-dist beta).
    """
    factor = shape_gen.get_shape_factor()
    if not factor.is_compatible(shape_dist_gen.get_model()):
        raise ValueError(
            f"{type(shape_gen).__name__} cannot evaluate with the shape "
            f"distribution {type(shape_dist_gen).__name__}."
        )


def shape_interp_gens(
    obs: Nc.GalaxyWLObs,
) -> tuple[GalaxyShapeFactorGenSpectral, GalaxyShapeDistGenTypes] | None:
    """Return the generators of the shape factor and population that prepared obs.

    A catalog prepared by ``numcosmo wl-catalog tables --shape-interp`` carries the
    interpolants of its galaxies and the record of what built them
    (``NcGalaxyWLObs:shape-interp``): a copy of the
    ``NcGalaxyShapeFactorSpectral`` and of the population. The generators
    returned here build the same objects, with the ellipticity frame of obs, so
    an experiment built from them uses the interpolants of the catalog.

    Returns:
        The shape-factor and population generators, or None when obs
        carries no current record.

    Raises:
        ValueError: The record holds a population with no generator.
    """
    source = obs.peek_shape_interp_source()
    if source is None:
        return None

    gsfs = source.peek("shape-factor")
    pop = source.peek("shape-pop")
    assert isinstance(gsfs, Nc.GalaxyShapeFactorSpectral)

    shape_gen = GalaxyShapeFactorGenSpectral(
        ellip_conv=EllipConv(gsfs.get_ellip_conv().value_nick),
        ellip_coord=EllipCoord(obs.get_coord().value_nick),
        reltol=gsfs.get_reltol(),
        interp_g_max=gsfs.get_interp_g_max(),
        interp_abstol=gsfs.get_interp_abstol(),
        interp_min_radial_panels=gsfs.get_interp_min_radial_panels(),
        interp_trim_frac=gsfs.get_interp_trim_frac(),
        interp_compress_frac=gsfs.get_interp_compress_frac(),
        interp_pop_level_min=gsfs.get_interp_pop_level_min(),
        interp_pop_level_cap=gsfs.get_interp_pop_level_cap(),
        interp_pop_one_integral=gsfs.get_interp_pop_one_integral(),
        restrict_range=gsfs.get_restrict_range(),
    )

    shape_dist_gen: GalaxyShapeDistGenTypes
    if isinstance(pop, Nc.GalaxyShapePopGauss):
        shape_dist_gen = GalaxyShapeDistGenGauss(sigma=pop["sigma"])
    elif isinstance(pop, Nc.GalaxyShapePopBeta):
        shape_dist_gen = GalaxyShapeDistGenBeta(alpha=pop["alpha"], beta=pop["beta"])
    elif isinstance(pop, Nc.GalaxyShapePopGaussLocal):
        shape_dist_gen = GalaxyShapeDistGenGaussLocal()
    else:
        # A wrong object in the record is a data error, not a TypeError.
        raise ValueError(  # noqa: TRY004
            f"The catalog was prepared with the population {type(pop).__name__}, "
            "which has no generator."
        )

    return shape_gen, shape_dist_gen


def shape_interp_free_params(obs: Nc.GalaxyWLObs) -> list[str]:
    """Return the population parameters that are variables of the interpolants of obs.

    The interpolants of a catalog prepared by ``numcosmo wl-catalog tables --shape-interp
    --free-pop`` have the free parameters of the population of the record as
    variables: a fit may free them or hold them fixed at any value in their
    ranges.

    Returns:
        The full names (``NcGalaxyShapePop:<name>``) of the free parameters of
        the population of the record; empty when obs carries no record.
    """
    source = obs.peek_shape_interp_source()
    if source is None:
        return []

    pop = source.peek("shape-pop")
    assert isinstance(pop, Nc.GalaxyShapePop)

    return [
        f"NcGalaxyShapePop:{pop.param_name(k)}"
        for k in range(pop.len())
        if pop.param_get_ftype(k) == Ncm.ParamType.FREE
    ]


def apply_shape_interp_bounds(obs: Nc.GalaxyWLObs, mset: Ncm.MSet) -> None:
    """Give the population of mset the bounds of the population of the record of obs.

    The free parameters of the population of the record are variables of the
    interpolants of obs, over the bounds they had in the build: a fit that frees
    one of them with other bounds aborts when it reads the catalog. The
    generators of ``shape_interp_gens()`` carry the values of the parameters,
    not their bounds, so the bounds of those parameters are copied here to the
    population of mset. Nothing changes when obs carries no record.
    """
    source = obs.peek_shape_interp_source()
    if source is None:
        return

    src_pop = source.peek("shape-pop")
    pop = mset.peek(Nc.GalaxyShapePop.id())
    assert isinstance(src_pop, Nc.GalaxyShapePop)
    assert isinstance(pop, Nc.GalaxyShapePop)

    for k in range(src_pop.len()):
        if src_pop.param_get_ftype(k) == Ncm.ParamType.FREE:
            pop.param_set_lower_bound(k, src_pop.param_get_lower_bound(k))
            pop.param_set_upper_bound(k, src_pop.param_get_upper_bound(k))


class GalaxyShapeDistGen(StrEnum):
    """Galaxy shape distributions: intrinsic-ellipticity populations and the shear scatter."""

    GAUSS = (auto(), GalaxyShapeDistGenGauss)
    GAUSS_LOCAL = (auto(), GalaxyShapeDistGenGaussLocal)
    BETA = (auto(), GalaxyShapeDistGenBeta)
    SHEAR_SCATTER = (auto(), GalaxyShapeDistGenShearScatter)

    def __new__(cls, value: str, _model_cls: type[GalaxyShapeDistGenTypes]) -> Self:
        """Create a new instance of the enum.

        Initialize the enum including help text and model class.
        """
        obj = str.__new__(cls, value)
        obj._value_ = value
        return obj

    def __init__(self, _value: str, model_cls: type[GalaxyShapeDistGenTypes]) -> None:
        """Initialize the enum."""
        self.model_cls = model_cls

    @classmethod
    def get_help_text(cls) -> str:
        """Return the help text for the galaxy shape distribution."""
        headers = ["Enum", "Model", "Params"]
        rows = []

        for value in cls:
            rows.append([value] + value.model_cls.help_text())

        return "\b" + tabulate(rows, headers=headers, tablefmt=DEFAULT_TABLE_FMT)

    @classmethod
    def get_help_metavar(cls) -> str:
        """Return the help metavar for the galaxy shape distribution."""
        metavar = "[" + "|".join([value.value for value in cls]) + "]"
        return metavar


DEFAULT_BINNED_N_BINS = 8
# GI reads small C float constants as 0.0, so the default comes from the property
DEFAULT_BINNED_PZ_RELTOL = float(
    Nc.GalaxyWLBinnedEstimatorDeltaSigma.new().props.pz_reltol
)
DEFAULT_BINNED_MOCK_PZ_RELTOL = 1.0e-6
DEFAULT_BINNED_EXACT_INTERVALS = Nc.GALAXY_WL_BINNED_ESTIMATOR_DEFAULT_EXACT_INTERVALS
DEFAULT_BINNED_GT_SIGMA_POP = Nc.GALAXY_WL_BINNED_ESTIMATOR_GT_DEFAULT_SIGMA_POP


def set_pz_from_redshift_factor(
    mset: Ncm.MSet,
    obs: Nc.GalaxyWLObs,
    redshift_factor: Nc.GalaxyRedshiftFactor,
    reltol: float,
) -> None:
    """Give every galaxy of obs the NcGalaxyPz of its redshift factor density.

    The density p(z_phot, z | I) is tabulated over its integration range, doubling the
    number of points until the spline of the table reproduces the density at the
    midpoints to reltol of its maximum.
    """
    redshift_factor.prepare(mset)
    data = Nc.GalaxyRedshiftFactorData.new(redshift_factor, mset)
    integ = redshift_factor.integ(mset, False)
    integ.prepare(mset)

    for i in range(obs.len()):
        data.read_row(obs, i)
        redshift_factor.update_data(data)
        z_min, z_max = redshift_factor.get_integ_lim(mset, data)

        z = np.linspace(z_min, z_max, 65)
        p = np.array([integ.eval(zj, data) for zj in z])

        while True:
            pz = Nc.GalaxyPzBSplineSqrt.new_from_table(
                Ncm.Vector.new_array(z.tolist()), Ncm.Vector.new_array(p.tolist())
            )
            z_mid = 0.5 * (z[1:] + z[:-1])
            p_mid = np.array([integ.eval(zj, data) for zj in z_mid])
            err = max(abs(pz.eval_p(zj) - pj) for zj, pj in zip(z_mid, p_mid))

            if err <= reltol * p.max() or len(z) > 4096:
                break

            z = np.insert(z, np.arange(1, len(z)), z_mid)
            p = np.insert(p, np.arange(1, len(p)), p_mid)

        obs.set_pz(i, pz)


class BinnedGtError(GEnum):
    """Error of each bin of the binned g_t profile."""

    STD_ERR = Nc.GalaxyWLBinnedEstimatorGtError.STD_ERR
    SHAPE_NOISE = Nc.GalaxyWLBinnedEstimatorGtError.SHAPE_NOISE

    @classmethod
    def __get_pydantic_core_schema__(
        cls, _source_type: Any, _handler: Any
    ) -> core_schema.CoreSchema:
        """Get the Pydantic core schema for the TypeSource class."""
        return core_schema.no_info_before_validator_function(
            # The nicks use dashes; accept underscores too (std_err, shape_noise).
            lambda v: cls(v.replace("_", "-")) if isinstance(v, str) else v,
            core_schema.enum_schema(cls, list(cls), sub_type="str"),
            serialization=core_schema.plain_serializer_function_ser_schema(
                lambda v: str(v.value)
            ),
        )


class BinnedGenBase(BaseModel):
    """Classic binned likelihood (``NcDataClusterWLBinned``) of a cluster WL catalog.

    The profile is built from the galaxies of the catalog, after it is generated or
    loaded, with the redshift densities of the unbinned likelihood: each galaxy's redshift
    density is the one ``NcDataClusterWLFactor`` integrates. The bins are ``n_bins``
    edges log-spaced in [r_min, r_max] unless ``edges`` lists them (proper Mpc), and they
    stay fixed during a fit. ``exact`` replaces the classic model of the estimator by its
    expected value computed galaxy by galaxy. ``e_rms`` replaces the column ``e_rms`` of
    the catalog; when neither is given, the intrinsic rms of the shape population of the
    model set is used.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    n_bins: Annotated[int, Field(ge=1)] = DEFAULT_BINNED_N_BINS
    edges: Annotated[list[float] | None, Field()] = None
    exact: Annotated[bool, Field()] = False
    e_rms: Annotated[float | None, Field(ge=0.0, lt=1.0)] = None
    pz_reltol: Annotated[float, Field(ge=1.0e-8, lt=1.0)] = DEFAULT_BINNED_PZ_RELTOL
    mock_pz_reltol: Annotated[float, Field(gt=0.0, lt=1.0)] = (
        DEFAULT_BINNED_MOCK_PZ_RELTOL
    )
    exact_intervals: Annotated[int, Field(ge=1)] = DEFAULT_BINNED_EXACT_INTERVALS

    @field_validator("edges", mode="before")
    @classmethod
    def _parse_edges(cls, v: Any) -> Any:
        """Accept the edges as a comma-separated string."""
        if isinstance(v, str):
            return [float(x) for x in v.split(",") if x.strip()]
        return v

    @field_validator("edges")
    @classmethod
    def _check_edges(cls, v: list[float] | None) -> list[float] | None:
        """At least two edges, positive and strictly increasing."""
        if v is None:
            return v
        if len(v) < 2:
            raise ValueError("edges needs at least two values")
        if v[0] <= 0.0 or any(b <= a for a, b in pairwise(v)):
            raise ValueError(f"edges must be positive and strictly increasing: {v}")
        return v

    @classmethod
    def from_args(cls, args: list[str]) -> "BinnedGenBase":
        """Create this binned likelihood from command line arguments."""
        opts = parse_options_strict(args)
        return cls.model_validate(opts)

    def resolve_edges(self, r_min: float, r_max: float) -> list[float]:
        """Return the bin edges: ``edges``, or ``n_bins`` log-spaced in [r_min, r_max]."""
        if self.edges is not None:
            return list(self.edges)
        return np.geomspace(r_min, r_max, self.n_bins + 1).tolist()

    def _build_estimator(self) -> Nc.GalaxyWLBinnedEstimator:
        """Build the concrete estimator. Overridden by each estimator."""
        raise NotImplementedError  # pragma: no cover

    def _resolve_e_rms(self, mset: Ncm.MSet, obs: Nc.GalaxyWLObs) -> float:
        """The e-rms property of the estimator: -1 reads the column of the catalog."""
        if self.e_rms is not None:
            return self.e_rms
        if obs.has_column(Nc.GALAXY_WL_BINNED_ESTIMATOR_COL_E_RMS):
            return -1.0
        pop = cast(Nc.GalaxyShapePop | None, mset.peek(Nc.GalaxyShapePop.id()))
        if pop is None:
            raise ValueError(
                "the catalog has no e_rms column and the model set no shape "
                "population; give e_rms to the binned likelihood"
            )
        pop_data = Nc.GalaxyShapePopData.new(pop)
        pop.prepare(pop_data)
        return pop.e_rms(pop_data)

    def build_data(
        self,
        mset: Ncm.MSet,
        obs: Nc.GalaxyWLObs,
        r_min: float,
        r_max: float,
        redshift_factor: Nc.GalaxyRedshiftFactor | None = None,
        mask: list[bool] | None = None,
    ) -> Nc.DataClusterWLBinned:
        """Build the binned likelihood of obs, adding a Gaussian scatter to mset.

        A mock has no p(z) per galaxy: given its redshift_factor, the densities are first
        set in obs (``set_pz_from_redshift_factor``), to ``mock_pz_reltol``. With
        ``mask``, only the rows of obs that are True enter the profile.
        """
        if redshift_factor is not None:
            set_pz_from_redshift_factor(mset, obs, redshift_factor, self.mock_pz_reltol)

        est = self._build_estimator()
        est.set_e_rms(self._resolve_e_rms(mset, obs))
        est.set_pz_reltol(self.pz_reltol)
        est.set_mask(mask)
        est.set_exact_intervals(self.exact_intervals)

        data = Nc.DataClusterWLBinned.new_from_obs(
            est, mset, obs, self.resolve_edges(r_min, r_max)
        )
        data.set_exact(self.exact)

        if mset.peek(Nc.GalaxyWLBinnedScatter.id()) is None:
            mset.set(Nc.GalaxyWLBinnedScatterGauss.new())
            mset.prepare_fparam_map()

        return data

    def __repr__(self):
        """Return a string representation of the model."""
        args = ", ".join(f"{k}={v!r}" for k, v in self.model_dump().items())
        return f"{self.__class__.__name__}({args})"


_SHARED_BINNED_HELP = (
    f"n_bins={DEFAULT_BINNED_N_BINS}, edges=None (r1,r2,...), exact=False, "
    f"e_rms=None, \npz_reltol={DEFAULT_BINNED_PZ_RELTOL}, "
    f"mock_pz_reltol={DEFAULT_BINNED_MOCK_PZ_RELTOL}, "
    f"exact_intervals={DEFAULT_BINNED_EXACT_INTERVALS}"
)


class BinnedGenDeltaSigma(BinnedGenBase):
    """Excess surface mass density of Umetsu et al. 2020."""

    subtract_additive_bias: Annotated[bool, Field()] = True

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for this estimator."""
        return [
            "BinnedGenDeltaSigma (excess surface mass density)",
            _SHARED_BINNED_HELP + ", \nsubtract_additive_bias=True",
        ]

    def _build_estimator(self) -> Nc.GalaxyWLBinnedEstimator:
        est = Nc.GalaxyWLBinnedEstimatorDeltaSigma.new()
        est.set_subtract_additive_bias(self.subtract_additive_bias)
        return est


class BinnedGenGt(BinnedGenBase):
    """Binned reduced tangential shear (Schrabback et al. 2018 model)."""

    sigma_pop: Annotated[float, Field(ge=0.0, le=1.0)] = DEFAULT_BINNED_GT_SIGMA_POP
    error_type: Annotated[BinnedGtError, Field()] = BinnedGtError.STD_ERR
    beta_weighted: Annotated[bool, Field()] = False

    @staticmethod
    def help_text() -> list[str]:
        """Return the help text for this estimator."""
        return [
            "BinnedGenGt (reduced tangential shear)",
            _SHARED_BINNED_HELP + f", \nsigma_pop={DEFAULT_BINNED_GT_SIGMA_POP}, "
            f"error_type={BinnedGtError.STD_ERR.value}, beta_weighted=False",
        ]

    def _build_estimator(self) -> Nc.GalaxyWLBinnedEstimator:
        est = Nc.GalaxyWLBinnedEstimatorGt.new()
        est.set_sigma_pop(self.sigma_pop)
        est.set_error_type(self.error_type.genum)
        est.set_beta_weighted(self.beta_weighted)
        return est


BinnedGenTypes = BinnedGenDeltaSigma | BinnedGenGt


class BinnedGen(StrEnum):
    """Classic binned cluster WL likelihoods (``NcGalaxyWLBinnedEstimator*``)."""

    DELTA_SIGMA = (auto(), BinnedGenDeltaSigma)
    GT = (auto(), BinnedGenGt)

    def __new__(cls, value: str, _model_cls: type[BinnedGenTypes]) -> Self:
        """Create a new instance of the enum.

        Initialize the enum including help text and model class.
        """
        obj = str.__new__(cls, value)
        obj._value_ = value
        return obj

    def __init__(self, _value: str, model_cls: type[BinnedGenTypes]) -> None:
        """Initialize the enum."""
        self.model_cls = model_cls

    @classmethod
    def get_help_text(cls) -> str:
        """Return the help text for the binned likelihood."""
        headers = ["Enum", "Model", "Params"]
        rows = []

        for value in cls:
            rows.append([value] + value.model_cls.help_text())

        return "\b" + tabulate(rows, headers=headers, tablefmt=DEFAULT_TABLE_FMT)

    @classmethod
    def get_help_metavar(cls) -> str:
        """Return the help metavar for the binned likelihood."""
        return "[" + "|".join([value.value for value in cls]) + "]"


def binned_summary_table(data: Nc.DataClusterWLBinned) -> Table:
    """Return a rich table with the bins of a binned likelihood."""
    binned = data.peek_binned()
    est = data.peek_estimator()
    cov = binned.peek_cov()

    table = Table(
        title=(
            f"Binned profile ({est.get_name()}, "
            f"{'exact' if data.get_exact() else 'classic'} model)"
        )
    )
    for col in ("Bin", "R range [Mpc]", "R [Mpc]", "N gal", "Value", "Sigma"):
        table.add_column(col)
    for b in range(binned.len()):
        table.add_row(
            f"{b}",
            f"[{binned.get('r_lo', b):.3f}, {binned.get('r_hi', b):.3f})",
            f"{binned.get('radius', b):.3f}",
            f"{binned.get('n_gal', b):.0f}",
            f"{binned.get('value', b):.4e}",
            f"{np.sqrt(cov.get(b, b)):.4e}",
        )
    return table


class HaloProfileType(StrEnum):
    """Halo density profile types."""

    NFW = auto()
    EINASTO = auto()
    HERNQUIST = auto()


class IntegMethod(GEnum):
    """Cluster WL redshift-integral method (``NcDataClusterWLIntegMethod``)."""

    LNINT = Nc.DataClusterWLIntegMethod.LNINT
    CUBATURE = Nc.DataClusterWLIntegMethod.CUBATURE
    CHEB_WEIGHTS = Nc.DataClusterWLIntegMethod.CHEB_WEIGHTS


DEFAULT_INTEG_CHEB_TOL = 1.0e-8
DEFAULT_INTEG_CHEB_LEVEL_MIN = 2


@dataclass(frozen=True, kw_only=True)
class IntegMethodOptions:
    """Redshift-integral method and its tuning knobs.

    ``cheb_tol``/``cheb_level_min`` are ``NcDataClusterWLFactor`` properties read
    only under CHEB_WEIGHTS; the other methods ignore them.

    ``apply()`` sets every knob unconditionally, so these defaults -- not the
    C-side property defaults -- are what an app-driven run gets. They are kept
    equal to the C defaults on purpose: a divergence here would silently give
    CLI runs a different integration configuration from every other entry
    point.
    """

    integ_method: IntegMethod = IntegMethod.CHEB_WEIGHTS
    cheb_tol: float = DEFAULT_INTEG_CHEB_TOL
    cheb_level_min: int = DEFAULT_INTEG_CHEB_LEVEL_MIN

    def apply(self, cluster_data: Nc.DataClusterWLFactor) -> None:
        """Apply these settings to a NcDataClusterWLFactor instance."""
        cluster_data.set_integ_method(self.integ_method.genum)
        cluster_data.set_cheb_tol(self.cheb_tol)
        cluster_data.set_cheb_level_min(self.cheb_level_min)


class HaloPositionData(BaseModel):
    """Cluster position parameters."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    ra: Annotated[float, Field(ge=-180.0, le=180.0)]
    dec: Annotated[float, Field(ge=-90.0, le=90.0)]
    z: Annotated[float, Field(ge=0.0, le=5.0)] = 0.2


@dataclass(frozen=True, kw_only=True)
class GalaxyDistributionData:
    """Galaxy distribution parameters.

    The galaxy distribution is defined by the minimum and maximum values of right
    ascension and declination, and the galaxy density. The galaxy density is given in
    deg^-2.
    """

    ra_min: float
    ra_max: float
    dec_min: float
    dec_max: float
    density: float = 18 * 60 * 60  # 18 arcmin^-2 in deg^-2


class ClusterModel(BaseModel):
    """Cluster model parameters."""

    model_config = ConfigDict(extra="forbid", arbitrary_types_allowed=True)

    mass_def: Annotated[MassDef, Field()] = MassDef.CRITICAL
    delta: Annotated[float, Field(gt=0.0)] = 200.0
    profile_type: Annotated[HaloProfileType, Field()] = HaloProfileType.NFW
    position: Annotated[HaloPositionData, Field()] = HaloPositionData(
        ra=12.34, dec=-55.123, z=0.2
    )
    cluster_c: Annotated[float, Field(ge=0.1, le=30.0)] = 4.0
    r_min: Annotated[float, Field(gt=0.0)] = 0.3
    r_max: Annotated[float, Field(gt=0.0)] = 3.0
    cluster_mass: Annotated[float, Field(ge=1.0e10, le=1.0e17)] = 1.0e14
    dist: Annotated[Nc.Distance, Field()] = Nc.Distance.new(5.0)

    _halo_mass_summary: Nc.HaloCMParam = PrivateAttr()
    _density_profile: Nc.HaloDensityProfile = PrivateAttr()
    _surface_mass_density: Nc.WLSurfaceMassDensity = PrivateAttr()
    _halo_position: Nc.HaloPosition = PrivateAttr()

    def model_post_init(self, _, /):
        """Initialize the cluster model."""
        self._halo_mass_summary = Nc.HaloCMParam.new(self.mass_def.genum, self.delta)
        match self.profile_type:
            case HaloProfileType.NFW:
                self._density_profile = Nc.HaloDensityProfileNFW.new(
                    self._halo_mass_summary
                )
            case HaloProfileType.EINASTO:
                self._density_profile = Nc.HaloDensityProfileEinasto.new(
                    self._halo_mass_summary
                )
            case HaloProfileType.HERNQUIST:
                self._density_profile = Nc.HaloDensityProfileHernquist.new(
                    self._halo_mass_summary
                )
            case _:  # pragma: no cover
                raise ValueError(f"Invalid halo profile type: {self.profile_type}")
        self._surface_mass_density = Nc.WLSurfaceMassDensity.new(self.dist)
        self._halo_position = Nc.HaloPosition.new(self.dist)
        self._halo_position["ra"] = self.position.ra
        self._halo_position["dec"] = self.position.dec
        self._halo_position["z"] = self.position.z
        self._halo_mass_summary["cDelta"] = self.cluster_c
        self._halo_mass_summary["log10MDelta"] = np.log10(self.cluster_mass)

    @property
    def position_data(self) -> HaloPositionData:
        """Return the cluster position."""
        return HaloPositionData(
            ra=self._halo_position["ra"],
            dec=self._halo_position["dec"],
            z=self._halo_position["z"],
        )

    @property
    def mass(self) -> float:
        """Return the cluster mass."""
        return 10.0 ** self._halo_mass_summary["log10MDelta"]

    @property
    def concentration(self) -> float:
        """Return the cluster concentration."""
        return self._halo_mass_summary["cDelta"]

    @property
    def density_profile(self) -> Nc.HaloDensityProfile:
        """Return the density profile."""
        return self._density_profile

    @property
    def surface_mass_density(self) -> Nc.WLSurfaceMassDensity:
        """Return the surface mass density."""
        return self._surface_mass_density

    @property
    def halo_position(self) -> Nc.HaloPosition:
        """Return the halo position."""
        return self._halo_position

    @property
    def halo_mass_summary(self) -> Nc.HaloCMParam:
        """Return the halo mass summary."""
        return self._halo_mass_summary

    def prepare(self, cosmo: Nc.HICosmo) -> None:
        """Prepare the cluster model."""
        self._surface_mass_density.prepare(cosmo)
        self._halo_position.prepare(cosmo)


# Defaults shared by every call that omits the argument; all four are frozen.
DEFAULT_Z_GEN = GalaxyZGenComposed()
DEFAULT_SHAPE_GEN = GalaxyShapeFactorGenVarAdd()
DEFAULT_SHAPE_DIST_GEN = GalaxyShapeDistGenGauss()
DEFAULT_INTEG_OPTIONS = IntegMethodOptions()


class GalaxyDistributionModel:
    """Galaxy distribution model parameters."""

    def __init__(
        self,
        galaxies: GalaxyDistributionData,
        z_gen: GalaxyZGenTypes = DEFAULT_Z_GEN,
        shape_gen: GalaxyShapeFactorGenTypes = DEFAULT_SHAPE_GEN,
        shape_dist_gen: GalaxyShapeDistGenTypes = DEFAULT_SHAPE_DIST_GEN,
    ) -> None:
        """Initialize the galaxy distribution model."""
        check_shape_dist_compat(shape_gen, shape_dist_gen)

        self.position_factor = Nc.GalaxyPositionFactorFlat.new(
            galaxies.ra_min, galaxies.ra_max, galaxies.dec_min, galaxies.dec_max
        )
        alpha_max = np.deg2rad(galaxies.ra_max)
        alpha_min = np.deg2rad(galaxies.ra_min)
        delta_max = np.deg2rad(galaxies.dec_max)
        delta_min = np.deg2rad(galaxies.dec_min)

        self.sky_area = (
            (alpha_max - alpha_min) * (np.sin(delta_max) - np.sin(delta_min))
        ) * (180.0 / np.pi) ** 2
        self.n_galaxies = int(galaxies.density * self.sky_area)
        self.z_gen = z_gen
        self.shape_gen = shape_gen
        self.shape_dist_gen = shape_dist_gen

    def generate_data(
        self,
        cosmo: Nc.HICosmo,
        cluster: ClusterModel,
        rng: Ncm.RNG,
        integ_options: IntegMethodOptions = DEFAULT_INTEG_OPTIONS,
    ) -> tuple[Nc.DataClusterWLFactor, Ncm.MSet]:
        """Generate the galaxy data.

        ``resample()`` retries each row's position draw until it lands in
        [r_min, r_max], so every requested row is kept -- ``self.n_galaxies``
        is the exact final count, not an upper bound.
        """
        cluster.prepare(cosmo)
        redshift_factor = self.z_gen.get_redshift_factor()
        shape_factor = self.shape_gen.get_shape_factor()

        mset = Ncm.MSet.new_array(
            [
                cosmo,
                cluster.density_profile,
                cluster.surface_mass_density,
                cluster.halo_position,
            ]
        )
        self.z_gen.register_models(mset)
        self.shape_dist_gen.register_models(mset)
        mset.prepare_fparam_map()

        cluster.halo_position.prepare_if_needed(cosmo)

        cols = Nc.DataClusterWLFactor.new(
            self.position_factor, redshift_factor, shape_factor
        ).required_columns(mset)

        obs = Nc.GalaxyWLObs.new(
            self.shape_gen.ellip_conv.genum,
            self.shape_gen.ellip_coord.genum,
            self.n_galaxies,
            cols,
            [Ncm.CatalogColType.DOUBLE] * len(cols),
        )
        for i in range(self.n_galaxies):
            for c in cols:
                obs.set(c, i, 0.0)
            self.z_gen.write_calib(obs, i)
            self.shape_gen.write_calib(obs, i, rng)
            self.shape_dist_gen.write_calib(obs, i, rng)

        cluster_data = Nc.DataClusterWLFactor.new(
            self.position_factor, redshift_factor, shape_factor
        )
        cluster_data.set_cut(cluster.r_min, cluster.r_max)
        integ_options.apply(cluster_data)
        cluster_data.set_obs(obs)
        cluster_data.resample(mset, rng)

        return cluster_data, mset


def create_cosmo() -> Nc.HICosmo:
    """Create a cosmology for the cluster model."""
    prim = Nc.HIPrimPowerLaw.new()
    prim["ln10e10ASA"] = 3.02745
    prim["n_SA"] = 0.9660

    reion = Nc.HIReionCamb.new()

    cosmo = Nc.HICosmoDEXcdm(prim=prim, reion=reion)

    cosmo.params_set_default_ftype()
    cosmo.omega_x2omega_k()
    cosmo["H0"] = 67.81
    cosmo["Omegab"] = 0.0486
    cosmo["Omegac"] = 0.2612
    cosmo["w"] = -1.0
    cosmo["Omegak"] = 0.00

    cosmo.param_set_desc("H0", {"fit": False})
    cosmo.param_set_desc("Omegac", {"fit": False})
    cosmo.param_set_desc("Omegab", {"fit": False})
    cosmo.param_set_desc("w", {"fit": False})
    cosmo.param_set_desc("Omegak", {"fit": False})
    prim.param_set_desc("ln10e10ASA", {"fit": False})
    prim.param_set_desc("n_SA", {"fit": False})
    reion.param_set_desc("z_re", {"fit": False})

    return cosmo


def generate_lsst_cluster_wl(
    *,
    cluster_ra: float,
    cluster_dec: float,
    cluster_z: float,
    cluster_mass: float,
    cluster_mass_min: float,
    cluster_mass_max: float,
    cluster_c: float,
    r_min: float,
    r_max: float,
    ra_min: float,
    ra_max: float,
    dec_min: float,
    dec_max: float,
    profile_type: HaloProfileType = HaloProfileType.NFW,
    z_gen: GalaxyZGenTypes,
    shape_gen: GalaxyShapeFactorGenTypes,
    shape_dist_gen: GalaxyShapeDistGenTypes,
    density: float,
    seed: None | int,
    integ_options: IntegMethodOptions,
    summary: bool,
    binned_gen: BinnedGenTypes | None = None,
) -> Ncm.ObjDictStr:
    """Generate a cluster weak lensing experiment.

    This function generates a cluster with galaxies following the LSST SRD redshift
    distribution. With ``binned_gen`` the likelihood is the binned one built from the
    generated galaxies (``BinnedGenBase.build_data``) instead of the per-galaxy one.
    """
    if (
        (cluster_ra < ra_min)
        or (cluster_ra > ra_max)
        or (cluster_dec < dec_min)
        or (cluster_dec > dec_max)
    ):
        raise ValueError(f"Cluster position out of bounds: {cluster_ra} {cluster_dec}")

    halo_position = HaloPositionData(ra=cluster_ra, dec=cluster_dec, z=cluster_z)
    cluster = ClusterModel(
        position=halo_position,
        cluster_mass=cluster_mass,
        cluster_c=cluster_c,
        r_min=r_min,
        r_max=r_max,
        profile_type=profile_type,
    )
    galaxy_distribution = GalaxyDistributionData(
        ra_min=ra_min,
        ra_max=ra_max,
        dec_min=dec_min,
        dec_max=dec_max,
        density=density * 60 * 60,
    )
    galaxy_model = GalaxyDistributionModel(
        galaxies=galaxy_distribution,
        z_gen=z_gen,
        shape_gen=shape_gen,
        shape_dist_gen=shape_dist_gen,
    )
    if seed is not None:
        rng = Ncm.RNG.seeded_new("mt19937", seed)
    else:
        rng = Ncm.RNG.new("mt19937")
        rng.set_random_seed(True)

    cluster.halo_position.param_set_desc(
        "ra", {"lower-bound": ra_min, "upper-bound": ra_max}
    )
    cluster.halo_position.param_set_desc(
        "dec", {"lower-bound": dec_min, "upper-bound": dec_max}
    )
    cluster.halo_mass_summary.param_set_desc(
        "log10MDelta",
        {
            "lower-bound": float(np.log10(cluster_mass_min)),
            "upper-bound": float(np.log10(cluster_mass_max)),
        },
    )

    cluster_data, mset = galaxy_model.generate_data(
        create_cosmo(), cluster, rng, integ_options=integ_options
    )

    binned_data = None
    if binned_gen is not None:
        binned_data = binned_gen.build_data(
            mset,
            cluster_data.peek_obs(),
            cluster.r_min,
            cluster.r_max,
            redshift_factor=z_gen.get_redshift_factor(),
        )

    dset = Ncm.Dataset.new_array(
        [binned_data if binned_data is not None else cluster_data]
    )
    likelihood = Ncm.Likelihood.new(dset)

    # Save experiment
    experiment = Ncm.ObjDictStr()

    experiment.set("likelihood", likelihood)
    experiment.set("model-set", mset)

    if summary:
        # Here we use typer and rich to print the summary
        # We print the Halo parameters
        # Then the Galaxy parameters
        # The number of galaxies
        console = Console()

        table = Table(title="Cluster Parameters")
        table.add_column("Parameter")
        table.add_column("Value")
        table.add_row("RA", f"{halo_position.ra}")
        table.add_row("DEC", f"{halo_position.dec}")
        table.add_row("z", f"{halo_position.z}")
        table.add_row("Mass Profile", f"{cluster.profile_type}")
        table.add_row("Mass Definition", f"{cluster.mass_def}")
        table.add_row("Mass Delta", f"{cluster.delta}")
        table.add_row("Mass", f"{cluster.mass:.2e}")
        table.add_row("Concentration", f"{cluster.concentration}")
        table.add_row("Minimum Radius", f"{cluster.r_min}")
        table.add_row("Maximum Radius", f"{cluster.r_max}")
        console.print(table)

        table = Table(title="Galaxy Sample Parameters")
        table.add_column("Parameter")
        table.add_column("Value")
        table.add_row("RA min", f"{galaxy_distribution.ra_min}")
        table.add_row("RA max", f"{galaxy_distribution.ra_max}")
        table.add_row("DEC min", f"{galaxy_distribution.dec_min}")
        table.add_row("DEC max", f"{galaxy_distribution.dec_max}")
        table.add_row("Density", f"{galaxy_distribution.density}")
        table.add_row("Redshift Generator", repr(z_gen))
        table.add_row("Shape Generator", repr(shape_gen))

        console.print(table)

        console.print(f"Number of galaxies: {galaxy_model.n_galaxies}")

        if binned_data is not None:
            console.print(binned_summary_table(binned_data))

    return experiment


class ResampleFlagChoice(StrEnum):
    """Which per-galaxy inputs ``ncm_data_resample()`` regenerates.

    The shape is redrawn in every case. For :func:`load_cluster_wl`'s
    real-catalog experiments, ``REDSHIFT`` draws the true redshift of each
    galaxy from its own P(z) (``NcGalaxyRedshiftFactorSpline``), and
    ``POSITION`` draws ra, dec from the sky footprint, the bounding box of the
    catalog (``NcGalaxyPositionFactorFlat``), within the radial cut. Without
    ``REDSHIFT`` the shear is computed at the catalog ``z`` column, a point
    estimate that the likelihood, which integrates over P(z), never reads; a
    mock consistent with the likelihood needs ``REDSHIFT | SHAPE``. ``ALL`` is
    the default.
    """

    POSITION = "position"
    REDSHIFT = "redshift"
    SHAPE = "shape"
    ALL = "all"

    @property
    def genum(self) -> Nc.DataClusterWLResampleFlag:
        """Return the corresponding NcDataClusterWLResampleFlag bit(s)."""
        return {
            ResampleFlagChoice.POSITION: Nc.DataClusterWLResampleFlag.POSITION,
            ResampleFlagChoice.REDSHIFT: Nc.DataClusterWLResampleFlag.REDSHIFT,
            ResampleFlagChoice.SHAPE: Nc.DataClusterWLResampleFlag.SHAPE,
            ResampleFlagChoice.ALL: Nc.DataClusterWLResampleFlag.ALL,
        }[self]


def resolve_resample_flag(
    choices: Sequence[ResampleFlagChoice],
) -> Nc.DataClusterWLResampleFlag:
    """OR a list of ResampleFlagChoice into a single NcDataClusterWLResampleFlag."""
    flag = 0
    for choice in choices:
        flag |= choice.genum
    return Nc.DataClusterWLResampleFlag(flag)


def _resolve_cluster_value(
    obs: Nc.GalaxyWLObs, key: str, override: float | None, human_name: str
) -> float:
    """Resolve a cluster property from an explicit override or catalog metadata.

    Raises:
        ValueError: Neither @override nor matching catalog metadata (see
            ncm_catalog_peek_meta()) is available.
    """
    if override is not None:
        return override

    meta = obs.peek_meta()

    if meta is not None:
        ok, val = meta.get_double(key)
        if ok:
            return val

    raise ValueError(
        f"{human_name} was not given and the catalog carries no '{key}' "
        "metadata; pass it explicitly."
    )


def load_cluster_wl(
    *,
    obs: Nc.GalaxyWLObs,
    cluster_ra: float | None = None,
    cluster_dec: float | None = None,
    cluster_z: float | None = None,
    cluster_mass: float,
    cluster_mass_min: float,
    cluster_mass_max: float,
    cluster_c: float | None = None,
    r_min: float,
    r_max: float,
    profile_type: HaloProfileType = HaloProfileType.NFW,
    shape_gen: GalaxyShapeFactorGenTypes,
    shape_dist_gen: GalaxyShapeDistGenTypes,
    integ_options: IntegMethodOptions,
    summary: bool,
    resample_flag: Nc.DataClusterWLResampleFlag = Nc.DataClusterWLResampleFlag.ALL,
    binned_gen: BinnedGenTypes | None = None,
    row_selector: RowSelector | None = None,
) -> Ncm.ObjDictStr:
    """Build a cluster weak lensing experiment from a real NcGalaxyWLObs catalog.

    Pairs the observed galaxies -- including their per-galaxy photometric
    redshift ``NcmSpline`` -- with a ``NcGalaxyRedshiftFactorSpline`` and the
    chosen ``shape_gen`` scheme, around a cluster at (cluster_ra, cluster_dec,
    cluster_z, cluster_c). The sky footprint for the position factor is the
    bounding box of the observed galaxies' RA/Dec.

    cluster_ra/cluster_dec/cluster_z/cluster_c fall back to the catalog's own
    metadata (see ncm_catalog_peek_meta(), keys ``cluster_ra``/``cluster_dec``/
    ``cluster_z``/``cluster_c``) when not given -- the galaxy catalog itself
    only describes the observed background galaxies, not the lensing cluster.

    ``resample_flag`` is written onto the resulting ``NcDataClusterWLFactor``
    as-is (default ``ALL``); see ``ResampleFlagChoice`` for what each flag
    redraws.

    With ``binned_gen`` the likelihood is the binned one built from the catalog's
    galaxies (``BinnedGenBase.build_data``), from the p(z) of the catalog, instead of
    the per-galaxy one; ``resample_flag`` and ``integ_options`` then do not apply, and
    ``row_selector`` restricts the galaxies of the profile.

    ``row_selector``, when given, is evaluated at the cluster and cosmology of the
    experiment and sets the mask of the ``NcDataClusterWLFactor`` (see
    ``numcosmo_py.experiments.wl_row_selection``).
    """
    if not (obs.has_column("ra") and obs.has_column("dec")):
        raise ValueError("obs must have 'ra' and 'dec' columns")

    obs_ellip_conv = obs.get_ellip_conv()
    obs_coord = obs.get_coord()

    # The binned likelihood reads the convention of the catalog itself and never
    # evaluates the shape factor, so only the per-galaxy likelihood needs them to agree.
    if (binned_gen is None) and (
        (shape_gen.ellip_conv.genum != obs_ellip_conv)
        or (shape_gen.ellip_coord.genum != obs_coord)
    ):
        raise ValueError(
            "shape_dist ellip_conv/ellip_coord must match the catalog's own "
            f"convention: ellip_conv={obs_ellip_conv.value_nick}, "
            f"ellip_coord={obs_coord.value_nick}."
        )

    check_shape_dist_compat(shape_gen, shape_dist_gen)

    cluster_ra = _resolve_cluster_value(
        obs, CATALOG_META_CLUSTER_RA, cluster_ra, "cluster_ra"
    )
    cluster_dec = _resolve_cluster_value(
        obs, CATALOG_META_CLUSTER_DEC, cluster_dec, "cluster_dec"
    )
    cluster_z = _resolve_cluster_value(
        obs, CATALOG_META_CLUSTER_Z, cluster_z, "cluster_z"
    )
    cluster_c = _resolve_cluster_value(
        obs, CATALOG_META_CLUSTER_C, cluster_c, "cluster_c"
    )

    ra_raw = catalog_column(obs, "ra")
    dec = catalog_column(obs, "dec")
    # NcHaloPosition's "ra" parameter (and HaloPositionData) are defined over
    # the signed [-180, 180] convention, not the standard [0, 360) RA used by
    # real survey catalogs -- wrap the cluster and a *separate* copy of the
    # galaxies into it, used only for HaloPosition's own fit bounds below.
    # The footprint (position_factor, further down) is built from ra_raw
    # instead: it must match obs's own stored "ra" column bit-for-bit, since
    # that is what NcGalaxyPositionFactorFlat reads back at evaluation time
    # -- reusing the wrapped copy there previously let floating-point
    # round-trip noise from the wrap (up to ~1 ULP, even where no galaxy
    # actually crosses the branch cut) push the extremal-RA galaxies just
    # outside their own defining bounds, silently zeroing their position
    # likelihood.
    ra = ((ra_raw + 180.0) % 360.0) - 180.0
    cluster_ra = ((cluster_ra + 180.0) % 360.0) - 180.0

    gal_ra_min = float(ra.min())
    gal_ra_max = float(ra.max())
    gal_dec_min = float(dec.min())
    gal_dec_max = float(dec.max())

    # cluster_ra/dec is an external estimate; reject it up front if outside
    # the galaxy window (fit bounds = that window), reporting both axes
    # together.
    ra_bad = not (gal_ra_min <= cluster_ra <= gal_ra_max)
    dec_bad = not (gal_dec_min <= cluster_dec <= gal_dec_max)

    if ra_bad or dec_bad:
        raise ValueError(
            f"Cluster position ({cluster_ra}, {cluster_dec}) outside the "
            f"catalog's RA/DEC window ([{gal_ra_min}, {gal_ra_max}], "
            f"[{gal_dec_min}, {gal_dec_max}])"
        )

    halo_position_data = HaloPositionData(ra=cluster_ra, dec=cluster_dec, z=cluster_z)
    cluster = ClusterModel(
        position=halo_position_data,
        cluster_mass=cluster_mass,
        cluster_c=cluster_c,
        r_min=r_min,
        r_max=r_max,
        profile_type=profile_type,
    )
    cosmo = create_cosmo()
    cluster.prepare(cosmo)

    cluster.halo_position.param_set_desc(
        "ra", {"lower-bound": gal_ra_min, "upper-bound": gal_ra_max}
    )
    cluster.halo_position.param_set_desc(
        "dec", {"lower-bound": gal_dec_min, "upper-bound": gal_dec_max}
    )
    cluster.halo_mass_summary.param_set_desc(
        "log10MDelta",
        {
            "lower-bound": float(np.log10(cluster_mass_min)),
            "upper-bound": float(np.log10(cluster_mass_max)),
        },
    )

    mset = Ncm.MSet.new_array(
        [
            cosmo,
            cluster.density_profile,
            cluster.surface_mass_density,
            cluster.halo_position,
        ]
    )
    shape_dist_gen.register_models(mset)
    mset.prepare_fparam_map()

    cluster.halo_position.prepare_if_needed(cosmo)

    position_factor = Nc.GalaxyPositionFactorFlat.new(
        float(ra_raw.min()) - FOOTPRINT_PAD_DEG,
        float(ra_raw.max()) + FOOTPRINT_PAD_DEG,
        float(dec.min()) - FOOTPRINT_PAD_DEG,
        float(dec.max()) + FOOTPRINT_PAD_DEG,
    )
    redshift_factor = Nc.GalaxyRedshiftFactorSpline.new()
    shape_factor = shape_gen.get_shape_factor()

    cluster_data = Nc.DataClusterWLFactor.new(
        position_factor, redshift_factor, shape_factor
    )
    cluster_data.set_cut(cluster.r_min, cluster.r_max)
    integ_options.apply(cluster_data)
    cluster_data.set_obs(obs)
    cluster_data.set_resample_flag(resample_flag)

    # The selection is evaluated here, at the cluster and cosmology of the experiment.
    mask = None
    if row_selector is not None:
        ctx = RowSelectionContext(
            obs=obs, cosmo=cosmo, halo_position=cluster.halo_position
        )
        mask = row_selection_mask(row_selector, ctx)
        cluster_data.set_mask(mask)

    binned_data = None
    if binned_gen is not None:
        binned_data = binned_gen.build_data(
            mset, obs, cluster.r_min, cluster.r_max, mask=mask
        )

    dset = Ncm.Dataset.new_array(
        [binned_data if binned_data is not None else cluster_data]
    )
    likelihood = Ncm.Likelihood.new(dset)

    experiment = Ncm.ObjDictStr()
    experiment.set("likelihood", likelihood)
    experiment.set("model-set", mset)

    if summary:
        console = Console()

        table = Table(title="Cluster Parameters")
        table.add_column("Parameter")
        table.add_column("Value")
        table.add_row("RA", f"{halo_position_data.ra}")
        table.add_row("DEC", f"{halo_position_data.dec}")
        table.add_row("z", f"{halo_position_data.z}")
        table.add_row("Mass Profile", f"{cluster.profile_type}")
        table.add_row("Mass Definition", f"{cluster.mass_def}")
        table.add_row("Mass Delta", f"{cluster.delta}")
        table.add_row("Mass", f"{cluster.mass:.2e}")
        table.add_row("Concentration", f"{cluster.concentration}")
        table.add_row("Minimum Radius", f"{cluster.r_min}")
        table.add_row("Maximum Radius", f"{cluster.r_max}")
        console.print(table)

        table = Table(title="Galaxy Sample")
        table.add_column("Parameter")
        table.add_column("Value")
        table.add_row("Number of galaxies", f"{obs.len()}")
        mask = cluster_data.get_mask()
        if mask:
            table.add_row("Galaxies used (row selection)", f"{sum(mask)}")
        table.add_row("RA range", f"[{ra.min():.4f}, {ra.max():.4f}]")
        table.add_row("DEC range", f"[{dec.min():.4f}, {dec.max():.4f}]")
        table.add_row("Shape Generator", repr(shape_gen))
        console.print(table)

        if binned_data is not None:
            console.print(binned_summary_table(binned_data))

    return experiment
