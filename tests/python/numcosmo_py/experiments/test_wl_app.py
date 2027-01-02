#
# test_py_cluster_wl_app.py
#
# Fri Jun 13 14:02:22 2025
# Copyright  2025  Caio Lima de Oliveira
# <caiolimadeoliveira@pm.me>
#
# test_py_cluster_wl_app.py
# Copyright (C) 2025 Caio Lima de Oliveira <caiolimadeoliveira@pm.me>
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

"""Test NumCosmo app's Cluster WL module.

Targets the ``NcGalaxy*Factor``/``NcDataClusterWLFactor`` pipeline.
"""

import errno
import os
from typing import cast
from filecmp import cmp
from pathlib import Path
import pytest
from typer.testing import CliRunner

pytest.importorskip("astropy")
pytest.importorskip("getdist")
# flake8: noqa: E402

import numpy as np
from numpy import sin, cos, pi, log10, deg2rad
from numpy.random import uniform, choice

from numcosmo_py import (
    Ncm,
    Nc,
)
from numcosmo_py.app import app
from numcosmo_py.app.testing import plain_output
from numcosmo_py.experiments.cluster_wl import (
    GalaxyZGen,
    ShapeFactorGen,
    GalaxyShapeDistGen,
    HaloProfileType,
    ClusterModel,
    HaloPositionData,
    GalaxyShapeDistGenBeta,
    ShapeInterpRangeGen,
)
from numcosmo_py.app.wl_catalog import shape_interp_tables_path

pytestmark = pytest.mark.app

runner = CliRunner()

Ncm.cfg_init()

# Columns written by NcDataClusterWLFactor.resample(): NOT the legacy
# sigma_0/sigma_z spelling -- just sigma0 (a fixed per-galaxy calibration
# input), no separately-stored sigma_z (it's sigma0*(1+z) internally).
_VARIANTS = ["y1-source", "y1-lens", "y10-source", "y10-lens"]


@pytest.fixture(name="experiment_file")
def fixture_experiment_file(tmp_path: Path) -> Path:
    """Fixture for the experiment file."""
    tmp_file = tmp_path / "experiment.yaml"
    return tmp_file


@pytest.fixture(name="experiment_file_copy")
def fixture_experiment_file_copy(tmp_path: Path) -> Path:
    """Fixture for the experiment file copy."""
    tmp_file = tmp_path / "experiment_copy.yaml"
    return tmp_file


def _build_real_wl_obs(
    tmp_path: Path, filename: str, with_meta: bool, n: int = 20
) -> Path:
    """A small synthetic NcGalaxyWLObs, standing in for a real catalog.

    Mirrors the column schema (and per-galaxy pz spline) of the curated
    Subaru HSC-SSP PDR1 catalogs shipped in the NumCosmo data file release,
    without requiring network access in tests. If with_meta, also carries the
    cluster_ra/cluster_dec/cluster_z/cluster_c catalog metadata those real
    catalogs are expected to ship with.
    """
    rng = np.random.default_rng(20260720)
    cols = [
        "epsilon_int_1",
        "epsilon_int_2",
        "epsilon_obs_1",
        "epsilon_obs_2",
        "std_noise",
        "c1",
        "c2",
        "m",
        "ra",
        "dec",
        "z",
    ]
    obs = Nc.GalaxyWLObs.new(
        Nc.GalaxyWLObsEllipConv.TRACE,
        Nc.WLEllipticityFrame.CELESTIAL,
        n,
        cols,
        [Ncm.CatalogColType.DOUBLE] * len(cols),
    )
    ra = rng.uniform(-0.05, 0.05, n)
    dec = rng.uniform(-0.05, 0.05, n)
    z = rng.uniform(0.5, 1.5, n)
    epsilon_obs_1 = rng.normal(0.0, 0.2, n)
    epsilon_obs_2 = rng.normal(0.0, 0.2, n)
    std_noise = rng.uniform(0.1, 0.2, n)

    for i in range(n):
        obs.set("epsilon_int_1", i, 0.0)
        obs.set("epsilon_int_2", i, 0.0)
        obs.set("epsilon_obs_1", i, float(epsilon_obs_1[i]))
        obs.set("epsilon_obs_2", i, float(epsilon_obs_2[i]))
        obs.set("std_noise", i, float(std_noise[i]))
        obs.set("c1", i, 0.0)
        obs.set("c2", i, 0.0)
        obs.set("m", i, 0.0)
        obs.set("ra", i, float(ra[i]))
        obs.set("dec", i, float(dec[i]))
        obs.set("z", i, float(z[i]))

        zs = np.linspace(max(z[i] - 0.3, 0.01), z[i] + 0.3, 16)
        pz_vals = np.exp(-0.5 * ((zs - z[i]) / 0.05) ** 2)
        obs.set_pz(
            i,
            Nc.GalaxyPzBSplineSqrt.new_from_table(
                Ncm.Vector.new_array(zs.tolist()),
                Ncm.Vector.new_array(pz_vals.tolist()),
            ),
        )

    if with_meta:
        meta = Ncm.VarDict.new()
        meta.set_double("cluster_ra", 0.0)
        meta.set_double("cluster_dec", 0.0)
        meta.set_double("cluster_z", 0.8)
        meta.set_double("cluster_c", 4.0)
        obs.set_meta(meta)

    obs_file = tmp_path / filename
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    ser.to_binfile(obs, obs_file.absolute().as_posix())

    return obs_file


@pytest.fixture(name="real_wl_obs_file")
def fixture_real_wl_obs_file(tmp_path: Path) -> Path:
    """A synthetic NcGalaxyWLObs with no catalog metadata."""
    return _build_real_wl_obs(tmp_path, "real_wl_obs.gvar", with_meta=False)


@pytest.fixture(name="real_wl_obs_file_with_meta")
def fixture_real_wl_obs_file_with_meta(tmp_path: Path) -> Path:
    """A synthetic NcGalaxyWLObs carrying cluster_ra/dec/z/c metadata."""
    return _build_real_wl_obs(tmp_path, "real_wl_obs_with_meta.gvar", with_meta=True)


@pytest.fixture(name="redshift_dist", params=[e.value for e in GalaxyZGen])
def fixture_redshift_dist(request) -> tuple[str, dict]:
    """Fixture for the redshift distribution."""
    config = {
        "variant": choice(_VARIANTS),
        "zp_min": uniform(0.1, 0.5),
        "zp_max": uniform(0.6, 10.0),
        "sigma0": uniform(0.01, 0.1),
    }
    return request.param, config


@pytest.fixture(
    name="redshift_dist_bad", params=[e.value for e in GalaxyZGen] + ["bogus"]
)
def fixture_redshift_dist_bad(request) -> tuple[str, list[dict]]:
    """Fixture for the redshift distribution bad configuration."""
    config: list[dict] = [
        {"zp_min": 0.5, "zp_max": 0.2, "sigma0": 0.01},
        {"zp_min": "a"},
        {"zp_max": "b"},
        {"sigma0": "c"},
        {"a": None},
        {"zp_min": -0.1},
        {"zp_max": -0.01},
        {"sigma0": -0.01},
        {"variant": "bogus"},
    ]
    return request.param, config


@pytest.fixture(name="shape_factor", params=[s.value for s in ShapeFactorGen])
def fixture_shape_factor(request) -> tuple[str, dict]:
    """Fixture for the galaxy shape-marginalization factor, sweeping the scheme."""
    config = {
        "ellip_conv": choice(["trace", "trace-det"]),
        "ellip_coord": choice(["celestial", "cartesian"]),
        "std_noise": uniform(0.01, 0.1),
        "std_sigma": uniform(0.01, 0.1),
        "c1_sigma": uniform(0.01, 0.1),
        "c2_sigma": uniform(0.01, 0.1),
        "m_sigma": uniform(0.01, 0.1),
    }
    return request.param, config


@pytest.fixture(name="shape_dist")
def fixture_shape_dist(shape_factor) -> tuple[str, dict]:
    """Fixture for the galaxy shape distribution of the scheme of ``shape_factor``.

    The scheme wtg takes the shear scatter; every other scheme is compatible
    with a Gaussian population (see check_shape_dist_compat()).
    """
    if shape_factor[0] == ShapeFactorGen.WTG.value:
        config = {"sigma": uniform(0.2, 0.4), "gamma": uniform(0.0, 0.05)}
        return GalaxyShapeDistGen.SHEAR_SCATTER.value, config
    config = {"sigma": uniform(0.2, 0.4)}
    return GalaxyShapeDistGen.GAUSS.value, config


@pytest.fixture(name="shape_factor_bad", params=[s.value for s in ShapeFactorGen])
def fixture_shape_factor_bad(request) -> tuple[str, list[dict]]:
    """Fixture for the galaxy shape-marginalization factor bad configuration."""
    config: list[dict] = [
        {"ellip_conv": "a"},
        {"ellip_coord": "b"},
        {"std_noise": "d"},
        {"std_sigma": "e"},
        {"c1_sigma": "f"},
        {"c2_sigma": "g"},
        {"m_sigma": "h"},
        {"a": None},
        {"std_noise": -0.01},
        {"std_sigma": -0.01},
        {"c1_sigma": -0.01},
        {"c2_sigma": -0.01},
        {"m_sigma": -0.01},
    ]
    return request.param, config


@pytest.fixture(
    name="halo_profile",
    params=[e.value for e in HaloProfileType],
)
def fixture_halo_profile(request) -> str:
    """Fixture for the halo profile configuration."""
    return request.param


@pytest.fixture(
    name="halo_profile_bad",
    params=[
        "--profile-type=bogus",
        "--profile-type=0",
    ],
)
def fixture_halo_profile_bad(request) -> str:
    """Fixture for the halo profile bad configuration."""
    return request.param


@pytest.fixture(
    name="halo_mass_summary", params=zip(uniform(1e13, 1e16, 3), uniform(1.0, 10.0, 3))
)
def fixture_halo_mass_summary(request) -> tuple[float, float]:
    """Fixture for the halo mass summary."""
    return request.param


@pytest.fixture(
    name="halo_mass_summary_bad",
    params=[
        "--cluster-mass=bogus",
        "--cluster-c=bogus",
        "--cluster-mass=0",
        "--cluster-mass=1e8",
        "--cluster-mass=1e20",
        "--cluster-mass=-5",
        "--cluster-c=0",
        "--cluster-c=-5",
        "--cluster-c=100",
    ],
)
def fixture_halo_mass_summary_bad(request) -> str:
    """Fixture for the halo mass summary bad configuration."""
    return request.param


@pytest.fixture(
    name="halo_position",
    params=zip(uniform(-180, 180, 3), uniform(-89, 89, 3), uniform(0.1, 1.0, 3)),
)
def fixture_halo_position(request) -> tuple[float, float, float]:
    """Fixture for the halo position.

    The declination is drawn in [-89, 89] so that the test's limits dec +- 0.2
    stay in [-90, 90] and its RA span 0.4 / cos(dec) stays below 23 degrees.
    """
    return request.param


@pytest.fixture(
    name="halo_position_bad",
    params=[
        ["--cluster-ra=bogus"],
        ["--cluster-dec=bogus"],
        ["--cluster-z=bogus"],
        ["--cluster-ra=192"],
        ["--cluster-dec=92"],
        ["--cluster-ra=-358"],
        ["--cluster-dec=-100"],
        ["--cluster-ra=10", "--ra-min=11", "--ra-max=12"],
        ["--cluster-ra=10", "--ra-min=9", "--ra-max=8"],
        ["--cluster-dec=10", "--dec-min=11", "--dec-max=12"],
        ["--cluster-dec=10", "--dec-min=9", "--dec-max=8"],
        ["--cluster-z=-0.1"],
        ["--cluster-z=5.1"],
        ["--ra-min=bogus"],
        ["--ra-max=bogus"],
        ["--dec-min=bogus"],
        ["--dec-max=bogus"],
    ],
)
def fixture_halo_position_bad(request) -> list[str]:
    """Fixture for the halo position bad configuration."""
    return request.param


@pytest.fixture(name="radius", params=zip(uniform(0.1, 1.0, 3), uniform(1.0, 10.0, 3)))
def fixture_radius(request) -> tuple[float, float]:
    """Fixture for the radius."""
    return request.param


@pytest.fixture(
    name="radius_bad",
    params=[
        "--r-min=bogus",
        "--r-max=bogus",
        "--r-min=0",
        "--r-max=0",
        "--r-min=-0.1",
        "--r-max=-0.1",
    ],
)
def fixture_radius_bad(request) -> list[str]:
    """Fixture for the radius bad configuration."""
    return request.param


@pytest.fixture(
    name="density_bad",
    params=[
        "bogus",
        "0",
        "-5",
    ],
)
def fixture_density_bad(request) -> str:
    """Fixture for the galaxy density bad configuration."""
    return request.param


@pytest.fixture(
    name="fit_parameters",
    params=[
        "NcHaloMassSummary:log10MDelta",
        "NcHaloMassSummary:cDelta",
        "NcHaloPosition:ra",
        "NcHaloPosition:dec",
    ],
)
def fixture_fit_parameters(request) -> str:
    """Fixture for the fit parameters."""
    return request.param


@pytest.fixture(
    name="fit_parameters_bad", params=["NcHaloMassSummary:bogus", "bougs:log10MDelta"]
)
def fixture_fit_parameters_bad(request) -> str:
    """Fixture for the fit parameters bad configuration."""
    return request.param


def test_cluster_wl_app_generate_default(experiment_file):
    """Test the default generation of the cluster WL app."""
    result = runner.invoke(app, ["generate", "cluster-wl", experiment_file.as_posix()])

    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."


def test_cluster_wl_app_summary(experiment_file):
    """Test the summary of the cluster WL app."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--summary",
        ],
    )
    assert result.exit_code == 0, result.output

    assert "Cluster Parameters" in plain_output(result.output)
    assert "Galaxy Sample Parameters" in plain_output(result.output)


def test_cluster_wl_app_generate_redshift(experiment_file, redshift_dist):
    """Test the generation of the cluster WL app with specific distributions."""
    z_dist = redshift_dist[0]
    for key, value in redshift_dist[1].items():
        z_dist += f" {key}={str(value)}"
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--z-dist={z_dist}",
            "--summary",
        ],
    )
    assert result.exit_code == 0, result.output

    assert "GalaxyZGenComposed" in plain_output(result.output)

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert (
        dataset_file.exists()
    ), f"Dataset file {dataset_file} does not exist:\n {result.output}"

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = ser.from_binfile(dataset_file.as_posix())
    cluster_data = dataset.get_data(0)
    obs = cluster_data.peek_obs()

    for i in range(obs.len()):
        assert obs.get("zp", i) >= redshift_dist[1]["zp_min"]
        assert obs.get("zp", i) <= redshift_dist[1]["zp_max"]
        assert obs.get("sigma0", i) == redshift_dist[1]["sigma0"]


def test_cluster_wl_app_generate_redshift_bad(experiment_file, redshift_dist_bad):
    """Test the generation of the cluster WL app with bad distribution configuration."""
    for bad_config in redshift_dist_bad[1]:
        z_dist = redshift_dist_bad[0]
        for key, value in bad_config.items():
            z_dist += f" {key}={str(value)}"
        result = runner.invoke(
            app,
            [
                "generate",
                "cluster-wl",
                experiment_file.as_posix(),
                f"--z-dist={z_dist}",
            ],
        )
        assert result.exit_code != 0, result.output

        dataset_file = experiment_file.with_suffix(".dataset.gvar")

        assert (
            not experiment_file.exists()
        ), f"Experiment file {experiment_file} should not exist."
        assert (
            not dataset_file.exists()
        ), f"Dataset file {dataset_file} should not exist."


def test_cluster_wl_app_generate_shape(experiment_file, shape_factor, shape_dist):
    """Test the generation of the cluster WL app with specific shape factors."""
    s_factor = shape_factor[0]
    for key, value in shape_factor[1].items():
        s_factor += f" {key}={str(value)}"
    p_dist = shape_dist[0]
    for key, value in shape_dist[1].items():
        p_dist += f" {key}={str(value)}"
    is_wtg = shape_factor[0] == ShapeFactorGen.WTG.value
    # wtg refuses the free halo center of the default --parameter-list.
    wtg_args = ["--parameter-list=NcHaloMassSummary:log10MDelta"] if is_wtg else []
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--shape-factor={s_factor}",
            f"--shape-dist={p_dist}",
            "--summary",
            "--seed=42",
        ]
        + wtg_args,
    )
    assert result.exit_code == 0, result.output

    scheme = shape_factor[0]
    assert ShapeFactorGen(scheme).model_cls.__name__ in plain_output(result.output)

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(Ncm.Dataset, ser.from_binfile(dataset_file.as_posix()))
    experiment = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    mset = cast(Ncm.MSet, experiment.get("model-set"))
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))
    obs = cluster_data.peek_obs()
    s_dist_name = "NcGalaxyShearScatter" if is_wtg else "NcGalaxyShapePop"
    s_dist_model = cast(Ncm.Model, mset.peek_by_name(s_dist_name))

    assert s_dist_model["sigma"] == shape_dist[1]["sigma"]

    m_sigma = shape_factor[1]["m_sigma"]
    for i in range(obs.len()):
        std_noise = obs.get("std_noise", i)
        c1 = obs.get("c1", i)
        c2 = obs.get("c2", i)

        assert std_noise <= 0.5
        assert abs(c1) <= 6.0 * shape_factor[1]["c1_sigma"]
        assert abs(c2) <= 6.0 * shape_factor[1]["c2_sigma"]
        # m = exp(N(0, m_sigma)), so 6 sigma is exp(-6 m_sigma)..exp(6 m_sigma).
        assert np.exp(-6.0 * m_sigma) <= obs.get("m", i) <= np.exp(6.0 * m_sigma)

        # The sheared intrinsic ellipticity has modulus at most 1; c enters
        # through the shear (background) or additively (foreground), and the
        # noise is Gaussian with this galaxy's own std_noise. wtg draws the
        # estimate from the shear scatter, with no bound on its modulus.
        if is_wtg:
            continue
        assert abs(obs.get("epsilon_obs_1", i)) <= 1.0 + abs(c1) + 6.0 * std_noise
        assert abs(obs.get("epsilon_obs_2", i)) <= 1.0 + abs(c2) + 6.0 * std_noise


def test_cluster_wl_app_generate_shape_bad(experiment_file, shape_factor_bad):
    """Test the generation of the cluster WL.

    Test the generation of the cluster WL app with bad shape factor
    configuration.
    """
    for bad_config in shape_factor_bad[1]:
        s_factor = shape_factor_bad[0]
        for key, value in bad_config.items():
            s_factor += f" {key}={str(value)}"
        result = runner.invoke(
            app,
            [
                "generate",
                "cluster-wl",
                experiment_file.as_posix(),
                f"--shape-factor={s_factor}",
            ],
        )
        assert result.exit_code != 0, result.output

        dataset_file = experiment_file.with_suffix(".dataset.gvar")

        assert (
            not experiment_file.exists()
        ), f"Experiment file {experiment_file} should not exist."
        assert (
            not dataset_file.exists()
        ), f"Dataset file {dataset_file} should not exist."


def test_cluster_wl_app_generate_shape_factor_bogus_type(experiment_file):
    """Test the generation of the cluster WL app with an unknown --shape-factor type."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--shape-factor=bogus",
        ],
    )
    assert result.exit_code != 0, result.output


@pytest.fixture(name="shape_dist_bad")
def fixture_shape_dist_bad() -> tuple[str, list[dict]]:
    """Fixture for the galaxy population distribution bad configuration."""
    config: list[dict] = [
        {"sigma": "c"},
        {"sigma": -0.1},
        {"a": None},
    ]
    return GalaxyShapeDistGen.GAUSS.value, config


def test_cluster_wl_app_generate_pop_bad(experiment_file, shape_dist_bad):
    """Test the generation of the cluster WL app with bad population configuration."""
    for bad_config in shape_dist_bad[1]:
        p_dist = shape_dist_bad[0]
        for key, value in bad_config.items():
            p_dist += f" {key}={str(value)}"
        result = runner.invoke(
            app,
            [
                "generate",
                "cluster-wl",
                experiment_file.as_posix(),
                f"--shape-dist={p_dist}",
            ],
        )
        assert result.exit_code != 0, result.output

        dataset_file = experiment_file.with_suffix(".dataset.gvar")

        assert (
            not experiment_file.exists()
        ), f"Experiment file {experiment_file} should not exist."
        assert (
            not dataset_file.exists()
        ), f"Dataset file {dataset_file} should not exist."


def test_cluster_wl_app_generate_shape_dist_bogus_type(experiment_file):
    """Test the generation of the cluster WL app with an unknown --shape-dist type."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--shape-dist=bogus",
        ],
    )
    assert result.exit_code != 0, result.output


@pytest.mark.parametrize(
    "factor, dist",
    [
        ("var_add", "beta"),
        ("wtg", "gauss"),
        ("spectral", "shear_scatter"),
        ("moments_gauss", "shear_scatter"),
    ],
)
def test_cluster_wl_app_generate_shape_dist_incompatible(experiment_file, factor, dist):
    """An incompatible shape factor and shape distribution fail as a usage error."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--shape-factor={factor}",
            f"--shape-dist={dist}",
            "--parameter-list=NcHaloMassSummary:log10MDelta",
        ],
    )
    assert result.exit_code != 0, result.output
    assert "cannot evaluate with the shape distribution" in plain_output(result.output)

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        not experiment_file.exists()
    ), f"Experiment file {experiment_file} should not exist."
    assert not dataset_file.exists(), f"Dataset file {dataset_file} should not exist."


def test_cluster_wl_app_generate_wtg(experiment_file):
    """--shape-factor wtg writes the responsivity and, with sigma_from_catalog, the
    e_rms of every galaxy; the shear scatter is registered with its options."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--shape-factor=wtg responsivity=0.8 sigma_from_catalog=true "
            "e_rms=0.3 std_e_rms=0.02",
            "--shape-dist=shear_scatter sigma=0.2 gamma=0.01 include_noise=false",
            "--parameter-list=NcHaloMassSummary:log10MDelta",
        ],
    )
    assert result.exit_code == 0, result.output

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset_file = experiment_file.with_suffix(".dataset.gvar")
    dataset = cast(Ncm.Dataset, ser.from_binfile(dataset_file.as_posix()))
    experiment = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    mset = cast(Ncm.MSet, experiment.get("model-set"))
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))
    obs = cluster_data.peek_obs()

    gss = cast(Nc.GalaxyShearScatter, mset.peek_by_name("NcGalaxyShearScatter"))
    assert gss.get_sigma() == 0.2
    assert gss.get_gamma() == 0.01
    assert not gss.get_include_noise()

    gsf = cluster_data.props.shape_factor
    assert isinstance(gsf, Nc.GalaxyShapeFactorWtG)
    assert gsf.get_sigma_from_catalog()

    n = obs.len()
    for i in range(n):
        assert obs.get(Nc.GALAXY_SHAPE_FACTOR_WTG_COL_RESPONSIVITY, i) == 0.8
    e_rms2 = np.array(
        [obs.get(Nc.GALAXY_SHAPE_FACTOR_WTG_COL_E_RMS, i) ** 2 for i in range(n)]
    )
    # e_rms**2 is Gamma distributed with mean 0.3**2 and standard deviation 0.02.
    assert np.all(e_rms2 > 0.0)
    assert abs(np.mean(e_rms2) - 0.09) < 5.0 * 0.02 / np.sqrt(n)


@pytest.mark.parametrize(
    "factor, param",
    [
        ("wtg", "NcHaloPosition:ra"),
        ("wtg", "NcHaloPosition:dec"),
        ("wtg sigma_from_catalog=true", "NcGalaxyShearScatter:sigma"),
    ],
)
def test_cluster_wl_app_generate_wtg_free_params(experiment_file, factor, param):
    """--shape-factor wtg refuses a free halo center, and a free sigma with
    sigma_from_catalog, as a usage error."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--shape-factor={factor}",
            "--shape-dist=shear_scatter",
            "--parameter-list=NcHaloMassSummary:log10MDelta",
            f"--parameter-list={param}",
        ],
    )
    assert result.exit_code != 0, result.output
    assert "must not be free" in plain_output(result.output)
    assert not experiment_file.exists()


def test_cluster_model_position_data():
    """ClusterModel.position_data reports back the position it was built with.

    A plain accessor (reads the internal NcHaloPosition back out as a
    HaloPositionData), not otherwise exercised by any CLI-level test.
    """
    position = HaloPositionData(ra=12.34, dec=-55.123, z=0.2)
    model = ClusterModel(position=position)

    reported = model.position_data

    assert reported.ra == pytest.approx(position.ra)
    assert reported.dec == pytest.approx(position.dec)
    assert reported.z == pytest.approx(position.z)


def test_galaxy_shape_dist_gen_beta_get_shape_pop():
    """GalaxyShapeDistGenBeta.get_shape_pop() returns the live NcGalaxyShapePopBeta
    it built, with alpha/beta already set -- e.g. for get_mean()/
    get_concentration() reporting, not otherwise exercised by any CLI-level
    test (those only inspect the model after a yaml round-trip)."""
    shape_dist_gen = GalaxyShapeDistGenBeta(alpha=2.0, beta=5.0)
    pop = shape_dist_gen.get_shape_pop()

    assert isinstance(pop, Nc.GalaxyShapePopBeta)
    assert pop["alpha"] == 2.0
    assert pop["beta"] == 5.0


def test_cluster_wl_load_app_missing_ra_dec_columns(experiment_file, tmp_path: Path):
    """load_cluster_wl()'s own guard: a catalog missing 'ra'/'dec' columns
    must fail cleanly, not proceed into a footprint computation that has
    nothing to compute from."""
    obs = Nc.GalaxyWLObs.new(
        Nc.GalaxyWLObsEllipConv.TRACE,
        Nc.WLEllipticityFrame.CELESTIAL,
        1,
        ["epsilon_obs_1", "epsilon_obs_2", "std_noise", "z"],
        [Ncm.CatalogColType.DOUBLE]
        * len(["epsilon_obs_1", "epsilon_obs_2", "std_noise", "z"]),
    )
    obs.set("epsilon_obs_1", 0, 0.0)
    obs.set("epsilon_obs_2", 0, 0.0)
    obs.set("std_noise", 0, 0.1)
    obs.set("z", 0, 0.8)

    no_ra_dec_file = tmp_path / "no_ra_dec.gvar"
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    ser.to_binfile(obs, no_ra_dec_file.as_posix())

    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={no_ra_dec_file.as_posix()}",
            "--cluster-ra=0.0",
            "--cluster-dec=0.0",
            "--cluster-z=0.8",
            "--cluster-c=4.0",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
        ],
    )
    assert result.exit_code != 0, result.output
    assert "'ra' and 'dec'" in str(result.exception)


def test_cluster_wl_app_generate_pop_gauss_local(experiment_file):
    """Test the generation of the cluster WL app with --shape-dist=gauss_local.

    GaussLocal reads a per-galaxy e_rms catalog column instead of a global
    model parameter -- the only ``GalaxyShapeDistGen`` branch not otherwise
    exercised by ``test_cluster_wl_app_generate_shape`` (which only sweeps
    Gauss). Covers ``GalaxyShapeDistGenGaussLocal``'s constructor/model_post_init/
    register_models/get_mfuncs/write_calib.
    """
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--shape-dist=gauss_local sigma=0.3 std_sigma=0.05",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(Ncm.Dataset, ser.from_binfile(dataset_file.as_posix()))
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))
    obs = cluster_data.peek_obs()

    for i in range(obs.len()):
        e_rms = obs.get(Nc.GALAXY_SHAPE_POP_GAUSS_LOCAL_COL_E_RMS, i)
        assert 0.0 < e_rms <= 1.0


def test_cluster_wl_app_generate_pop_beta(experiment_file):
    """Test the generation of the cluster WL app with --shape-dist=beta,
    alpha/beta free.

    Beta requires a scheme that doesn't linearize around a Gaussian (see
    ``check_shape_dist_compat()``) -- spectral qualifies. Covers
    ``GalaxyShapeDistGenBeta``'s get_shape_pop/register_models/get_mfuncs, and
    ``mfunc_oa.add(func)`` in generate.py's own ``_build_experiment`` (the
    only ``GalaxyShapeDistGen`` variant with non-empty ``get_mfuncs()``), plus
    the ``NcGalaxyShapePopBeta:mode``/``:e_rms`` ``NcmMSetFuncList`` entries
    read back from the written ``.functions.yaml`` -- present because alpha
    and beta are explicitly freed here (see the fixed-alpha/beta counterpart
    test below for the empty-list case).
    """
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--shape-factor=spectral",
            "--shape-dist=beta alpha=2.0 beta=3.0",
            "--parameter-list=NcGalaxyShapePop:alpha",
            "--parameter-list=NcGalaxyShapePop:beta",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")
    functions_file = experiment_file.with_suffix(".functions.yaml")
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."
    assert functions_file.exists(), f"Functions file {functions_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    # Dataset must be read first with the same NcmSerialize instance --
    # shared object aliases span both files.
    ser.from_binfile(dataset_file.as_posix())
    experiment = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    mset = cast(Ncm.MSet, experiment.get("model-set"))
    pop_model = cast(Nc.GalaxyShapePopBeta, mset.peek_by_name("NcGalaxyShapePop"))

    assert pop_model["alpha"] == 2.0
    assert pop_model["beta"] == 3.0

    mfunc_oa = cast(Ncm.ObjArray, ser.array_from_yaml_file(functions_file.as_posix()))
    funcs = [cast(Ncm.MSetFuncList, mfunc_oa.get(i)) for i in range(mfunc_oa.len())]
    names = {(f.peek_ns(), f.peek_name()) for f in funcs}
    assert names == {
        ("NcGalaxyShapePopBeta", "mode"),
        ("NcGalaxyShapePopBeta", "e_rms"),
        ("NcGalaxyShapePopBeta", "mean"),
        ("NcGalaxyShapePopBeta", "std"),
    }
    for func in funcs:
        func.eval0(mset)


def test_cluster_wl_app_generate_pop_beta_fixed_no_mfuncs(experiment_file):
    """--shape-dist=beta with alpha/beta both fixed (the default
    --parameter-list doesn't mention them) must skip mode/e_rms entirely:
    with alpha/beta fixed those would just be the same constant repeated on
    every catalog row of a later MC/MCMC run."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--shape-factor=spectral",
            "--shape-dist=beta alpha=2.0 beta=5.0",
        ],
    )
    assert result.exit_code == 0, result.output

    functions_file = experiment_file.with_suffix(".functions.yaml")
    assert functions_file.exists(), f"Functions file {functions_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    mfunc_oa = cast(Ncm.ObjArray, ser.array_from_yaml_file(functions_file.as_posix()))
    assert mfunc_oa.len() == 0


def test_cluster_wl_app_generate_spectral_reltol(experiment_file):
    """spectral's reltol is reachable through --shape-factor's key=value parsing
    and is the reltol of the NcGalaxyShapeFactorSpectral of the saved dataset."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--shape-factor=spectral reltol=1e-4",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(Ncm.Dataset, ser.from_binfile(dataset_file.as_posix()))
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))
    factor = cluster_data.props.shape_factor

    assert isinstance(factor, Nc.GalaxyShapeFactorSpectral)
    assert factor.props.reltol == pytest.approx(1e-4)


def test_cluster_wl_app_generate_spectral_interp(experiment_file):
    """spectral's interpolation options are reachable through --shape-factor's
    key=value parsing and are those of the NcGalaxyShapeFactorSpectral of the saved
    dataset."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--shape-factor=spectral interp_g_max=0.2 interp_abstol=1e-4 "
            "interp_min_radial_panels=4 interp_trim_frac=1e-3 "
            "interp_compress_frac=0.05 interp_pop_level_min=1 interp_pop_level_cap=4 "
            "interp_pop_one_integral=false interp_fixed_tol=1e-9 line_abstol=1e-6",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(Ncm.Dataset, ser.from_binfile(dataset_file.as_posix()))
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))
    factor = cluster_data.props.shape_factor

    assert isinstance(factor, Nc.GalaxyShapeFactorSpectral)
    assert factor.props.interp_g_max == pytest.approx(0.2)
    assert factor.props.interp_abstol == pytest.approx(1e-4)
    assert factor.props.interp_min_radial_panels == 4
    assert factor.props.interp_trim_frac == pytest.approx(1e-3)
    assert factor.props.interp_compress_frac == pytest.approx(0.05)
    assert factor.props.interp_pop_level_min == 1
    assert factor.props.interp_pop_level_cap == 4
    assert not factor.props.interp_pop_one_integral
    assert factor.props.interp_fixed_tol == pytest.approx(1e-9)
    assert factor.props.line_abstol == pytest.approx(1e-6)


def test_cluster_wl_app_generate_redshift_dist_bogus_type(experiment_file):
    """Test the generation of the cluster WL app with an unknown --z-dist type."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--z-dist=bogus",
        ],
    )
    assert result.exit_code != 0, result.output


def test_cluster_wl_app_generate_halo_profile(experiment_file: Path, halo_profile: str):
    """Test the generation of the cluster WL app with diferent cluster profiles."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--profile-type={halo_profile}",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    _ = ser.from_binfile(dataset_file.as_posix())
    experiment = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    mset: Ncm.MSet = cast(Ncm.MSet, experiment.get("model-set"))

    hp = mset.peek_by_name("NcHaloDensityProfile")

    match halo_profile:
        case HaloProfileType.NFW.value:
            assert isinstance(hp, Nc.HaloDensityProfileNFW)
        case HaloProfileType.EINASTO.value:
            assert isinstance(hp, Nc.HaloDensityProfileEinasto)
        case HaloProfileType.HERNQUIST.value:
            assert isinstance(hp, Nc.HaloDensityProfileHernquist)


def test_cluster_wl_app_generate_halo_profile_bad(experiment_file, halo_profile_bad):
    """Test the generation of the cluster WL app.

    Test the generation of the cluster WL app with bad cluster profile configuration.
    """
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            halo_profile_bad,
        ],
    )
    assert result.exit_code != 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        not experiment_file.exists()
    ), f"Experiment file {experiment_file} should not exist."
    assert not dataset_file.exists(), f"Dataset file {dataset_file} should not exist."


def test_cluster_wl_app_halo_mass_summary(experiment_file, halo_mass_summary):
    """Test the generation of the cluster WL app with specific halo mass summary."""
    mass, c = halo_mass_summary
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--cluster-mass={mass}",
            f"--cluster-c={c}",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    _ = ser.from_binfile(dataset_file.as_posix())
    experiment = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    mset = cast(Ncm.MSet, experiment.get("model-set"))
    hms = cast(Nc.HaloMassSummary, mset.peek_by_name("NcHaloMassSummary"))

    assert hms["log10MDelta"] == log10(mass)
    assert hms["cDelta"] == c


def test_cluster_wl_app_halo_mass_summary_bad(experiment_file, halo_mass_summary_bad):
    """Test the generation of the cluster WL app.

    Test the generation of the cluster WL app with bad halo mass summary
    configuration.
    """
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            halo_mass_summary_bad,
        ],
    )
    assert result.exit_code != 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        not experiment_file.exists()
    ), f"Experiment file {experiment_file} should not exist."
    assert not dataset_file.exists(), f"Dataset file {dataset_file} should not exist."


def _check_halo_position(
    experiment_file: Path, cluster_ra: float, cluster_dec: float, cluster_z: float
) -> None:
    """Generate a cluster WL experiment centered on the given halo position, with
    footprint dec +- 0.2 and RA span 0.4 / cos(dec), and check the saved
    NcHaloPosition."""
    dec_min = cluster_dec - 0.2
    dec_max = cluster_dec + 0.2
    ra_min = cluster_ra - 0.2 / cos(deg2rad(cluster_dec))
    ra_max = cluster_ra + 0.2 / cos(deg2rad(cluster_dec))
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--cluster-ra={cluster_ra}",
            f"--cluster-dec={cluster_dec}",
            f"--cluster-z={cluster_z}",
            f"--ra-min={ra_min}",
            f"--ra-max={ra_max}",
            f"--dec-min={dec_min}",
            f"--dec-max={dec_max}",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    _ = ser.from_binfile(dataset_file.as_posix())
    experiment = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    mset = cast(Ncm.MSet, experiment.get("model-set"))
    hp = cast(Nc.HaloPosition, mset.peek_by_name("NcHaloPosition"))

    assert hp["ra"] == cluster_ra
    assert hp["dec"] == cluster_dec
    assert hp["z"] == cluster_z


def test_cluster_wl_app_halo_position(experiment_file, halo_position):
    """Test the generation of the cluster WL app with specific RA and Dec."""
    _check_halo_position(experiment_file, *halo_position)


@pytest.mark.parametrize("cluster_dec", [-89.8, 89.8])
def test_cluster_wl_app_halo_position_pole_edge(experiment_file, cluster_dec):
    """At dec = +-89.8 the footprint's declination limit is exactly -90 or 90 and
    its RA span is 114.6 degrees."""
    _check_halo_position(experiment_file, 10.0, cluster_dec, 0.5)


def test_cluster_wl_app_halo_position_bad(experiment_file, halo_position_bad):
    """Test the generation of the cluster WL app with specific RA and Dec."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            *halo_position_bad,
        ],
    )
    assert result.exit_code != 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert not experiment_file.exists(), f"Experiment file {experiment_file} exists."
    assert not dataset_file.exists(), f"Dataset file {dataset_file} exists."


def test_cluster_wl_app_radius(experiment_file, radius):
    """Test the generation of the cluster WL app with specific radius."""
    r_min, r_max = radius
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--r-min={r_min}",
            f"--r-max={r_max}",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(Ncm.Dataset, ser.from_binfile(dataset_file.as_posix()))
    experiment = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    mset = cast(Ncm.MSet, experiment.get("model-set"))
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))
    obs = cluster_data.peek_obs()
    hp = cast(Nc.HaloPosition, mset.peek_by_name("NcHaloPosition"))
    cosmo = cast(Nc.HICosmo, mset.peek_by_name("NcHICosmo"))

    hp.prepare(cosmo)

    for i in range(obs.len()):
        ra = obs.get("ra", i)
        dec = obs.get("dec", i)
        r = hp.projected_radius_from_ra_dec(cosmo, ra, dec)

        assert r >= r_min
        assert r <= r_max


def test_cluster_wl_app_radius_bad(experiment_file, radius_bad):
    """Test the generation of the cluster WL app with bad radius configuration."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            radius_bad,
        ],
    )
    assert result.exit_code != 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        not experiment_file.exists()
    ), f"Experiment file {experiment_file} should not exist."
    assert not dataset_file.exists(), f"Dataset file {dataset_file} should not exist."


def test_cluster_wl_app_galaxy_density(experiment_file, halo_position):
    """Test the generation of the cluster WL app with specific galaxy density."""
    galaxy_density = uniform(10, 50)
    cluster_ra, cluster_dec, cluster_z = halo_position
    dec_min = cluster_dec - 0.2
    dec_max = cluster_dec + 0.2
    ra_min = cluster_ra - 0.2 / cos(deg2rad(cluster_dec))
    ra_max = cluster_ra + 0.2 / cos(deg2rad(cluster_dec))
    n_galaxies = int(
        (deg2rad(ra_max) - deg2rad(ra_min))
        * (sin(deg2rad(dec_max)) - sin(deg2rad(dec_min)))
        * (180.0 / pi) ** 2.0
        * galaxy_density
        * 60
        * 60
    )
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--galaxy-density={galaxy_density}",
            f"--cluster-ra={cluster_ra}",
            f"--cluster-dec={cluster_dec}",
            f"--cluster-z={cluster_z}",
            f"--ra-min={ra_min}",
            f"--ra-max={ra_max}",
            f"--dec-min={dec_min}",
            f"--dec-max={dec_max}",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = ser.from_binfile(dataset_file.as_posix())
    cluster_data = dataset.get_data(0)
    obs = cluster_data.peek_obs()

    # resample() retries each row's position draw until it lands in the
    # cut -- every requested galaxy is kept, so this is exact.
    assert obs.len() == n_galaxies


def test_cluster_wl_app_galaxy_density_bad(experiment_file, density_bad):
    """Test the generation of the cluster WL app.

    Test the generation of the cluster WL app with bad galaxy density configuration.
    """
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--galaxy-density={density_bad}",
        ],
    )
    assert result.exit_code != 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        not experiment_file.exists()
    ), f"Experiment file {experiment_file} should not exist."
    assert not dataset_file.exists(), f"Dataset file {dataset_file} should not exist."


def test_cluster_wl_app_seed(experiment_file, experiment_file_copy):
    """Test the generation of the cluster WL app with a specific seed."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--seed=42",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file_copy.as_posix(),
            "--seed=42",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file_copy = experiment_file_copy.with_suffix(".dataset.gvar")

    assert (
        experiment_file_copy.exists()
    ), f"Experiment file {experiment_file_copy} does not exist."
    assert (
        dataset_file_copy.exists()
    ), f"Dataset file {dataset_file_copy} does not exist."
    assert cmp(
        dataset_file.as_posix(), dataset_file_copy.as_posix(), shallow=False
    ), f"Dataset files {dataset_file} and {dataset_file_copy} are not equal."


def test_cluster_wl_app_file_extension_bad(experiment_file):
    """Test the generation of the cluster WL app with an invalid file extension."""
    experiment_file = experiment_file.with_suffix(".bogus")
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
        ],
    )
    assert result.exit_code != 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        not experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert not dataset_file.exists(), f"Dataset file {dataset_file} does not exist."


def test_cluster_wl_app_fit_parameters(experiment_file, fit_parameters):
    """Test the generation of the cluster WL app with specific fit parameters."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--parameter-list={fit_parameters}",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    _ = ser.from_binfile(dataset_file.as_posix())
    experiment = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    mset = cast(Ncm.MSet, experiment.get("model-set"))
    fparam = mset.fparam_full_name(0)

    assert (
        fparam == fit_parameters
    ), f"Fit parameter {fparam} does not match {fit_parameters}."


def test_cluster_wl_app_fit_parameters_bad(experiment_file, fit_parameters_bad):
    """Test the generation of the cluster WL app with bad fit parameters."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--parameter-list={fit_parameters_bad}",
        ],
    )
    assert result.exit_code != 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        not experiment_file.exists()
    ), f"Experiment file {experiment_file} should not exist."
    assert not dataset_file.exists(), f"Dataset file {dataset_file} should not exist."


def test_cluster_wl_load_app_data_file(experiment_file, real_wl_obs_file_with_meta):
    """Test loading a real NcGalaxyWLObs catalog via --data-file.

    cluster_ra/dec/z/c are all taken from the catalog's own metadata --
    none are given on the command line.
    """
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file_with_meta.as_posix()}",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
            "--summary",
        ],
    )
    assert result.exit_code == 0, result.output
    assert "Number of galaxies" in plain_output(result.output)

    dataset_file = experiment_file.with_suffix(".dataset.gvar")

    assert (
        experiment_file.exists()
    ), f"Experiment file {experiment_file} does not exist."
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(Ncm.Dataset, ser.from_binfile(dataset_file.as_posix()))
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))

    assert cluster_data.peek_obs().len() == 20


def test_cluster_wl_load_app_spectral_interp(
    experiment_file, real_wl_obs_file_with_meta
):
    """Same interpolation-option CLI wiring as
    test_cluster_wl_app_generate_spectral_interp, but through
    cluster-wl-load (a real catalog) instead of cluster-wl (mock
    generation) -- both commands share the same --shape-factor parsing, but
    this exercises it end to end on the load path too."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file_with_meta.as_posix()}",
            "--shape-factor=spectral ellip_conv=trace ellip_coord=celestial "
            "interp_g_max=0.2 interp_abstol=1e-4",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(Ncm.Dataset, ser.from_binfile(dataset_file.as_posix()))
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))
    factor = cast(Nc.GalaxyShapeFactorSpectral, cluster_data.props.shape_factor)

    assert factor.props.interp_g_max == pytest.approx(0.2)
    assert factor.props.interp_abstol == pytest.approx(1e-4)


@pytest.mark.parametrize("inline", [False, True], ids=["file", "inline"])
def test_cluster_wl_load_app_mask(
    experiment_file, real_wl_obs_file_with_meta, tmp_path: Path, inline: bool
):
    """--mask, a file or inline YAML, sets the mask of its selection on the likelihood."""
    mask_file = tmp_path / "selection.yaml"
    mask_file.write_text("kind: column\ncolumn: z\nmax: 1.0\n")
    mask = "{kind: column, column: z, max: 1.0}" if inline else mask_file.as_posix()
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file_with_meta.as_posix()}",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
            f"--mask={mask}",
            "--summary",
        ],
    )
    assert result.exit_code == 0, result.output
    assert "Galaxies used (row selection)" in plain_output(result.output)

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(
        Ncm.Dataset,
        ser.from_binfile(experiment_file.with_suffix(".dataset.gvar").as_posix()),
    )
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))
    obs = cluster_data.peek_obs()
    expected = [obs.get("z", i) <= 1.0 for i in range(obs.len())]

    assert cluster_data.get_mask() == expected
    assert 0 < sum(expected) < obs.len()


def test_cluster_wl_load_app_mask_invalid(
    experiment_file, real_wl_obs_file_with_meta, tmp_path: Path
):
    """An invalid --mask is a bad parameter with the validation error."""
    mask_file = tmp_path / "selection.yaml"
    mask_file.write_text("kind: box\n")
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file_with_meta.as_posix()}",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
            f"--mask={mask_file.as_posix()}",
        ],
    )
    assert result.exit_code != 0
    assert "Input tag 'box' found using 'kind'" in plain_output(result.output)


def test_cluster_wl_load_app_cheb_weights(experiment_file, real_wl_obs_file_with_meta):
    """--integ-method cheb-weights, --cheb-tol and --cheb-level-min reach the saved
    dataset."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file_with_meta.as_posix()}",
            "--integ-method=cheb-weights",
            "--cheb-tol=1e-9",
            "--cheb-level-min=3",
            "--shape-factor=spectral ellip_conv=trace ellip_coord=celestial",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset_file = experiment_file.with_suffix(".dataset.gvar")
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(Ncm.Dataset, ser.from_binfile(dataset_file.as_posix()))
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))

    assert cluster_data.get_integ_method() == Nc.DataClusterWLIntegMethod.CHEB_WEIGHTS
    assert cluster_data.get_cheb_tol() == pytest.approx(1e-9)
    assert cluster_data.get_cheb_level_min() == 3


def _run_cluster_wl_load_prior(experiment_file, data_file, prior, *options):
    """Run cluster-wl-load with a concentration prior."""
    return runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={data_file.as_posix()}",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
            "--parameter-list=NcHaloMassSummary:log10MDelta",
            f"--concentration-prior={prior}",
            *options,
        ],
    )


@pytest.mark.parametrize(
    "relation_cls, relation, sigma, options",
    [
        (Nc.HaloCMDutton14, "dutton14 sigma_log10c=0.11", 0.11, []),
        (Nc.HaloCMDuffy08, "duffy08 sigma_log10c=0.2", 0.2, []),
        (
            Nc.HaloCMDutton14,
            "dutton14 sigma_log10c=0.11",
            0.11,
            ["--binned=delta_sigma n_bins=3"],
        ),
    ],
)
def test_cluster_wl_load_app_concentration_prior(
    experiment_file, real_wl_obs_file_with_meta, relation_cls, relation, sigma, options
):
    """The prior of --concentration-prior is in the likelihood of the experiment."""
    result = _run_cluster_wl_load_prior(
        experiment_file,
        real_wl_obs_file_with_meta,
        relation,
        "--parameter-list=NcHaloMassSummary:cDelta",
        *options,
    )
    assert result.exit_code == 0, result.output

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    ser.from_binfile(experiment_file.with_suffix(".dataset.gvar").as_posix())
    exp = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    likelihood = cast(Ncm.Likelihood, exp.peek("likelihood"))
    assert likelihood.priors_length_m2lnL() == 1
    prior = likelihood.priors_peek_m2lnL(0)
    assert isinstance(prior, Nc.HaloCMPrior)
    assert isinstance(prior.peek_relation(), relation_cls)
    assert prior.get_sigma_log10c() == sigma
    assert np.isfinite(prior.eval0(cast(Ncm.MSet, exp.peek("model-set"))))


@pytest.mark.parametrize(
    "prior, options, message",
    [
        ("dutton14 sigma_log10c=0.11", [], "the concentration is fixed"),
        ("dutton14", [], "sigma_log10c"),
        ("dutton14 relation=duffy08 sigma_log10c=0.1", [], "not an option"),
        ("", ["--parameter-list=NcHaloMassSummary:cDelta"], "relation is missing"),
        (
            "dutton15 sigma_log10c=0.11",
            ["--parameter-list=NcHaloMassSummary:cDelta"],
            "dutton14",
        ),
        (
            "dutton14 sigma_log10c=-1",
            ["--parameter-list=NcHaloMassSummary:cDelta"],
            "sigma_log10c",
        ),
    ],
)
def test_cluster_wl_load_app_concentration_prior_invalid(
    experiment_file, real_wl_obs_file_with_meta, prior, options, message
):
    """An invalid prior, or a fixed concentration, is a CLI error."""
    result = _run_cluster_wl_load_prior(
        experiment_file, real_wl_obs_file_with_meta, prior, *options
    )
    assert result.exit_code == 2, result.output
    assert isinstance(result.exception, SystemExit)
    assert message in plain_output(result.output)


def test_cluster_wl_app_concentration_prior(experiment_file):
    """The generator of mock galaxies has the same option."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--parameter-list=NcHaloMassSummary:log10MDelta",
            "--parameter-list=NcHaloMassSummary:cDelta",
            "--concentration-prior=dutton14 sigma_log10c=0.11",
        ],
    )
    assert result.exit_code == 0, result.output
    assert "NcHaloCMPrior" in experiment_file.read_text(encoding="utf-8")


def test_cluster_wl_load_app_bad_parameter_list(
    experiment_file, real_wl_obs_file_with_meta
):
    """A parameter name that is not a full name is a CLI error, not a traceback."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file_with_meta.as_posix()}",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
            "--parameter-list=log10MDelta",
        ],
    )
    assert result.exit_code == 2, result.output
    assert isinstance(result.exception, SystemExit)
    assert "give the full name" in plain_output(result.output)


def test_cluster_wl_load_app_no_metadata_requires_explicit_values(
    experiment_file, real_wl_obs_file
):
    """Without --cluster-ra/dec/z/c and without catalog metadata, this must
    fail with a clear error rather than silently using a meaningless value.
    """
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file.as_posix()}",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
        ],
    )
    assert result.exit_code != 0, result.output


def test_cluster_wl_load_app_cli_override_beats_metadata(
    experiment_file, real_wl_obs_file_with_meta
):
    """An explicit --cluster-ra takes precedence over catalog metadata, and
    is still validated against the catalog's RA/Dec window (there is no
    lensing signal outside it to fit) even though metadata is present.
    """
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file_with_meta.as_posix()}",
            "--cluster-ra=999",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
        ],
    )
    assert result.exit_code != 0, result.output


def test_cluster_wl_load_app_cluster_position_inside_window(
    experiment_file, real_wl_obs_file
):
    """An explicit cluster position inside the catalog's RA/Dec window is
    accepted (catalog has no metadata, so all four values must be given).
    """
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file.as_posix()}",
            "--cluster-ra=0.0",
            "--cluster-dec=0.0",
            "--cluster-z=0.8",
            "--cluster-c=4.0",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
        ],
    )
    assert result.exit_code == 0, result.output


def test_cluster_wl_load_app_catalog(experiment_file):
    """Test loading a real catalog via --catalog (downloaded and cached from
    the NumCosmo datafile-release-v1.0.0 GitHub release on first use).

    Uses the smallest curated Subaru HSC-SSP PDR1 field (HWL16a-094, ~3MB,
    2200 galaxies) to keep the download light; requires network access, same
    as nc.data.test_snia_cov.test_constructor_catalog_id's own real-download
    convention. Covers LoadClusterWL._load_obs's --catalog branch and, in the
    C layer, nc_galaxy_wl_obs_new_from_catalog_id()/
    nc_galaxy_wl_obs_catalog_id_get_filename() -- otherwise untested (0%
    coverage), since every other cluster-wl-load test in this file uses
    --data-file with a small synthetic catalog instead.
    """
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            "--catalog=hsc-pdr1-hwl16a-094",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
            "--summary",
        ],
    )
    assert result.exit_code == 0, result.output
    assert "Number of galaxies" in plain_output(result.output)

    dataset_file = experiment_file.with_suffix(".dataset.gvar")
    assert dataset_file.exists(), f"Dataset file {dataset_file} does not exist."

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(Ncm.Dataset, ser.from_binfile(dataset_file.as_posix()))
    cluster_data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))

    assert cluster_data.peek_obs().len() == 2200


def test_cluster_wl_load_app_catalog_data_file_mutually_exclusive(
    experiment_file, real_wl_obs_file
):
    """--catalog and --data-file cannot be given together."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file.as_posix()}",
            "--catalog=hsc-pdr1-hwl16a-002",
        ],
    )
    assert result.exit_code != 0, result.output


def test_cluster_wl_load_app_catalog_data_file_neither_given(experiment_file):
    """Exactly one of --catalog or --data-file is required."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
        ],
    )
    assert result.exit_code != 0, result.output


def test_cluster_wl_load_app_data_file_wrong_type(experiment_file, tmp_path: Path):
    """--data-file pointing at a validly-serialized object of the wrong type
    must fail with a clear error (LoadClusterWL._load_obs's isinstance
    check), not silently misinterpret it as a NcGalaxyWLObs."""
    wrong_type_file = tmp_path / "not_a_wl_obs.gvar"
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    ser.to_binfile(Nc.HICosmoDEXcdm.new(), wrong_type_file.as_posix())

    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={wrong_type_file.as_posix()}",
            "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial",
        ],
    )
    assert result.exit_code != 0, result.output
    assert "NcGalaxyWLObs" in str(result.exception)


def test_cluster_wl_load_app_ellip_conv_mismatch(experiment_file, real_wl_obs_file):
    """--shape-factor ellip_conv/ellip_coord must match the catalog's own."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file.as_posix()}",
            "--shape-factor=var_add ellip_conv=trace-det ellip_coord=celestial",
        ],
    )
    assert result.exit_code != 0, result.output


def _experiment_m2lnL(experiment_file: Path) -> float:
    """-2 ln L of an experiment at its own model-set values."""
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.CLEAN_DUP)
    ser.from_binfile(experiment_file.with_suffix(".dataset.gvar").as_posix())
    exp = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    likelihood = cast(Ncm.Likelihood, exp.get("likelihood"))
    mset = cast(Ncm.MSet, exp.get("model-set"))
    mset.prepare_fparam_map()
    return likelihood.m2lnL_val(mset)


_SPECTRAL = "--shape-factor=spectral ellip_conv=trace ellip_coord=celestial"
_VAR_ADD = "--shape-factor=var_add ellip_conv=trace ellip_coord=celestial"


def _load_experiment(experiment: Path, data_file: Path, *args: str) -> None:
    """Run numcosmo generate cluster-wl-load."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment.as_posix(),
            f"--data-file={data_file.as_posix()}",
            *args,
        ],
    )
    assert result.exit_code == 0, result.output


def _tables(experiment: Path, *args: str):
    """Run numcosmo wl-catalog tables."""
    return runner.invoke(app, ["wl-catalog", "tables", experiment.as_posix(), *args])


def _read_experiment_files(
    experiment_file: Path,
) -> tuple[Ncm.ObjDictStr | None, Ncm.Dataset, Ncm.ObjDictStr, Ncm.ObjArray]:
    """The objects of the files of an experiment, read as the app reads them: the
    builders file when present, the dataset file, the experiment file and the functions
    file, with one serializer."""
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    builders_file = experiment_file.with_suffix(".builders.yaml")
    builders = None
    if builders_file.exists():
        builders = ser.dict_str_from_yaml_file(builders_file.as_posix())
        for name in builders.keys():  # noqa: SIM118
            cast(Ncm.ModelBuilder, builders.get(name)).create()
    dataset = cast(
        Ncm.Dataset,
        ser.from_binfile(experiment_file.with_suffix(".dataset.gvar").as_posix()),
    )
    exp = ser.dict_str_from_yaml_file(experiment_file.as_posix())
    functions = ser.array_from_yaml_file(
        experiment_file.with_suffix(".functions.yaml").as_posix()
    )
    return builders, dataset, exp, functions


def _experiment_data(experiment_file: Path) -> Nc.DataClusterWLFactor:
    """The first data object of an experiment, read as the app reads it."""
    _, dataset, _, _ = _read_experiment_files(experiment_file)
    return cast(Nc.DataClusterWLFactor, dataset.get_data(0))


def test_wl_catalog_shape_interp(tmp_path: Path, real_wl_obs_file_with_meta):
    """The command builds the interpolants of an experiment into a file in its
    directory and writes the experiment again: its catalog refers to that file and has
    the record of the build, and its -2 ln L agrees with the one of the same experiment
    without tables, which takes the integrals, within the tolerance of the interpolants.
    A second call stops: the catalog already has interpolants."""
    args = [_SPECTRAL, "--shape-dist=beta alpha=1.8 beta=2.1"]
    exp = tmp_path / "exp.yaml"
    exp_integ = tmp_path / "exp_integ.yaml"
    _load_experiment(exp, real_wl_obs_file_with_meta, *args)
    _load_experiment(exp_integ, real_wl_obs_file_with_meta, *args)

    result = _tables(exp, "--shape-interp")
    assert result.exit_code == 0, result.output
    output = plain_output(result.output)
    assert "interpolants of 20 galaxies" in output
    assert "0 with a range below interp_g_max = 0.3" in output
    # The temporary files of the build and of the rewrite are removed
    assert not list(tmp_path.glob("*.records"))
    assert not list(tmp_path.glob("*.tmp"))
    tables = shape_interp_tables_path(exp)
    assert tables.name == "exp.shape_interp.gvar"
    assert tables.exists()

    # The dataset file holds the bare name of the interpolants file, not the
    # interpolants, which are read from it.
    obs = _experiment_data(exp).peek_obs()
    assert obs.props.shape_interp.peek_filename() == tables.as_posix()
    source = obs.peek_shape_interp_source()
    assert source is not None
    assert isinstance(source.peek("shape-pop"), Nc.GalaxyShapePopBeta)
    assert all(obs.peek_shape_interp(i) is not None for i in range(obs.len()))
    assert (
        exp.with_suffix(".dataset.gvar").stat().st_size
        < exp_integ.with_suffix(".dataset.gvar").stat().st_size + 1024
    )

    # Each galaxy's ln P differs by at most interp-abstol (1e-5) from the integral's.
    assert _experiment_m2lnL(exp) == pytest.approx(
        _experiment_m2lnL(exp_integ), rel=0.0, abs=2.0 * 20 * 1.0e-5
    )

    result = _tables(exp, "--shape-interp")
    assert result.exit_code == 2, result.output
    assert "already has shape interpolants" in plain_output(result.output)


def test_wl_catalog_shape_interp_range(tmp_path: Path, real_wl_obs_file_with_meta):
    """--shape-interp-range gives the largest |g| of each interpolant: with ``const``
    every interpolant has that range; with ``halo`` and only the mass free, the largest
    |g| of its galaxy over the limits of the mass. The command reports how many ranges
    are below interp_g_max, and -2 ln L agrees with the one of the integrals."""
    args = [
        _SPECTRAL,
        "--shape-dist=gauss sigma=0.3",
        "--parameter-list=NcHaloMassSummary:log10MDelta",
    ]
    exp_integ = tmp_path / "exp_integ.yaml"
    _load_experiment(exp_integ, real_wl_obs_file_with_meta, *args)
    m2lnL_integ = _experiment_m2lnL(exp_integ)

    for name, range_str in (("const", "const g_max=0.25"), ("halo", "halo n_cdelta=9")):
        exp = tmp_path / f"exp_{name}.yaml"
        _load_experiment(exp, real_wl_obs_file_with_meta, *args)
        result = _tables(exp, "--shape-interp", f"--shape-interp-range={range_str}")
        assert result.exit_code == 0, result.output

        obs = _experiment_data(exp).peek_obs()
        g_max = [obs.peek_shape_interp(i).get_g_max() for i in range(obs.len())]
        n_below = sum(g < 0.3 * (1.0 - 1.0e-13) for g in g_max)
        assert f"{n_below} with a range below interp_g_max = 0.3" in plain_output(
            result.output
        )
        if name == "const":
            assert g_max == pytest.approx([0.25] * obs.len(), rel=1.0e-13)
        else:
            assert n_below > 0
            assert all(0.0 < g <= 0.3 * (1.0 + 1.0e-13) for g in g_max)

        assert _experiment_m2lnL(exp) == pytest.approx(
            m2lnL_integ, rel=0.0, abs=2.0 * 20 * 1.0e-5
        )


def test_wl_catalog_shape_interp_mask(tmp_path: Path, real_wl_obs_file_with_meta):
    """An experiment with a row selection receives the interpolant of every row of its
    catalog and keeps its selection."""
    args = [
        _SPECTRAL,
        "--shape-dist=gauss sigma=0.3",
        "--mask={kind: column, column: z, max: 1.0}",
    ]
    exp = tmp_path / "exp.yaml"
    exp_integ = tmp_path / "exp_integ.yaml"
    _load_experiment(exp, real_wl_obs_file_with_meta, *args)
    _load_experiment(exp_integ, real_wl_obs_file_with_meta, *args)

    result = _tables(exp, "--shape-interp")
    assert result.exit_code == 0, result.output
    assert "interpolants of 20 galaxies" in plain_output(result.output)

    data = _experiment_data(exp)
    obs = data.peek_obs()
    assert 0 < data.get_length() < obs.len() == 20
    assert all(obs.peek_shape_interp(i) is not None for i in range(obs.len()))
    assert _experiment_m2lnL(exp) == pytest.approx(
        _experiment_m2lnL(exp_integ), rel=0.0, abs=2.0 * 20 * 1.0e-5
    )


def test_wl_catalog_cheb_grid(tmp_path: Path, real_wl_obs_file_with_meta):
    """The command stores in the catalog of a CHEB_WEIGHTS experiment the grid for its
    cluster redshift, and the experiment gives the -2 ln L it gave when it built the grid
    itself. A second call stops: the catalog already has a grid."""
    exp = tmp_path / "exp.yaml"
    _load_experiment(
        exp, real_wl_obs_file_with_meta, "--integ-method=cheb-weights", _VAR_ADD
    )
    m2lnL = _experiment_m2lnL(exp)
    assert _experiment_data(exp).peek_obs().peek_cheb_grid() is None

    result = _tables(exp, "--cheb-grid")
    assert result.exit_code == 0, result.output
    assert "Chebyshev grid of 20 galaxies" in plain_output(result.output)

    obs = _experiment_data(exp).peek_obs()
    grid = obs.peek_cheb_grid()
    assert grid is not None
    assert grid.len() == obs.len()
    meta = obs.peek_meta()
    assert meta is not None
    assert grid.get_z_cl() == meta.get_double("cluster_z")[1]
    assert _experiment_m2lnL(exp) == m2lnL

    result = _tables(exp, "--cheb-grid")
    assert result.exit_code == 2, result.output
    assert "already has a Chebyshev grid" in plain_output(result.output)


def test_wl_catalog_cheb_grid_and_shape_interp(
    tmp_path: Path, real_wl_obs_file_with_meta
):
    """The grid and the interpolants are independent: one call builds both, either may be
    built first, and the experiment keeps both."""
    args = [_SPECTRAL, "--shape-dist=gauss sigma=0.3", "--integ-method=cheb-weights"]

    both = tmp_path / "both.yaml"
    _load_experiment(both, real_wl_obs_file_with_meta, *args)
    result = _tables(both, "--cheb-grid", "--shape-interp")
    assert result.exit_code == 0, result.output
    assert "interpolants of 20 galaxies" in plain_output(result.output)
    assert "Chebyshev grid of 20 galaxies" in plain_output(result.output)

    interp_first = tmp_path / "interp_first.yaml"
    _load_experiment(interp_first, real_wl_obs_file_with_meta, *args)
    assert _tables(interp_first, "--shape-interp").exit_code == 0
    result = _tables(interp_first, "--cheb-grid")
    assert result.exit_code == 0, result.output

    grid_first = tmp_path / "grid_first.yaml"
    _load_experiment(grid_first, real_wl_obs_file_with_meta, *args)
    assert _tables(grid_first, "--cheb-grid").exit_code == 0
    result = _tables(grid_first, "--shape-interp")
    assert result.exit_code == 0, result.output

    m2lnL = [_experiment_m2lnL(exp) for exp in (both, interp_first, grid_first)]
    assert m2lnL[1] == m2lnL[0]
    assert m2lnL[2] == m2lnL[0]

    for exp in (both, interp_first, grid_first):
        obs = _experiment_data(exp).peek_obs()
        assert obs.peek_cheb_grid() is not None, exp
        assert obs.peek_shape_interp_source() is not None, exp


@pytest.mark.parametrize(
    "args, message",
    [
        ([], "choose at least one table"),
        (
            ["--cheb-grid", "--shape-interp-range=halo"],
            "--shape-interp-range applies only to --shape-interp",
        ),
        (["--shape-interp", "--shape-interp-range="], "empty --shape-interp-range"),
        (["--shape-interp", "--shape-interp-range=box"], "'box' is not a valid"),
        (["--shape-interp", "--shape-interp-range=const g_max=-1"], "g_max"),
        (["--shape-interp", "--shape-interp-range=const g_max=inf"], "g_max"),
        (["--shape-interp", "--shape-interp-range=halo n_cdelta=1"], "n_cdelta"),
        (["--shape-interp", "--shape-interp-range=halo g_max=0.1"], "g_max"),
    ],
)
def test_wl_catalog_tables_options(
    tmp_path: Path, real_wl_obs_file_with_meta, args, message
):
    """No table, a range without the interpolants, or a range that is not valid are CLI
    errors, found before the experiment is read."""
    exp = tmp_path / "exp.yaml"
    _load_experiment(exp, real_wl_obs_file_with_meta, _VAR_ADD)
    result = _tables(exp, *args)
    assert result.exit_code == 2, result.output
    assert message in plain_output(result.output)


@pytest.mark.parametrize(
    "generate_args, table, message",
    [
        ([_VAR_ADD], "--shape-interp", "those of --shape-factor spectral"),
        (
            [_VAR_ADD, "--integ-method=lnint"],
            "--cheb-grid",
            "the one of --integ-method cheb-weights",
        ),
    ],
)
def test_wl_catalog_tables_rejects(
    tmp_path: Path, real_wl_obs_file_with_meta, generate_args, table, message
):
    """An experiment whose shape factor is not Spectral, for the interpolants, or whose
    redshift integration is not CHEB_WEIGHTS, for the grid, stops the command with a
    message, and nothing is written."""
    exp = tmp_path / "exp.yaml"
    _load_experiment(exp, real_wl_obs_file_with_meta, *generate_args)
    before = exp.read_bytes()

    result = _tables(exp, table)
    assert result.exit_code == 2, result.output
    assert isinstance(result.exception, SystemExit)
    assert message in plain_output(result.output)
    assert exp.read_bytes() == before
    assert not list(tmp_path.glob("*.shape_interp*"))


def test_wl_catalog_cheb_grid_model_redshift(experiment_file: Path):
    """A redshift distribution that depends on the models, as the one of a mock, stops
    the build of the grid with a message."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--integ-method=cheb-weights",
        ],
    )
    assert result.exit_code == 0, result.output

    result = _tables(experiment_file, "--cheb-grid")
    assert result.exit_code == 2, result.output
    assert "depends on the models" in plain_output(result.output)


def test_wl_catalog_tables_bad_experiment(tmp_path: Path, real_wl_obs_file_with_meta):
    """An experiment file without the .yaml suffix, or without its dataset file, is a
    CLI error."""
    exp = tmp_path / "exp.yaml"
    _load_experiment(exp, real_wl_obs_file_with_meta, _VAR_ADD)

    other = tmp_path / "exp.txt"
    other.write_bytes(exp.read_bytes())
    result = _tables(other, "--cheb-grid")
    assert result.exit_code == 2, result.output
    assert "Invalid experiment file suffix" in plain_output(result.output)

    exp.with_suffix(".dataset.gvar").unlink()
    result = _tables(exp, "--cheb-grid")
    assert result.exit_code == 2, result.output
    assert "has no dataset file" in plain_output(result.output)


def test_wl_catalog_tables_file_errors(
    tmp_path: Path, real_wl_obs_file_with_meta, monkeypatch
):
    """An interpolants file that cannot be created is a CLI error, found before the
    build. One that cannot be assembled after the build, and a file of the experiment
    that cannot be replaced, stop the command with a message and exit code 1."""
    no_create = tmp_path / "no_create.yaml"
    _load_experiment(no_create, real_wl_obs_file_with_meta, _SPECTRAL)
    tables = shape_interp_tables_path(no_create, None)
    tables.with_name(tables.name + ".records").mkdir()
    result = _tables(no_create, "--shape-interp")
    assert result.exit_code == 2, result.output
    assert isinstance(result.exception, SystemExit)

    no_close = tmp_path / "no_close.yaml"
    _load_experiment(no_close, real_wl_obs_file_with_meta, _SPECTRAL)
    shape_interp_tables_path(no_close, None).mkdir()
    before = no_close.read_bytes()
    result = _tables(no_close, "--shape-interp")
    assert result.exit_code == 1, result.output
    assert "Cannot write the interpolants file" in plain_output(result.output)
    assert no_close.read_bytes() == before

    no_replace = tmp_path / "no_replace.yaml"
    _load_experiment(no_replace, real_wl_obs_file_with_meta, _VAR_ADD)
    os_replace = os.replace
    calls: list[str] = []

    def replace_once(src, dst):
        calls.append(Path(dst).name)
        if len(calls) > 1:
            raise PermissionError(errno.EACCES, "Permission denied")
        os_replace(src, dst)

    monkeypatch.setattr("numcosmo_py.app.wl_catalog.os.replace", replace_once)
    result = _tables(no_replace, "--cheb-grid")
    assert result.exit_code == 1, result.output
    output = plain_output(result.output)
    assert "Cannot replace no_replace.yaml" in output
    assert "no_replace.dataset.gvar" in output
    assert calls == ["no_replace.dataset.gvar", "no_replace.yaml"]


_FREE_POP_N_GALAXIES = 4


def test_wl_catalog_shape_interp_free_pop(tmp_path: Path):
    """A free population parameter of the experiment is a variable of its interpolants,
    over its limits: -2 ln L at two values of sigma agrees with the integrals within the
    tolerance of the interpolants. The catalog has _FREE_POP_N_GALAXIES galaxies: the
    build of tables over the default range of sigma takes about a second per galaxy."""
    small_obs_file = _build_real_wl_obs(
        tmp_path, "small_wl_obs.gvar", with_meta=True, n=_FREE_POP_N_GALAXIES
    )
    args = [
        _SPECTRAL,
        "--shape-dist=gauss sigma=0.3",
        "--parameter-list=NcGalaxyShapePop:sigma",
    ]
    exp = tmp_path / "exp.yaml"
    exp_integ = tmp_path / "exp_integ.yaml"
    _load_experiment(exp, small_obs_file, *args)
    _load_experiment(exp_integ, small_obs_file, *args)

    result = _tables(exp, "--shape-interp")
    assert result.exit_code == 0, result.output

    obs = _experiment_data(exp).peek_obs()
    interps = [obs.peek_shape_interp(i) for i in range(obs.len())]
    assert all(gsi.get_n_pop() == 1 for gsi in interps)
    # The interpolants with a population variable are compressed (interp-compress-frac)
    tensors = [gsi.peek_tensor() for gsi in interps]
    assert any(
        st.get_panel_format(p) == Ncm.SpectralTensorPanelFormat.TUCKER
        for st in tensors
        for p in range(st.get_n_panels())
    )

    m2lnL = {}
    for name, exp_file in [("tables", exp), ("integ", exp_integ)]:
        ser = Ncm.Serialize.new(Ncm.SerializeOpt.CLEAN_DUP)
        ser.from_binfile(exp_file.with_suffix(".dataset.gvar").as_posix())
        exp_dict = ser.dict_str_from_yaml_file(exp_file.as_posix())
        likelihood = cast(Ncm.Likelihood, exp_dict.get("likelihood"))
        mset = cast(Ncm.MSet, exp_dict.get("model-set"))
        pindex = mset.param_get_by_full_name("NcGalaxyShapePop:sigma")
        assert pindex is not None
        assert mset.param_get_ftype(pindex.mid, pindex.pid) == Ncm.ParamType.FREE
        mset.prepare_fparam_map()
        m2lnL[name] = []
        for sigma in [0.3, 0.6]:
            mset.param_set(pindex.mid, pindex.pid, sigma)
            m2lnL[name].append(likelihood.m2lnL_val(mset))

    # Each galaxy's ln P differs by at most interp-abstol (1e-5) from the integral's.
    assert m2lnL["tables"] == pytest.approx(
        m2lnL["integ"], rel=0.0, abs=2.0 * _FREE_POP_N_GALAXIES * 1.0e-5
    )


def test_cluster_wl_load_app_catalog_with_tables(tmp_path: Path):
    """A catalog that already has tables stops cluster-wl-load with a message: an
    experiment is generated from a catalog without tables."""
    small_obs_file = _build_real_wl_obs(
        tmp_path, "small_wl_obs.gvar", with_meta=True, n=_FREE_POP_N_GALAXIES
    )
    exp = tmp_path / "exp.yaml"
    _load_experiment(
        exp,
        small_obs_file,
        _SPECTRAL,
        "--shape-dist=gauss sigma=0.3",
        "--integ-method=cheb-weights",
    )
    assert _tables(exp, "--shape-interp", "--cheb-grid").exit_code == 0

    # The catalog of the experiment, written next to its interpolants file
    with_tables = tmp_path / "with_tables.gvar"
    obs = _experiment_data(exp).peek_obs()
    Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED).to_binfile(
        obs, with_tables.as_posix()
    )

    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            (tmp_path / "other.yaml").as_posix(),
            f"--data-file={with_tables.as_posix()}",
        ],
    )
    assert result.exit_code == 2, result.output
    assert isinstance(result.exception, SystemExit)
    assert (
        "already has tables (shape interpolants and a Chebyshev grid)"
        in plain_output(result.output)
    )
    assert not (tmp_path / "other.yaml").exists()


def test_shape_interp_range_gen():
    """Each range of --shape-interp-range builds its NcGalaxyShapeInterpRange."""
    const = ShapeInterpRangeGen.CONST.model_cls.from_args(["g_max=0.1"]).get_range()
    halo = ShapeInterpRangeGen.HALO.model_cls.from_args(["n_cdelta=5"]).get_range()
    assert isinstance(const, Nc.GalaxyShapeInterpRangeConst)
    assert const.get_g_max() == 0.1
    assert isinstance(halo, Nc.GalaxyShapeInterpRangeHalo)
    assert halo.get_n_cdelta() == 5
    assert ShapeInterpRangeGen.get_help_metavar() == "[const|halo]"
    assert "ShapeInterpRangeGenHalo" in ShapeInterpRangeGen.get_help_text()


def _load_dataset_and_mset(experiment_file: Path) -> tuple[Ncm.Dataset, Ncm.MSet]:
    """The dataset and the model set written by a generate command."""
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    dataset = cast(
        Ncm.Dataset,
        ser.from_binfile(experiment_file.with_suffix(".dataset.gvar").as_posix()),
    )
    exp = cast(Ncm.ObjDictStr, ser.dict_str_from_yaml_file(experiment_file.as_posix()))
    mset = cast(Ncm.MSet, exp.peek("model-set"))
    return dataset, mset


@pytest.mark.parametrize(
    "binned, est_type",
    [
        ("delta_sigma", Nc.GalaxyWLBinnedEstimatorDeltaSigma),
        ("gt", Nc.GalaxyWLBinnedEstimatorGt),
        ("gt error_type=shape_noise beta_weighted=true", Nc.GalaxyWLBinnedEstimatorGt),
    ],
)
def test_cluster_wl_app_generate_binned(experiment_file, binned, est_type):
    """--binned replaces the per-galaxy likelihood by NcDataClusterWLBinned, with the
    Gaussian scatter in the model set and only the mass free by default."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            f"--binned={binned}",
            "--summary",
            "--seed=7",
        ],
    )
    assert result.exit_code == 0, result.output
    assert "Binned profile" in plain_output(result.output)

    dataset, mset = _load_dataset_and_mset(experiment_file)
    data = dataset.get_data(0)
    assert isinstance(data, Nc.DataClusterWLBinned)
    assert isinstance(data.peek_estimator(), est_type)
    assert isinstance(data.peek_binned().peek_source().peek_pz(0), Nc.GalaxyPz)
    assert not data.get_exact()
    assert 1 <= data.get_length() <= 8
    assert data.peek_binned().has_members()

    assert isinstance(
        mset.peek(Nc.GalaxyWLBinnedScatter.id()), Nc.GalaxyWLBinnedScatterGauss
    )
    mset.prepare_fparam_map()
    assert mset.fparams_len() == 1
    assert mset.fparam_full_name(0) == "NcHaloMassSummary:log10MDelta"

    result = runner.invoke(app, ["run", "fit", experiment_file.as_posix()])
    assert result.exit_code == 0, result.output


def test_cluster_wl_app_generate_binned_edges_exact(experiment_file):
    """Explicit edges and the exact model."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl",
            experiment_file.as_posix(),
            "--binned=delta_sigma edges=0.5,1.0,2.0 exact=true",
            "--seed=7",
        ],
    )
    assert result.exit_code == 0, result.output

    dataset, mset = _load_dataset_and_mset(experiment_file)
    data = dataset.get_data(0)
    assert isinstance(data, Nc.DataClusterWLBinned)
    assert data.get_exact()
    binned = data.peek_binned()
    np.testing.assert_allclose(
        binned.get_column("r_lo").dup_array(), [0.5, 1.0], rtol=1e-12
    )
    np.testing.assert_allclose(
        binned.get_column("r_hi").dup_array(), [1.0, 2.0], rtol=1e-12
    )
    assert np.isfinite(data.m2lnL_val(mset))


def test_cluster_wl_app_load_binned_mask(experiment_file, real_wl_obs_file_with_meta):
    """--mask restricts the galaxies of the binned profile."""
    args = [
        "generate",
        "cluster-wl-load",
        experiment_file.as_posix(),
        f"--data-file={real_wl_obs_file_with_meta.as_posix()}",
        "--binned=gt n_bins=2",
        "--r-min=0.05",
        "--r-max=2.0",
    ]
    counts = []
    for extra in ([], ["--mask={kind: column, column: z, max: 1.0}"]):
        result = runner.invoke(app, args + extra)
        assert result.exit_code == 0, result.output
        dataset, _ = _load_dataset_and_mset(experiment_file)
        binned = dataset.get_data(0).peek_binned()
        counts.append(binned.peek_members().len())

    assert 0 < counts[1] < counts[0]


def test_cluster_wl_app_load_binned(experiment_file, real_wl_obs_file_with_meta):
    """--binned on a catalog: the redshifts are the p(z) of the catalog,
    and the shape factor need not follow the convention of the catalog."""
    result = runner.invoke(
        app,
        [
            "generate",
            "cluster-wl-load",
            experiment_file.as_posix(),
            f"--data-file={real_wl_obs_file_with_meta.as_posix()}",
            "--binned=gt n_bins=2 error_type=shape_noise",
            "--r-min=0.05",
            "--r-max=2.0",
            "--summary",
        ],
    )
    assert result.exit_code == 0, result.output
    assert "Binned profile" in plain_output(result.output)

    dataset, mset = _load_dataset_and_mset(experiment_file)
    data = dataset.get_data(0)
    assert isinstance(data, Nc.DataClusterWLBinned)
    assert isinstance(data.peek_binned().peek_source().peek_pz(0), Nc.GalaxyPz)
    assert data.get_length() <= 2
    assert np.isfinite(data.m2lnL_val(mset))


@pytest.mark.parametrize(
    "args",
    [
        ["--binned=bogus"],
        ["--binned="],
        ["--binned=delta_sigma bogus_key=1"],
        ["--binned=delta_sigma edges=1.0,0.5"],
        ["--binned=delta_sigma edges=1.0"],
        ["--binned=gt error_type=bogus"],
        ["--binned=delta_sigma", "--parameter-list=NcHaloPosition:ra"],
    ],
)
def test_cluster_wl_app_generate_binned_bad(experiment_file, args):
    """Malformed --binned options and freeing the centre with --binned are rejected."""
    result = runner.invoke(
        app, ["generate", "cluster-wl", experiment_file.as_posix(), *args]
    )
    assert result.exit_code != 0, result.output
    assert not experiment_file.exists()


def test_wl_catalog_tables_functions_file(tmp_path: Path):
    """The command writes the functions file of the experiment again with the dataset
    and experiment files. An experiment with a free parameter of the Beta population
    has a functions file with entries, whose object names follow those of the
    experiment file: after the build the three files are read with one serializer and
    the functions are the same."""
    small_obs_file = _build_real_wl_obs(
        tmp_path, "small_wl_obs.gvar", with_meta=True, n=_FREE_POP_N_GALAXIES
    )
    exp = tmp_path / "exp.yaml"
    _load_experiment(
        exp,
        small_obs_file,
        _SPECTRAL,
        "--shape-dist=beta alpha=1.8 beta=2.1",
        "--parameter-list=NcGalaxyShapePop:alpha",
    )
    _, _, _, functions = _read_experiment_files(exp)
    n_functions = functions.len()
    assert n_functions > 0

    result = _tables(exp, "--cheb-grid")
    assert result.exit_code == 0, result.output
    assert not list(tmp_path.glob("*.tmp"))

    _, dataset, _, functions = _read_experiment_files(exp)
    assert functions.len() == n_functions
    assert all(
        isinstance(functions.get(i), Ncm.MSetFunc) for i in range(functions.len())
    )
    data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))
    assert data.peek_obs().peek_cheb_grid() is not None


def test_wl_catalog_tables_builders_file(tmp_path: Path, real_wl_obs_file_with_meta):
    """The command writes the builders file of an experiment that has one again, before
    the other files, as it is read: the four files are read with one serializer after
    the build."""
    exp = tmp_path / "exp.yaml"
    _load_experiment(exp, real_wl_obs_file_with_meta, _SPECTRAL)
    _, dataset, exp_dict, functions = _read_experiment_files(exp)

    model_builder = Ncm.ModelBuilder.new(
        Ncm.Model, "NcmTestWLTablesBuilderModel", "Model created by a builder"
    )
    model_builder.add_sparam("p_1", "p1", 0.0, 1.0, 0.1, 0.0, 0.5, Ncm.ParamType.FIXED)
    builders = Ncm.ObjDictStr.new()
    builders.add("NcmTestWLTablesBuilderModel", model_builder)

    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    ser.dict_str_to_yaml_file(builders, exp.with_suffix(".builders.yaml").as_posix())
    ser.to_binfile(dataset, exp.with_suffix(".dataset.gvar").as_posix())
    ser.dict_str_to_yaml_file(exp_dict, exp.as_posix())
    ser.array_to_yaml_file(functions, exp.with_suffix(".functions.yaml").as_posix())

    result = _tables(exp, "--cheb-grid")
    assert result.exit_code == 0, result.output
    assert not list(tmp_path.glob("*.tmp"))

    builders_read, dataset, _, _ = _read_experiment_files(exp)
    assert builders_read is not None
    assert isinstance(
        builders_read.get("NcmTestWLTablesBuilderModel"), Ncm.ModelBuilder
    )
    data = cast(Nc.DataClusterWLFactor, dataset.get_data(0))
    assert data.peek_obs().peek_cheb_grid() is not None
