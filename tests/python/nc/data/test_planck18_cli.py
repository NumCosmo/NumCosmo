#
# test_planck18_cli.py
#
# Mon September 01 2026
# Copyright  2026  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# test_planck18_cli.py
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

"""Generating and evaluating a Planck 2018 experiment through the CLI.

The subject is #NcDataPlanckLKL -- construction, properties, filename resolution, the
Boltzmann hookup and the likelihood evaluation -- which nothing else reaches; the CLI is
only the driver. Split out of test_numcosmo_app.py, which is marked ``app`` as a whole so
the default runs skip its parallel MCMC tests, leaving that surface uninstrumented. These
need no Planck data files and take a few seconds.

It lives here rather than beside the other CLI tests because conftest gates on
``"app" in item.keywords``, and pytest puts a test's directory names in its keywords: any
file under tests/python/numcosmo_py/app/ is gated whether or not it carries the marker.
"""

from pathlib import Path

import pytest
from typer.testing import CliRunner

pytest.importorskip("astropy")
pytest.importorskip("getdist")
# flake8: noqa: E402

from numcosmo_py import Ncm
from numcosmo_py.app import app
from numcosmo_py.app.generate import Planck18Types

runner = CliRunner()


@pytest.fixture(name="planck18_type", params=[e.value for e in Planck18Types])
def fixture_planck18_type(request) -> str:
    """Return planck18 type."""
    return request.param


def test_generate_planck(tmp_path: Path, planck18_type):
    """Generate a Planck 2018 experiment file."""
    tmp_file = tmp_path / "planck_generated1.yaml"

    result = runner.invoke(
        app,
        ["generate", "planck18", tmp_file.as_posix(), "--data-type", planck18_type],
    )

    if result.exit_code != 0:
        raise result.exception


def test_generate_planck_test(tmp_path: Path, planck18_type):
    """Generate a Planck 2018 experiment file and evaluate it."""
    tmp_file = tmp_path / "planck_generated2.yaml"

    result = runner.invoke(
        app,
        ["generate", "planck18", tmp_file.as_posix(), "--data-type", planck18_type],
    )

    if result.exit_code != 0:
        raise result.exception

    result = runner.invoke(app, ["run", "test", tmp_file.as_posix()])

    if result.exit_code != 0:
        raise result.exception


def _load_experiment(path: Path) -> Ncm.ObjDictStr:
    """Read back a generated experiment with its dataset."""
    ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
    ser.from_binfile(path.with_suffix(".dataset.gvar").as_posix())
    return ser.dict_str_from_yaml_file(path.as_posix())


@pytest.mark.parametrize(
    "options,n_blocks,highl",
    [
        ([], 3, True),
        (["--no-lowe"], 2, True),
        (["--no-lowe", "--no-lowl"], 1, True),
        (["--no-highl", "--no-lowe"], 1, False),
    ],
)
def test_generate_planck_block_options(
    tmp_path: Path, planck18_type, options, n_blocks, highl
):
    """The block options select the likelihoods; without high-l only A_planck is free."""
    tmp_file = tmp_path / "planck_blocks.yaml"

    result = runner.invoke(
        app,
        ["generate", "planck18", tmp_file.as_posix(), "--data-type", planck18_type]
        + options,
    )
    if result.exit_code != 0:
        raise result.exception

    experiment = _load_experiment(tmp_file)
    likelihood = experiment.peek("likelihood")
    mset = experiment.peek("model-set")
    assert likelihood.peek_dataset().get_ndata() == n_blocks
    planck_model = mset.peek_by_name("NcPlanckFI")
    free = [
        planck_model.param_name(i)
        for i in range(planck_model.len())
        if planck_model.param_get_ftype(i) == Ncm.ParamType.FREE
    ]
    assert (free == ["A_planck"]) != highl


def test_generate_planck_no_block(tmp_path: Path):
    """Turning every block off is a usage error."""
    tmp_file = tmp_path / "planck_none.yaml"

    result = runner.invoke(
        app,
        [
            "generate",
            "planck18",
            tmp_file.as_posix(),
            "--no-lowl",
            "--no-lowe",
            "--no-highl",
        ],
    )

    assert result.exit_code != 0
    assert not tmp_file.exists()


def test_generate_planck_running(tmp_path: Path):
    """--n-run-length frees the running coefficients of the power law."""
    tmp_file = tmp_path / "planck_running.yaml"

    result = runner.invoke(
        app, ["generate", "planck18", tmp_file.as_posix(), "--n-run-length", "1"]
    )
    if result.exit_code != 0:
        raise result.exception

    mset = _load_experiment(tmp_file).peek("model-set")
    names = [mset.fparam_name(i) for i in range(mset.fparams_len())]
    assert "n_run_0" in names
    assert "n_run_1" not in names


def test_generate_planck_power_law_reion(tmp_path: Path):
    """--reion-model power-law frees z_end and alpha in place of z_re."""
    tmp_file = tmp_path / "planck_power_law_reion.yaml"

    result = runner.invoke(
        app,
        ["generate", "planck18", tmp_file.as_posix(), "--reion-model", "power-law"],
    )
    if result.exit_code != 0:
        raise result.exception

    mset = _load_experiment(tmp_file).peek("model-set")
    names = [mset.fparam_name(i) for i in range(mset.fparams_len())]
    assert "z_end" in names
    assert "alpha" in names
    assert "z_re" not in names


def test_generate_planck_running_other_model(tmp_path: Path):
    """--n-run-length with a primordial model other than the power law is an error."""
    tmp_file = tmp_path / "planck_running_2f.yaml"

    result = runner.invoke(
        app,
        [
            "generate",
            "planck18",
            tmp_file.as_posix(),
            "--prim-model",
            "two-fluids",
            "--n-run-length",
            "1",
        ],
    )

    assert result.exit_code != 0
    assert not tmp_file.exists()
