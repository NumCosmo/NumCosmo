#
# wl_catalog.py
#
# Fri Nov 13 2026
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
# with this program. If not, see <http://www.gnu.org/licenses/>.

"""NumCosmo APP commands that build the tables of weak lensing catalogs."""

from __future__ import annotations

import dataclasses
import os
import shlex
import time
from pathlib import Path
from typing import Annotated, cast

import typer
from gi.repository import GLib
from rich.console import Console

from numcosmo_py import Nc, Ncm
from numcosmo_py.experiments.cluster_wl import ShapeInterpRangeGen


def shape_interp_tables_path(experiment: Path, position: int | None = None) -> Path:
    """The interpolants file of the experiment file EXPERIMENT.

    Its .yaml suffix is replaced by .shape_interp.gvar, or by
    .shape_interp.POSITION.gvar for the data object at POSITION of the dataset when the
    experiment has several catalogs.
    """
    suffix = "" if position is None else f".{position}"
    return experiment.with_name(f"{experiment.stem}.shape_interp{suffix}.gvar")


def parse_shape_interp_range(range_str: str) -> Nc.GalaxyShapeInterpRange:
    """Parse a --shape-interp-range string into its range object.

    Raises:
        typer.BadParameter: Empty string, unknown type or invalid arguments.
    """
    range_list = shlex.split(range_str)
    if not range_list:
        raise typer.BadParameter("empty --shape-interp-range")
    range_type = range_list.pop(0)
    try:
        # Lookup by value; mypy checks it against the (value, model_cls)
        # signature that builds the members.
        range_gen = ShapeInterpRangeGen(range_type)  # type: ignore[call-arg]
        return range_gen.model_cls.from_args(range_list).get_range()
    except ValueError as e:
        raise typer.BadParameter(str(e), param_hint="--shape-interp-range") from e


@dataclasses.dataclass(frozen=True)
class _ExperimentObjects:
    """The objects of the files of an experiment, in the order they are read.

    One serializer reads the builders file, the dataset file, the experiment file and
    the functions file in this order, and names the objects in that order: the files
    are written again together, in the same order, with one serializer.
    """

    builders: Ncm.ObjDictStr | None
    dataset: Ncm.Dataset
    exp: Ncm.ObjDictStr
    functions: Ncm.ObjArray | None


@dataclasses.dataclass(kw_only=True)
class TablesWLCatalog:
    """Build the tables of the weak lensing catalogs of an experiment.

    Reads the experiment EXPERIMENT written by ``numcosmo generate cluster-wl-load`` or
    ``cluster-wl`` (the file EXPERIMENT, its ``.dataset.gvar`` and, when present, its
    ``.functions.yaml`` and ``.builders.yaml``), builds the tables chosen, at least one,
    for every NcDataClusterWLFactor of its dataset, and writes the files of the
    experiment again. The tables are built with the model set of the experiment, in
    parallel with OMP_NUM_THREADS threads, for every row of each catalog, whether or not
    the data object has a row selection. The two tables are independent, and one call
    builds both. A catalog that already has a table chosen stops the command.

    --shape-interp builds the interpolant of ln P(eps_obs | g) of every galaxy with the
    NcGalaxyShapeFactorSpectral and the shape population of the experiment. A free
    parameter of the population is a variable of the interpolants over its limits, so
    the experiment lists it in --parameter-list when it is generated. The interpolants
    are written to the file EXPERIMENT with the suffix ``.shape_interp.gvar`` in place
    of ``.yaml``, and the dataset file stores the bare name of that file: the files of
    the experiment move together. Each interpolant covers |g| up to the smaller of
    interp_g_max of the shape factor and the value of --shape-interp-range for its
    galaxy, and a shear above it is evaluated by the integral.

    --cheb-grid builds the CHEB_WEIGHTS redshift grid of every galaxy for the cluster
    redshift of the experiment, stored in the dataset file. It needs ``--integ-method
    cheb-weights`` and a redshift distribution that does not depend on the models, as
    the per-galaxy p(z) of a catalog loaded by ``cluster-wl-load``.
    """

    experiment: Annotated[
        Path,
        typer.Argument(
            help="Path of the experiment file (.yaml).", exists=True, readable=True
        ),
    ]

    shape_interp: Annotated[
        bool,
        typer.Option(
            "--shape-interp",
            help="Build the shape interpolants of the galaxies.",
            rich_help_panel="Tables",
        ),
    ] = False

    cheb_grid: Annotated[
        bool,
        typer.Option(
            "--cheb-grid",
            help="Build the CHEB_WEIGHTS redshift grid of the galaxies.",
            rich_help_panel="Tables",
        ),
    ] = False

    shape_interp_range: Annotated[
        str | None,
        typer.Option(
            help=(
                ShapeInterpRangeGen.get_help_text()
                + " The largest |g| the interpolant of each galaxy covers. Default: "
                "interp_g_max of the shape factor for every galaxy. Only with "
                "--shape-interp."
            ),
            metavar=ShapeInterpRangeGen.get_help_metavar(),
            rich_help_panel="Range of the shape interpolants",
        ),
    ] = None

    def _check_options(self) -> Nc.GalaxyShapeInterpRange | None:
        """Reject an invalid experiment name, no table, or a range without interpolants.

        Returns:
            The range object of --shape-interp-range, or None without the option.
        """
        if self.experiment.suffix != ".yaml":
            raise typer.BadParameter(
                f"Invalid experiment file suffix: {self.experiment.suffix}"
            )
        if not (self.cheb_grid or self.shape_interp):
            raise typer.BadParameter(
                "choose at least one table: --cheb-grid, --shape-interp"
            )
        if self.shape_interp_range is None:
            return None
        if not self.shape_interp:
            raise typer.BadParameter(
                "--shape-interp-range applies only to --shape-interp"
            )
        return parse_shape_interp_range(self.shape_interp_range)

    def _load_experiment(self) -> _ExperimentObjects:
        """Read the files of the experiment with one serializer.

        Raises:
            typer.BadParameter: The experiment has no dataset file.
        """
        ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
        dataset_file = self.experiment.with_suffix(".dataset.gvar")
        builders_file = self.experiment.with_suffix(".builders.yaml")
        functions_file = self.experiment.with_suffix(".functions.yaml")
        builders: Ncm.ObjDictStr | None = None
        functions: Ncm.ObjArray | None = None

        if not dataset_file.exists():
            raise typer.BadParameter(
                f"the experiment has no dataset file {dataset_file.name}"
            )

        # The models of a builders file exist before the files that use them are read.
        if builders_file.exists():
            builders = ser.dict_str_from_yaml_file(builders_file.absolute().as_posix())
            # NcmObjDictStr is not iterable; keys() is its only key listing.
            for name in builders.keys():  # noqa: SIM118
                cast(Ncm.ModelBuilder, builders.get(name)).create()

        dataset = ser.from_binfile(dataset_file.absolute().as_posix())
        exp = ser.dict_str_from_yaml_file(self.experiment.absolute().as_posix())
        assert isinstance(dataset, Ncm.Dataset)

        if functions_file.exists():
            functions = ser.array_from_yaml_file(functions_file.absolute().as_posix())

        return _ExperimentObjects(
            builders=builders, dataset=dataset, exp=exp, functions=functions
        )

    def _check_data(self, position: int, data: Nc.DataClusterWLFactor, mset) -> None:
        """Reject a data object that cannot receive the tables chosen.

        Raises:
            typer.BadParameter: A shape factor other than Spectral, a redshift
                integration other than CHEB_WEIGHTS or that depends on the models, or
                a catalog that already has a table chosen.
        """
        which = f"the data object {position} of the experiment"
        obs = data.peek_obs()

        if self.shape_interp:
            shape_factor = data.props.shape_factor
            if not isinstance(shape_factor, Nc.GalaxyShapeFactorSpectral):
                raise typer.BadParameter(
                    f"{which} has the shape factor {type(shape_factor).__name__}; "
                    "the shape interpolants are those of --shape-factor spectral"
                )
            if obs.props.shape_interp is not None:
                raise typer.BadParameter(
                    f"the catalog of {which} already has shape interpolants"
                )

        if self.cheb_grid:
            redshift_factor = data.props.redshift_factor
            if data.get_integ_method() != Nc.DataClusterWLIntegMethod.CHEB_WEIGHTS:
                raise typer.BadParameter(
                    f"{which} has the redshift integration "
                    f"{data.get_integ_method().value_nick}; the Chebyshev grid is the "
                    "one of --integ-method cheb-weights"
                )
            redshift_factor.prepare(mset)
            if redshift_factor.get_hash() != 0:
                raise typer.BadParameter(
                    f"the redshift distribution {type(redshift_factor).__name__} of "
                    f"{which} depends on the models; the Chebyshev grid is built only "
                    "for one that does not"
                )
            if obs.peek_cheb_grid() is not None:
                raise typer.BadParameter(
                    f"the catalog of {which} already has a Chebyshev grid"
                )

    def __post_init__(self) -> None:
        """Build the tables chosen and write the experiment again.

        Raises:
            typer.BadParameter: Invalid experiment file, no table chosen, a range
                without interpolants, or an experiment that cannot receive a table
                chosen.
        """
        Ncm.cfg_init()
        shape_interp_range = self._check_options()

        objs = self._load_experiment()
        dataset = objs.dataset
        mset = objs.exp.peek("model-set")
        assert isinstance(mset, Ncm.MSet)
        mset.prepare_fparam_map()

        targets = [
            (position, data)
            for position in range(dataset.get_length())
            if isinstance(data := dataset.get_data(position), Nc.DataClusterWLFactor)
        ]
        if not targets:
            raise typer.BadParameter("the experiment has no NcDataClusterWLFactor")
        for position, data in targets:
            self._check_data(position, data, mset)

        # A catalog that several data objects share receives its tables once.
        catalogs: list[Nc.GalaxyWLObs] = []
        built: list[str] = []
        for position, data in targets:
            obs = data.peek_obs()
            if obs not in catalogs:
                catalogs.append(obs)
                if self.shape_interp:
                    tables = shape_interp_tables_path(
                        self.experiment, None if len(targets) == 1 else position
                    )
                    built.append(
                        self._build_shape_interp(mset, data, shape_interp_range, tables)
                    )
                if self.cheb_grid:
                    built.append(self._build_cheb_grid(mset, data))
            # The data object reads the tables of its catalog when it is set again.
            data.set_obs(obs)

        self._write_experiment(objs)

        console = Console()
        console.print(f"Wrote the files of the experiment {self.experiment} with:")
        for line in built:
            console.print(f"  {line}")

    def _build_shape_interp(
        self,
        mset: Ncm.MSet,
        data: Nc.DataClusterWLFactor,
        shape_interp_range: Nc.GalaxyShapeInterpRange | None,
        tables: Path,
    ) -> str:
        """Build the interpolants into their file; return the summary of the build.

        Each interpolant goes to a temporary records file as it is built, and the
        interpolants file is assembled from them: they are never all in memory. The
        catalog then refers to that file.

        Raises:
            typer.BadParameter: The interpolants file cannot be created.
            typer.Exit: The interpolants file cannot be assembled after the build.
        """
        obs = data.peek_obs()
        g_max = cast(
            Nc.GalaxyShapeFactorSpectral, data.props.shape_factor
        ).get_interp_g_max()
        t_start = time.perf_counter()
        try:
            si = Nc.GalaxyWLObsShapeInterp.create_empty(
                tables.absolute().as_posix(), obs.len()
            )
        except GLib.Error as e:
            raise typer.BadParameter(e.message) from e
        n_below = data.build_shape_interp(mset, shape_interp_range, si)
        try:
            si.close()
        except GLib.Error as e:
            Console().print(f"Cannot write the interpolants file: {e.message}")
            raise typer.Exit(code=1) from e
        obs.set_shape_interp(si)

        return (
            f"{tables.name}: interpolants of {obs.len()} galaxies, {n_below} with a "
            f"range below interp_g_max = {g_max:g}, built in "
            f"{time.perf_counter() - t_start:.1f} s"
        )

    def _build_cheb_grid(self, mset: Ncm.MSet, data: Nc.DataClusterWLFactor) -> str:
        """Build the grid into the catalog; return the summary of the build."""
        obs = data.peek_obs()
        t_start = time.perf_counter()
        data.write_cheb_grid(mset, obs)
        grid = obs.peek_cheb_grid()
        assert grid is not None

        return (
            f"Chebyshev grid of {grid.len()} galaxies for z_cl = {grid.get_z_cl()}, "
            f"built in {time.perf_counter() - t_start:.1f} s"
        )

    def _write_experiment(self, objs: _ExperimentObjects) -> None:
        """Write the files of the experiment with one serializer.

        Each file refers to the objects of the files before it by the names that one
        serializer gives them, so they are written together, in the order they are
        read. They are written under temporary names in the directory of the experiment
        and renamed at the end.
        """
        ser = Ncm.Serialize.new(Ncm.SerializeOpt.KEEP_SHARED)
        renames: list[tuple[Path, Path]] = []

        def tmp_name(suffix: str) -> str:
            final = self.experiment.with_suffix(suffix).absolute()
            tmp = final.with_name(final.name + ".tmp")
            renames.append((tmp, final))
            return tmp.as_posix()

        if objs.builders is not None:
            ser.dict_str_to_yaml_file(objs.builders, tmp_name(".builders.yaml"))
        ser.to_binfile(objs.dataset, tmp_name(".dataset.gvar"))
        ser.dict_str_to_yaml_file(objs.exp, tmp_name(".yaml"))
        if objs.functions is not None:
            ser.array_to_yaml_file(objs.functions, tmp_name(".functions.yaml"))

        replaced: list[str] = []
        for tmp, final in renames:
            try:
                os.replace(tmp, final)
            except OSError as e:
                Console().print(
                    f"Cannot replace {final.name}: {e.strerror}. Replaced before it: "
                    f"{', '.join(replaced) if replaced else 'no file'}. The experiment "
                    "loads only with every file replaced or none."
                )
                raise typer.Exit(code=1) from e
            replaced.append(final.name)
