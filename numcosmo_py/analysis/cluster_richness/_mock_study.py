#
# _mock_study.py
#
# Copyright (C) 2025 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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

"""MockStudy class for mock data generation and analysis.

This module provides tools for generating mock realizations from a fiducial
model and analyzing them to assess parameter biases and uncertainties.
"""

from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table
from rich.console import Console, Group
from rich.live import Live
from rich.panel import Panel
from rich.table import Table as RichTable

from numcosmo_py import Nc, Ncm

from ._analyzer import ClusterData, CutAnalyzer
from ._database import BestfitDatabase
from ._parameters import (
    CutAnalysisResult,
    dup_model,
    get_model_param_names,
    model_params_as_list,
    model_params_to_dict,
)
from ._utils import PARAM_FORMAT


def _get_default_console() -> Console:
    """Get or create the default console instance.

    :return: Default Console instance
    """
    return Console()


class MockStudy:
    """Generate mocks from a fiducial model and analyze them with CutAnalyzer."""

    def __init__(
        self,
        model_fiducial: Nc.ClusterMassRichness,
        data: ClusterData,
        cuts: list[float],
        compute_mcmc: bool = False,
        compute_bootstrap: bool = False,
        n_mocks: int = 100,
        n_bootstrap: int = 100,
        n_mcmc_steps: int = 400,
        n_mcmc_burnin: int = 150,
        file_prefix: str | None = None,
        base_dir: Path | None = None,
        verbose: bool = True,
        fiducial_results: dict[float, CutAnalysisResult] | None = None,
        db_path: Path = Path("bestfits.db"),
        recompute: bool = False,
        console: Console | None = None,
        ignore_truncation: bool = False,
    ):
        """Initialize mock study.

        :param model_fiducial: Fiducial model to generate mocks from
        :param data: ClusterData with lnM, z, lnR, sigma_lnR (template for mock
            generation)
        :param cuts: List of richness cuts to analyze
        :param compute_mcmc: Whether to compute MCMC results (default: False)
        :param compute_bootstrap: Whether to compute bootstrap results (default: False)
        :param n_mocks: Number of mocks to generate (default: 100)
        :param n_bootstrap: Number of bootstrap resamples per analysis (default: 100)
        :param n_mcmc_steps: Number of MCMC steps per analysis (default: 400)
        :param n_mcmc_burnin: Number of MCMC burn-in steps to discard (default: 150)
        :param file_prefix: If provided, pass seed-based prefix to CutAnalyzer for
            saving data (default: None)
        :param base_dir: Base directory for output files (default: None, uses current
            dir)
        :param verbose: Whether to print progress (default: True)
        :param fiducial_results: Results from real data analysis for GOF comparison
            (default: None)
        :param db_path: Path to SQLite database for bestfit caching (default:
            "bestfits.db")
        :param recompute: Force recomputation of all bestfits, ignoring cached values
            (default: False)
        :param console: Rich console for output (default: None, creates new Console)
        :param ignore_truncation: If True, the mocks are still generated from the
            truncated model and selected by each cut, but fitted with a likelihood
            that ignores the truncation at the cut (default: False)
        """
        self.model_fiducial = model_fiducial
        self.data = data
        self.cuts = cuts
        self.compute_mcmc = compute_mcmc
        self.compute_bootstrap = compute_bootstrap
        self.n_mocks = n_mocks
        self.n_bootstrap = n_bootstrap
        self.n_mcmc_steps = n_mcmc_steps
        self.n_mcmc_burnin = n_mcmc_burnin
        self.file_prefix = file_prefix
        self.base_dir = base_dir if base_dir is not None else Path(".")
        self.mock_results: list[dict[float, CutAnalysisResult]] = []
        self.mock_seeds: list[int] = []
        self.fiducial_results = fiducial_results
        self.verbose = verbose
        # Ensure db_path is in base_dir if it's a relative path
        if not db_path.is_absolute():
            db_path = self.base_dir / db_path
        self.db = BestfitDatabase(db_path)
        self.recompute = recompute
        self.cached_bestfits: dict[tuple[int, float], Nc.ClusterMassRichness] = {}
        self.console = console if console is not None else _get_default_console()
        self.ignore_truncation = ignore_truncation

    def _generate_mock(self, mock_seed: int) -> ClusterData:
        """Generate a single mock realization.

        :param mock_seed: Random seed for reproducible generation
        :return: ClusterData with lnM, z, lnR_mock, and sigma_lnR from fiducial
        """
        # Duplicate fiducial model to avoid modifying it
        cluster_m = dup_model(self.model_fiducial)
        cluster_m["cut"] = np.log(5.0)  # Same initial cut of the real data
        # For mock generation we need the full richness distribution, i.e., we keep all
        # clusters. Setting sample_full_dist to False restricts sampling to the allowed
        # richness range only.
        cluster_m.set_sample_full_dist(False)

        mset = Ncm.MSet.new_array([cluster_m])
        mset.prepare_fparam_map()

        rng = Ncm.RNG.seeded_new(None, int(mock_seed))
        nc_data = Nc.DataClusterMassRich.new()

        lnM_v = Ncm.Vector.new_array(self.data.lnM)
        z_v = Ncm.Vector.new_array(self.data.z)
        rich = Ncm.Vector.new(len(self.data))
        rich.set_zero()
        sigma_lnR_v = Ncm.Vector.new_array(self.data.sigma_lnR)

        nc_data.set_data(lnM_v, z_v, rich, sigma_lnR_v)
        nc_data.resample(mset, rng)

        # Extract resampled data
        lnR_mock = np.array(
            [nc_data.peek_lnR().get(i) for i in range(nc_data.peek_lnR().len())]
        )
        lnM_mock = np.array(
            [nc_data.peek_lnM().get(i) for i in range(nc_data.peek_lnM().len())]
        )
        z_mock = np.array(
            [nc_data.peek_z().get(i) for i in range(nc_data.peek_z().len())]
        )
        sigma_lnR_mock = np.array(
            [
                nc_data.peek_sigma_lnR().get(i)
                for i in range(nc_data.peek_sigma_lnR().len())
            ]
        )

        return ClusterData(
            lnM=lnM_mock, z=z_mock, lnR=lnR_mock, sigma_lnR=sigma_lnR_mock
        )

    def run(self, seed: int | None = None):
        """Run the mock study.

        Generates mocks and analyzes each one, storing results in mock_results.

        :param seed: Random seed for reproducibility (default: None)
        """
        rng = np.random.default_rng(seed)
        mock_seeds = [rng.integers(0, 2**31) for _ in range(self.n_mocks)]

        self.console.print(
            f"[magenta]Running mock study: {self.n_mocks} mocks "
            f"x {len(self.cuts)} cuts[/magenta]"
        )

        # Get parameter names for display
        param_names = get_model_param_names(self.model_fiducial)

        # Initialize tracking for running means
        running_bestfit: dict[float, list[Nc.ClusterMassRichness]] = {
            cut: [] for cut in self.cuts
        }
        running_mcmc: dict[float, list[Nc.ClusterMassRichness]] = {
            cut: [] for cut in self.cuts
        }
        running_mcmc_median: dict[float, list[Nc.ClusterMassRichness]] = {
            cut: [] for cut in self.cuts
        }
        running_bs: dict[float, list[Nc.ClusterMassRichness]] = {
            cut: [] for cut in self.cuts
        }
        running_m2lnL: dict[float, list[float]] = {cut: [] for cut in self.cuts}

        def create_gof_table():
            """Create GOF statistics table updated in real-time."""
            gof_table = RichTable(
                title="GOF: Fiducial m2lnL vs Mock Distribution",
                show_header=True,
                header_style="bold magenta",
            )
            gof_table.add_column("Cut", style="green", width=6)
            gof_table.add_column("Fiducial m2lnL", style="yellow", width=14)
            gof_table.add_column("Mock Mean +/- Std", style="cyan", width=18)
            gof_table.add_column("p-value", style="blue", width=10)
            gof_table.add_column("z-score", style="magenta", width=10)
            gof_table.add_column("n_mocks", style="white", width=8)

            for cut in sorted(self.cuts):
                if self.fiducial_results is None or cut not in self.fiducial_results:
                    continue
                if len(running_m2lnL[cut]) == 0:
                    continue

                fiducial_m2lnL = self.fiducial_results[cut].m2lnL
                mock_m2lnLs = np.array(running_m2lnL[cut])
                mock_mean = np.mean(mock_m2lnLs)
                mock_std = np.std(mock_m2lnLs)
                p_value = np.sum(mock_m2lnLs >= fiducial_m2lnL) / len(mock_m2lnLs)
                z_score = (
                    (fiducial_m2lnL - mock_mean) / mock_std if mock_std > 0 else 0.0
                )

                gof_table.add_row(
                    f"{np.exp(cut):.1f}",
                    f"{fiducial_m2lnL:.2f}",
                    f"{mock_mean:.2f} +/- {mock_std:.2f}",
                    f"{p_value:.4f}",
                    f"{z_score:+.2f}",
                    f"{len(mock_m2lnLs)}",
                )

            return gof_table

        def create_status_table():
            """Create the status table.

            Contains with latest and running mean values for all cuts.
            """
            table = RichTable(
                title="Mock Study Progress",
                show_header=True,
                header_style="bold cyan",
            )
            table.add_column("Cut", style="green", width=4)
            labels = param_names
            table.add_column("Latest: " + ", ".join(labels), style="white")
            table.add_column("Mean: " + ", ".join(labels), style="white")

            # Iterate through all cuts
            for cut in sorted(self.cuts):
                cut_label = f"{np.exp(cut):.1f}"

                if cut in running_bestfit and len(running_bestfit[cut]) > 0:
                    latest_bf = running_bestfit[cut][-1]
                    bf_list = [model_params_as_list(p) for p in running_bestfit[cut]]
                    mean_bf = np.mean(bf_list, axis=0)
                    std_bf = np.std(bf_list, axis=0)
                    table.add_row(
                        cut_label,
                        ", ".join(
                            [
                                f"{val: {PARAM_FORMAT}}"
                                for val in model_params_as_list(latest_bf)
                            ]
                        ),
                        ", ".join(
                            [
                                f"{val: {PARAM_FORMAT}} +/- {err: {PARAM_FORMAT}}"
                                for val, err in zip(mean_bf, std_bf)
                            ]
                        ),
                    )

                if cut in running_mcmc and len(running_mcmc[cut]) > 0:
                    latest_mc = running_mcmc[cut][-1]
                    mc_list = [model_params_as_list(p) for p in running_mcmc[cut]]
                    mean_mc = np.mean(mc_list, axis=0)
                    std_mc = np.std(mc_list, axis=0)
                    table.add_row(
                        "",
                        ", ".join(
                            [
                                f"{val: {PARAM_FORMAT}}"
                                for val in model_params_as_list(latest_mc)
                            ]
                        ),
                        ", ".join(
                            [
                                f"{val: {PARAM_FORMAT}} +/- {err: {PARAM_FORMAT}}"
                                for val, err in zip(mean_mc, std_mc)
                            ]
                        ),
                    )

                if cut in running_mcmc_median and len(running_mcmc_median[cut]) > 0:
                    latest_mc = running_mcmc_median[cut][-1]
                    mc_list = [
                        model_params_as_list(p) for p in running_mcmc_median[cut]
                    ]
                    mean_mc = np.mean(mc_list, axis=0)
                    std_mc = np.std(mc_list, axis=0)
                    table.add_row(
                        "",
                        ", ".join(
                            [
                                f"{val: {PARAM_FORMAT}}"
                                for val in model_params_as_list(latest_mc)
                            ]
                        ),
                        ", ".join(
                            [
                                f"{val: {PARAM_FORMAT}} +/- {err: {PARAM_FORMAT}}"
                                for val, err in zip(mean_mc, std_mc)
                            ]
                        ),
                    )

                if cut in running_bs and len(running_bs[cut]) > 0:
                    latest_bs = running_bs[cut][-1]
                    bs_list = [model_params_as_list(p) for p in running_bs[cut]]
                    mean_bs = np.mean(bs_list, axis=0)
                    std_bs = np.std(bs_list, axis=0)
                    table.add_row(
                        "",
                        ", ".join(
                            [
                                f"{val: {PARAM_FORMAT}}"
                                for val in model_params_as_list(latest_bs)
                            ]
                        ),
                        ", ".join(
                            [
                                f"{val: {PARAM_FORMAT}} +/- {err: {PARAM_FORMAT}}"
                                for val, err in zip(mean_bs, std_bs)
                            ]
                        ),
                    )

            return table

        with Live(console=self.console, refresh_per_second=1) as live:
            # Load existing bestfits from database if not recomputing
            if not self.recompute:
                all_computed_seeds = self.db.get_all_computed_seeds()
                for mock_seed in all_computed_seeds:
                    for cut in self.cuts:
                        bestfit = self.db.get_bestfit(mock_seed, cut)
                        if bestfit:
                            self.cached_bestfits[(mock_seed, cut)] = bestfit
                if all_computed_seeds:
                    self.console.print(
                        f"[cyan]Loaded {len(all_computed_seeds)} seeds from database "
                        f"({self.db.count_entries()} total entries)[/cyan]"
                    )

            for i, mock_seed_int in enumerate(mock_seeds):
                mock_seed = int(mock_seed_int)  # type: ignore
                # Generate mock
                mock_data = self._generate_mock(mock_seed)

                # Create seed-based prefix if file_prefix is provided
                mock_file_prefix = None
                if self.file_prefix is not None:
                    mock_file_prefix = f"{self.file_prefix}_seed{int(mock_seed)}"

                # Analyze with CutAnalyzer
                analyzer = CutAnalyzer(
                    mock_data,
                    self.cuts,
                    n_bootstrap=self.n_bootstrap,
                    n_mcmc_steps=self.n_mcmc_steps,
                    n_mcmc_burnin=self.n_mcmc_burnin,
                    compute_mcmc=self.compute_mcmc,
                    compute_bootstrap=self.compute_bootstrap,
                    file_prefix=mock_file_prefix,
                    base_dir=self.base_dir,
                    sample_desc=f"Mock Seed: {int(mock_seed)}",
                    verbose=False,
                    console=self.console,
                    ignore_truncation=self.ignore_truncation,
                )
                results = analyzer.analyze(model_init=self.model_fiducial)
                self.mock_results.append(results)
                self.mock_seeds.append(mock_seed)

                # Save bestfits to database with transaction wrapping
                for cut in self.cuts:
                    if cut in results:
                        self.db.insert_bestfit(mock_seed, results[cut])

                # Update running means for all cuts
                for cut in self.cuts:
                    if cut in results:
                        running_bestfit[cut].append(results[cut].bestfit)
                        running_mcmc[cut].append(results[cut].mcmc_mean)
                        running_mcmc_median[cut].append(results[cut].mcmc_median)
                        running_bs[cut].append(results[cut].bootstrap_mean)
                        running_m2lnL[cut].append(results[cut].m2lnL)

                # Create display content
                status_table = create_status_table()
                gof_table = create_gof_table()
                progress_text = f"[cyan]Processed {i + 1}/{self.n_mocks} mocks[/cyan]"

                # Combine tables for display
                display_content = Group(
                    Panel(status_table, subtitle=progress_text),
                    Panel(gof_table),
                )

                # Update live display
                live.update(display_content)

        self.console.print("[green]Mock study complete![/green]")

    def save_bestfits_fits(self, filename: Path, overwrite: bool = True) -> Path:
        """Save the mock best-fit parameters of every cut to a FITS file.

        The file has one binary table HDU per cut, named ``CUT_<richness>``
        (e.g. ``CUT_10``, ``CUT_12p5``), with one row per mock and the columns
        ``mock_seed``, ``richness_cut``, ``lnR_cut``, ``n_clusters``, ``m2lnL``
        followed by one column per free parameter. The cut is also stored in the
        header of each cut HDU as ``LNRCUT`` (ln richness) and ``RICHCUT``
        (richness). A final ``TRUTH`` HDU holds a
        single row with the fiducial parameters used to generate the mocks. The
        primary header ``LIKTRUNC`` says whether the fits used the truncated
        likelihood (False when ``ignore_truncation`` was set).

        :param filename: Output FITS file; relative paths are taken in base_dir
        :param overwrite: Whether to overwrite an existing file (default: True)
        :return: The path the file was written to
        """
        filename = Path(filename)
        if not filename.is_absolute():
            filename = self.base_dir / filename

        model = self.model_fiducial
        param_names = [
            model.param_name(i)
            for i in range(model.sparam_len())
            if model.param_get_ftype(i) != Ncm.ParamType.FIXED
        ]
        fiducial = model_params_to_dict(model)

        primary = fits.PrimaryHDU()
        primary.header["NMOCKS"] = (len(self.mock_results), "Number of mocks")
        primary.header["NCUTS"] = (len(self.cuts), "Number of richness cuts")
        primary.header["MODEL"] = (type(model).__name__, "Richness model type")
        primary.header["LIKTRUNC"] = (
            not self.ignore_truncation,
            "Likelihood truncated at the cut",
        )
        hdus: list[fits.PrimaryHDU | fits.BinTableHDU] = [primary]

        for cut in sorted(self.cuts):
            rows = [
                (seed, result[cut])
                for seed, result in zip(self.mock_seeds, self.mock_results)
                if cut in result
            ]
            columns: dict[str, np.ndarray] = {
                "mock_seed": np.array([seed for seed, _ in rows], dtype=np.int64),
                "richness_cut": np.full(len(rows), np.exp(cut), dtype=np.float64),
                "lnR_cut": np.full(len(rows), cut, dtype=np.float64),
                "n_clusters": np.array(
                    [res.n_clusters for _, res in rows], dtype=np.int64
                ),
                "m2lnL": np.array([res.m2lnL for _, res in rows], dtype=np.float64),
            }
            bestfit_dicts = [model_params_to_dict(res.bestfit) for _, res in rows]
            for name in param_names:
                columns[name] = np.array(
                    [bf[name] for bf in bestfit_dicts], dtype=np.float64
                )

            hdu = fits.BinTableHDU(
                Table(columns), name=f"CUT_{np.exp(cut):g}".replace(".", "p")
            )
            hdu.header["LNRCUT"] = (float(cut), "ln(richness) cut")
            hdu.header["RICHCUT"] = (float(np.exp(cut)), "Richness cut")
            hdus.append(hdu)

        truth = Table({name: np.array([fiducial[name]]) for name in param_names})
        hdus.append(fits.BinTableHDU(truth, name="TRUTH"))

        filename.parent.mkdir(parents=True, exist_ok=True)
        fits.HDUList(hdus).writeto(filename, overwrite=overwrite)
        return filename

    def compute_gof_statistics(self) -> dict[float, dict[str, float]]:
        """Compute goodness-of-fit (GOF) statistics using parametric bootstrap.

        Compares the fiducial m2lnL values against the distribution from mocks using
        a parametric bootstrap with refit approach. For each cut, computes:
        - p-value: fraction of mocks with m2lnL >= fiducial m2lnL
        - z-score: standardized deviation from mock mean
        - Mean and std of mock m2lnL distribution

        :return: dictionary mapping cuts to GOF statistics
        """
        if not self.mock_results:
            self.console.print(
                "[red]No mock results available for GOF computation[/red]"
            )
            return {}

        if self.fiducial_results is None:
            self.console.print(
                "[red]Fiducial results not provided for GOF computation[/red]"
            )
            return {}

        gof_stats: dict[float, dict[str, float]] = {}

        for cut in sorted(self.cuts):
            if cut not in self.fiducial_results:
                continue

            fiducial_m2lnL = self.fiducial_results[cut].m2lnL
            mock_m2lnLs_list = [
                mock_result[cut].m2lnL
                for mock_result in self.mock_results
                if cut in mock_result
            ]

            if len(mock_m2lnLs_list) == 0:
                continue

            mock_m2lnLs = np.array(mock_m2lnLs_list)
            mock_mean = np.mean(mock_m2lnLs)
            mock_std = np.std(mock_m2lnLs)

            # Compute p-value: fraction of mocks with m2lnL >= fiducial
            p_value = np.sum(mock_m2lnLs >= fiducial_m2lnL) / len(mock_m2lnLs)

            # Compute z-score
            z_score = (fiducial_m2lnL - mock_mean) / mock_std if mock_std > 0 else 0.0

            gof_stats[cut] = {
                "fiducial_m2lnL": float(fiducial_m2lnL),
                "mock_mean": float(mock_mean),
                "mock_std": float(mock_std),
                "p_value": float(p_value),
                "z_score": float(z_score),
                "n_mocks": len(mock_m2lnLs),
            }

        return gof_stats

    def display_gof_results(self, gof_stats: dict[float, dict[str, float]]):
        """Display GOF statistics in a formatted panel.

        :param gof_stats: dictionary of GOF statistics from compute_gof_statistics
        """
        if not gof_stats:
            return

        table = RichTable(
            title="Goodness-of-Fit Analysis (Parametric Bootstrap with Refit)",
            show_header=True,
            header_style="bold magenta",
        )
        table.add_column("Cut", style="green", width=6)
        table.add_column("Fiducial m2lnL", style="yellow", width=14)
        table.add_column("Mock Mean +/- Std", style="cyan", width=18)
        table.add_column("p-value", style="blue", width=10)
        table.add_column("z-score", style="magenta", width=10)
        table.add_column("n_mocks", style="white", width=8)

        for cut in sorted(gof_stats.keys()):
            stats = gof_stats[cut]
            table.add_row(
                f"{np.exp(cut):.1f}",
                f"{stats['fiducial_m2lnL']:.2f}",
                f"{stats['mock_mean']:.2f} +/- {stats['mock_std']:.2f}",
                f"{stats['p_value']:.4f}",
                f"{stats['z_score']:+.2f}",
                f"{stats['n_mocks']}",
            )

        self.console.print(Panel(table))
