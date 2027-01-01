#
# _analyzer.py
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

"""CutAnalyzer class for cluster mass-richness analysis.

This module provides the main analysis pipeline for studying cluster
mass-richness relations with progressive richness cuts.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rich.console import Console
from rich.panel import Panel
from rich.table import Table as RichTable

from numcosmo_py import Nc, Ncm

from ._parameters import (
    CutAnalysisResult,
    dup_model,
    get_model_param_names,
    model_params_as_list,
    model_params_from_list,
)
from ._utils import PARAM_FORMAT, setup_model_fit_params


@dataclass
class ClusterData:
    """Container for cluster observable data.

    This dataclass holds all the observables for a cluster sample:
    - Independent variables: lnM (log mass), z (redshift)
    - Dependent variable: lnR (log richness)
    - Observational uncertainty: sigma_lnR (catalog uncertainty on log richness)

    All arrays must have the same length.
    """

    lnM: np.ndarray
    """Log mass array (natural log of solar masses)"""

    z: np.ndarray
    """Redshift array"""

    lnR: np.ndarray
    """Log richness array (natural log)"""

    sigma_lnR: np.ndarray
    """Catalog uncertainty on log richness (natural log units)"""

    def __post_init__(self):
        """Validate that all arrays have the same length."""
        lengths = {
            "lnM": len(self.lnM),
            "z": len(self.z),
            "lnR": len(self.lnR),
            "sigma_lnR": len(self.sigma_lnR),
        }
        if len(set(lengths.values())) != 1:
            raise ValueError(f"All arrays must have the same length. Got: {lengths}")

    def __len__(self) -> int:
        """Return the number of clusters in the dataset."""
        return len(self.lnM)

    def apply_cut(self, lnR_cut: float) -> "ClusterData":
        """Apply a richness cut and return a new ClusterData instance.

        :param lnR_cut: Richness cut in log units
        :return: New ClusterData with only clusters above the cut
        """
        mask = self.lnR >= lnR_cut
        return ClusterData(
            lnM=self.lnM[mask],
            z=self.z[mask],
            lnR=self.lnR[mask],
            sigma_lnR=self.sigma_lnR[mask],
        )


#: ln-richness put in the model ``cut`` parameter when the likelihood should ignore
#: the truncation: far enough below any cluster that the erfc normalization term is
#: exactly 2 ln 2 and cancels, leaving a plain (untruncated) Gaussian likelihood.
NO_TRUNCATION_CUT = -1.0e3


def _get_default_console() -> Console:
    """Get or create the default console instance.

    :return: Default Console instance
    """
    return Console()


class CutAnalyzer:
    """Analyze a cluster mass-richness relation for a sequence of cuts."""

    def __init__(
        self,
        data: ClusterData,
        cuts: list[float],
        n_bootstrap: int = 100,
        n_mcmc_steps: int = 400,
        n_mcmc_burnin: int = 150,
        compute_mcmc: bool = False,
        compute_bootstrap: bool = False,
        file_prefix: str | None = None,
        base_dir: Path | None = None,
        sample_desc: str = "Sample",
        verbose: bool = True,
        console: Console | None = None,
        ignore_truncation: bool = False,
    ):
        """Initialize the analyzer.

        :param data: ClusterData object containing lnM, z, lnR, and sigma_lnR
        :param cuts: List of richness cuts (in log units)
        :param n_bootstrap: Number of bootstrap resamples (default: 100)
        :param n_mcmc_steps: Number of MCMC steps to run (default: 400)
        :param n_mcmc_burnin: Number of MCMC burn-in steps to discard (default: 150)
        :param compute_mcmc: Whether to run MCMC (default: False)
        :param compute_bootstrap: Whether to run bootstrap (default: False)
        :param file_prefix: Prefix for output files (default: None)
        :param base_dir: Base directory for output files (default: None, uses current
            dir)
        :param sample_desc: Description of the sample for display (default: "Sample")
        :param verbose: Whether to print progress (default: True)
        :param console: Rich Console for output (default: creates new Console)
        :param ignore_truncation: If True, clusters are still selected by the cut but
            the likelihood ignores the truncation at the cut, i.e., it is a plain
            Gaussian in ln richness (default: False)
        """
        self.data = data
        self.cuts = cuts
        self.n_bootstrap = n_bootstrap
        self.n_mcmc_steps = n_mcmc_steps
        self.n_mcmc_burnin = n_mcmc_burnin
        self.compute_mcmc = compute_mcmc
        self.compute_bootstrap = compute_bootstrap
        self.file_prefix = file_prefix
        self.base_dir = base_dir if base_dir is not None else Path(".")
        self.sample_desc = sample_desc
        self.verbose = verbose
        self.console = console if console is not None else _get_default_console()
        self.ignore_truncation = ignore_truncation
        self.results: dict[float, CutAnalysisResult] = {}

        # Will be initialized in _initialize_model
        self.cluster_m: Nc.ClusterMassRichness | None = None

    def _initialize_model(self, model_init: Nc.ClusterMassRichness) -> None:
        """Initialize the cluster mass model from a template.

        :param model_init: Template model with initial parameters
        """
        # Duplicate the model to avoid modifying the original
        self.cluster_m = dup_model(model_init)
        setup_model_fit_params(self.cluster_m)

    def _setup_real_data(self) -> Nc.DataClusterMassRich:
        """Create NumCosmo data object from ClusterData.

        :return: DataClusterMassRich object
        """
        nc_data = Nc.DataClusterMassRich.new()

        lnM_v = Ncm.Vector.new_array(self.data.lnM)
        z_v = Ncm.Vector.new_array(self.data.z)
        lnR_v = Ncm.Vector.new_array(self.data.lnR)
        sigma_lnR_v = Ncm.Vector.new_array(self.data.sigma_lnR)

        nc_data.set_data(lnM_v, z_v, lnR_v, sigma_lnR_v)
        return nc_data

    def _analyze_cut(
        self, data: Nc.DataClusterMassRich, cut: float
    ) -> CutAnalysisResult:
        """Analyze a single cut.

        :param data: The cluster data
        :param mset: The model set
        :param cut: The richness cut value (log units)
        :return: Analysis result for this cut
        """
        assert self.cluster_m is not None
        cluster_m = dup_model(self.cluster_m)
        mset = Ncm.MSet.new_array([cluster_m])
        mset.prepare_fparam_map()

        # Apply cut
        data.apply_cut(cut)
        # The data selection always uses the cut; the likelihood truncation uses it
        # only when the truncation is not ignored.
        cluster_m["cut"] = NO_TRUNCATION_CUT if self.ignore_truncation else cut
        n_clusters = int(np.sum(self.data.lnR >= cut))

        # Best-fit
        if self.verbose:
            self.console.print("    [yellow]-> Running fit...[/yellow]", end="")
        dset = Ncm.Dataset.new()
        dset.append_data(data)
        likelihood = Ncm.Likelihood.new(dset)

        fit = Ncm.Fit.factory(
            Ncm.FitType.NLOPT,
            "ln-neldermead",
            likelihood,
            mset,
            Ncm.FitGradType.NUMDIFF_CENTRAL,
        )
        fit.set_params_reltol(1.0e-11)
        fit.set_m2lnL_reltol(1.0e-11)
        fit.run_restart(Ncm.FitRunMsgs.NONE, 1.0e-3, 0.0, None, None)
        bestfit_model = dup_model(cluster_m)
        m2lnL = fit.peek_state().get_m2lnL_curval()

        if self.verbose:
            self.console.print(" [green]OK[/green]")

        # MCMC (if requested)
        if self.compute_mcmc:
            if self.verbose:
                self.console.print(
                    "    [yellow]-> Running MCMC (1000 walkers)...[/yellow]", end=""
                )
            nwalkers = 1000
            init_sampler = Ncm.MSetTransKernGauss.new(0)
            init_sampler.set_mset(mset)
            init_sampler.set_prior_from_mset()
            init_sampler.set_cov_from_rescale(1.0)
            nparams = mset.fparam_len()
            apes_walker = Ncm.FitESMCMCWalkerAPES.new(nwalkers, nparams)
            esmcmc = Ncm.FitESMCMC.new(
                fit, nwalkers, init_sampler, apes_walker, Ncm.FitRunMsgs.NONE
            )

            esmcmc.set_use_threads(True)
            # Set data file if prefix is provided
            if self.file_prefix is not None:
                mcmc_file = (
                    self.base_dir / f"{self.file_prefix}_{np.exp(cut):.2f}_mcmc.fits"
                )
                storage = Ncm.MSetCatalogStorageFits.new(str(mcmc_file), False)
                assert storage is not None
                esmcmc.set_storage(storage)

            esmcmc.start_run()
            esmcmc.run(self.n_mcmc_steps)
            esmcmc.end_run()

            mcat = esmcmc.get_catalog()
            rows = np.array(
                [
                    mcat.peek_row(i).dup_array()[1:]
                    for i in range(self.n_mcmc_burnin, mcat.len())
                ]
            )
            # Compute mean from rows
            mcmc_mean_model = dup_model(cluster_m)
            model_params_from_list(mcmc_mean_model, np.mean(rows, axis=0).tolist())

            mcmc_median_model = dup_model(cluster_m)
            model_params_from_list(mcmc_median_model, np.median(rows, axis=0).tolist())

            if self.verbose:
                self.console.print(" [green]OK[/green]")
        else:
            mcmc_mean_model = dup_model(bestfit_model)
            mcmc_median_model = dup_model(bestfit_model)

        # Bootstrap
        if self.verbose:
            self.console.print(
                (
                    f"    [yellow]-> Running bootstrap "
                    f"({self.n_bootstrap} samples)...[/yellow]"
                ),
                end="",
            )
        if self.compute_bootstrap:
            fitmc = Ncm.FitMC.new(
                fit, Ncm.FitMCResampleType.BOOTSTRAP_NOMIX, Ncm.FitRunMsgs.NONE
            )
            fitmc.set_use_threads(True)

            # Set data file if prefix is provided
            if self.file_prefix is not None:
                bs_file = (
                    self.base_dir / f"{self.file_prefix}_{np.exp(cut):.2f}_bs.fits"
                )
                storage = Ncm.MSetCatalogStorageFits.new(str(bs_file), False)
                assert storage is not None
                fitmc.set_storage(storage)

            fitmc.start_run()
            fitmc.run(self.n_bootstrap)
            fitmc.end_run()
            fitmc.mean_covar()

            bootstrap_model = dup_model(cluster_m)
            model_params_from_list(
                bootstrap_model,
                fitmc.get_catalog().get_mean().dup_array(),
            )
        else:
            bootstrap_model = dup_model(bestfit_model)
        if self.verbose:
            self.console.print(" [green]OK[/green]")

        return CutAnalysisResult(
            cut=cut,
            n_clusters=n_clusters,
            bestfit=bestfit_model,
            mcmc_mean=mcmc_mean_model,
            mcmc_median=mcmc_median_model,
            bootstrap_mean=bootstrap_model,
            m2lnL=m2lnL,
        )

    def analyze(
        self, model_init: Nc.ClusterMassRichness
    ) -> dict[float, CutAnalysisResult]:
        """Analyze dataset with progressive cuts.

        Iterates through all cuts, performing the complete analysis pipeline on each.

        :param model_init: Initial model with starting parameters.
        :return: Results indexed by cut value
        """
        self._initialize_model(model_init)
        data = self._setup_real_data()

        if self.verbose:
            self.console.print(
                f"[cyan]Analyzing {len(self.data)} objects with "
                f"{len(self.cuts)} cuts...[/cyan]"
            )

        for cut in self.cuts:
            if self.verbose:
                self.console.print(f"  Processing cut {np.exp(cut):.2f}...")
            result = self._analyze_cut(data, cut)
            self.results[cut] = result
            if self.verbose:
                self.console.print(
                    f"    Found {result.n_clusters} objects. "
                    f"mu0={result.bestfit['mup0']:.3f}"
                )

        # Display results table
        self.display_results(
            f"[bold cyan]{self.sample_desc}: Analysis Results[/bold cyan]"
        )
        return self.results

    def display_results(self, title: str = "Analysis Results"):
        """Display analysis results in a formatted table.

        :param title: Title for the results table
        """
        if not self.results:
            return

        # Get parameter names from first result
        first_result = next(iter(self.results.values()))
        param_names = get_model_param_names(first_result.bestfit)
        labels = param_names  # Use actual parameter names

        table = RichTable(title=title, show_header=True, header_style="bold cyan")
        table.add_column("Cut", style="green", width=4)
        table.add_column("N_clusters", style="cyan", width=7)
        table.add_column("Best-fit: " + ", ".join(labels), style="yellow")
        table.add_column("MCMC (mean): " + ", ".join(labels), style="magenta")
        table.add_column("Bootstrap: " + ", ".join(labels), style="blue")

        for cut in sorted(self.results.keys()):
            result = self.results[cut]
            table.add_row(
                f"{np.exp(cut):.1f}",
                str(result.n_clusters),
                ", ".join(
                    [
                        f"{val: {PARAM_FORMAT}}"
                        for val in model_params_as_list(result.bestfit)
                    ]
                ),
                ", ".join(
                    [
                        f"{val: {PARAM_FORMAT}}"
                        for val in model_params_as_list(result.mcmc_mean)
                    ]
                ),
                ", ".join(
                    [
                        f"{val: {PARAM_FORMAT}}"
                        for val in model_params_as_list(result.bootstrap_mean)
                    ]
                ),
            )

        self.console.print(Panel(table))
