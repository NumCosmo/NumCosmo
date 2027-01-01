#
# _core.py
#
# Wed Feb 8 10:00:00 2023
# Copyright  2023  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# _core.py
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

"""Shared tools of the CCL and NumCosmo comparisons."""

import timeit

import matplotlib.pyplot as plt
import numpy as np
import numpy.typing as npt

from numcosmo_py import Ncm
from numcosmo_py.plotting.tools import latex_float


class CompareFunc1d:
    """Class for functions comparison."""

    def __init__(
        self,
        x: npt.NDArray[np.float64],
        y1: npt.NDArray[np.float64],
        y2: npt.NDArray[np.float64],
        *,
        model: str = "unnamed",
        name1: str = "1",
        name2: str = "2",
        x_symbol: str = "x",
        y_symbol: str = "y",
        x_unit: str | None = None,
        y_unit: str | None = None,
        xscale: str = "linear",
        yscale: str = "log",
    ) -> None:
        """Compare CCL and NumCosmo results for a function."""
        assert x.shape == y1.shape
        assert x.shape == y2.shape
        self.x = x
        self.y1 = y1
        self.y2 = y2
        self.model = model
        self.name1 = name1
        self.name2 = name2
        self.x_symbol = x_symbol
        self.y_symbol = y_symbol
        self.x_unit = x_unit
        self.y_unit = y_unit
        self.xscale = xscale
        self.yscale = yscale
        self.diff: npt.NDArray[np.float64] = np.zeros_like(y1)

        non_zero_indices = y1 != 0.0
        zero_indices = ~non_zero_indices
        self.diff[non_zero_indices] = y2[non_zero_indices] / y1[non_zero_indices] - 1.0
        self.diff[zero_indices] = y2[zero_indices] - y1[zero_indices]
        self.abs_diff: npt.NDArray[np.float64] = np.abs(self.diff)

    @property
    def rel_diff_min(self) -> float:
        """Return the minimum relative difference."""
        return np.min(self.abs_diff)

    @property
    def rel_diff_max(self) -> float:
        """Return the maximum relative difference."""
        return np.max(self.abs_diff)

    @property
    def rel_diff_mean(self) -> float:
        """Return the mean relative difference."""
        return float(np.mean(self.abs_diff))

    @property
    def rel_diff_std(self) -> float:
        """Return the standard deviation of the relative difference."""
        return float(np.std(self.abs_diff))

    @property
    def rel_diff_median(self) -> float:
        """Return the median relative difference."""
        return float(np.median(self.abs_diff))

    @property
    def x_label(self) -> str:
        """Return the label for the x axis."""
        if self.x_unit:
            return f"${self.x_symbol}$ [{self.x_unit}]"
        else:
            return f"${self.x_symbol}$"

    @property
    def y_label(self) -> str:
        """Return the label for the y axis."""
        if self.y_unit:
            return f"${self.y_symbol}$ [{self.y_unit}]"
        else:
            return f"${self.y_symbol}$"

    def plot(
        self,
        axs: list[plt.Axes],
        *,
        color: str = "black",
        lw: float = 0.8,
    ) -> None:
        """Plot the comparison."""
        assert len(axs) == 2
        assert isinstance(axs[0], plt.Axes)
        assert isinstance(axs[1], plt.Axes)
        y1_name, y2_name = (
            f"{self.y_symbol}^\\mathrm{{{self.name1}}}",
            f"{self.y_symbol}^\\mathrm{{{self.name2}}}",
        )
        axs[0].plot(
            self.x, self.y1, label=self.model, lw=lw, color=color, linestyle="-"
        )
        axs[0].plot(self.x, self.y2, lw=lw, color=color, linestyle="--")
        if np.sum(self.abs_diff) > 0.0:
            axs[1].plot(self.x, self.abs_diff, lw=lw, color=color)
        axs[1].set_xscale(self.xscale)
        axs[1].set_yscale("log")
        axs[0].set_xscale(self.xscale)
        axs[0].set_yscale(self.yscale)
        axs[0].legend(loc="best")
        axs[0].set_ylabel(self.y_label)
        axs[1].set_xlabel(self.x_label)
        axs[1].set_ylabel(f"${y1_name}/{y2_name}-1$")

    def summary_row(self, precision: int = 2, convert_g: bool = True) -> list[str]:
        """Return a summary row."""
        rel_diff_min = latex_float(
            self.rel_diff_min, precision=precision, convert_g=convert_g
        )
        rel_diff_max = latex_float(
            self.rel_diff_max, precision=precision, convert_g=convert_g
        )
        rel_diff_mean = latex_float(
            self.rel_diff_mean, precision=precision, convert_g=convert_g
        )
        rel_diff_std = latex_float(
            self.rel_diff_std, precision=precision, convert_g=convert_g
        )
        return [
            self.model,
            self.y_label,
            f"${rel_diff_min}$",
            f"${rel_diff_max}$",
            f"${rel_diff_mean}$",
            f"${rel_diff_std}$",
        ]

    @classmethod
    def table_header(cls) -> list[str]:
        """Return the table header."""
        return [
            "Model",
            "Quantity",
            "$\\Delta P_{\\text{min}}/P$",
            "$\\Delta P_{\\text{max}}/P$",
            "$\\overline{\\Delta P / P}$",
            "$\\sigma_{\\Delta P / P}$",
        ]


def compute_times(func, repeat=5, number=100):
    """Compute times for a function."""
    times = timeit.repeat(func, repeat=repeat, number=number)

    return [np.mean(times) / number, np.std(times) / number]


def _check_filter_redshift(psf: Ncm.PowspecFilter, z: float) -> None:
    """Raise ValueError if z is outside the redshift range of the filter psf."""
    zi = psf.props.zi
    zf = psf.props.zf
    if not zi <= z <= zf:
        raise ValueError(
            f"z = {z:g} is outside the filter's redshift range [{zi:g}, {zf:g}]."
        )
