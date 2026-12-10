#!/usr/bin/env python3
#
# make_halo_profile_fourier_cases.py
#
# Thu Dec 10 2026
# Copyright  2026  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# make_halo_profile_fourier_cases.py
# Copyright (C) 2026 Sandro Dias Pinto Vitenti <vitenti@uel.br>
#
# numcosmo is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# numcosmo is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# General Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program.  If not, see <http://www.gnu.org/licenses/>.

"""Reference Fourier transforms of tests/c/nc/lss/halo/test_nc_halo_density_profile.c.

The quantity is the Fourier transform of a halo density profile truncated at x = c and
normalized by the mass inside c,

    u(q, c) = int_0^c x^2 rho(x) j_0(q x) dx / int_0^c x^2 rho(x) dx,

computed with mpmath at 40 digits: the NFW and Hernquist values from their closed forms
in the sine and cosine integrals, the Einasto values by quadrature split at the zeros of
sin (q x).

Two modes, chosen by the first argument:

    python3 tests/tools/make_halo_profile_fourier_cases.py tables

prints the tables that replace the block between the BEGIN and END markers of the test.

    python3 tests/tools/make_halo_profile_fourier_cases.py measure

prints the errors of the library against these references, the values the tolerances of
the test and the statements of the documentation are set from. This mode needs the
NumCosmo Python bindings.
"""

from __future__ import annotations

import sys
from collections.abc import Callable
from typing import Any

import mpmath as mp
import numpy as np

mp.mp.dps = 40

Reference = Callable[[mp.mpf, mp.mpf], mp.mpf]


def nfw(q: mp.mpf, c: mp.mpf) -> mp.mpf:
    """Return u(q, c) of rho = 1 / (x (1 + x)^2)."""
    d_si = mp.si((1 + c) * q) - mp.si(q)
    d_ci = mp.ci((1 + c) * q) - mp.ci(q)
    integral = mp.cos(q) * d_ci + mp.sin(q) * d_si - mp.sin(c * q) / ((1 + c) * q)

    return integral / (mp.log(1 + c) - c / (1 + c))


def hernquist(q: mp.mpf, c: mp.mpf) -> mp.mpf:
    """Return u(q, c) of rho = 1 / (x (1 + x)^3)."""
    d_si = mp.si((1 + c) * q) - mp.si(q)
    d_ci = mp.ci((1 + c) * q) - mp.ci(q)
    integral = (
        mp.mpf(1) / 2
        - mp.sin(q * c) / (2 * q * (1 + c) ** 2)
        - mp.cos(q * c) / (2 * (1 + c))
        - q / 2 * (mp.cos(q) * d_si - mp.sin(q) * d_ci)
    )

    return integral / (c**2 / (2 * (1 + c) ** 2))


def einasto(alpha: str) -> Reference:
    """Return the function u(q, c) of rho = exp (-2 (x^alpha - 1) / alpha)."""
    alpha_mp = mp.mpf(alpha)

    def rho(x: mp.mpf) -> mp.mpf:
        return mp.exp(-2 / alpha_mp * (x**alpha_mp - 1))

    def transform(q: mp.mpf, c: mp.mpf) -> mp.mpf:
        # The integrand is not smooth at x = 0: geometric breakpoints toward the origin.
        base = [mp.mpf(10) ** e for e in (-12, -9, -6, -3, -1, 0, 1, 2)]
        zeros = [mp.pi * n / q for n in range(1, int(q * c / mp.pi) + 1)]
        points = sorted(set([mp.mpf(0), c] + [p for p in base + zeros if p < c]))
        numerator = mp.quad(lambda x: x * rho(x) * mp.sin(q * x) / q, points)
        denominator = mp.quad(
            lambda x: x * x * rho(x), [mp.mpf(0)] + [p for p in base if p < c] + [c]
        )

        return numerator / denominator

    return transform


# (name of the C table, reference function, [(q, c), ...]); q and c are the doubles the
# C table holds.
TABLES: list[tuple[str, Reference, list[tuple[float, float]]]] = [
    (
        "test_fourier_nfw_points",
        nfw,
        [(1.0e-3, 4.0), (1.0, 4.0), (10.0, 4.0), (49.0, 30.0), (100.0, 4.0)]
        + [(1000.0, 30.0)],
    ),
    (
        "test_fourier_hernquist_points",
        hernquist,
        [(1.0e-3, 4.0), (1.0, 4.0), (10.0, 4.0), (49.0, 30.0), (100.0, 4.0)]
        + [(1000.0, 30.0)],
    ),
    (
        "test_fourier_einasto_points",
        einasto("0.18"),
        [(1.0e-2, 5.0), (1.0, 5.0), (10.0, 5.0), (100.0, 5.0), (3.0, 1.0)],
    ),
    (
        "test_fourier_einasto_a012_points",
        einasto("0.12"),
        [(1e-5 / 500.0, 500.0), (1e-3 / 220.0, 220.0), (0.1 / 5.0, 5.0)]
        + [(1.0 / 0.5, 0.5), (3.0 / 220.0, 220.0), (30.0 / 5.0, 5.0)]
        + [(1000.0 / 500.0, 500.0)],
    ),
    (
        "test_fourier_einasto_a018_points",
        einasto("0.18"),
        [(1e-5 / 220.0, 220.0), (1e-3 / 500.0, 500.0), (1.0 / 220.0, 220.0)]
        + [(10.0 / 500.0, 500.0), (300.0 / 0.5, 0.5)],
    ),
    (
        "test_fourier_einasto_a035_points",
        einasto("0.35"),
        [(1e-5 / 5.0, 5.0), (0.1 / 500.0, 500.0), (1.0 / 5.0, 5.0)]
        + [(3.0 / 0.5, 0.5), (100.0 / 220.0, 220.0), (1000.0 / 5.0, 5.0)],
    ),
]

EINASTO_ALPHA = {
    "test_fourier_einasto_points": 0.18,
    "test_fourier_einasto_a012_points": 0.12,
    "test_fourier_einasto_a018_points": 0.18,
    "test_fourier_einasto_a035_points": 0.35,
}


def print_tables() -> None:
    """Print the C tables of reference values."""
    for name, reference, points in TABLES:
        print(f"static const TestNcHaloDensityProfileFourierPoint {name}[] = {{")

        for q, c in points:
            value = reference(mp.mpf(q), mp.mpf(c))
            value_str = mp.nstr(value, 17, min_fixed=0, max_fixed=0)
            print(f"  {{{q!r}, {c!r}, {value_str}}},")

        print("};\n")


def rel_err(value: float, reference: mp.mpf) -> float:
    """Return the relative error of a double against a reference."""
    return float(abs(mp.mpf(value) / reference - 1))


def measure_tables(profiles: dict[str, Any]) -> None:
    """Print the largest relative error at the points of each table."""
    with_numint = TABLES[:3]

    print("Table points, largest relative error (default reltol):")

    for table in TABLES:
        name, reference, points = table
        kind = name.split("_")[2]
        dp = profiles[kind]

        if kind == "einasto":
            dp.param_set_by_name("alpha", EINASTO_ALPHA[name])

        refs = [reference(mp.mpf(q), mp.mpf(c)) for q, c in points]
        err = max(
            rel_err(dp.eval_dl_fourier(q, c), r) for (q, c), r in zip(points, refs)
        )
        line = f"  {name}: eval_dl_fourier {err:.1e}"

        if table in with_numint:
            err = max(
                rel_err(dp.eval_numint_dl_fourier(q, c), r)
                for (q, c), r in zip(points, refs)
            )
            line += f", eval_numint_dl_fourier {err:.1e}"

        print(line)


def measure_closed_forms(profiles: dict[str, Any]) -> None:
    """Print the largest difference between the closed forms and the Levin integral."""
    print("Closed form against the Levin integral, 3000 random q in [1e-4, 1e4]")
    print("and c in [0.1, 30], largest relative difference:")

    for kind in ("nfw", "hernquist"):
        dp = profiles[kind]
        rng = np.random.default_rng(1)
        worst = 0.0

        for _ in range(3000):
            q = 10.0 ** rng.uniform(-4.0, 4.0)
            c = rng.uniform(0.1, 30.0)
            diff = dp.eval_numint_dl_fourier(q, c) / dp.eval_dl_fourier(q, c) - 1.0
            worst = max(worst, abs(diff))

        print(f"  {kind}: {worst:.1e}")


def measure_einasto(dp: Any) -> None:
    """Print the errors of the Einasto transform and of the bound on 1 - u."""
    print("Einasto, largest |u - u_ref| over c = 0.5, 5, 220, 500 (default reltol):")

    for alpha in ("0.12", "0.18", "0.35"):
        dp.param_set_by_name("alpha", float(alpha))
        reference = einasto(alpha)
        worst = {True: 0.0, False: 0.0}

        for c in (0.5, 5.0, 220.0, 500.0):
            for y in (1e-5, 1e-3, 0.1, 1.0, 3.0, 10.0, 100.0, 1000.0):
                q = y / c
                u_ref = reference(mp.mpf(q), mp.mpf(c))
                err = float(abs(dp.eval_dl_fourier(q, c) - u_ref))
                worst[y <= 1.0] = max(worst[y <= 1.0], err)

        print(
            f"  alpha {alpha}: q c <= 1: {worst[True]:.1e}, q c > 1: {worst[False]:.1e}"
        )

    rng = np.random.default_rng(7)
    violation = 0.0

    for _ in range(20000):
        dp.param_set_by_name("alpha", rng.uniform(0.12, 0.35))
        c = float(np.exp(rng.uniform(np.log(0.5), np.log(500.0))))
        y = 10.0 ** rng.uniform(-6.0, -2.0)
        one_m_u = 1.0 - dp.eval_dl_fourier(y / c, c)
        violation = max(violation, -one_m_u, one_m_u - y * y / 6.0)

    print("Einasto, bound 0 <= 1 - u <= (q c)^2 / 6, 20000 random alpha, c and q c")
    print(f"in [1e-6, 1e-2], largest violation: {violation:.1e}")


def measure_levin_small_argument(dp: Any) -> None:
    """Print the error of the Levin integral from x = 0 at a small q c."""
    dp.param_set_by_name("alpha", 0.18)
    dp.set_reltol(1.0e-10)

    q, c = 1e-5 / 220.0, 220.0
    u_ref = einasto("0.18")(mp.mpf(q), mp.mpf(c))
    loss = rel_err(dp.eval_numint_dl_fourier(q, c), u_ref)

    print("Levin integral from x = 0 (eval_numint_dl_fourier), Einasto alpha 0.18,")
    print(f"c = 220, q c = 1e-5, reltol 1e-10, relative error: {loss:.1e}")


def measure() -> None:
    """Print the errors of the library against the references."""
    from numcosmo_py import Nc, Ncm  # pylint: disable=import-outside-toplevel

    Ncm.cfg_init()

    def summary() -> Any:
        return Nc.HaloCMParam.new(Nc.HaloMassSummaryMassDef.CRITICAL, 200.0)

    profiles = {
        "nfw": Nc.HaloDensityProfileNFW.new(summary()),
        "hernquist": Nc.HaloDensityProfileHernquist.new(summary()),
        "einasto": Nc.HaloDensityProfileEinasto.new(summary()),
    }

    measure_tables(profiles)
    measure_closed_forms(profiles)
    measure_einasto(profiles["einasto"])
    measure_levin_small_argument(profiles["einasto"])


def main() -> None:
    """Run the mode given by the first argument."""
    if len(sys.argv) != 2 or sys.argv[1] not in ("tables", "measure"):
        sys.exit("usage: make_halo_profile_fourier_cases.py tables|measure")

    if sys.argv[1] == "tables":
        print_tables()
    else:
        measure()


if __name__ == "__main__":
    main()
