#!/usr/bin/env python3
#
# make_gauss_jacobi_cases.py
#
# Thu Dec 10 2026
# Copyright  2026  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# make_gauss_jacobi_cases.py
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

"""Reference Gauss-Jacobi rules of tests/c/ncm/integration/test_ncm_integral_fixed.c.

A rule has the weight (1 - s)^a (1 + s)^b on [-1, 1]. The reference is the Golub-Welsch
construction at 60 digits with mpmath: the nodes are the eigenvalues of the symmetric
tridiagonal matrix of the monic three-term recurrence, and the weights, divided by the
zeroth moment, are the squared first components of its normalized eigenvectors.

Two modes, chosen by the first argument:

    python3 tests/tools/make_gauss_jacobi_cases.py tables

prints the tables that replace the block between the BEGIN and END markers of the test.

    python3 tests/tools/make_gauss_jacobi_cases.py measure

prints the largest errors of ncm_integral_gauss_jacobi_rule over the exponents and sizes
the test uses, the values its tolerances are set from: the moments of ((1 + s) / 2)^k,
k <= 2n - 1, against prod_{j < k} (b + 1 + j) / (a + b + 2 + j); the nodes and the
weights against the reference for n <= 32; the sum of the weights. This mode needs the
NumCosmo Python bindings.
"""

from __future__ import annotations

import sys

import mpmath as mp

mp.mp.dps = 60

# (n, a, b, entries of the ascending rule, name of the C table)
TABLES = [
    (8, "0.0", "174.0", list(range(8)), "test_gj_n8_a0_b174"),
    (32, "0.0", "174.0", [0, 1, 2, 3, 15, 31], "test_gj_n32_a0_b174"),
    (6, "2.5", "300.0", list(range(6)), "test_gj_n6_a2p5_b300"),
]

# The exponents and sizes of test_gj_exps and test_gj_sizes in the C test.
EXPS = [
    (0.0, 0.0),
    (-0.5, -0.5),
    (0.0, 15.67),
    (0.0, 174.0),
    (0.0, 1000.0),
    (2.5, 300.0),
    (-0.9, 50.0),
    (300.0, 2.5),
    (40.0, 40.0),
]
SIZES = [1, 2, 3, 5, 8, 16, 32, 64, 128, 257]


def reference_rule(n: int, a: mp.mpf, b: mp.mpf) -> tuple[list[mp.mpf], list[mp.mpf]]:
    """Return the ascending nodes and the weights divided by the zeroth moment."""
    jacobi = mp.zeros(n)
    jacobi[0, 0] = (b - a) / (a + b + 2)

    for k in range(1, n):
        t = 2 * k + a + b
        jacobi[k, k] = (b * b - a * a) / (t * (t + 2))

        if k == 1:
            beta = 4 * (1 + a) * (1 + b) / ((2 + a + b) ** 2 * (3 + a + b))
        else:
            beta = 4 * k * (k + a) * (k + b) * (k + a + b) / (t * t * (t + 1) * (t - 1))

        jacobi[k, k - 1] = jacobi[k - 1, k] = mp.sqrt(beta)

    eigval, eigvec = mp.eigsy(jacobi)
    order = sorted(range(n), key=lambda i: eigval[i])

    return [eigval[i] for i in order], [eigvec[0, i] ** 2 for i in order]


def print_tables() -> None:
    """Print the C tables of reference nodes and weights."""
    for n, a_str, b_str, entries, name in TABLES:
        x, w = reference_rule(n, mp.mpf(a_str), mp.mpf(b_str))
        print(f"static const TestNcmIntegralGaussJacobiPoint {name}[] = {{")

        for i in entries:
            x_str = mp.nstr(x[i], 17, min_fixed=0, max_fixed=0)
            w_str = mp.nstr(w[i], 17, min_fixed=0, max_fixed=0)
            print(f"  {{{i}, {x_str}, {w_str}}},")

        print("};\n")


def measure() -> None:
    """Print the largest errors of the library rule over EXPS and SIZES."""
    from numcosmo_py import Ncm  # pylint: disable=import-outside-toplevel

    Ncm.cfg_init()

    worst = {"moments": 0.0, "nodes": 0.0, "weights": 0.0, "sum": 0.0}

    for a, b in EXPS:
        a_mp, b_mp = mp.mpf(repr(a)), mp.mpf(repr(b))

        for n in SIZES:
            x, w, _ = Ncm.integral_gauss_jacobi_rule(n, a, b)
            x_mp = [mp.mpf(v) for v in x]
            w_mp = [mp.mpf(v) for v in w]
            power = [mp.mpf(1)] * n
            exact = mp.mpf(1)

            worst["sum"] = max(worst["sum"], float(abs(mp.fsum(w_mp) - 1)))

            for k in range(2 * n):
                moment = mp.fsum(w_i * p_i for w_i, p_i in zip(w_mp, power))
                worst["moments"] = max(worst["moments"], float(abs(moment / exact - 1)))
                power = [p_i * (1 + x_i) / 2 for p_i, x_i in zip(power, x_mp)]
                exact *= (b_mp + 1 + k) / (a_mp + b_mp + 2 + k)

            if n <= 32:
                x_ref, w_ref = reference_rule(n, a_mp, b_mp)
                worst["nodes"] = max(
                    worst["nodes"],
                    max(float(abs(u - v)) for u, v in zip(x_mp, x_ref)),
                )
                worst["weights"] = max(
                    worst["weights"],
                    max(float(abs(u / v - 1)) for u, v in zip(w_mp, w_ref)),
                )

    print(f"moments, largest relative error:            {worst['moments']:.1e}")
    print(f"nodes (n <= 32), largest error:             {worst['nodes']:.1e}")
    print(f"weights (n <= 32), largest relative error:  {worst['weights']:.1e}")
    print(f"sum of the weights minus one, largest:      {worst['sum']:.1e}")


def main() -> None:
    """Run the mode given by the first argument."""
    if len(sys.argv) != 2 or sys.argv[1] not in ("tables", "measure"):
        sys.exit("usage: make_gauss_jacobi_cases.py tables|measure")

    if sys.argv[1] == "tables":
        print_tables()
    else:
        measure()


if __name__ == "__main__":
    main()
