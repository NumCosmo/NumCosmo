#
# test_halo_cm_prior.py
#
# Copyright (C) 2026 Caio Lima de Oliveira <caiolimadeoliveira@pm.me>
# Copyright (C) 2027 Sandro Dias Pinto Vitenti <vitenti@uel.br>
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
#

"""NcHaloCMPrior against an independent implementation of the same prior.

The reference was written by Caio Lima de Oliveira. It evaluates the same density with three
``Ncm.PriorGaussFunc`` and the function ``erf`` of Python, so the two share no code for the
density and its normalization. The median concentration comes from the library in both. The
reference gives -2 ln P up to a constant that does not depend on the mass or on the
concentration.
"""

import math

import numpy as np
import pytest
from numpy.testing import assert_allclose

from numcosmo_py import GObject, Nc, Ncm

Ncm.cfg_init()

SIGMA = 0.11
PIVOT = 14.0


class LogUniformArg(Ncm.MSetFunc1):
    """Return sqrt(2 ln(c / c_lo)), whose square is 2 ln c minus a constant."""

    __gtype_name__ = "TestHaloCMPriorLogUniformArg"

    c_lo = GObject.Property(type=float, default=1.0)

    def __init__(self, c_lo: float = 1.0):
        """Create the function for the lower limit c_lo."""
        super().__init__(dimension=1, nvariables=0, c_lo=c_lo)  # type: ignore[call-arg]

    def do_eval1(self, mset: Ncm.MSet, _):  # pylint: disable=arguments-differ
        """Evaluate the function."""
        ratio = mset["NcHaloMassSummary"]["cDelta"] / self.c_lo
        return [math.sqrt(2.0 * math.log(ratio)) if ratio > 1.0 else 0.0]


class CMResidualArg(Ncm.MSetFunc1):
    """Return log10 c - b (log10 M - pivot)."""

    __gtype_name__ = "TestHaloCMPriorResidualArg"

    b = GObject.Property(type=float, default=0.0)

    def __init__(self, b: float = 0.0):
        """Create the function for the slope b of the relation."""
        super().__init__(dimension=1, nvariables=0, b=b)  # type: ignore[call-arg]

    def do_eval1(self, mset: Ncm.MSet, _):  # pylint: disable=arguments-differ
        """Evaluate the function."""
        hms = mset["NcHaloMassSummary"]
        return [math.log10(hms["cDelta"]) - self.b * (hms["log10MDelta"] - PIVOT)]


def ln_inside(mu: float, c_lo: float, c_hi: float) -> float:
    """Return ln of the probability that log10 c lies between the limits."""
    u_lo, u_hi = ((math.log10(c) - mu) / (SIGMA * math.sqrt(2.0)) for c in (c_lo, c_hi))
    return math.log(0.5 * (math.erf(u_hi) - math.erf(u_lo)))


class CMNormArg(Ncm.MSetFunc1):
    """Return sqrt(2 (ln N(M) - ln N_min)), N(M) the normalization at the mass M."""

    __gtype_name__ = "TestHaloCMPriorNormArg"

    a = GObject.Property(type=float, default=0.0)
    b = GObject.Property(type=float, default=0.0)
    c_lo = GObject.Property(type=float, default=1.0)
    c_hi = GObject.Property(type=float, default=10.0)
    ln_n_min = GObject.Property(type=float, default=0.0)

    def __init__(self, **props):
        """Create the function for a relation, the limits of c and the minimum of N."""
        super().__init__(dimension=1, nvariables=0, **props)

    def do_eval1(self, mset: Ncm.MSet, _):  # pylint: disable=arguments-differ
        """Evaluate the function."""
        mu = self.a + self.b * (mset["NcHaloMassSummary"]["log10MDelta"] - PIVOT)
        d = ln_inside(mu, self.c_lo, self.c_hi) - self.ln_n_min
        return [math.sqrt(2.0 * d) if d > 0.0 else 0.0]


for arg_type in (LogUniformArg, CMResidualArg, CMNormArg):
    GObject.type_register(arg_type)


def reference_priors(relation, cosmo, z, log10m_lim, c_lim) -> list[Ncm.PriorGaussFunc]:
    """Return the three priors, for a relation that is linear in log10 M."""

    def log10_c(log10m: float) -> float:
        return math.log10(relation.concentration_at_mass(cosmo, 10.0**log10m, z))

    a = log10_c(PIVOT)
    b = (log10_c(log10m_lim[1]) - log10_c(log10m_lim[0])) / (
        log10m_lim[1] - log10m_lim[0]
    )
    # N(M) has one maximum, so its minimum is at one of the limits of the mass
    ln_n_min = min(ln_inside(a + b * (m - PIVOT), *c_lim) for m in log10m_lim)
    norm = CMNormArg(a=a, b=b, c_lo=c_lim[0], c_hi=c_lim[1], ln_n_min=ln_n_min)
    return [
        Ncm.PriorGaussFunc.new(LogUniformArg(c_lim[0]), 0.0, 1.0, 0.0),
        Ncm.PriorGaussFunc.new(CMResidualArg(b), a, SIGMA, 0.0),
        Ncm.PriorGaussFunc.new(norm, 0.0, 1.0, 0.0),
    ]


@pytest.mark.parametrize("relation_cls", [Nc.HaloCMDutton14, Nc.HaloCMDuffy08])
@pytest.mark.parametrize("z", [0.226, 0.671])
@pytest.mark.parametrize("c_lim", [(1.0, 10.0), (2.0, 6.0)])
def test_prior_against_python(relation_cls, z: float, c_lim: tuple[float, float]):
    """The two priors differ by a constant over the limits of mass and concentration."""
    log10m_lim = (10.0, 16.0)
    definition = (Nc.HaloMassSummaryMassDef.CRITICAL, 200.0)
    hms = Nc.HaloCMParam.new(*definition)
    hms.param_set_desc("cDelta", {"lower-bound": c_lim[0], "upper-bound": c_lim[1]})
    hp = Nc.HaloPosition.new(Nc.Distance.new(5.0))
    hp["z"] = z
    cosmo = Nc.HICosmoDEXcdm()
    mset = Ncm.MSet.new_array([cosmo, Nc.HaloDensityProfileNFW.new(hms), hp])

    relation = relation_cls.new(*definition)
    prior = Nc.HaloCMPrior.new(relation, SIGMA)
    reference = reference_priors(relation, cosmo, z, log10m_lim, c_lim)

    diff = []
    for hms["log10MDelta"] in np.linspace(*log10m_lim, 13):
        for hms["cDelta"] in np.linspace(*c_lim, 13):
            ref = sum(p.eval0(mset) ** 2 for p in reference)
            diff.append(prior.eval0(mset) - ref)

    # The largest deviation is 6.0e-14 in the eight cases
    assert_allclose(diff, diff[0], rtol=0.0, atol=1.0e-12)
