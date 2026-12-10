#!/usr/bin/env python3
#
# make_halo_cm_native_cases.py
#
# Thu Dec 10 2026
# Copyright  2026  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# make_halo_cm_native_cases.py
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

"""Concentrations at native definitions of tests/c/nc/lss/halo/test_nc_halo_mass_summary.c.

A mass-concentration relation is calibrated at its native mass definitions. This script
evaluates each relation of the library at each of its native definitions, on a grid of
masses and redshifts, with the cosmology and the mass function of the fixture of the
test, and prints the values as a C table:

    python3 tests/tools/make_halo_cm_native_cases.py

prints the table that replaces the block between the BEGIN and END markers of the test.
The values are those of the library the script runs with, so the table records the
library at the time it was printed.
"""

from __future__ import annotations

from collections.abc import Callable

from numcosmo_py import Nc, Ncm

MassDef = Nc.HaloMassSummaryMassDef

LOG10M = (12.0, 13.5, 15.0)
REDSHIFT = (0.0, 1.0)

MDEF_NAMES = {
    MassDef.MEAN: "NC_HALO_MASS_SUMMARY_MASS_DEF_MEAN",
    MassDef.CRITICAL: "NC_HALO_MASS_SUMMARY_MASS_DEF_CRITICAL",
    MassDef.VIRIAL: "NC_HALO_MASS_SUMMARY_MASS_DEF_VIRIAL",
}

Builder = Callable[[MassDef, Nc.HaloMassFunction, Nc.GrowthFunc], Nc.HaloMassSummary]

# Each relation with its native definitions, all at Delta = 200. The names are the
# suffixes of the enumerators TEST_NC_HALO_MASS_SUMMARY_CM_* of the test.
RELATIONS: tuple[tuple[str, Builder, tuple[MassDef, ...]], ...] = (
    (
        "KLYPIN11",
        lambda mdef, mfp, gf: Nc.HaloCMKlypin11.new(mdef, 200.0),
        (MassDef.VIRIAL,),
    ),
    (
        "DUTTON14",
        lambda mdef, mfp, gf: Nc.HaloCMDutton14.new(mdef, 200.0),
        (MassDef.CRITICAL, MassDef.VIRIAL),
    ),
    (
        "DUFFY08",
        lambda mdef, mfp, gf: Nc.HaloCMDuffy08.new(mdef, 200.0),
        (MassDef.MEAN, MassDef.CRITICAL, MassDef.VIRIAL),
    ),
    (
        "PRADA12",
        lambda mdef, mfp, gf: Nc.HaloCMPrada12.new(mdef, 200.0, mfp),
        (MassDef.CRITICAL,),
    ),
    (
        "BHATTACHARYA13",
        lambda mdef, mfp, gf: Nc.HaloCMBhattacharya13.new(mdef, 200.0, mfp, gf),
        (MassDef.MEAN, MassDef.CRITICAL, MassDef.VIRIAL),
    ),
    (
        "DIEMER15",
        lambda mdef, mfp, gf: Nc.HaloCMDiemer15.new(mdef, 200.0, mfp),
        (MassDef.CRITICAL,),
    ),
    (
        "LUDLOW16",
        lambda mdef, mfp, gf: Nc.HaloCMLudlow16(
            mass_def=mdef, Delta=200.0, mass_function=mfp, growth_function=gf
        ),
        (MassDef.CRITICAL,),
    ),
)


def fixture() -> tuple[Nc.HICosmo, Nc.HaloMassFunction, Nc.GrowthFunc]:
    """Build the cosmology, mass function and growth function of the test fixture."""
    cosmo = Nc.HICosmoDEXcdm.new_full(
        Nc.HIReionCamb.new(), Nc.HIPrimPowerLaw.new(), None
    )
    cosmo.omega_x2omega_k()
    cosmo["Omegak"] = 0.0

    dist = Nc.Distance.new(3.0)
    ps_ml = Nc.PowspecMLTransfer.new(Nc.TransferFuncEH.new())
    psf = Ncm.PowspecFilter.new(ps_ml, Ncm.PowspecFilterType.TOPHAT)
    mulf = Nc.MultiplicityFuncTinker.new_full(
        Nc.MultiplicityFuncMassDef.CRITICAL, 200.0
    )

    return cosmo, Nc.HaloMassFunction.new(dist, psf, mulf), Nc.GrowthFunc.new()


def main() -> None:
    """Print the C table."""
    Ncm.cfg_init()
    cosmo, mfp, gf = fixture()

    print("/* BEGIN make_halo_cm_native_cases.py */")
    print("static const TestNcHaloMassSummaryNativePoint test_native_points[] = {")

    for name, builder, mdefs in RELATIONS:
        for mdef in mdefs:
            hms = builder(mdef, mfp, gf)

            for z in REDSHIFT:
                for log10M in LOG10M:
                    c = hms.concentration_at_mass(cosmo, 10.0**log10M, z)

                    print(
                        f"  {{ TEST_NC_HALO_MASS_SUMMARY_CM_{name}, {MDEF_NAMES[mdef]}, "
                        f"{log10M:.1f}, {z:.1f}, {c:.17e} }},"
                    )

    print("};")
    print("/* END make_halo_cm_native_cases.py */")


if __name__ == "__main__":
    main()
