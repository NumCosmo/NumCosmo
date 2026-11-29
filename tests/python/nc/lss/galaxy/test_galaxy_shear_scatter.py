#
# test_galaxy_shear_scatter.py
#
# Fri Nov 27 2026
# Copyright  2026  Caio Lima de Oliveira
# <caiolimadeoliveira@pm.me>
#
# test_galaxy_shear_scatter.py
# Copyright (C) 2026 Caio Lima de Oliveira <caiolimadeoliveira@pm.me>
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

"""NcGalaxyShearScatter against scipy.special.voigt_profile.

The other checks of the kernel are in test_nc_galaxy_shear_scatter.c; this one needs
scipy.
"""

import numpy as np
import pytest
from scipy.special import voigt_profile

from numcosmo_py import Nc, Ncm

Ncm.cfg_init()


@pytest.mark.parametrize("gamma", [0.0, 1.0e-4, 1.0e-2, 0.1])
def test_kernel_matches_scipy(gamma):
    """The density agrees with scipy's Voigt profile (the Gaussian at gamma = 0) to
    1e-13 relative; the measured maximum over these points is 7e-15."""
    gss = Nc.GalaxyShearScatter.new()
    gss.param_set_by_name("gamma", gamma)
    sigma_t = 0.25
    deltas = np.linspace(-2.5, 2.5, 41)

    p = np.array([gss.eval_p(d, sigma_t**2) for d in deltas])
    ref = voigt_profile(deltas, sigma_t, gamma)

    np.testing.assert_allclose(p, ref, rtol=1.0e-13, atol=0.0)
