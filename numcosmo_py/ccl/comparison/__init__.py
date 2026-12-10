#
# __init__.py
#
# Wed Feb 8 10:00:00 2023
# Copyright  2023  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# __init__.py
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

"""Compare CCL and NumCosmo results."""

from numcosmo_py.ccl.comparison._background import (
    compare_distance_angular_diameter,
    compare_distance_comoving,
    compare_distance_comoving_volume,
    compare_distance_lookback_time,
    compare_distance_luminosity,
    compare_distance_modulus,
    compare_distance_transverse,
    compare_growth_factor,
    compare_growth_rate,
    compare_Hubble,
    compare_Omega_de,
    compare_Omega_g,
    compare_Omega_k,
    compare_Omega_m,
    compare_Omega_mnu,
    compare_Omega_nu,
    compare_scale_factor,
    compare_Sigma_crit,
)
from numcosmo_py.ccl.comparison._core import (
    CompareFunc1d,
    compute_times,
)
from numcosmo_py.ccl.comparison._halo import (
    compare_halo_bias,
    compare_halo_bias_sigma,
    compare_mass_function,
    compare_multiplicity_function,
)
from numcosmo_py.ccl.comparison._halo_model import (
    compare_halo_model_power_spectrum,
)
from numcosmo_py.ccl.comparison._powspec import (
    compare_power_spectrum_linear,
    compare_power_spectrum_nonlinear,
    compare_sigma_r,
)
from numcosmo_py.ccl.comparison._two_point import (
    compare_cmb_isw_auto,
    compare_cmb_isw_kernel,
    compare_cmb_len_auto,
    compare_cmb_lens_kernel,
    compare_galaxy_number_count_auto,
    compare_galaxy_number_count_kernel,
    compare_galaxy_weak_lensing_auto,
    compare_galaxy_weak_lensing_kernel,
    compare_tsz_auto,
    compare_tsz_kernel,
    prepare_dndz,
)

__all__ = [
    "CompareFunc1d",
    "compare_Hubble",
    "compare_Omega_de",
    "compare_Omega_g",
    "compare_Omega_k",
    "compare_Omega_m",
    "compare_Omega_mnu",
    "compare_Omega_nu",
    "compare_Sigma_crit",
    "compare_cmb_isw_auto",
    "compare_cmb_isw_kernel",
    "compare_cmb_len_auto",
    "compare_cmb_lens_kernel",
    "compare_distance_angular_diameter",
    "compare_distance_comoving",
    "compare_distance_comoving_volume",
    "compare_distance_lookback_time",
    "compare_distance_luminosity",
    "compare_distance_modulus",
    "compare_distance_transverse",
    "compare_galaxy_number_count_auto",
    "compare_galaxy_number_count_kernel",
    "compare_galaxy_weak_lensing_auto",
    "compare_galaxy_weak_lensing_kernel",
    "compare_growth_factor",
    "compare_growth_rate",
    "compare_halo_bias",
    "compare_halo_bias_sigma",
    "compare_halo_model_power_spectrum",
    "compare_mass_function",
    "compare_multiplicity_function",
    "compare_power_spectrum_linear",
    "compare_power_spectrum_nonlinear",
    "compare_scale_factor",
    "compare_sigma_r",
    "compare_tsz_auto",
    "compare_tsz_kernel",
    "compute_times",
    "prepare_dndz",
]
