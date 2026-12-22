"""efshear.kernels.term must agree with the stress-correlator kernel of the zero-field package (latvisc)."""

from math import pi

import numpy as np
import pytest

from efshear.kernels import term
from latvisc.viscosity import shear_viscosity, thz_to_rad_per_s, tau_two_pole_stress

# (cyclic f in THz, cyclic HWHM in THz): underdamped, near the sign change of d tau / d Gamma, critical, overdamped
CASES = [(5.0, 0.2), (2.67, 0.05), (1.0, 0.5), (1.0, 1.0), (0.5, 1.5), (3.0, 7.5)]


@pytest.mark.parametrize("f, half", CASES)
@pytest.mark.parametrize("T", [250.0, 300.0])
def test_stress_term_matches_latvisc(f, half, T):
    K = -12.0  # THz^2 per unit engineering shear
    gamma = -K / (2*f*f)
    omega = thz_to_rad_per_s(f)
    linewidth = 2*pi*1e12*half
    volume = 1.0
    eta_latvisc = shear_viscosity([omega], [gamma], [tau_two_pole_stress(omega, linewidth)], volume, T)
    assert np.isclose(term(f, half, K, T, stress=True)/volume, eta_latvisc, rtol=1e-12)


@pytest.mark.parametrize("f, half", CASES)
def test_stress_time_matches_latvisc(f, half):
    """Isolate the time: term(stress) / term(occupation) * 1/(2 Gamma) = tau_two_pole_stress."""
    T = 300.0
    omega = thz_to_rad_per_s(f)
    linewidth = 2*pi*1e12*half
    tau_occ = 1/(2*linewidth)
    ratio = term(f, half, 1.0, T, stress=True)/term(f, half, 1.0, T, stress=False)
    assert np.isclose(ratio*tau_occ, tau_two_pole_stress(omega, linewidth), rtol=1e-12)
