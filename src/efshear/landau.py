"""Landau sensitivity screen for the zone-centre xy contribution at 300 K.

Coefficients: unstarred SrTiO3 Landau coefficients of G. Bai et al., J. Adv. Dielectr. 5, 1550031 (2015),
Table 1, https://doi.org/10.1142/S2010135X15500319, used as a strain-relaxed bulk polynomial

    F = a1 sum_i P_i^2 + a11 sum_i P_i^4 + a12 sum_{i<j} P_i^2 P_j^2 - E P_z

(SI units, T in kelvin). This is a strain-relaxed bulk polynomial, sensitivity illustration only, not a fixed-cell
phonon calculation. No film terms or imposed misfit.

At the analytic zone centre, xy shear probes the transverse pair for a [001] field; no xz estimate is made here.
The centre-only share CENTER_SHARE is the rounded finite-mesh value of S. Moid, Eur. Phys. J. B 99, 187 (2026),
Table 1, https://doi.org/10.1140/epjb/s10051-026-01298-w; it is not a finite-q weight. The 2 K weights use
illustrative energies only; no neutron fit or measured width is inferred.

Ported from the author's working script ``landau_screen.py`` (21 December 2026); formulae and constants unchanged.
"""

from math import copysign, exp, expm1, isclose, nan, sqrt, tanh
from typing import NamedTuple

__all__ = [
    "T",
    "A1",
    "A11",
    "A12",
    "CENTER_CM",
    "CENTER_SHARE",
    "HC_KB_CM",
    "KB_MEV",
    "thermal",
    "ratios",
    "xy_ratio",
    "a1",
    "LandauShifts",
    "shifts",
    "PERPENDICULAR_CASES",
    "perpendicular_shift",
    "omega_model_cm1",
]

#: Temperature of the screen, K.
T = 300.0
#: Bai et al. (2015) Table 1: a1(T) = 4.05e7 [coth(54/T) - coth(54/30)], SI units.
A1 = 4.05e7 * (1 / tanh(54 / T) - 1 / tanh(54 / 30))
#: Bai et al. (2015) Table 1: quartic coefficients, SI units (a11 sum P_i^4 + a12 sum_{i<j} P_i^2 P_j^2).
A11, A12 = 1.70e9, 1.37e9
#: Approximate 300 K TO1 frequency, cm^-1 (Moid 2026, section 3.3).
CENTER_CM = 89.0
#: Rounded finite-mesh centre-only share of eta_xyxy (Moid 2026, Table 1).
CENTER_SHARE = 0.003
#: h c / k_B in K cm.
HC_KB_CM = 1.4387768775
#: k_B in meV/K.
KB_MEV = 0.08617333262


def thermal(x):
    """C/k_B for a fixed-frequency Bose oscillator, with x = hbar omega / (k_B T)."""
    if x == 0:
        return 1.0
    return exp(-x) * (x / -expm1(-x)) ** 2


def ratios(field_kV_cm):
    """Equilibrium polarisation and frequency ratios at a [001] field.

    Input in kV/cm. Returns (P_z in C/m^2, parallel cyclic-frequency ratio, perpendicular cyclic-frequency ratio),
    with squared-frequency ratios taken from the curvature ratios at fixed mode mass and effective charge.
    """
    E = field_kV_cm * 1e5
    p = E / (2 * A1)
    for _ in range(15):
        p -= (2 * A1 * p + 4 * A11 * p**3 - E) / (2 * A1 + 12 * A11 * p * p)
    assert isclose(2 * A1 * p + 4 * A11 * p**3, E, rel_tol=1e-12, abs_tol=1e-9)
    parallel = sqrt(1 + 6 * A11 * p * p / A1)
    perpendicular = sqrt(1 + A12 * p * p / A1)
    return p, parallel, perpendicular


def xy_ratio(field_kV_cm, L_ratio=1.0, width_ratio=1.0):
    """Ratio of the centre xy contribution at field to its zero-field value.

    Occupation approximation, constant oscillator mass and [001] symmetry: the perpendicular pair changes by
    R_W R_L^2 / (R_omega^4 R_Gamma). ``L_ratio`` and ``width_ratio`` are the assumed ratios of the projected
    derivative and the linewidth.
    """
    if width_ratio <= 0:
        raise ValueError("Need a positive linewidth ratio")
    t = ratios(field_kV_cm)[2]
    x = HC_KB_CM * CENTER_CM / T
    return thermal(t * x) / thermal(x) * L_ratio**2 / (t**4 * width_ratio)


# Temperature-dependent extension. Same polynomial and coefficients; a1 at any T from the Barrett form above.
# Strain-relaxed bulk cubic polynomial; ignores the antiferrodistortive tetragonal phase below about 105 K and domain
# structure; model, not measurement. With these coefficients a1(T) <= 0 for T <= 30 K (the Barrett form changes sign
# at 30 K): the polynomial has no paraelectric state there, and ``shifts`` returns NaN with ``paraelectric`` False.


def a1(T):
    """Bai et al. (2015) Table 1: a1(T) = 4.05e7 [coth(54/T) - coth(54/30)], SI units; a1(300 K) equals ``A1``."""
    if not T > 0:
        raise ValueError("Need a positive temperature")
    return 4.05e7 * (1 / tanh(54 / T) - 1 / tanh(54 / 30))


class LandauShifts(NamedTuple):
    """Equilibrium P_z (C/m^2) and squared-frequency ratios at a [001] field; NaN where a1 <= 0."""

    T: float
    field_kV_cm: float
    a1: float
    P_z: float
    parallel_sq: float
    perpendicular_sq: float
    paraelectric: bool


def shifts(field_kV_cm, T):
    """P_z and the squared-frequency ratios 1 + 6 a11 P^2/a1 (parallel) and 1 + a12 P^2/a1 (perpendicular).

    Solves 2 a1 P + 4 a11 P^3 = E by Newton iteration from E/(2 a1) (as ``ratios`` does; from the cubic root when
    that is smaller), 15 steps and then until converged. For
    a1(T) <= 0 the cubic polynomial has no paraelectric reference state; P_z and both ratios are NaN and
    ``paraelectric`` is False. No coupling to the antiferrodistortive order is included.
    """
    a = a1(T)
    if a <= 0:
        return LandauShifts(T, field_kV_cm, a, nan, nan, nan, False)
    E = field_kV_cm * 1e5
    p = abs(E) / (2 * a)
    p = min(p, (abs(E) / (4 * A11)) ** (1 / 3))  # cubic-dominated start when a1 is small; equals E/(2 a1) otherwise
    for n in range(200):  # the first 15 steps are those of ``ratios``, so the 300 K values agree bit for bit
        if n >= 15 and isclose(2 * a * p + 4 * A11 * p**3, abs(E), rel_tol=1e-13, abs_tol=1e-10):
            break
        p -= (2 * a * p + 4 * A11 * p**3 - abs(E)) / (2 * a + 12 * A11 * p * p)
    assert isclose(2 * a * p + 4 * A11 * p**3, abs(E), rel_tol=1e-12, abs_tol=1e-9)
    p = copysign(p, E) if E else 0.0
    return LandauShifts(T, field_kV_cm, a, p, 1 + 6 * A11 * p * p / a, 1 + A12 * p * p / a, True)


#: Cases for the perpendicular squared-frequency ratio (Section 2.3 decision): central a12 value and two limits.
PERPENDICULAR_CASES = ("landau", "zero", "parallel")


def perpendicular_shift(field_kV_cm, T, case="landau"):
    """Perpendicular squared-frequency ratio: "landau" = 1 + a12 P^2/a1 (central), "zero" = 1 (no hardening),
    "parallel" = 1 + 6 a11 P^2/a1 (isotropic upper case). NaN where the model has no paraelectric state."""
    if case not in PERPENDICULAR_CASES:
        raise ValueError(f"case must be one of {PERPENDICULAR_CASES}")
    s = shifts(field_kV_cm, T)
    if case == "zero":
        return 1.0 if s.paraelectric else nan
    return s.perpendicular_sq if case == "landau" else s.parallel_sq


def omega_model_cm1(T, omega_300_cm1=CENTER_CM):
    """Zero-field soft-mode frequency from Omega proportional to sqrt(a1), normalised to ``omega_300_cm1`` at 300 K;
    NaN where a1 <= 0."""
    a = a1(T)
    return omega_300_cm1 * sqrt(a / A1) if a > 0 else nan
