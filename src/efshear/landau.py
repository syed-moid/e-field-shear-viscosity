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

from math import exp, expm1, isclose, sqrt, tanh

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
