"""Quantum-paraelectric Landau model for SrTiO3 under a [001] field, calibrated to measured soft-mode frequencies.

Scope: quantum-paraelectric Barrett form calibrated to measured soft-mode frequencies; single tetragonal domain with
axis along the field assumed below about 105 K; antiferrodistortive coupling not included.

Polynomial (SI units, T in kelvin), as in ``efshear.landau`` but with a1 replaced:

    F = a1(T) sum_i P_i^2 + a11 sum_i P_i^4 + a12 sum_{i<j} P_i^2 P_j^2 - E P_z

1. Shape. a1(T) = A [(T1/2) coth(T1/2T) - T0] (Barrett form), and Omega^2(T) = kappa a1(T) for the zero-field soft
   mode (Lyddane-Sachs-Teller proportionality at fixed mode mass and effective charge). T1, T0 and the product
   kappa A are fitted to Omega^2 from:
   - H. Vogt, Phys. Rev. B 51, 8046 (1995), Fig. 6, in the reading of S. Moid, Eur. Phys. J. B 99, 187 (2026)
     (``data/paper1/softmode_inputs_SrTiO3.csv``): cubic F1u at T >= 110 K, and the Eu component below 105 K,
     taken as the in-plane branch of the tetragonal phase;
   - H. Jacobsen et al., Phys. Rev. B 110, 054302 (2024), Fig. 5(a): the zero-field gap at 2 K (TASP point).
   The residual is ln(Omega^2), with unit weight per point (the digitised series carries no errors). Yamada and
   Shirane (1969) is held out of the fit and serves only as an independent check.
2. SI scale. A is fixed by matching the mean of a1 over 150-300 K (1 K grid) to the mean of the a1 of G. Bai et al.,
   J. Adv. Dielectr. 5, 1550031 (2015), Table 1, over the same grid. Bai's Omega lies within about 7 % of the
   measured values there. kappa = (kappa A)/A.
3. Quartic coefficients. a11 is fitted to Jacobsen's TASP parallel gaps at 3.4 and 6.8 kV/cm through
   Delta(E)^2/Delta(0)^2 = 1 + 6 a11 P^2/a1(2 K), with 2 a1 P + 4 a11 P^3 = E and Delta(0) the TASP zero-field gap.
   The EIGER points at 4.5 and 9 kV/cm are held out. a12 = a11 (1.37/1.70), which keeps Bai's ratio.
4. Perpendicular branch, three cases: "landau" 1 + a12 P^2/a1 (central), "zero" 1 (no hardening), "parallel"
   1 + 6 a11 P^2/a1 (parallel-like hardening).

This is a model with stated inputs, not a measurement. The fitted constants below are reproduced by
``scripts/calibrate_landau_qpe.py`` and checked by ``tests/test_landau_qpe.py``.
"""

from math import copysign, isclose, nan, sqrt
from typing import NamedTuple

import numpy as np
from scipy.optimize import least_squares

from . import landau

__all__ = [
    "SCOPE",
    "T1",
    "T0",
    "KAPPA_A_CM2_PER_K",
    "A",
    "KAPPA",
    "A11",
    "A11_ERR",
    "A12",
    "A12_OVER_A11",
    "BAI_MATCH_RANGE_K",
    "MEV_PER_CM1",
    "barrett",
    "a1",
    "omega_cm1",
    "fit_barrett",
    "match_bai_scale",
    "polarisation",
    "QpeShifts",
    "shifts",
    "fit_a11",
    "PERPENDICULAR_CASES",
    "perpendicular_shift_qpe",
]

SCOPE = ("quantum-paraelectric Barrett form calibrated to measured soft-mode frequencies; single tetragonal domain "
         "with axis along the field assumed below about 105 K; antiferrodistortive coupling not included")

#: meV per cm^-1.
MEV_PER_CM1 = 0.12398419843320026
#: Temperature range of the SI-scale match to Bai et al. (2015), K.
BAI_MATCH_RANGE_K = (150.0, 300.0)
#: Bai et al. (2015) ratio a12/a11, kept for the central perpendicular case.
A12_OVER_A11 = landau.A12 / landau.A11

# Calibrated values (scripts/calibrate_landau_qpe.py; data/processed/landau_qpe_calibration.csv).
#: Barrett T1, K.
T1 = 103.25068122856499
#: Barrett T0, K.
T0 = 47.95018073947372
#: kappa A, cm^-2 K^-1: Omega^2 = kappa A [(T1/2) coth(T1/2T) - T0].
KAPPA_A_CM2_PER_K = 31.405083533934036
#: A, SI units per K (a1 in J m C^-2).
A = 713975.84988465
#: kappa = Omega^2 / a1, cm^-2 per SI unit of a1.
KAPPA = 4.398619860742887e-05
#: a11 fitted to the TASP parallel gaps, SI units, and its one-standard-deviation error from the gap error bars.
A11 = 2765899704.5548654
A11_ERR = 212876184.51355556
#: a12 = a11 * A12_OVER_A11, SI units.
A12 = A11 * A12_OVER_A11


def barrett(T, t1=None, t0=None):
    """Barrett bracket (T1/2) coth(T1/2T) - T0 in K; at T = 0 it is T1/2 - T0. Accepts arrays."""
    t1 = T1 if t1 is None else t1
    t0 = T0 if t0 is None else t0
    T = np.asarray(T, dtype=float)
    if np.any(T < 0):
        raise ValueError("Need a non-negative temperature")
    with np.errstate(divide="ignore", over="ignore"):
        x = np.where(T > 0, t1 / (2 * np.where(T > 0, T, 1.0)), np.inf)
        coth = np.where(x > 20, 1.0, 1 / np.tanh(np.minimum(x, 20)))
        coth = np.where(x < 1e-8, 2 * np.where(T > 0, T, 1.0) / t1, coth)  # T >> T1: (T1/2) coth -> T
    out = 0.5 * t1 * coth - t0
    return float(out) if out.ndim == 0 else out


def a1(T):
    """Calibrated a1(T) = A [(T1/2) coth(T1/2T) - T0], SI units."""
    return A * barrett(T)


def omega_cm1(T):
    """Zero-field soft-mode frequency sqrt(kappa A [(T1/2) coth(T1/2T) - T0]), cm^-1; NaN where a1 <= 0."""
    b = np.asarray(barrett(T))
    out = np.where(b > 0, np.sqrt(KAPPA_A_CM2_PER_K * np.clip(b, 0, None)), nan)
    return float(out) if out.ndim == 0 else out


class BarrettFit(NamedTuple):
    t1: float
    t0: float
    kappa_a: float
    cov: np.ndarray  # covariance of (t1, t0, kappa_a), scaled by the residual variance
    rms_log: float  # rms of ln(Omega^2) residuals
    n: int


def fit_barrett(T, omega, p0=(100.0, 40.0, 40.0)):
    """Fit Omega^2 = kappa A [(T1/2) coth(T1/2T) - T0] to (T, Omega) by least squares in ln(Omega^2), unit weights.

    Returns BarrettFit with the covariance scaled by the residual variance (no measurement errors are used)."""
    T = np.asarray(T, float)
    w2 = np.asarray(omega, float) ** 2

    def resid(p):
        b = barrett(T, p[0], p[1])
        return np.log(np.clip(p[2] * b, 1e-300, None)) - np.log(w2)

    sol = least_squares(resid, p0, bounds=([1e-3, -np.inf, 1e-12], [np.inf, np.inf, np.inf]), x_scale="jac",
                        xtol=1e-14, ftol=1e-14, gtol=1e-14)
    dof = len(T) - 3
    s2 = float(sol.fun @ sol.fun) / dof if dof > 0 else nan
    cov = np.linalg.pinv(sol.jac.T @ sol.jac) * s2
    return BarrettFit(*map(float, sol.x), cov, float(np.sqrt(np.mean(sol.fun**2))), len(T))


def match_bai_scale(t1, t0, T_range=BAI_MATCH_RANGE_K):
    """A such that the mean of A [(T1/2) coth(T1/2T) - T0] over a 1 K grid on T_range equals the mean of Bai's a1."""
    grid = np.arange(T_range[0], T_range[1] + 0.5, 1.0)
    bai = np.mean([landau.a1(t) for t in grid])
    return float(bai / np.mean(barrett(grid, t1, t0)))


def polarisation(field_kV_cm, a1_value, a11):
    """P_z (C/m^2) solving 2 a1 P + 4 a11 P^3 = E for a1 > 0, a11 > 0; odd in the field."""
    if not a1_value > 0:
        raise ValueError("Need a1 > 0 (paraelectric reference state)")
    if not a11 > 0:
        raise ValueError("Need a11 > 0")
    E = abs(field_kV_cm) * 1e5
    if E == 0:
        return 0.0
    p = min(E / (2 * a1_value), (E / (4 * a11)) ** (1 / 3))
    for _ in range(200):
        f = 2 * a1_value * p + 4 * a11 * p**3 - E
        if isclose(f + E, E, rel_tol=1e-14):
            break
        p -= f / (2 * a1_value + 12 * a11 * p * p)
    assert isclose(2 * a1_value * p + 4 * a11 * p**3, E, rel_tol=1e-12)
    return copysign(p, field_kV_cm)


class QpeShifts(NamedTuple):
    """Equilibrium P_z (C/m^2) and squared-frequency ratios at a [001] field in the calibrated model."""

    T: float
    field_kV_cm: float
    a1: float
    P_z: float
    parallel_sq: float
    perpendicular_sq: float


def shifts(field_kV_cm, T, a11=None, a12=None):
    """P_z, parallel 1 + 6 a11 P^2/a1 and perpendicular (central) 1 + a12 P^2/a1 at T."""
    a11 = A11 if a11 is None else a11
    a12 = a11 * A12_OVER_A11 if a12 is None else a12
    a = a1(T)
    p = polarisation(field_kV_cm, a, a11)
    return QpeShifts(T, field_kV_cm, a, p, 1 + 6 * a11 * p * p / a, 1 + a12 * p * p / a)


def fit_a11(fields_kV_cm, delta_meV, delta_err_meV, delta0_meV, a1_value, p0=1e9):
    """Fit a11 to Delta(E) = Delta(0) sqrt(1 + 6 a11 P(E)^2/a1), weighted by the gap errors; returns (a11, error)."""
    fields = np.asarray(fields_kV_cm, float)
    d = np.asarray(delta_meV, float)
    s = np.asarray(delta_err_meV, float)

    def model(a11):
        return np.array([delta0_meV * sqrt(1 + 6 * a11 * polarisation(f, a1_value, a11) ** 2 / a1_value)
                         for f in fields])

    def resid(x):
        return (model(x[0] * p0) - d) / s

    sol = least_squares(resid, [1.0], bounds=([1e-6], [np.inf]), xtol=1e-14, ftol=1e-14, gtol=1e-14)
    err = float(np.sqrt(np.linalg.inv(sol.jac.T @ sol.jac)[0, 0])) * p0
    return float(sol.x[0] * p0), err


#: Cases for the perpendicular squared-frequency ratio (decision of 22 Dec 2026): central and two limits.
PERPENDICULAR_CASES = ("landau", "zero", "parallel")


def perpendicular_shift_qpe(field_kV_cm, T, case="landau"):
    """Perpendicular squared-frequency ratio Delta_perp(E)^2/Delta_perp(0)^2 in the calibrated model:
    "landau" 1 + a12 P^2/a1 (central), "zero" 1 (no hardening), "parallel" 1 + 6 a11 P^2/a1."""
    if case not in PERPENDICULAR_CASES:
        raise ValueError(f"case must be one of {PERPENDICULAR_CASES}")
    if case == "zero":
        return 1.0
    s = shifts(field_kV_cm, T)
    return s.perpendicular_sq if case == "landau" else s.parallel_sq

