"""Quantum-paraelectric Landau model for SrTiO3 under a [001] field, calibrated to measured soft-mode frequencies.

Scope: quantum-paraelectric Barrett form calibrated to measured soft-mode frequencies; degenerate zero-field reference.
Tetragonal domain scenarios are evaluated separately in tetragonal.py.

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
3. Quartic coefficients. Delta(E) = Delta0 sqrt(1 + 6 a11 P^2/a1(2 K)), with 2 a1 P + 4 a11 P^3 = E and a1(2 K) of
   the calibrated model held fixed. Central (``fit_a11_common``): one zero-field gap Delta0 and one a11 fitted to all
   six parallel gaps of Jacobsen Fig. 5(a) (TASP 0, 3.4, 6.8 kV/cm; EIGER 0, 4.5, 9 kV/cm), the plotted vertical
   errors taken as independent standard deviations; chi^2 and degrees of freedom are reported, the a11 interval is
   the chi^2 profile (Delta0 refitted at each a11, Delta chi^2 = 1), and a11 with Delta0 fixed at its -1 and +1 sigma
   ends is a separate uncertainty row. Sensitivity: each instrument fitted with its own zero-field point
   (``fit_a11("TASP")``, ``fit_a11("EIGER")``; constants A11_TASP, A11_EIGER); their ratio is a sensitivity to fixing
   the two inferred baselines, not a measured instrument systematic. One continuous model is used per curve; ratios
   to different zero-field points are not combined. a12 = a11 (1.37/1.70), which keeps Bai's ratio.
4. Perpendicular branch, three cases: "landau" 1 + a12 P^2/a1 (central), "zero" 1 (no hardening), "parallel"
   1 + 6 a11 P^2/a1 (parallel-like hardening).

This is a model with stated inputs, not a measurement. The fitted constants below are reproduced by
``scripts/calibrate_landau_qpe.py`` and checked by ``tests/test_landau_qpe.py``.
"""

from math import copysign, isclose, nan, sqrt
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd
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
    "DELTA0_COMMON_MEV",
    "DELTA0_COMMON_ERR_MEV",
    "A11_TASP",
    "A11_TASP_ERR",
    "A11_EIGER",
    "A11_EIGER_ERR",
    "A12",
    "A12_OVER_A11",
    "A12_OVER_A11_SHENG",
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
    "CommonA11",
    "fit_a11_common",
    "TiedA11",
    "fit_a11_tied",
    "INSTRUMENTS",
    "CENTRAL_CALIBRATION",
    "JACOBSEN_FIG5A",
    "InstrumentA11",
    "instrument_gaps",
    "fit_a11_instrument",
    "PERPENDICULAR_CASES",
    "perpendicular_shift_qpe",
]

SCOPE = ("quantum-paraelectric Barrett form calibrated to measured soft-mode frequencies; degenerate zero-field reference. "
         "Tetragonal domain scenarios are evaluated separately in tetragonal.py")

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
#: Central a11: common-gap fit to all six parallel gaps (fit_a11_common), SI units, and its linearised standard
#: error (large: a11 and Delta0 are strongly correlated; the chi^2 profile interval is in the calibration table).
A11 = 1809598493.4208045
A11_ERR = 1654272082.076928
#: Common zero-field gap of that fit, meV, and its standard error.
DELTA0_COMMON_MEV = 1.4815470907996318
DELTA0_COMMON_ERR_MEV = 0.24755417421749165
#: Sensitivity: a11 from the TASP series with its own zero-field point, SI units, and its error.
A11_TASP = 2765899704.5548654
A11_TASP_ERR = 212876184.51355556
#: Sensitivity: a11 from the EIGER series with its own zero-field point, SI units, and its error.
A11_EIGER = 661471270.8233618
A11_EIGER_ERR = 76587700.28499036
#: a12 = a11 * A12_OVER_A11, SI units.
A12 = A11 * A12_OVER_A11
#: Transferred-ratio sensitivity: a12/a11 = 4.85/2.10 as listed in G. Sheng et al., J. Appl. Phys. 108, 084113 (2010),
#: ref. 30 (original: Appl. Phys. Lett. 96, 232902 (2010); data/literature/transverse_coefficient.csv), applied at the
#: fitted a11. A sensitivity, not a calibration.
A12_OVER_A11_SHENG = 4.85 / 2.10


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


def shifts(field_kV_cm, T, a11=None, a12=None):  # a11 default: the central (TASP) value
    """P_z, parallel 1 + 6 a11 P^2/a1 and perpendicular (central) 1 + a12 P^2/a1 at T."""
    a11 = A11 if a11 is None else a11
    a12 = a11 * A12_OVER_A11 if a12 is None else a12
    a = a1(T)
    p = polarisation(field_kV_cm, a, a11)
    return QpeShifts(T, field_kV_cm, a, p, 1 + 6 * a11 * p * p / a, 1 + a12 * p * p / a)


def fit_a11(fields_kV_cm, delta_meV=None, delta_err_meV=None, delta0_meV=None, a1_value=None, p0=1e9):
    """Fit a11 to Delta(E) = Delta(0) sqrt(1 + 6 a11 P(E)^2/a1), weighted by the gap errors; returns (a11, error).

    ``fit_a11("TASP")`` or ``fit_a11("EIGER")`` instead fits one instrument's series of Jacobsen Fig. 5(a) with that
    instrument's own zero-field point and returns an ``InstrumentA11`` (see ``fit_a11_instrument``)."""
    if isinstance(fields_kV_cm, str):
        return fit_a11_instrument(fields_kV_cm)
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


#: Jacobsen et al. (2024) Fig. 5(a), as extracted in this repository.
JACOBSEN_FIG5A = Path(__file__).resolve().parents[2] / "data" / "literature" / "STO" / "jacobsen_2024" / \
    "fig5a_gap_vs_field.csv"
#: Instruments of Fig. 5(a): TASP (cold triple-axis, E_f = 8 meV) at 0, 3.4, 6.8 kV/cm; EIGER (thermal, E_f = 14.7 meV)
#: at 0, 4.5, 9 kV/cm. Each series is referred to its own zero-field point.
INSTRUMENTS = ("TASP", "EIGER")
#: Central calibration: one common zero-field gap for both instruments (per-instrument fits are sensitivities).
CENTRAL_CALIBRATION = "common"


class InstrumentA11(NamedTuple):
    """a11 from one instrument's parallel gaps, its error from the gap error bars, and the a11 values with that
    instrument's zero-field gap at its -1 and +1 standard-deviation ends (a separate uncertainty row)."""

    instrument: str
    a11: float
    a11_err: float
    a11_zero_minus: float
    a11_zero_plus: float
    delta0_meV: float
    delta0_err_meV: float
    fields_kV_cm: tuple


def instrument_gaps(instrument, path=JACOBSEN_FIG5A):
    """(zero-field row, field rows) of one instrument in Jacobsen Fig. 5(a); the zero-field tag is inferred (README)."""
    if instrument not in INSTRUMENTS:
        raise ValueError(f"instrument must be one of {INSTRUMENTS}")
    table = pd.read_csv(path, comment="#")
    mine = table[table.instrument == instrument]
    zero = mine[np.isclose(mine.field_nominal_kV_cm, 0)]
    if len(zero) != 1:
        raise ValueError(f"{instrument}: expected one zero-field point, found {len(zero)}")
    return zero.iloc[0], mine[mine.field_nominal_kV_cm > 0]


def fit_a11_instrument(instrument, a1_value=None, path=JACOBSEN_FIG5A):
    """a11 from one instrument's Fig. 5(a) series with its own zero-field gap, at a1(2 K) of the calibrated model."""
    a1_value = a1(2.0) if a1_value is None else a1_value
    zero, rows = instrument_gaps(instrument, path)
    d0, s0 = float(zero.delta_meV), float(zero.delta_err_meV)
    args = (rows.field_kV_cm, rows.delta_meV, rows.delta_err_meV)
    a11, err = fit_a11(*args, d0, a1_value)
    minus = fit_a11(*args, d0 - s0, a1_value)[0]
    plus = fit_a11(*args, d0 + s0, a1_value)[0]
    return InstrumentA11(instrument, a11, err, minus, plus, d0, s0, tuple(float(f) for f in rows.field_kV_cm))


class CommonA11(NamedTuple):
    """Common-gap fit: zero-field gap (meV) and a11 (SI) with standard errors and covariance, chi^2 and degrees of
    freedom; the chi^2-profile interval of a11 (Delta0 refitted); a11 with Delta0 fixed at its -1/+1 sigma ends; and
    the summed chi^2 and degrees of freedom of the two per-instrument fits (each with its own zero)."""

    delta0_meV: float
    delta0_err_meV: float
    a11: float
    a11_err: float
    covariance: np.ndarray
    chi2: float
    dof: int
    a11_profile_lo: float
    a11_profile_hi: float
    a11_zero_minus: float
    a11_zero_plus: float
    chi2_per_instrument: float
    dof_per_instrument: int


def _gap_model(fields, delta0, a11, a1_value):
    return np.array([delta0 * sqrt(1 + 6 * a11 * polarisation(f, a1_value, a11) ** 2 / a1_value) for f in fields])


def fit_a11_common(a1_value=None, path=JACOBSEN_FIG5A, scale=1e9):
    """One zero-field gap and one a11 for all points of Jacobsen Fig. 5(a) (both instruments), weighted by the plotted
    errors as independent standard deviations, at fixed a1(2 K); returns CommonA11."""
    a1_value = a1(2.0) if a1_value is None else a1_value
    table = pd.read_csv(path, comment="#")
    f, d, s = (table[c].to_numpy(float) for c in ("field_kV_cm", "delta_meV", "delta_err_meV"))

    def resid(p, fields=f, gaps=d, sig=s):
        return (_gap_model(fields, p[0], p[1] * scale, a1_value) - gaps) / sig

    opts = dict(xtol=1e-15, ftol=1e-15, gtol=1e-15)
    sol = least_squares(resid, [1.5, 2.0], bounds=([1e-6, 1e-6], [np.inf, np.inf]), **opts)
    cov = np.linalg.inv(sol.jac.T @ sol.jac)
    chi2 = float(sol.fun @ sol.fun)
    d0, a11 = float(sol.x[0]), float(sol.x[1]) * scale
    d0_err, a11_err = float(np.sqrt(cov[0, 0])), float(np.sqrt(cov[1, 1])) * scale

    def chi2_at(a11_value):  # profile: refit Delta0 at fixed a11
        r = least_squares(lambda p: resid([p[0], a11_value / scale]), [d0], **opts)
        return float(r.fun @ r.fun)

    from scipy.optimize import brentq
    lo = brentq(lambda x: chi2_at(x) - chi2 - 1, a11 * 1e-3, a11, xtol=1e-6 * a11)
    hi = brentq(lambda x: chi2_at(x) - chi2 - 1, a11, a11 * 50, xtol=1e-6 * a11)

    def a11_at(delta0):  # Delta0 fixed, a11 refitted
        r = least_squares(lambda p: resid([delta0, p[0]]), [a11 / scale], bounds=([1e-9], [np.inf]), **opts)
        return float(r.x[0]) * scale

    per_chi2, per_dof = 0.0, 0
    for inst in INSTRUMENTS:
        m = (table.instrument == inst).to_numpy()
        r = least_squares(lambda p: resid(p, f[m], d[m], s[m]), [1.5, 2.0], bounds=([1e-6, 1e-6], [np.inf, np.inf]),
                          **opts)
        per_chi2 += float(r.fun @ r.fun)
        per_dof += int(m.sum()) - 2
    return CommonA11(d0, d0_err, a11, a11_err, cov * np.array([[1, scale], [scale, scale**2]]), chi2,
                     len(f) - 2, lo, hi, a11_at(d0 - d0_err), a11_at(d0 + d0_err), per_chi2, per_dof)


class TiedA11(NamedTuple):
    """Tied-scale fit: the zero-field energy scale fixed to the model gap sqrt(kappa a1) at 2 K, a11 alone fitted to
    all six parallel gaps; chi^2 with len - 1 degrees of freedom (nominal, a conditional diagnostic)."""

    delta0_meV: float
    a11: float
    a11_err: float
    chi2: float
    dof: int


def fit_a11_tied(a1_value=None, kappa=None, path=JACOBSEN_FIG5A, scale=1e9):
    """a11 with the field-fit intercept tied to the model gap at 2 K (control for the free-scale common fit, whose
    intercept is a nuisance parameter; the free-scale fit fixes only a11/a1^3)."""
    a1_value = a1(2.0) if a1_value is None else a1_value
    kappa = KAPPA if kappa is None else kappa
    d0 = sqrt(kappa * a1_value) * MEV_PER_CM1
    table = pd.read_csv(path, comment="#")
    f, d, s = (table[c].to_numpy(float) for c in ("field_kV_cm", "delta_meV", "delta_err_meV"))
    sol = least_squares(lambda p: (_gap_model(f, d0, p[0] * scale, a1_value) - d) / s, [2.0], bounds=([1e-9], [np.inf]),
                        xtol=1e-15, ftol=1e-15, gtol=1e-15)
    err = float(np.sqrt(np.linalg.inv(sol.jac.T @ sol.jac)[0, 0])) * scale
    return TiedA11(d0, float(sol.x[0]) * scale, err, float(sol.fun @ sol.fun), len(f) - 1)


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

