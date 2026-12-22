"""Soft transverse-optic dispersion of H. Jacobsen et al., Phys. Rev. B 110, 054302 (2024), Eq. (2), and its fitter.

Eq. (2) as printed:

    hbar omega_TO(q) = Delta/2 + sqrt((Delta/2)^2 + C^2 sin^2(D |q|)),

with Delta the gap at q = 0. Energies are in meV. The paper does not give the units of D. This module assumes that
D |q| is dimensionless with |q| in inverse angstrom, so D is in angstrom; the assumption is the single constant
``Q_UNIT_PER_INV_ANGSTROM`` (the number of |q| units per inverse angstrom used inside the sine) and can be changed
there. Wave vectors in reciprocal-lattice units are converted with a = 3.89 angstrom, the cubic lattice parameter
used in Sect. II of the paper.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import curve_fit

__all__ = [
    "A_JACOBSEN_M",
    "Q_UNIT_PER_INV_ANGSTROM",
    "DIRECTIONS",
    "q_rlu_to_inv_angstrom",
    "jacobsen_to",
    "gap_limit",
    "slope_limit",
    "DispersionFit",
    "fit_dispersion",
]

#: Cubic lattice parameter of Jacobsen et al. (2024), Sect. II, in metres.
A_JACOBSEN_M = 3.89e-10
#: Units of |q| inside sin(D |q|) per inverse angstrom. 1.0 means D is in angstrom (assumption, not from the paper).
Q_UNIT_PER_INV_ANGSTROM = 1.0
#: Length of the reduced wave vector, in units of 2 pi / a, per unit of the coordinate H along each scan direction.
DIRECTIONS = {"H0_2": 1.0, "HH_2": np.sqrt(2.0)}

_PARAMETERS = ("delta", "C", "D")


def q_rlu_to_inv_angstrom(q_rlu, direction="H0_2", a=A_JACOBSEN_M):
    """|q| in inverse angstrom from the scan coordinate H (r.l.u.) along (H,0,2) or (H,H,2) around (0,0,2)."""
    if direction not in DIRECTIONS:
        raise ValueError(f"direction must be one of {sorted(DIRECTIONS)}")
    return np.abs(np.asarray(q_rlu, float)) * DIRECTIONS[direction] * 2.0 * np.pi / (a * 1e10)


def _energy(q_inv_angstrom, delta, C, D):
    s = np.sin(D * Q_UNIT_PER_INV_ANGSTROM * np.abs(np.asarray(q_inv_angstrom, float)))
    half = 0.5 * delta
    return half + np.sqrt(half * half + (C * s) ** 2)


def jacobsen_to(q_rlu, delta, C, D, a=A_JACOBSEN_M, direction="H0_2"):
    """hbar omega_TO in meV from Eq. (2), with q given in r.l.u. along ``direction`` and Delta, C in meV, D in
    the units fixed by ``Q_UNIT_PER_INV_ANGSTROM`` (angstrom by default)."""
    return _energy(q_rlu_to_inv_angstrom(q_rlu, direction, a), delta, C, D)


def gap_limit(delta, C, D):
    """Energy at q = 0: Eq. (2) gives Delta for any C and D."""
    return float(_energy(0.0, delta, C, D))


def slope_limit(C, D):
    """Small-q slope d(hbar omega)/d|q| for Delta -> 0: hbar v = C D (meV times the unit of D)."""
    return C * D


@dataclass(frozen=True)
class DispersionFit:
    """Least-squares result: fitted names, all three parameter values, standard errors (zero for fixed ones), the
    covariance of the free parameters, their correlation matrix, residual sum of squares and degrees of freedom."""

    free: tuple
    values: dict
    errors: dict
    covariance: np.ndarray
    correlation: np.ndarray
    rss: float
    dof: int

    def corr(self, a, b):
        """Correlation coefficient of two free parameters."""
        i, j = self.free.index(a), self.free.index(b)
        return float(self.correlation[i, j])


def fit_dispersion(points, fix=None, p0=None, sigma=None, absolute_sigma=False):
    """Fit Eq. (2) to points (|q| in inverse angstrom, energy in meV).

    ``points`` is an (n, 2) array-like of (|q|, energy). ``fix`` maps any of "delta", "C", "D" to a fixed value; the
    others are fitted with scipy.optimize.curve_fit. ``p0`` gives starting values for the free parameters (defaults
    delta 2, C 20, D 3). With ``sigma`` None the errors come from the residual scatter (curve_fit default).
    Nothing other than (Delta, C, D) is fitted.
    """
    fix = dict(fix or {})
    unknown = set(fix) - set(_PARAMETERS)
    if unknown:
        raise ValueError(f"unknown parameters {sorted(unknown)}")
    free = tuple(p for p in _PARAMETERS if p not in fix)
    if not free:
        raise ValueError("at least one parameter must be free")
    data = np.asarray(points, float)
    q, energy = data[:, 0], data[:, 1]
    if len(q) <= len(free):
        raise ValueError("need more points than free parameters")
    start = {"delta": 2.0, "C": 20.0, "D": 3.0}
    start.update(p0 or {})

    def model(x, *args):
        values = dict(fix)
        values.update(zip(free, args))
        return _energy(x, values["delta"], values["C"], values["D"])

    popt, pcov = curve_fit(model, q, energy, p0=[start[p] for p in free], sigma=sigma,
                           absolute_sigma=absolute_sigma, maxfev=20000)
    values = dict(fix)
    values.update(zip(free, map(float, popt)))
    std = np.sqrt(np.diag(pcov))
    errors = {p: 0.0 for p in fix}
    errors.update(zip(free, map(float, std)))
    with np.errstate(invalid="ignore", divide="ignore"):
        correlation = pcov / np.outer(std, std)  # NaN where a standard error is zero (exact data)
    rss = float(np.sum((model(q, *popt) - energy) ** 2))
    return DispersionFit(free, values, errors, pcov, correlation, rss, len(q) - len(free))
