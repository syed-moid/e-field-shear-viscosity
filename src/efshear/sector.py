"""Continuum soft-sector contribution to the occupation shear viscosity ("A finite soft sector").

For branches b with model dispersion omega_b(q), constant projected coupling L_b and constant angular HWHM Gamma_b,
integrated over a sphere |q| < q_c:

    eta_S = sum_b g_b int_{|q|<q_c} d^3q/(2 pi)^3 W_b(q) |L_b|^2 / (4 omega_b^4) tau_b,

with W = (hbar omega)^2 n(n+1)/(k_B T), the occupation time tau = 1/(2 Gamma) or the stress-correlator time
tau_sigma = 1/(2 Gamma) + 2 Gamma/omega^2, and g_b the branch degeneracy (each branch counted once). SI units:
Delta, Gamma in rad/s, v in m/s, q_c in 1/m, L = d(omega^2)/dh in rad^2/s^2 per unit engineering shear h = 2s, T in
K; the result is in Pa s. This is a sector model result, not a full-zone viscosity: a spherical, isotropic model with
constant L and Gamma per branch.

Dispersion forms (``Branch``): isotropic omega^2 = Delta^2 + v^2 q^2 (default), or, with ``sine_d`` = D (m), the form
of H. Jacobsen et al., Phys. Rev. B 110, 054302 (2024), Eq. (2),

    omega(q) = Delta/2 + sqrt(Delta^2/4 + c^2 sin^2(D q)),   c = v/D,

so that v = c D is the slope scale C D/hbar of that equation. Its small-q expansion is Delta + v^2 q^2/Delta, which the
isotropic form matches with v -> sqrt(2) v (curvature), and its intermediate slope is v (the isotropic form with the
same v).

Pair terms (``sector_eta_pair``): for an off-diagonal derivative k between two branches, one pair per q,

    eta_P = int_{|q|<q_c} d^3q/(2 pi)^3 k^2 k_B T J(q),

with J = I_12/(omega_a^2 omega_b^2) for independent classical oscillators or the quantum Gaussian J of
``kernels.pair_quantum`` (thermal weight inside the frequency integral).

The radial integral uses q = (Delta/v) tan(theta), which maps the peak of omega^-4 near q ~ Delta/v onto a smooth
integrand, and Gauss-Legendre quadrature in theta; the number of nodes is doubled until two successive values agree
to ``rtol``.
"""

from dataclasses import dataclass

import numpy as np

from .kernels import pair_integral, pair_quantum
from scipy.constants import Boltzmann as K_B
from scipy.constants import hbar as HBAR

__all__ = ["KERNELS", "Branch", "SectorResult", "sector_eta", "sector_eta_pair", "sector_eta_gauss"]

KERNELS = ("occupation", "stress")


@dataclass(frozen=True)
class Branch:
    """Model branch: gap Delta (rad/s), velocity scale v (m/s), angular HWHM Gamma (rad/s), degeneracy, label, and
    ``sine_d`` (m) for the Jacobsen Eq. (2) form (None: isotropic omega^2 = Delta^2 + v^2 q^2)."""

    delta: float
    v: float
    gamma: float
    degeneracy: int = 1
    label: str = ""
    sine_d: float = None

    def __post_init__(self):
        if not (self.delta > 0 and self.v > 0 and self.gamma > 0):
            raise ValueError("Delta, v and Gamma must be positive")
        if int(self.degeneracy) != self.degeneracy or self.degeneracy < 1:
            raise ValueError("degeneracy must be a positive integer")
        if self.sine_d is not None and not self.sine_d > 0:
            raise ValueError("sine_d must be positive")

    def omega(self, q):
        """Angular frequency at |q| (1/m)."""
        q = np.asarray(q, float)
        if self.sine_d is None:
            return np.sqrt(self.delta**2 + (self.v * q) ** 2)
        c = self.v / self.sine_d
        return 0.5 * self.delta + np.sqrt(0.25 * self.delta**2 + (c * np.sin(self.sine_d * q)) ** 2)


@dataclass(frozen=True)
class SectorResult:
    """Total eta (Pa s), per-branch values, node count used and relative change at the last doubling."""

    eta: float
    by_branch: tuple
    n_grid: int
    rel_change: float


def _weight(omega, T, classical):
    if classical:
        return np.full_like(omega, K_B * T)
    x = HBAR * omega / (K_B * T)
    # (hbar omega)^2 n (n + 1) / (k_B T) = k_B T x^2 e^-x / (1 - e^-x)^2
    return K_B * T * (x / -np.expm1(-x)) ** 2 * np.exp(-x)


def _branch_eta(branch, L, T, kernel, q_cut, n, classical):
    theta_max = np.arctan(branch.v * q_cut / branch.delta)
    nodes, weights = np.polynomial.legendre.leggauss(n)
    theta = 0.5 * theta_max * (nodes + 1.0)
    w = 0.5 * theta_max * weights
    q = branch.delta / branch.v * np.tan(theta)
    dq = branch.delta / branch.v / np.cos(theta) ** 2
    if branch.sine_d is None:
        omega = branch.delta / np.cos(theta)  # sqrt(Delta^2 + v^2 q^2)
    else:
        if branch.sine_d * q_cut > np.pi / 2:
            raise ValueError("sine dispersion not monotonic below the cutoff (D q_c > pi/2)")
        omega = branch.omega(q)
    tau = 1.0 / (2.0 * branch.gamma)
    if kernel == "stress":
        tau = tau + 2.0 * branch.gamma / omega**2
    integrand = _weight(omega, T, classical) * L**2 / (4.0 * omega**4) * tau * 4.0 * np.pi * q**2 * dq
    return branch.degeneracy * float(np.sum(w * integrand)) / (2.0 * np.pi) ** 3


def sector_eta(branches, L, T, kernel="stress", q_cut=None, n_grid=32, rtol=1e-10, max_grid=4096,
               classical=False):
    """Soft-sector eta (Pa s) for ``branches`` with couplings ``L`` (one value per branch, or one for all).

    ``kernel`` is "occupation" or "stress"; ``q_cut`` the sphere radius in 1/m (required); ``n_grid`` the starting
    number of Gauss-Legendre nodes, doubled until the relative change is below ``rtol`` (ValueError if ``max_grid``
    is reached first). ``classical=True`` replaces W by k_B T (for limit checks only).
    """
    if kernel not in KERNELS:
        raise ValueError(f"kernel must be one of {KERNELS}")
    if q_cut is None or not q_cut > 0:
        raise ValueError("Need a positive cutoff q_cut (1/m)")
    if not T > 0:
        raise ValueError("Need a positive temperature")
    branches = list(branches)
    couplings = np.broadcast_to(np.asarray(L, float), (len(branches),))
    n = int(n_grid)
    previous = [_branch_eta(b, c, T, kernel, q_cut, n, classical) for b, c in zip(branches, couplings)]
    while True:
        n *= 2
        if n > max_grid:
            raise ValueError("radial quadrature did not converge")
        current = [_branch_eta(b, c, T, kernel, q_cut, n, classical) for b, c in zip(branches, couplings)]
        total, old = sum(current), sum(previous)
        change = abs(total - old) / abs(total) if total else 0.0
        if change < rtol:
            return SectorResult(total, tuple(current), n, change)
        previous = current


def _pair_eta(a, b, k, T, q_cut, n, model="classical"):
    scale = min(a.delta / a.v, b.delta / b.v)
    theta_max = np.arctan(q_cut / scale)
    nodes, weights = np.polynomial.legendre.leggauss(n)
    theta = 0.5 * theta_max * (nodes + 1.0)
    w = 0.5 * theta_max * weights
    q = scale * np.tan(theta)
    dq = scale / np.cos(theta) ** 2
    for br in (a, b):
        if br.sine_d is not None and br.sine_d * q_cut > np.pi / 2:
            raise ValueError("sine dispersion not monotonic below the cutoff (D q_c > pi/2)")
    wa2 = a.omega(q) ** 2
    wb2 = b.omega(q) ** 2
    if model == "classical":
        spectral = pair_integral(np.sqrt(wa2), np.sqrt(wb2), a.gamma, b.gamma) / (wa2 * wb2)
    else:
        spectral = pair_quantum(np.sqrt(wa2), np.sqrt(wb2), 2 * a.gamma, 2 * b.gamma, T,
                                classical=(model == "gauss_classical"))
    integrand = K_B * T * k**2 * spectral * 4.0 * np.pi * q**2 * dq
    return float(np.sum(w * integrand)) / (2.0 * np.pi) ** 3


def sector_eta_pair(branch_a, branch_b, k, T, q_cut=None, n_grid=32, rtol=1e-10, max_grid=4096,
                    model="classical"):
    """Pair-term sector eta (Pa s) for off-diagonal derivative ``k`` (rad^2/s^2 per unit h) between ``branch_a`` and
    ``branch_b`` (degeneracies not used: one pair per q). ``model`` "classical": classical pair integral;
    "gauss": quantum Gaussian pair (kernels.pair_quantum); "gauss_classical": its hbar -> 0 limit (checks). Same
    units, measure and convergence control as ``sector_eta``."""
    if q_cut is None or not q_cut > 0:
        raise ValueError("Need a positive cutoff q_cut (1/m)")
    if not T > 0:
        raise ValueError("Need a positive temperature")
    if model not in ("classical", "gauss", "gauss_classical"):
        raise ValueError("model must be classical, gauss or gauss_classical")
    n = int(n_grid)
    previous = _pair_eta(branch_a, branch_b, k, T, q_cut, n, model)
    while True:
        n *= 2
        if n > max_grid:
            raise ValueError("radial quadrature did not converge")
        current = _pair_eta(branch_a, branch_b, k, T, q_cut, n, model)
        change = abs(current - previous) / abs(current) if current else 0.0
        if change < rtol:
            return SectorResult(current, (current,), n, change)
        previous = current


def sector_eta_gauss(branch_a, branch_b, k, T, q_cut=None, **kw):
    """Quantum Gaussian pair-term sector eta (Pa s): ``sector_eta_pair`` with model "gauss". For the xy doublet pass
    the same branch twice (one pair with identical spectra = the two diagonalised modes +-k, by Wick); never add a
    diagonalised block to its pair representation."""
    return sector_eta_pair(branch_a, branch_b, k, T, q_cut=q_cut, model="gauss", **kw)
