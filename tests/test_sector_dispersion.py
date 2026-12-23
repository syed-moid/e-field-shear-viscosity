"""Tests for the measured (sine) dispersion form in the sector integrals."""

import numpy as np
import pytest
from scipy.constants import Boltzmann as KB
from scipy.constants import hbar as HB
from scipy.integrate import quad

from efshear.sector import Branch, sector_eta, sector_eta_pair

C = 2 * np.pi * 2.99792458e10
D_A = 2.73945e-10
V = 8.62e3


def test_sine_omega_limits():
    b = Branch(10.0 * C, V, 0.5 * C, sine_d=D_A)
    assert float(b.omega(0.0)) == pytest.approx(10.0 * C, rel=1e-15, abs=0.0)
    q = 1e5  # small q: Delta + v^2 q^2/Delta (relative O(q^2) correction ~2e-7), matched by sqrt(2) v isotropic
    expected = b.delta + (V * q) ** 2 / b.delta
    assert float(b.omega(q)) - b.delta == pytest.approx(expected - b.delta, rel=1e-6, abs=0.0)
    iso = Branch(10.0 * C, np.sqrt(2) * V, 0.5 * C)
    assert float(iso.omega(q)) - iso.delta == pytest.approx(expected - b.delta, rel=1e-6, abs=0.0)
    big = 1.0 / D_A * 0.3  # large Delta -> 0 limit: slope scale v
    b0 = Branch(1e-6 * C, V, 0.5 * C, sine_d=D_A)
    assert float(b0.omega(big)) == pytest.approx(V / D_A * np.sin(0.3), rel=1e-6, abs=0.0)


@pytest.mark.parametrize("kernel", ["occupation", "stress"])
def test_sine_sector_matches_direct_quadrature(kernel):
    T, qc, L = 15.0, 1.4675e9, 3.9e24
    b = Branch(10.5 * C, V, 0.49 * C, 2, sine_d=D_A)

    def f(q):
        w = b.omega(q)
        x = HB * w / (KB * T)
        W = KB * T * x * x * np.exp(-x) / np.expm1(-x) ** 2
        tau = 1 / (2 * b.gamma) + (2 * b.gamma / w**2 if kernel == "stress" else 0)
        return 2 * W * L**2 / (4 * w**4) * tau * 4 * np.pi * q * q / (2 * np.pi) ** 3

    direct = quad(f, 0, qc, epsabs=0, epsrel=1e-12, limit=500, points=[b.delta / V])[0]
    assert sector_eta([b], L, T, kernel, q_cut=qc).eta == pytest.approx(direct, rel=1e-9, abs=0.0)


def test_sine_pair_equals_diagonal_sector_at_equal_gaps():
    a = Branch(10.5 * C, V, 0.49 * C, 1, sine_d=D_A)
    two = Branch(10.5 * C, V, 0.49 * C, 2, sine_d=D_A)
    pair = sector_eta_pair(a, a, 3.9e24, 15.0, q_cut=1.4675e9).eta
    diag = sector_eta([two], 3.9e24, 15.0, "stress", q_cut=1.4675e9, classical=True).eta
    assert pair == pytest.approx(diag, rel=1e-10, abs=0.0)


def test_non_monotonic_cutoff_rejected():
    b = Branch(10.5 * C, V, 0.49 * C, 2, sine_d=D_A)
    with pytest.raises(ValueError):
        sector_eta([b], 3.9e24, 15.0, q_cut=0.6 * np.pi / D_A)
