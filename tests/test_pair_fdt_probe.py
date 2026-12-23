"""Finite-probe fluctuation-dissipation check of the quantum Gaussian pair kernel.

The static kernel J = pair_quantum(w1, w2, g1, g2, T) is the zero-frequency limit of the Kubo transform of the
product correlation <Q1^2 Q2^2>. At a probe frequency p the Kubo transform of a product of two unsymmetrised spectra
S_i(nu) = 2 hbar chi_i''(nu) / (1 - exp(-hbar nu / k_B T)) is

    J(p) = (1 - exp(-hbar p / k_B T)) / (hbar p) * (1 / 2 pi) int S_1(nu) S_2(p - nu) dnu / (2 k_B T),

which tends to the static form (1 / 2 pi) int S_1(nu) S_2(-nu) dnu / (2 (k_B T)^2) as p -> 0. Here everything is
written in reduced frequency y = nu / u0 with u0 = 2 pi c (1 cm^-1), so the inputs are wavenumbers and the integrand
is of order one; J scales as u0^-5. The test checks J(0) = J to 1e-12 and J(p) -> J (as p^2) at three small probes,
for the quantum regime (2 K), the low-temperature sector (15 K) and a classical temperature (300 K), with
underdamped, detuned and overdamped pairs. All comparisons are relative (abs = 0).
"""

from math import expm1, inf, pi

import numpy as np
import pytest
from scipy.constants import c as C_LIGHT
from scipy.constants import hbar, k as KB
from scipy.integrate import quad

from efshear.kernels import pair_quantum

U0 = 2 * pi * C_LIGHT * 100.0  # rad/s per cm^-1
PAIRS = [(10.5, 10.5, 0.99, 0.99),  # degenerate, underdamped (cm^-1: w1, w2, friction g1, g2)
         (12.0, 18.0, 0.6, 0.5),    # detuned
         (5.0, 40.0, 0.2, 0.2),     # strongly detuned, narrow
         (2.0, 3.0, 5.0, 4.0)]      # overdamped
TEMPS = (2.0, 15.0, 300.0)
PROBES = (1e-2, 1e-3, 1e-4)  # cm^-1


def reduced_spectrum(y, w, g, beta):
    """u0^3 S(u0 y) / (k_B T) for a damped oscillator of reduced frequency w and friction g; beta = hbar u0/k_B T."""
    if beta * y < -700.0:
        return 0.0
    bose = 1.0 if y == 0.0 else beta * y / -expm1(-beta * y)
    return 2.0 * g * bose / ((w * w - y * y) ** 2 + (g * y) ** 2)


def kubo_probe(w1, w2, g1, g2, T, p):
    """u0^5 J(p) from the convolution of the two reduced spectra (p in cm^-1; p = 0 gives the static limit)."""
    beta = hbar * U0 / (KB * T)

    def product(y):
        return reduced_spectrum(y, w1, g1, beta) * reduced_spectrum(p - y, w2, g2, beta)

    nodes = sorted({-w1, w1, p - w2, p + w2, 0.0, p})
    edges = [-inf, *nodes, inf]
    total = sum(quad(product, a, b, epsabs=0.0, epsrel=1e-12, limit=600)[0] for a, b in zip(edges, edges[1:]))
    kubo = 0.5 if p == 0.0 else -expm1(-beta * p) / (2.0 * beta * p)
    return total / (2.0 * pi) * kubo


def static_kernel(w1, w2, g1, g2, T):
    return float(pair_quantum(U0 * w1, U0 * w2, U0 * g1, U0 * g2, T)[0]) * U0**5


@pytest.mark.parametrize("T", TEMPS)
@pytest.mark.parametrize("w1, w2, g1, g2", PAIRS)
def test_static_limit_of_the_kubo_transform(w1, w2, g1, g2, T):
    target = static_kernel(w1, w2, g1, g2, T)
    assert np.isfinite(target) and target > 0.0
    assert kubo_probe(w1, w2, g1, g2, T, 0.0) == pytest.approx(target, rel=1e-12, abs=0.0)


@pytest.mark.parametrize("T", TEMPS)
@pytest.mark.parametrize("w1, w2, g1, g2", PAIRS)
def test_small_probe_tends_to_the_static_kernel(w1, w2, g1, g2, T):
    """J(p) / J - 1 falls as p^2: a factor 100 per decade of probe, and below 2e-8 at the
    smallest probe. The quadratic approach shows the limit is the static kernel itself, not a nearby value."""
    target = static_kernel(w1, w2, g1, g2, T)
    dev = [kubo_probe(w1, w2, g1, g2, T, p) / target - 1.0 for p in PROBES]
    assert abs(dev[-1]) < 2e-8
    for big, small in zip(dev, dev[1:]):
        assert big / small == pytest.approx(100.0, rel=1e-3, abs=0.0)


def test_relative_tolerances_reject_a_factor_of_two():
    """Control: the comparisons above fail for a kernel that is wrong by a factor of two. With pytest's default
    absolute tolerance (1e-12) and values of order 1e-60 s^5 in SI units, they would not."""
    w1, w2, g1, g2, T = *PAIRS[1], 15.0
    target = static_kernel(w1, w2, g1, g2, T)
    assert kubo_probe(w1, w2, g1, g2, T, 0.0) != pytest.approx(2.0 * target, rel=1e-7, abs=0.0)
    si = float(pair_quantum(U0 * w1, U0 * w2, U0 * g1, U0 * g2, T)[0])
    assert 0.0 < si < 1e-12
    assert si == pytest.approx(2.0 * si)  # the default absolute tolerance hides the error
    assert si != pytest.approx(2.0 * si, rel=1e-7, abs=0.0)
