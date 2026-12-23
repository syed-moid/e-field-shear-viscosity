"""Limits of the continuum soft-sector integral (efshear.sector)."""

from math import log, pi

import pytest
from scipy.constants import Boltzmann as K_B
from scipy.constants import hbar as HBAR

from efshear.landau import thermal
from efshear.sector import Branch, sector_eta

L0 = 3.0e27  # rad^2 s^-2 per unit h


def _exponent(f, x, factor=2.0):
    return log(f(factor * x) / f(x)) / log(factor)


# Classical narrow-line limit: eta = g k_B T L^2 / (64 pi Gamma v^3 Delta) for v q_c >> Delta, Gamma << omega,
# hbar omega << k_B T.
NARROW = {"delta": 1e10, "v": 1e3, "gamma": 1e8, "T": 1e4, "L": L0, "q_cut": 1e10}


def _narrow(delta=NARROW["delta"], v=NARROW["v"], gamma=NARROW["gamma"], T=NARROW["T"], L=NARROW["L"]):
    return sector_eta([Branch(delta, v, gamma)], L, T, "occupation", q_cut=NARROW["q_cut"]).eta


def test_narrow_line_absolute():
    p = NARROW
    expected = K_B * p["T"] * p["L"] ** 2 / (64 * pi * p["gamma"] * p["v"] ** 3 * p["delta"])
    assert _narrow() == pytest.approx(expected, rel=0.01, abs=0.0)


@pytest.mark.parametrize("name, expected", [("delta", -1), ("v", -3), ("gamma", -1), ("L", 2), ("T", 1)])
def test_narrow_line_exponents(name, expected):
    exponent = _exponent(lambda x: _narrow(**{name: x}), NARROW[name])
    assert exponent == pytest.approx(expected, rel=0.01, abs=0.01)


# Classical friction-dominated limit, stress kernel: eta = g k_B T L^2 Gamma / (64 pi v^3 Delta^3) for Gamma >> omega
# over the region that carries the integral.
FRICTION = {"delta": 1e10, "v": 1e3, "gamma": 1e12, "T": 1e4, "L": L0, "q_cut": 1e10}


def _friction(delta=FRICTION["delta"], v=FRICTION["v"], gamma=FRICTION["gamma"], T=FRICTION["T"], L=FRICTION["L"]):
    return sector_eta([Branch(delta, v, gamma)], L, T, "stress", q_cut=FRICTION["q_cut"]).eta


def test_friction_dominated_absolute():
    p = FRICTION
    expected = K_B * p["T"] * p["L"] ** 2 * p["gamma"] / (64 * pi * p["v"] ** 3 * p["delta"] ** 3)
    assert _friction() == pytest.approx(expected, rel=0.01, abs=0.0)


@pytest.mark.parametrize("name, expected", [("delta", -3), ("v", -3), ("gamma", 1), ("L", 2), ("T", 1)])
def test_friction_dominated_exponents(name, expected):
    exponent = _exponent(lambda x: _friction(**{name: x}), FRICTION[name])
    assert exponent == pytest.approx(expected, rel=0.01, abs=0.01)


def test_quantum_weight_flat_branch():
    # k_B T << hbar Delta and a flat branch (v q_c << Delta): the result drops by C/k_B of the gap mode.
    delta, T = 3e12, 2.0
    branch = [Branch(delta, 1e3, 1e10)]
    q_cut = 1e-3 * delta / 1e3
    quantum = sector_eta(branch, L0, T, "stress", q_cut=q_cut).eta
    classical = sector_eta(branch, L0, T, "stress", q_cut=q_cut, classical=True).eta
    x = HBAR * delta / (K_B * T)
    assert x > 10
    assert quantum / classical == pytest.approx(thermal(x), rel=1e-5, abs=0.0)


def test_quantum_weight_dispersive_branch_is_below_gap_factor():
    # With dispersion, modes above the gap are frozen more strongly: 0 < ratio <= C/k_B(Delta).
    delta, T = 3e12, 2.0
    branch = [Branch(delta, 5e3, 1e10)]
    q_cut = 100 * delta / 5e3
    quantum = sector_eta(branch, L0, T, "stress", q_cut=q_cut).eta
    classical = sector_eta(branch, L0, T, "stress", q_cut=q_cut, classical=True).eta
    assert 0 < quantum / classical <= thermal(HBAR * delta / (K_B * T))


def test_degeneracy_counts_once():
    single = sector_eta([Branch(1.7e13, 5e3, 2e12, 1)], L0, 300, "stress", q_cut=1.6e9)
    double = sector_eta([Branch(1.7e13, 5e3, 2e12, 2)], L0, 300, "stress", q_cut=1.6e9)
    split = sector_eta([Branch(1.7e13, 5e3, 2e12, 1), Branch(1.7e13, 5e3, 2e12, 1)], L0, 300, "stress", q_cut=1.6e9)
    assert double.eta == pytest.approx(2 * single.eta, rel=1e-14, abs=0.0)
    assert split.eta == pytest.approx(double.eta, rel=1e-14, abs=0.0)


def test_per_branch_couplings_and_convergence():
    branches = [Branch(1.7e13, 5e3, 2e12, 2, "a"), Branch(2.0e13, 4e3, 1e12, 1, "b")]
    result = sector_eta(branches, [L0, 2 * L0], 300, "occupation", q_cut=1.6e9)
    assert result.eta == pytest.approx(sum(result.by_branch), rel=1e-14, abs=0.0)
    alone = sector_eta(branches[1:], 2 * L0, 300, "occupation", q_cut=1.6e9).eta
    assert result.by_branch[1] == pytest.approx(alone, rel=1e-10, abs=0.0)
    assert result.rel_change < 1e-10


def test_stress_exceeds_occupation():
    branch = [Branch(1.7e13, 5e3, 2e12)]
    occ = sector_eta(branch, L0, 300, "occupation", q_cut=1.6e9).eta
    stress = sector_eta(branch, L0, 300, "stress", q_cut=1.6e9).eta
    assert stress > occ


def test_bad_input():
    with pytest.raises(ValueError):
        Branch(0, 1, 1)
    with pytest.raises(ValueError):
        Branch(1, 1, 1, degeneracy=1.5)
    with pytest.raises(ValueError):
        sector_eta([Branch(1, 1, 1)], 1, 300, "energy", q_cut=1)
    with pytest.raises(ValueError):
        sector_eta([Branch(1, 1, 1)], 1, 300, "stress")
