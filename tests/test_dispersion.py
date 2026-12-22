"""Eq. (2) of Jacobsen et al. (2024): limits, round trip and the small-q C-D degeneracy."""

import numpy as np
import pytest

from efshear.dispersion import (
    fit_dispersion,
    gap_limit,
    jacobsen_to,
    q_rlu_to_inv_angstrom,
    slope_limit,
)


def test_gap_limit_is_delta():
    for delta in (0.0, 1.4, 4.4):
        assert gap_limit(delta, 19.4, 2.9) == pytest.approx(delta, abs=1e-15)
        assert jacobsen_to(0.0, delta, 19.4, 2.9) == pytest.approx(delta, abs=1e-15)


def test_slope_limit_for_zero_gap():
    C, D = 19.4, 2.9
    q = 1e-6
    assert jacobsen_to(q / (2 * np.pi / 3.89), 0.0, C, D) / q == pytest.approx(slope_limit(C, D), rel=1e-9)
    assert slope_limit(C, D) == C * D


def test_small_q_with_gap_is_quadratic():
    # hbar omega = Delta + (C D q)^2 / Delta + O(q^4) for C D q << Delta
    delta, C, D, q = 2.0, 19.4, 2.9, 1e-4
    x = q / (2 * np.pi / 3.89)
    assert jacobsen_to(x, delta, C, D) - delta == pytest.approx((C * D * q) ** 2 / delta, rel=1e-4)


def test_rlu_conversion():
    assert q_rlu_to_inv_angstrom(0.1) == pytest.approx(0.1 * 2 * np.pi / 3.89)
    assert q_rlu_to_inv_angstrom(-0.1, "HH_2") == pytest.approx(0.1 * np.sqrt(2) * 2 * np.pi / 3.89)
    with pytest.raises(ValueError):
        q_rlu_to_inv_angstrom(0.1, "H00")


def test_synthetic_round_trip():
    rng = np.random.default_rng(20261222)
    true = {"delta": 1.6, "C": 19.5, "D": 2.9}
    q = np.linspace(0.0, 0.45, 25)
    noise = 0.05
    energy = jacobsen_to(q / (2 * np.pi / 3.89), **true) + rng.normal(0, noise, q.size)
    fit = fit_dispersion(np.column_stack([q, energy]), sigma=np.full(q.size, noise), absolute_sigma=True)
    for name, value in true.items():
        assert abs(fit.values[name] - value) < 3 * fit.errors[name], name
    assert fit.dof == q.size - 3


def test_fixed_parameters_are_respected():
    q = np.linspace(0.02, 0.3, 10)
    energy = jacobsen_to(q / (2 * np.pi / 3.89), 1.9, 20.0, 3.0)
    fit = fit_dispersion(np.column_stack([q, energy]), fix={"delta": 1.9})
    assert fit.free == ("C", "D")
    assert fit.values["delta"] == 1.9 and fit.errors["delta"] == 0.0
    assert fit.values["C"] == pytest.approx(20.0, rel=1e-6)
    assert fit.values["D"] == pytest.approx(3.0, rel=1e-6)


def test_small_q_degeneracy_C_D():
    # D|q| << 1: only C D is constrained, so C and D are strongly anticorrelated in a three-parameter fit.
    rng = np.random.default_rng(7)
    q = np.linspace(0.0, 0.03, 20)  # D q <= 0.09
    energy = jacobsen_to(q / (2 * np.pi / 3.89), 1.6, 19.5, 2.9) + rng.normal(0, 0.02, q.size)
    fit = fit_dispersion(np.column_stack([q, energy]))
    assert abs(fit.corr("C", "D")) > 0.95


def test_bad_input():
    with pytest.raises(ValueError):
        fit_dispersion([[0.1, 2.0], [0.2, 3.0]], fix={"delta": 1, "C": 1, "D": 1})
    with pytest.raises(ValueError):
        fit_dispersion([[0.1, 2.0]], fix={"bogus": 1})
