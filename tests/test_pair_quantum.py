"""Tests for the quantum Gaussian pair kernel and its use in the sector integrals."""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

from efshear.kernels import diag_quantum, pair_integral, pair_quantum, pair_two_sided
from efshear.sector import Branch, sector_eta_gauss, sector_eta_pair

REPO = Path(__file__).resolve().parents[1]
C = 2 * np.pi * 2.99792458e10  # rad/s per cm^-1

CASES = [(10.0, 10.0, 1.0, 1.0), (12.0, 18.0, 0.6, 0.5), (30.0, 31.0, 3.0, 2.4), (5.0, 40.0, 0.2, 0.2),
         (10.5, 10.5, 0.99, 0.99), (2.0, 3.0, 5.0, 4.0)]  # cm^-1: w1, w2, g1, g2 (last: overdamped)


@pytest.mark.parametrize("w1, w2, g1, g2", CASES)
def test_classical_limit_equals_pair_integral(w1, w2, g1, g2):
    a, b, g, h = w1 * C, w2 * C, g1 * C, g2 * C
    J = pair_quantum(a, b, g, h, 15.0, classical=True)[0]
    assert J == pytest.approx(pair_integral(a, b, g / 2, h / 2) / (a * a * b * b), rel=1e-12, abs=0.0)


@pytest.mark.parametrize("T", [2.0, 15.0, 300.0])
@pytest.mark.parametrize("w1, w2, g1, g2", CASES[:4])
def test_folded_form_equals_two_sided_product_and_is_even(w1, w2, g1, g2, T):
    a, b, g, h = w1 * C, w2 * C, g1 * C, g2 * C
    two, asym = pair_two_sided(a, b, g, h, T)
    assert pair_quantum(a, b, g, h, T)[0] == pytest.approx(two, rel=1e-9, abs=0.0)
    assert asym < 1e-12  # S1(nu) S2(-nu) is even in nu before folding


@pytest.mark.parametrize("T", [2.0, 15.0, 300.0])
def test_degenerate_pair_equals_two_diagonalised_modes(T):
    w, g = 10.5 * C, 0.98 * C
    assert pair_quantum(w, w, g, g, T)[0] == pytest.approx(2 * diag_quantum(w, g, T), rel=1e-9, abs=0.0)


def test_quantum_weight_lowers_the_integral_and_tends_to_classical():
    a, b, g = 10.0 * C, 14.0 * C, 0.8 * C
    cl = pair_quantum(a, b, g, g, 1.0, classical=True)[0]
    vals = [pair_quantum(a, b, g, g, T)[0] for T in (2.0, 15.0, 300.0, 3000.0)]
    assert all(v < cl for v in vals) and vals == sorted(vals)
    assert vals[-1] == pytest.approx(cl, rel=1e-4, abs=0.0)


def test_vectorised_matches_scalar():
    w1 = np.array([10.0, 20.0, 35.0]) * C
    w2 = np.array([11.0, 25.0, 35.0]) * C
    J = pair_quantum(w1, w2, 0.7 * C, 0.9 * C, 20.0)
    for i in range(3):
        assert J[i] == pytest.approx(pair_quantum(w1[i], w2[i], 0.7 * C, 0.9 * C, 20.0)[0], rel=1e-14, abs=0.0)


def test_sector_classical_limit_and_degenerate_continuity():
    a = Branch(10.5 * C, 8.6e3, 0.49 * C)
    b = Branch(17.0 * C, 8.6e3, 0.49 * C)
    k, qc = 3.9e24, 1.47e9
    cl = sector_eta_pair(a, b, k, 15.0, q_cut=qc).eta
    gcl = sector_eta_pair(a, b, k, 15.0, q_cut=qc, model="gauss_classical").eta
    assert gcl == pytest.approx(cl, rel=1e-10, abs=0.0)
    assert sector_eta_gauss(a, b, k, 15.0, q_cut=qc).eta < cl


def test_script_xz_equals_xy_at_zero_field_in_gauss_model():
    sys.path.insert(0, str(REPO / "scripts"))
    spec = importlib.util.spec_from_file_location("field_sector_xz", REPO / "scripts" / "field_sector_xz.py")
    xz = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(xz)
    k, _ = xz.xy.pair_L_cm2()
    v = xz.xy.velocities()["Jacobsen_D_central"][0]
    for T in (15.0, 30.0):
        g, d0 = xz.xy.gamma_cm1(T), xz.q.omega_cm1(T)
        assert xz.eta_xz(d0, d0, v, g, k, T, 1.0, "gauss") == pytest.approx(
            xz.eta_xy(d0, v, g, k, T, 1.0, True, "gauss"), rel=1e-12, abs=0.0)
