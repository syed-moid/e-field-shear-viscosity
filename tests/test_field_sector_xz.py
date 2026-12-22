"""Tests for the classical pair-term xz sector."""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from efshear import landau_qpe as q
from efshear.kernels import pair_integral
from efshear.sector import Branch, sector_eta, sector_eta_pair

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def xz():
    sys.path.insert(0, str(REPO / "scripts"))
    spec = importlib.util.spec_from_file_location("field_sector_xz", REPO / "scripts" / "field_sector_xz.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("delta, v, gamma, T, q_cut", [(2e12, 8.6e3, 9e10, 15.0, 1.47e9),
                                                       (5e12, 6.6e3, 2e11, 30.0, 2.9e9),
                                                       (1.7e13, 5.2e3, 2e12, 300.0, 1.47e9)])
def test_zero_field_continuity(delta, v, gamma, T, q_cut):
    k = 3.9e24
    pair = sector_eta_pair(Branch(delta, v, gamma), Branch(delta, v, gamma), k, T, q_cut=q_cut).eta
    diag = sector_eta([Branch(delta, v, gamma, 2)], k, T, "stress", q_cut=q_cut, classical=True).eta
    assert pair == pytest.approx(diag, rel=1e-10)


def test_script_continuity_at_zero_field(xz):
    xy = xz.xy
    k, _ = xy.pair_L_cm2()
    v = xy.velocities()["Jacobsen_D_central"][0]
    for T in (15.0, 30.0):
        g, d0 = xy.gamma_cm1(T), q.omega_cm1(T)
        assert xz.eta_xz(d0, d0, v, g, k, T, 1.0) == pytest.approx(xz.eta_xy(d0, v, g, k, T, 1.0, True), rel=1e-10)


def test_field_reversal(xz):
    xy = xz.xy
    k, _ = xy.pair_L_cm2()
    v = xy.velocities()["Jacobsen_D_central"][0]
    measured = xy.measured_parallel_sq()
    T = 20.0
    g, d0 = xy.gamma_cm1(T), q.omega_cm1(T)
    for field in (1.0, 3.4, 9.0):
        for case in xy.CASES:
            out = []
            for f in (field, -field):
                r2p, _ = xy.ratio_sq(f, T, "parallel", q.A11, measured)
                r2q, _ = xy.ratio_sq(f, T, case, q.A11, measured)
                out.append(xz.point(d0, r2p, r2q, v, g, k, T)[1])
            assert out[0] == out[1]


def test_no_splitting_gives_xy_change(xz):
    xy = xz.xy
    k, _ = xy.pair_L_cm2()
    v = xy.velocities()["Yamada_Shirane_100"][0]
    measured = xy.measured_parallel_sq()
    for T in (15.0, 40.0):
        g, d0 = xy.gamma_cm1(T), q.omega_cm1(T)
        for field in (2.0, 6.8, 9.0):
            r2, _ = xy.ratio_sq(field, T, "parallel", q.A11, measured)
            _, ch = xz.point(d0, r2, r2, v, g, k, T)  # perpendicular case = parallel case
            assert ch["xz"][0] == pytest.approx(ch["xy_cl"][0], rel=1e-10)


@pytest.mark.parametrize("detune", [0.0, 0.3, 1.0, 3.0])
def test_pair_integral_weak_damping_lorentzian(detune):
    w1, g1, g2 = 1.0e13, 1.0e10, 2.0e10
    w2 = w1 + detune * (g1 + g2)
    exact = pair_integral(w1, w2, g1, g2)
    lorentz = 0.5 * (g1 + g2) / ((w1 - w2) ** 2 + (g1 + g2) ** 2)
    assert exact == pytest.approx(lorentz, rel=0.02)


def test_pair_integral_degenerate_is_half_stress_time():
    w, g = 3e12, 4e11
    assert 2 * pair_integral(w, w, g, g) == pytest.approx(1 / (2 * g) + 2 * g / w**2, rel=1e-14)


def test_csv_validity_and_blanks():
    t = pd.read_csv(REPO / "data" / "processed" / "field_sector_xz.csv", comment="#")
    assert (t.valid == (t.point_spread <= 0.05)).all()
    bad = t[~t.valid]
    assert bad.delta_eta_xz_rel.isna().all() and bad.anisotropy_rel.isna().all()
    assert t[~t.q_ratio_valid].q_ratio.isna().all()
    good_q = t[t.q_ratio_valid & t.q_ratio.notna()]
    assert ((good_q.q_ratio > 0) & (good_q.q_ratio < 1.5)).all()
    assert (t.classical_flag == (~t.q_ratio.between(0.8, 1.25) & t.q_ratio.notna())).all()
    assert np.isfinite(t.spread_xz.dropna()).all()
