"""Tests for the coupling and width cancellation thresholds."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))


@pytest.fixture(scope="module")
def table():
    return pd.read_csv(REPO / "data" / "processed" / "cancellation.csv", comment="#")


def test_coupling_threshold_definition(table):
    t = table.dropna(subset=["ell", "R_fixed"])
    assert len(t) > 0
    # R_fixed at 7 significant figures; 1 + R loses digits when R is near -1
    assert np.allclose(t.ell**2 * (1 + t.R_fixed), 1.0, rtol=0, atol=1e-5)


def test_occupation_width_ratio_is_one_plus_R(table):
    t = table[(table.kernel == "occupation")].dropna(subset=["width_ratio_check", "width_ratio"])
    assert len(t) > 0 and np.allclose(t.width_ratio, t.width_ratio_check, rtol=1e-6)


def test_stress_width_root_restores_eta():
    import cancellation as c
    import field_sector_xy as xy
    from efshear import landau_qpe as q
    L, _ = xy.pair_L_cm2()
    v, _, _, _, dd = xy.dispersions()["Jacobsen_D_central"]
    T, d0 = 15.0, q.omega_cm1(15.0)
    gamma = xy.gamma_cm1(T)
    dE = d0 * np.sqrt(xy.ratio_sq(9.0, T, "landau", q.A11, None)[0])
    base = xy.eta(d0, v, gamma, L, T, "stress", 1.0, "sine", dd)
    near, broad = c.width_roots(lambda g: xy.eta(dE, v, gamma * g, L, T, "stress", 1.0, "sine", dd), base)
    assert near < 1 < broad
    for g in (near, broad):
        assert xy.eta(dE, v, gamma * g, L, T, "stress", 1.0, "sine", dd) == pytest.approx(base, rel=1e-9)


def test_reported_thresholds_pass_their_own_cutoff_test(table):
    low = table[table.regime == "low_T_sector"]
    assert (low.loc[low.ell.notna(), "S_ell"] <= 0.05).all()
    assert (low.loc[low.width_ratio.notna(), "S_width_ratio"] <= 0.05).all()
    assert low.width_ratio.isna().any()  # some thresholds fail their own test and are blanked


def test_high_temperature_rows_are_small(table):
    hi = table[(table.regime == "300K_imposed_shift") & (table.field_kV_cm <= 9.1)]
    assert len(hi) == 12 and (hi.ell - 1).abs().max() < 1e-3
