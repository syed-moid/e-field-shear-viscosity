"""Cutoff test against the dispersion length (scripts/cutoff_vs_D.py)."""

from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def scan():
    return pd.read_csv(REPO / "data" / "processed" / "cutoff_vs_D.csv", comment="#")


def test_nominal_matches_production_validity(scan):
    val = pd.read_csv(REPO / "data" / "processed" / "field_sector_xy_validity.csv", comment="#")
    val = val[(val.v_source == "Jacobsen_D_central") & (val.model == "occupation_diagonal")]
    nom = scan[scan.D_label == "Jacobsen D (nominal)"]
    for _, r in nom.iterrows():
        for X in ("D", "R", "B"):
            ref = val[(val.T_K == r.T_K) & (val.quantity == X)].worst_S.iloc[0]
            assert r[f"worst_S_{X}"] == pytest.approx(ref, rel=1e-5, abs=0.0)


def test_30K_marginal_and_crossing(scan):
    s = scan[scan.T_K == 30.0].set_index("D_label")
    assert s.loc["Jacobsen D (nominal)", "worst_S_D"] == pytest.approx(0.0498722, abs=2e-7)
    assert s.loc["Jacobsen D (nominal)", "worst_row_D"] == "occupation, parallel, 9.0 kV/cm"
    assert s.loc["Jacobsen D (nominal)", "worst_S_D_central_case"] == pytest.approx(0.0328492, abs=2e-7)
    assert not s.loc["Jacobsen D - 1 sigma", "valid_D"] and s.loc["Jacobsen D + 1 sigma", "valid_D"]
    cross = s.D_cross_A.iloc[0]
    assert s.loc["Jacobsen D - 1 sigma", "D_A"] < cross < s.loc["Jacobsen D (nominal)", "D_A"]
    assert cross == pytest.approx(2.73688, abs=2e-5)


def test_central_fraction_moves_little(scan):
    s = scan[(scan.T_K == 30.0) & scan.D_label.str.startswith("Jacobsen")]
    assert s.R_central_9kV_occupation.max() - s.R_central_9kV_occupation.min() < 0.004
