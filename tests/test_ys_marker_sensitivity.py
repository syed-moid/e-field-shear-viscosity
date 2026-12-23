"""Graphical-reading sensitivity of the Yamada-Shirane [100] dispersion length."""
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ys_marker_sensitivity as ms  # noqa: E402

SAVED = pd.read_csv(ROOT / "data/processed/ys_marker_sensitivity.csv", comment="#")


def test_inherited_length_matches_central_fit():
    fits = pd.read_csv(ROOT / "data/processed/zero_field_dispersion_fits.csv", comment="#")
    gap, sets = ms.inputs()
    assert gap == 1.9
    d, _ = ms.fit_length(*sets[0][1:], gap, SAVED.C_meV.iloc[0])
    assert d == pytest.approx(SAVED.loc[SAVED.source == "inherited", "D_A"].iloc[0], rel=1e-9, abs=0)
    rows = fits[(fits.direction == "q_100_e_010") & (fits.fit == "C_fixed")]
    assert (rows.D_A - d).abs().min() < 1e-5  # the committed C-fixed fit with the central C


@pytest.mark.parametrize("source,d,r15", [("inherited", 2.1243, -53.330), ("symbols_nominal_q", 2.1296, -53.325),
                                          ("symbols_read_q", 2.1128, -53.341)])
def test_reference_values(source, d, r15):
    row = SAVED[(SAVED.source == source) & (SAVED.T_K == 15)].iloc[0]
    assert row.D_A == pytest.approx(d, abs=6e-5)
    assert row.R9_central_occupation_pct == pytest.approx(r15, abs=6e-4)


def test_recomputed_table_matches_file():
    fresh = ms.table()
    pd.testing.assert_frame_equal(fresh, SAVED, check_exact=False, rtol=1e-8, atol=0)
