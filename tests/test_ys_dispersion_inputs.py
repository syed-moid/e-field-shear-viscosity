"""The Yamada-Shirane dispersion series are selected by direction and carry the 4.5 K label of the source figures."""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import fit_zero_field_dispersion as fit  # noqa: E402


def test_ys_series_are_separate():
    d = fit.dispersion_inputs()
    assert len(d) == 8 and d.T_K.eq(4.5).all()
    assert d.T_K_source.eq(4).all()
    assert set(d.condition_direction) == {"q_100_e_010", "q_110_e_1-10"}
    raw = pd.read_csv(fit.YS)
    peaks = raw[raw.condition_direction == "q_0_TO_soft"]
    assert len(peaks) == 19 and peaks.T_K.min() == 4.5


def test_derived_table_matches_selection():
    d = fit.dispersion_inputs().reset_index(drop=True)
    saved = pd.read_csv(ROOT / "data/processed/ys_dispersion_4p5K.csv")
    pd.testing.assert_frame_equal(saved, d, check_dtype=False)
