"""The uncalibrated screening table must include the six measured parallel gaps."""
from pathlib import Path

import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "data"


def test_screening_table_includes_field_data():
    inputs = pd.read_csv(DATA / "literature/STO/jacobsen_2024/fig5a_gap_vs_field.csv", comment="#")
    screen = pd.read_csv(DATA / "processed/landau_vs_measured.csv", comment="#")
    measured = screen[screen["mode"] == "parallel gap"]
    assert len(measured) == len(inputs) == 6
    assert measured["T_K"].eq(2).all()
    assert measured["omega_model_cm1"].isna().all()
    assert sorted(measured["E_kV_cm"]) == sorted(inputs["field_kV_cm"])
