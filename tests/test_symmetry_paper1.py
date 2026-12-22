"""Zero-field control: Gamma-point blocks of the earlier study follow the O_h form within its reported remainder."""

import importlib.util
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "symmetry_control_paper1.py"
spec = importlib.util.spec_from_file_location("symmetry_control_paper1", SCRIPT)
control = importlib.util.module_from_spec(spec)
spec.loader.exec_module(control)


def test_reported_mesh_remainder():
    mesh = control.mesh_remainder()
    assert round(100 * mesh.loc["K_HA (production, B)", "median"], 1) == 1.2
    assert round(100 * mesh.loc["K_HA (production, B)", "max"], 1) == 2.8


@pytest.mark.parametrize("row", control.gamma_triplets(), ids=lambda r: f"{r['construction']}-{r['omega_r_cm1']}")
def test_gamma_triplet_within_reported_remainder(row):
    _, label = control.CONSTRUCTIONS[row["construction"]]
    limit = control.mesh_remainder().loc[label, "max"]  # the earlier study's own maximum, not tuned here
    assert row["k_cm2"] > 0
    assert row["remainder"] <= limit
