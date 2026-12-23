"""The imposed-shift figure function reproduces the tabulated changes for both kernels at every field."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import fig_manuscript as fig  # noqa: E402


def test_shift_plot_matches_table():
    f = pd.read_csv(ROOT / "data/processed/field_bound_mesh.csv", comment="#")
    for kernel in ("occupation", "stress"):
        a, b = fig.imposed_shift(f.field_kV_cm, kernel=kernel)
        np.testing.assert_allclose(a, f["rel_a_soft_" + kernel], rtol=6e-6, atol=0)
        np.testing.assert_allclose(b, f["rel_b_all_" + kernel], rtol=6e-6, atol=0)


def test_default_kernel_is_occupation():
    f = pd.read_csv(ROOT / "data/processed/field_bound_mesh.csv", comment="#")
    a, _ = fig.imposed_shift(f.field_kV_cm)
    np.testing.assert_allclose(a, f["rel_a_soft_occupation"], rtol=6e-6, atol=0)
