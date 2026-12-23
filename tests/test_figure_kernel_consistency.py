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


def test_declared_kernels_are_the_ones_plotted(monkeypatch, tmp_path):
    seen = {}

    def record(name):
        def fake_save(fig, out, figname):
            seen.setdefault(figname, set()).update(seen.pop("_current", set()))
            import matplotlib.pyplot as plt
            plt.close(fig)
        return fake_save

    monkeypatch.setattr(fig, "save", record(None))
    real_shift = fig.imposed_shift

    def shift(fields, kernel="occupation"):
        seen.setdefault("_current", set()).add(kernel)
        return real_shift(fields, kernel=kernel)

    monkeypatch.setattr(fig, "imposed_shift", shift)
    fig.fig4(tmp_path)
    assert seen["fig4_imposed_shift_300K"] == set(fig.FIGURE_KERNELS["fig4_imposed_shift_300K"])
    assert seen["figS1_imposed_shift_50kV"] == set(fig.FIGURE_KERNELS["figS1_imposed_shift_50kV"])

    real_eta = fig.xy.eta

    def eta(*args, **kwargs):
        seen.setdefault("_current", set()).add(args[5])
        return real_eta(*args, **kwargs)

    monkeypatch.setattr(fig.xy, "eta", eta)
    fig.sector_curve(15, "landau", np.array([0.0, 9.0]))
    assert seen.pop("_current") == set(fig.FIGURE_KERNELS["fig3_lowT_sector"])


def test_cancellation_kernels_exist_in_data():
    cur = pd.read_csv(ROOT / "data/processed/cancellation_curve.csv", comment="#")
    for regime in ("low_T_sector", "300K_imposed_shift"):
        assert set(fig.FIGURE_KERNELS["fig5_cancellation"]) <= set(cur[cur.regime == regime].kernel)
