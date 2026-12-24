"""Regenerate field tables and plots from archived inputs in dependency order."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STEPS = (
    "compare_vogt_digitisations",
    "landau_screen_300K",
    "landau_shifts_vs_T",
    "fit_zero_field_dispersion",
    "calibrate_landau_qpe",
    "sector_weights_300K",
    "sector_vs_mesh_300K",
    "softmode_weight_vs_T",
    "sector_zero_field_vs_T",
    "field_bound_mesh",
    "field_sector_xy",
    "field_sector_xz",
    "field_sector_tetragonal",
    "cancellation",
    "cutoff_vs_D",
    "estimate_polar_xz",
    "gap_sensitivity",
    "anisotropy_polar",
    "xz_coupling_consistency",
    "ys_marker_sensitivity",
    "build_numbers_ledger",
    "build_data_inventory",
    "fig_selection_rules",
    "fig_manuscript",
    "fig_graphical_abstract",
)


def main():
    for name in STEPS:
        print(f"Running {name}", flush=True)
        subprocess.run([sys.executable, str(ROOT / "scripts" / (name + ".py"))], cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
