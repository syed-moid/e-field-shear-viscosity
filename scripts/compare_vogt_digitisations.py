"""Compare two independent digitisations of Vogt, Phys. Rev. B 51, 8046 (1995), Fig. 6.

Reference: the zero-field study's reading (data/paper1/softmode_inputs_SrTiO3.csv, HWHM = gamma/2 in cm^-1).
Second reading: data/literature/STO/vogt_1995/ (plotted gamma in meV, read as FWHM and halved).
The reference is interpolated linearly onto the temperatures of the second reading, inside its own range only.
Writes data/processed/vogt_digitisation_comparison.csv. Ratios are second reading / reference.
"""

from pathlib import Path

import numpy as np
import pandas as pd

from efshear.softmode_inputs import interp, paper1_vogt, tc_vogt

OUT = Path(__file__).resolve().parent.parent / "data" / "processed" / "vogt_digitisation_comparison.csv"
PHASES = {"cubic_F1u": "omega_F1u", "tetragonal_A2u": "omega_A2u", "tetragonal_Eu": "omega_Eu"}


def build():
    ref = paper1_vogt()
    omega, gamma = tc_vogt()
    rows = []
    for phase, key in PHASES.items():
        part = omega[omega["phase_mode"] == phase]
        r = interp(part["T_K"], ref[key]["T_K"], ref[key]["rad_s"])
        for T, value, rv in zip(part["T_K"], part["rad_s"], r):
            if np.isfinite(rv):
                rows.append({"quantity": f"Omega_{phase}", "T_K": T, "second_rad_s": value, "reference_rad_s": rv,
                             "ratio": value / rv})
    r = interp(gamma["T_K"], ref["Gamma"]["T_K"], ref["Gamma"]["rad_s"])
    for T, value, rv in zip(gamma["T_K"], gamma["Gamma_rad_s"], r):
        if np.isfinite(rv):
            rows.append({"quantity": "Gamma_HWHM", "T_K": T, "second_rad_s": value, "reference_rad_s": rv,
                         "ratio": value / rv})
    return pd.DataFrame(rows)


def summary(frame):
    out = []
    for quantity, part in frame.groupby("quantity", sort=False):
        out.append((quantity, len(part), part["T_K"].min(), part["T_K"].max(), part["ratio"].mean(),
                    part["ratio"].min(), part["ratio"].max()))
    return out


def main():
    frame = build()
    lines = summary(frame)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8", newline="") as handle:
        handle.write("# vogt_digitisation_comparison.csv - produced by scripts/compare_vogt_digitisations.py\n"
                     "# Vogt PRB 51, 8046 (1995) Fig. 6: second digitisation (data/literature/STO/vogt_1995, gamma read as\n"
                     "# FWHM and halved) / reference (data/paper1/softmode_inputs_SrTiO3.csv, stored HWHM), reference\n"
                     "# interpolated onto the second reading's temperatures. Angular units (rad/s). A digitisation\n"
                     "# sensitivity, not an alternative model; the reference is used in every calculation.\n")
        for quantity, n, tmin, tmax, mean, lo, hi in lines:
            handle.write(f"# {quantity}: n={n}, T {tmin:.0f}-{tmax:.0f} K, ratio mean {mean:.3f}, "
                         f"min {lo:.3f}, max {hi:.3f}\n")
        frame.to_csv(handle, index=False, float_format="%.8g", lineterminator="\n")
    for quantity, n, tmin, tmax, mean, lo, hi in lines:
        print(f"{quantity:20s} n={n:2d}  T {tmin:5.0f}-{tmax:3.0f} K  ratio mean {mean:.3f}  min {lo:.3f}  max {hi:.3f}")


if __name__ == "__main__":
    main()
