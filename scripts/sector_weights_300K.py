"""Shares of the zero-field eta_xyxy(300 K) of the earlier study by sector, frequency band and distance from Gamma.

Source: data/paper1/mode_table_SrTiO3_300K_v6.csv (construction C, 11^3 mesh, stored total 4.749411e-04 Pa s).
Writes data/processed/sector_weights_300K.csv. A diagnostic of where the zero-field viscosity sits on the finite
mesh, not a result of this study.

Bands use the renormalised frequency omega_r_cm1 (the Gamma-point TO1 triplet keeps omega_r = 133.7 cm^-1 in this
column; its contribution was evaluated with the measured 89.0 cm^-1, column omega_used_cm1). Imaginary renormalised
modes (sector 'imaginary') are reported as their own band. |q| is in units of 2 pi/a, after folding each reduced
coordinate to [-1/2, 1/2); a shell is a set of points with the same |q|.
"""

from pathlib import Path

import numpy as np
import pandas as pd

from efshear.paper1_modes import MESH_N, read_mode_table

OUT = Path(__file__).resolve().parent.parent / "data" / "processed" / "sector_weights_300K.csv"
EDGES = list(range(0, 201, 10)) + list(range(250, 1001, 50))


def band_label(lo, hi):
    return f"[{lo}-{hi})"


def build():
    table = read_mode_table()
    d = table.frame.copy()
    total = d["eta_contrib_Pas"].sum()
    rows = []

    def add(grouping, label, mask, extra=""):
        part = d.loc[mask, "eta_contrib_Pas"].sum()
        rows.append({"grouping": grouping, "label": label, "n_modes": int(mask.sum()),
                     "n_q": int(d.loc[mask, "iq"].nunique()), "eta_Pas": part, "share": part / total,
                     "note": extra})

    for sector in sorted(d["sector"].unique()):
        add("sector_column", sector, d["sector"] == sector)

    omega = d["omega_r_cm1"]
    imaginary = d["sector"] == "imaginary"
    add("omega_r_band_cm1", "imaginary", imaginary, "sector == imaginary")
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        mask = (~imaginary) & (omega >= lo) & (omega < hi)
        if mask.any():
            add("omega_r_band_cm1", band_label(lo, hi), mask)
    over = (~imaginary) & (omega >= EDGES[-1])
    if over.any():
        add("omega_r_band_cm1", f"[{EDGES[-1]}-inf)", over)

    folded = d[["qa", "qb", "qc"]].to_numpy(float)
    folded = folded - np.round(folded)
    index = np.round(folded * MESH_N).astype(int)
    n2 = (index**2).sum(axis=1)
    for shell, value in enumerate(sorted(np.unique(n2))):
        mask = n2 == value
        add("q_shell", f"shell_{shell}", pd.Series(mask, index=d.index),
            f"|q| = sqrt({value})/{MESH_N} (2 pi/a) = {np.sqrt(value) / MESH_N:.6f}")

    add("check", "gamma_TO1_triplet", d["sector"] == "gamma_sector", "earlier study quotes about 0.3 %")
    band = (~imaginary) & (omega >= 100) & (omega < 150)
    add("check", "omega_r_[100-150)", band, "earlier study quotes 76 %")
    used = (~imaginary) & (d["omega_used_cm1"] >= 100) & (d["omega_used_cm1"] < 150)
    add("check", "omega_used_[100-150)", used, "same band on omega_used_cm1")
    return table, pd.DataFrame(rows), total


def main():
    table, frame, total = build()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8", newline="") as handle:
        handle.write("# sector_weights_300K.csv - produced by scripts/sector_weights_300K.py\n"
                     "# source: data/paper1/mode_table_SrTiO3_300K_v6.csv (lattice-shear-viscosity v3.1), hybrid model,\n"
                     "# construction C, 11^3 mesh, 300 K, stress-correlator kernel; zero field.\n"
                     f"# share = eta_Pas / summed eta_contrib ({total:.7e} Pa s). Diagnostic on the finite mesh, not a\n"
                     "# result; bands on omega_r_cm1 (cm^-1); shells by |q| in 2 pi/a; n_q = distinct q points.\n")
        frame.to_csv(handle, index=False, float_format="%.6g", lineterminator="\n")
    with pd.option_context("display.width", 160, "display.max_rows", 200):
        print(frame.to_string(index=False, float_format=lambda x: f"{x:.4g}"))


if __name__ == "__main__":
    main()
