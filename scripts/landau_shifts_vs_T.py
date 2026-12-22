"""Landau shifts of the zone-centre soft pair across temperature, and a zero-field model check against measurement.

Writes
- data/processed/landau_shifts_vs_T.csv: T x E grid, P_z, squared-frequency ratios, frequency shifts in %, and the
  zero-field Omega predicted from Omega proportional to sqrt(a1), normalised to 89 cm^-1 at 300 K;
- data/processed/landau_vs_measured.csv: that zero-field Omega(T) against Vogt (1995, reading of the zero-field
  study) and Yamada-Shirane (1969) at their temperatures; Jacobsen (2024) Fig. 5(a) gaps once digitised.

No coefficient is adjusted to improve agreement.
"""

from pathlib import Path

import numpy as np
import pandas as pd

from efshear.landau import CENTER_CM, omega_model_cm1, shifts
from efshear.softmode_inputs import paper1_vogt, yamada_shirane_omega
from efshear.units import MEV_TO_CM1

REPO = Path(__file__).resolve().parents[1]
OUT_GRID = REPO / "data" / "processed" / "landau_shifts_vs_T.csv"
OUT_CHECK = REPO / "data" / "processed" / "landau_vs_measured.csv"
JAC_GAP = REPO / "data" / "literature" / "STO" / "jacobsen_2024" / "fig5a_gap_vs_field.csv"

TEMPERATURES = (2, 5, 10, 20, 30, 50, 80, 105, 150, 200, 250, 300)
FIELDS = (0, 1, 2, 3.4, 4.5, 6.8, 9)
HIGH_FIELDS = (25, 50)  # only at T >= 105 K

MODEL_NOTE = ("# strain-relaxed bulk cubic Landau polynomial (Bai et al. 2015 Table 1); ignores the antiferrodistortive\n"
              "# tetragonal phase below about 105 K and domain structure; model, not measurement.\n")


def grid():
    rows = []
    for T in TEMPERATURES:
        for E in FIELDS + (HIGH_FIELDS if T >= 105 else ()):
            s = shifts(E, T)
            rows.append({
                "T_K": T, "E_kV_cm": E, "a1_SI": s.a1, "paraelectric": s.paraelectric, "P_z_C_m2": s.P_z,
                "parallel_sq_ratio": s.parallel_sq, "perpendicular_sq_ratio": s.perpendicular_sq,
                "parallel_shift_pct": 100 * (np.sqrt(s.parallel_sq) - 1),
                "perpendicular_shift_pct": 100 * (np.sqrt(s.perpendicular_sq) - 1),
                "omega0_model_cm1": omega_model_cm1(T),
            })
    return pd.DataFrame(rows)


def check():
    rows = []
    vogt = paper1_vogt()
    for mode in ("F1u", "A2u", "Eu"):
        for _, r in vogt[f"omega_{mode}"].iterrows():
            rows.append(("Vogt 1995 (zero-field study reading)", mode, r["T_K"], r["value_cm1"], np.nan))
    for _, r in yamada_shirane_omega().iterrows():
        rows.append(("Yamada-Shirane 1969 Table II", "soft TO", r["T_K"], r["omega_meV"] * MEV_TO_CM1,
                     r["omega_uncertainty_meV"] * MEV_TO_CM1))
    frame = pd.DataFrame(rows, columns=["source", "mode", "T_K", "omega_measured_cm1", "omega_err_cm1"])
    frame["E_kV_cm"] = 0.0
    frame["omega_model_cm1"] = [omega_model_cm1(T) for T in frame["T_K"]]
    gaps = pd.read_csv(JAC_GAP, comment="#").dropna(how="all")
    if len(gaps):
        for _, r in gaps.iterrows():
            s = shifts(r["field_kV_cm"], 2.0)
            model = omega_model_cm1(2.0) * np.sqrt(s.parallel_sq)
            frame.loc[len(frame)] = {"source": f"Jacobsen 2024 Fig. 5(a) {r['instrument']}", "mode": "parallel gap",
                                     "T_K": 2.0, "omega_measured_cm1": r["delta_meV"] * MEV_TO_CM1,
                                     "omega_err_cm1": r["delta_err_meV"] * MEV_TO_CM1, "E_kV_cm": r["field_kV_cm"],
                                     "omega_model_cm1": model}
    else:
        print("Jacobsen Fig. 5(a) is still a template: gap comparison skipped")
    frame["model_over_measured"] = frame["omega_model_cm1"] / frame["omega_measured_cm1"]
    return frame.sort_values(["source", "mode", "T_K"]).reset_index(drop=True)


def main():
    table = grid()
    with OUT_GRID.open("w", encoding="utf-8") as handle:
        handle.write("# landau_shifts_vs_T.csv - produced by scripts/landau_shifts_vs_T.py (efshear.landau.shifts)\n")
        handle.write(MODEL_NOTE)
        handle.write("# [001] field. Ratios are of squared frequencies: parallel 1 + 6 a11 P^2/a1, perpendicular\n"
                     "# 1 + a12 P^2/a1; shifts are of cyclic frequencies. omega0_model_cm1: zero-field Omega from Omega\n"
                     f"# proportional to sqrt(a1), normalised to {CENTER_CM:g} cm^-1 at 300 K (the zero-field study's 300 K soft\n"
                     "# mode). a1 <= 0 for T <= 30 K with these coefficients: no paraelectric state, values NaN.\n")
        table.to_csv(handle, index=False, float_format="%.8g")
    frame = check()
    with OUT_CHECK.open("w", encoding="utf-8") as handle:
        handle.write("# landau_vs_measured.csv - produced by scripts/landau_shifts_vs_T.py\n")
        handle.write(MODEL_NOTE)
        handle.write(f"# Model: Omega proportional to sqrt(a1(T)), normalised to {CENTER_CM:g} cm^-1 at 300 K (agreement at\n"
                     "# 300 K is by construction). Model NaN where a1 <= 0. Below about 105 K the measured A2u and Eu\n"
                     "# are tetragonal-phase components that the cubic model does not describe. No coefficient tuned.\n")
        frame.to_csv(handle, index=False, float_format="%.6g")
    pivot = table.pivot(index="T_K", columns="E_kV_cm", values="parallel_shift_pct")
    with pd.option_context("display.width", 200, "display.float_format", "{:.4g}".format):
        print("parallel shift %\n", pivot)
        print("perpendicular shift %\n", table.pivot(index="T_K", columns="E_kV_cm", values="perpendicular_shift_pct"))
        print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
