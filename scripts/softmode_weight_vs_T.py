"""Zero-field thermal weight of the zone-centre soft mode against temperature, from measured inputs.

Zone-centre mode only, fixed strain derivative L, zero field; a temperature diagnostic for where field-induced
changes could matter, not a viscosity.

Series (each pairs Omega and Gamma from one source; damping converted to the angular HWHM in efshear.units):
- vogt_paper1: Vogt (1995) as read in the zero-field study; rows at the damping temperatures, Omega interpolated
  (F1u at 85.7-297.9 K; A2u and Eu separately at 11.1-80.5 K; no extrapolation).
- yamada_shirane: Yamada and Shirane (1969), Fig. 6 widths (HWHM, Eq. 7) at their temperatures, Omega from Table II
  at the same temperatures (SrTiO3 rows only).

Columns: x = hbar Omega / k_B T; C/k_B = [x / (2 sinh(x/2))]^2; tau_occ = 1/(2 Gamma); tau_stress = 1/(2 Gamma) +
2 Gamma/Omega^2; Gamma/Omega (flag >= 1/2, where d tau_stress / d Gamma changes sign); F = W Omega^-4 tau with
W = k_B T C/k_B (fixed L, so gamma^2 is proportional to Omega^-4), for both kernels, divided by the same factor at the
zero-field study's 300 K soft-mode inputs (Omega = 88.9641 cm^-1, Gamma = 11.2969 cm^-1 HWHM: the Gamma-point
row of data/paper1/mode_table_SrTiO3_300K_v6.csv).
"""

from math import sinh
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import Boltzmann as K_B
from scipy.constants import hbar as HBAR

from efshear.paper1_modes import read_mode_table
from efshear.softmode_inputs import interp, paper1_vogt, yamada_shirane_gamma, yamada_shirane_omega
from efshear.units import CM1_TO_RAD_S

OUT = Path(__file__).resolve().parent.parent / "data" / "processed" / "softmode_weight_vs_T.csv"


def heat_capacity(x):
    """C/k_B = [x / (2 sinh(x/2))]^2."""
    return 1.0 if x == 0 else (x / (2.0 * sinh(x / 2.0))) ** 2


def factors(T, omega, gamma):
    x = HBAR * omega / (K_B * T)
    c = heat_capacity(x)
    tau_occ = 1.0 / (2.0 * gamma)
    tau_stress = tau_occ + 2.0 * gamma / omega**2
    w = K_B * T * c
    return {"x": x, "C_over_kB": c, "tau_occ_ps": tau_occ * 1e12, "tau_stress_ps": tau_stress * 1e12,
            "Gamma_over_Omega": gamma / omega, "underdamped_lt_half": gamma / omega < 0.5,
            "_F_occ": w * omega**-4 * tau_occ, "_F_stress": w * omega**-4 * tau_stress}


def reference():
    frame = read_mode_table().frame
    row = frame[frame["sector"] == "gamma_sector"].iloc[0]
    omega = row["omega_used_cm1"] * CM1_TO_RAD_S
    gamma = row["Gamma_hwhm_cm1"] * CM1_TO_RAD_S
    return factors(300.0, omega, gamma), row["omega_used_cm1"], row["Gamma_hwhm_cm1"]


def rows():
    vogt = paper1_vogt()
    for T, gamma in zip(vogt["Gamma"]["T_K"], vogt["Gamma"]["rad_s"]):
        for key, mode in (("omega_F1u", "F1u"), ("omega_A2u", "A2u"), ("omega_Eu", "Eu")):
            omega = float(interp([T], vogt[key]["T_K"], vogt[key]["rad_s"])[0])
            if np.isfinite(omega):
                yield "vogt_paper1", mode, T, omega, gamma
    om = yamada_shirane_omega()
    for T, gamma in zip(yamada_shirane_gamma()["T_K"], yamada_shirane_gamma()["Gamma_rad_s"]):
        match = om[om["T_K"] == T]
        if len(match) == 1:
            yield "yamada_shirane", "TO_q0", T, float(match["rad_s"].iloc[0]), gamma


def build():
    ref, ref_omega_cm1, ref_gamma_cm1 = reference()
    out = []
    for series, mode, T, omega, gamma in rows():
        f = factors(T, omega, gamma)
        out.append({"series": series, "mode": mode, "T_K": T, "Omega_cm1": omega / CM1_TO_RAD_S,
                    "Gamma_hwhm_cm1": gamma / CM1_TO_RAD_S, **{k: v for k, v in f.items() if not k.startswith("_")},
                    "F_occ_rel300K": f["_F_occ"] / ref["_F_occ"], "F_stress_rel300K": f["_F_stress"] / ref["_F_stress"]})
    frame = pd.DataFrame(out).sort_values(["series", "mode", "T_K"], kind="stable").reset_index(drop=True)
    return frame, ref_omega_cm1, ref_gamma_cm1


def main():
    frame, omega_ref, gamma_ref = build()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8", newline="") as handle:
        handle.write("# softmode_weight_vs_T.csv - produced by scripts/softmode_weight_vs_T.py\n"
                     "# zone-centre mode only, fixed strain derivative L, zero field; a temperature diagnostic for where\n"
                     "# field-induced changes could matter, not a viscosity.\n"
                     "# sources: Vogt PRB 51, 8046 (1995) as read in data/paper1/softmode_inputs_SrTiO3.csv (HWHM);\n"
                     "# Yamada & Shirane JPSJ 26, 396 (1969) Table II and Fig. 6 (hbar Gamma = HWHM, Eq. 7), SrTiO3 rows.\n"
                     "# F = W Omega^-4 tau (W = k_B T C/k_B), normalised to the zero-field study's 300 K soft-mode inputs\n"
                     f"# (Omega = {omega_ref} cm^-1, Gamma = {gamma_ref} cm^-1 HWHM). Frequencies and widths in cm^-1.\n")
        frame.to_csv(handle, index=False, float_format="%.6g", lineterminator="\n")
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(frame.to_string(index=False, float_format=lambda v: f"{v:.4g}"))


if __name__ == "__main__":
    main()
