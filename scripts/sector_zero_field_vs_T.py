"""Continuum soft sector at zero field across temperature (diagnostic).

For each row of data/processed/softmode_weight_vs_T.csv (the step-2 temperature table), the sector of
scripts/sector_vs_mesh_300K.py is evaluated with the measured Delta(T) = Omega and Gamma(T) of that row, and with L,
v and q_c fixed at their 300 K values (data/processed/sector_vs_mesh_300K.csv, first-shell cutoff). The reference
series is Vogt (1995) as read in the zero-field study; Yamada-Shirane (1969) is listed as a second series. Each row is
one triplet branch of degeneracy 3 at that row's Omega. Where both tetragonal components exist at the same
temperature, an additional row combines A2u (degeneracy 1) and Eu (degeneracy 2). Both kernels are given; the
relative columns are normalised to the same sector at the zero-field study's 300 K soft-mode inputs (Omega =
88.9641 cm^-1, Gamma = 11.2969 cm^-1, T = 300 K), the normalisation of the step-2 table; that row is included.

Output: data/processed/sector_zero_field_vs_T.csv
"""

from pathlib import Path

import numpy as np
import pandas as pd

from efshear.paper1_modes import A_CELL_M, CM1_TO_RAD_S
from efshear.sector import Branch, sector_eta

REPO = Path(__file__).resolve().parents[1]
TABLE = REPO / "data" / "processed" / "softmode_weight_vs_T.csv"
FIXED = REPO / "data" / "processed" / "sector_vs_mesh_300K.csv"
OUT = REPO / "data" / "processed" / "sector_zero_field_vs_T.csv"
#: The zero-field study's 300 K Gamma-row soft-mode inputs (mode table), cm^-1.
REF_OMEGA_CM1, REF_GAMMA_CM1 = 88.9641, 11.2969


def fixed_inputs():
    frame = pd.read_csv(FIXED, comment="#")
    row = frame[frame.cutoff.str.startswith("first-shell")].iloc[0]
    q_c = float(row.q_c_2pi_a) * 2 * np.pi / A_CELL_M
    return float(row.L_rms_cm2), float(row.v_m_s), q_c, float(row.q_c_2pi_a)


def evaluate(branches, L, T, q_c):
    return {k: sector_eta(branches, L, T, k, q_cut=q_c).eta for k in ("occupation", "stress")}


def main():
    L_cm2, v, q_c, q_c_rlu = fixed_inputs()
    L = L_cm2 * CM1_TO_RAD_S**2
    table = pd.read_csv(TABLE, comment="#")
    rows = []
    for r in table.itertuples():
        branch = Branch(r.Omega_cm1 * CM1_TO_RAD_S, v, r.Gamma_hwhm_cm1 * CM1_TO_RAD_S, 3, r.mode)
        eta = evaluate([branch], L, r.T_K, q_c)
        rows.append({"series": r.series, "branches": f"{r.mode} x3", "T_K": r.T_K, "Omega_cm1": r.Omega_cm1,
                     "Gamma_hwhm_cm1": r.Gamma_hwhm_cm1, "eta_occ_Pas": eta["occupation"],
                     "eta_stress_Pas": eta["stress"]})
    vogt = table[table.series == "vogt_paper1"]
    a2u, eu = vogt[vogt["mode"] == "A2u"].set_index("T_K"), vogt[vogt["mode"] == "Eu"].set_index("T_K")
    for T in sorted(set(a2u.index) & set(eu.index)):
        gamma = float(a2u.loc[T, "Gamma_hwhm_cm1"]) * CM1_TO_RAD_S
        branches = [Branch(float(a2u.loc[T, "Omega_cm1"]) * CM1_TO_RAD_S, v, gamma, 1, "A2u"),
                    Branch(float(eu.loc[T, "Omega_cm1"]) * CM1_TO_RAD_S, v, gamma, 2, "Eu")]
        eta = evaluate(branches, L, T, q_c)
        rows.append({"series": "vogt_paper1", "branches": "A2u x1 + Eu x2", "T_K": T, "Omega_cm1": np.nan,
                     "Gamma_hwhm_cm1": float(a2u.loc[T, "Gamma_hwhm_cm1"]), "eta_occ_Pas": eta["occupation"],
                     "eta_stress_Pas": eta["stress"]})
    ref_branch = Branch(REF_OMEGA_CM1 * CM1_TO_RAD_S, v, REF_GAMMA_CM1 * CM1_TO_RAD_S, 3, "F1u")
    eta = evaluate([ref_branch], L, 300.0, q_c)
    rows.append({"series": "reference_300K_inputs", "branches": "F1u x3", "T_K": 300.0, "Omega_cm1": REF_OMEGA_CM1,
                 "Gamma_hwhm_cm1": REF_GAMMA_CM1, "eta_occ_Pas": eta["occupation"], "eta_stress_Pas": eta["stress"]})
    out = pd.DataFrame(rows)
    ref = out[out.series == "reference_300K_inputs"].iloc[0]
    out["occ_rel_ref"] = out.eta_occ_Pas / ref.eta_occ_Pas
    out["stress_rel_ref"] = out.eta_stress_Pas / ref.eta_stress_Pas
    out = out.sort_values(["series", "branches", "T_K"]).reset_index(drop=True)
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write("# sector_zero_field_vs_T.csv - produced by scripts/sector_zero_field_vs_T.py\n"
                     "# zero field, fixed L and v, constant-Gamma sector model; diagnostic.\n"
                     f"# L_rms = {L_cm2:.6g} cm^-2 per unit h, v = {v:.6g} m/s (300 K fit), q_c = {q_c_rlu:.6g} (2 pi/a); sphere,\n"
                     "# isotropic. Omega and Gamma (HWHM, cm^-1) per row from data/processed/softmode_weight_vs_T.csv.\n"
                     "# *_rel_ref: relative to the reference_300K_inputs row (Omega 88.9641, Gamma 11.2969 cm^-1, 300 K).\n"
                     "# Sector model result, not a viscosity of the crystal.\n")
        out.to_csv(handle, index=False, float_format="%.6g")
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(out.to_string(index=False))


if __name__ == "__main__":
    main()
