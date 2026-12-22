"""Numbers ledger: one row per number the paper quotes, generated only from data/processed and data/paper1.

Columns: key, value (full precision), unit, printed (the string as printed, Unicode minus), rounding (format rule),
source_file, selector (row/column), producer (script that wrote the source). A text source refers to a number by
``{{key}}``; scripts/check_manuscript_numbers.py checks placeholders and literal numbers against this file.
Quantities that are not determined have no value and the printed text "not determined".

Output: data/processed/numbers_ledger.csv
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from efshear.paper1_modes import read_mode_table, total_viscosity  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
P = REPO / "data" / "processed"
P1 = REPO / "data" / "paper1"
OUT = P / "numbers_ledger.csv"
MINUS = "−"
VS = {"J": "Jacobsen_D_central", "YS": "Yamada_Shirane_100"}
FIELDS = {"3p4": 3.4, "6p8": 6.8, "9": 9.0}

rows = []


def fmt(value, rule):
    """Format with rule 'f<n>' (fixed decimals), 'g<n>' (significant figures) or 'pct<n>' (percent, n decimals)."""
    if rule.startswith("pct"):
        text = f"{100 * value:.{int(rule[3:])}f}"
    elif rule.startswith("f"):
        text = f"{value:.{int(rule[1:])}f}"
    elif rule.startswith("g"):
        text = f"{value:#.{int(rule[1:])}g}".rstrip(".")
    else:
        raise ValueError(rule)
    if text.lstrip("-").strip("0.") == "":
        text = text.lstrip("-")  # no negative zero
    return text.replace("-", MINUS)


def add(key, value, unit, rule, source, selector, producer, scale=1.0, printed=None):
    rows.append({"key": key, "value": value, "unit": unit,
                 "printed": printed if printed is not None else fmt(value * scale, rule),
                 "rounding": rule if printed is None else "text", "source_file": source, "selector": selector,
                 "producer": producer})


def read(name, folder=P):
    return pd.read_csv(folder / name, comment="#")


def anchors():
    eta = read("eta_SrTiO3.csv", P1)
    for T in (250, 300, 350, 400):
        v = float(eta.loc[eta.T_K == T, "eta_total_Pas"].iloc[0])
        add(f"anchor_eta_{T}K", v, "10^-3 Pa s", "f3", "data/paper1/eta_SrTiO3.csv", f"T_K == {T}; eta_total_Pas",
            "paper 1 scripts/compute_eta_SrTiO3.py", scale=1e3)
    v = total_viscosity(read_mode_table().frame)
    add("repro_eta_300K", v, "10^-4 Pa s", "f6", "data/paper1/mode_table_SrTiO3_300K_v6.csv",
        "all rows; efshear.paper1_modes.total_viscosity", "efshear.paper1_modes", scale=1e4)


def shares():
    s = read("sector_weights_300K.csv")
    col = s[s.grouping == "sector_column"].set_index("label").share
    band = s[s.grouping == "omega_r_band_cm1"].set_index("label").share
    src, prod = "data/processed/sector_weights_300K.csv", "scripts/sector_weights_300K.py"
    add("share_gamma_triplet", col["gamma_sector"], "%", "pct2", src, "sector_column gamma_sector; share", prod)
    b = float(sum(band[f"[{lo}-{lo + 10})"] for lo in range(100, 150, 10)))
    add("share_band_100_150", b, "%", "pct0", src, "omega_r_band_cm1 [100-110) ... [140-150); share summed", prod)
    soft = float(col["gamma_sector"] + col["imaginary"])
    add("share_soft_manifold", soft, "%", "pct1", src, "sector_column gamma_sector + imaginary; share", prod)


def calibration():
    c = read("landau_qpe_calibration.csv").set_index("parameter")
    src, prod = "data/processed/landau_qpe_calibration.csv", "scripts/calibrate_landau_qpe.py"
    for key, par, rule, scale, unit in (("T1", "T1_K", "f1", 1, "K"), ("T0", "T0_K", "f2", 1, "K"),
                                        ("a11_TASP", "a11_SI", "f2", 1e-9, "10^9 J m^5 C^-4"),
                                        ("a11_EIGER", "a11_EIGER_SI", "f2", 1e-9, "10^9 J m^5 C^-4"),
                                        ("a11_ratio", "a11_TASP_over_EIGER", "f1", 1, "1")):
        add(key, float(c.loc[par, "value"]), unit, rule, src, f"{par}; value", prod, scale=scale)
        add(f"{key}_err", float(c.loc[par, "error"]), unit, "f1" if key in ("a11_ratio", "T1") else "f2", src,
            f"{par}; error", prod, scale=scale if key.startswith("a11_") and key != "a11_ratio" else 1)
    add("T1_half_minus_T0", float(c.loc["T1_half_minus_T0_K", "value"]), "K", "f2", src, "T1_half_minus_T0_K", prod)
    add("a11_Bai", float(c.loc["a11_Bai", "value"]), "10^9 J m^5 C^-4", "f2", src, "a11_Bai", prod, scale=1e-9)
    add("a11_TASP_zero_minus", float(c.loc["a11_if_delta0_minus_1sigma", "value"]), "10^9 J m^5 C^-4", "f1", src,
        "a11_if_delta0_minus_1sigma", prod, scale=1e-9)
    add("a11_TASP_zero_plus", float(c.loc["a11_if_delta0_plus_1sigma", "value"]), "10^9 J m^5 C^-4", "f2", src,
        "a11_if_delta0_plus_1sigma", prod, scale=1e-9)
    chk = read("landau_qpe_checks.csv")
    ys = chk[chk.series == "Yamada-Shirane 1969"]
    hi = ys[ys.T_K >= 60]
    src2 = "data/processed/landau_qpe_checks.csv"
    add("ys_ratio_min_ge60K", float(hi.model_over_measured.min()), "1", "f2", src2,
        "Yamada-Shirane rows, T_K >= 60; min model_over_measured", prod)
    add("ys_ratio_max_ge60K", float(hi.model_over_measured.max()), "1", "f2", src2,
        "Yamada-Shirane rows, T_K >= 60; max model_over_measured", prod)
    lo = ys[ys.T_K <= 24]
    add("ys_ratio_min_le24K", float(lo.model_over_measured.min()), "1", "f2", src2,
        "Yamada-Shirane rows, T_K <= 24; min", prod)
    add("ys_ratio_max_le24K", float(lo.model_over_measured.max()), "1", "f2", src2,
        "Yamada-Shirane rows, T_K <= 24; max", prod)


def dispersion():
    f = read("zero_field_dispersion_fits.csv")
    src, prod = "data/processed/zero_field_dispersion_fits.csv", "scripts/fit_zero_field_dispersion.py"
    jac = f[f.source.str.startswith("Jacobsen") & (f.fit == "C_fixed")].iloc[0]
    ys = f[f.source.str.startswith("Yamada") & (f.direction == "q_100_e_010") & (f.fit == "linear_limit")].iloc[0]
    ysc = f[f.source.str.startswith("Yamada") & (f.direction == "q_100_e_010") & (f.fit == "C_fixed")
            & f.fixed.str.endswith("TASP")].iloc[0]
    add("D_jacobsen", jac.D_A, "Angstrom", "f2", src, "Jacobsen C_fixed; D_A", prod)
    add("D_jacobsen_err", jac.D_err_A, "Angstrom", "f2", src, "Jacobsen C_fixed; D_err_A", prod)
    add("CD_jacobsen", jac.C_D_meV_A, "meV Angstrom", "f1", src, "Jacobsen C_fixed; C_D_meV_A", prod)
    add("CD_ys_100", ys.C_D_meV_A, "meV Angstrom", "f1", src, "Yamada-Shirane q_100 linear_limit; C_D_meV_A", prod)
    add("CD_ys_100_err", ys.C_D_err_meV_A, "meV Angstrom", "f1", src, "Yamada-Shirane q_100 linear_limit; err", prod)
    add("D_ys_100_Ctasp", ysc.D_A, "Angstrom", "f2", src, "Yamada-Shirane q_100 C_fixed TASP; D_A", prod)
    add("D_ys_100_Ctasp_err", ysc.D_err_A, "Angstrom", "f2", src, "Yamada-Shirane q_100 C_fixed TASP; D_err_A", prod)
    xy = read("field_sector_xy.csv")
    for k, name in VS.items():
        v = float(xy[xy.v_source == name].v_m_s.iloc[0])
        add(f"v_{k}", v, "km/s", "f1", "data/processed/field_sector_xy.csv", f"v_source == {name}; v_m_s",
            "scripts/field_sector_xy.py", scale=1e-3)


def xy_low_t():
    xy = read("field_sector_xy.csv")
    src, prod = "data/processed/field_sector_xy.csv", "scripts/field_sector_xy.py"
    stress = xy[xy.kernel == "stress"]
    for k, name in VS.items():
        point = stress[stress.v_source == name].groupby("T_K").agg(valid=("valid", "first"),
                                                                   spread=("point_spread", "first"))
        valid = point[point.valid].index
        add(f"xy_valid_Tmax_{k}", float(valid.max()), "K", "f0", src, f"v_source == {name}; max T_K with valid",
            prod)
        for T in point.index:
            add(f"xy_spread_{int(T)}K_{k}", float(point.loc[T, "spread"]), "%", "pct1", src,
                f"v_source == {name}, T_K == {T}; point_spread", prod)
        for T in valid:
            for fk, field in FIELDS.items():
                sel = stress[(stress.v_source == name) & (stress.T_K == T) & (stress.field_kV_cm == field)]
                for case in ("landau", "parallel"):
                    r = sel[sel.case == case].iloc[0]
                    base = f"xy_{int(T)}K_{k}_{fk}_{case}"
                    add(base, r.delta_eta_rel, "%", "pct0", src,
                        f"stress, {name}, T_K == {T}, field {field}, case {case}; delta_eta_rel", prod)
                    if field == 9.0:
                        for var in ("a11_zero_minus", "a11_zero_plus", "a11_EIGER", "parallel_model"):
                            val = r[f"delta_eta_rel_{var}"]
                            if case == "landau" and var == "parallel_model":
                                continue
                            add(f"{base}_{var}", val, "%", "pct0", src,
                                f"same row; delta_eta_rel_{var}", prod,
                                printed=None if np.isfinite(val) else "not determined")
    two = read("field_sector_xy_2K_scenario.csv")
    r = two[(two.kernel == "stress") & (two.v_source == VS["J"]) & (two.case == "landau") & (two.field_kV_cm == 3.4)]
    add("xy_2K_scenario_J_3p4_landau", float(r.delta_eta_rel.iloc[0]), "%", "pct0",
        "data/processed/field_sector_xy_2K_scenario.csv", "stress, Jacobsen, landau, 3.4 kV/cm; delta_eta_rel", prod)


def xz():
    z = read("field_sector_xz.csv")
    src, prod = "data/processed/field_sector_xz.csv", "scripts/field_sector_xz.py"
    add("xz_n_valid_points", float(z.groupby(["T_K", "v_source"]).valid.first().sum()), "1", "f0", src,
        "number of valid (T, v) points", prod)
    spreads = z.groupby(["T_K", "v_source"]).point_spread.first()
    add("xz_spread_min", float(spreads.min()), "%", "pct0", src, "min point_spread over (T, v)", prod)
    add("xz_spread_max", float(spreads.max()), "%", "pct0", src, "max point_spread over (T, v)", prod)
    for fk, field in FIELDS.items():
        for k, name in VS.items():
            for T in (15.0, 40.0):
                for case in ("landau", "parallel"):
                    add(f"xz_{int(T)}K_{k}_{fk}_{case}", np.nan, "%", "text", src, "valid == False", prod,
                        printed="not determined")
    q = z[z.q_ratio_valid & z.q_ratio.notna()]
    add("q_ratio_min", float(q.q_ratio.min()), "1", "f2", src, "q_ratio_valid rows; min q_ratio", prod)
    add("q_ratio_max", float(q.q_ratio.max()), "1", "f2", src, "q_ratio_valid rows; max q_ratio", prod)
    add("q_ratio_n_flagged", float(q.classical_flag.sum()), "1", "f0", src, "q_ratio_valid rows; classical_flag", prod)


def bound_and_polar():
    b = read("field_bound_mesh.csv").set_index("field_kV_cm")
    src, prod = "data/processed/field_bound_mesh.csv", "scripts/field_bound_mesh.py"
    for E, fk in ((9.0, "9"), (50.0, "50")):
        add(f"bound_a_{fk}", b.loc[E, "rel_a_soft_stress"], "%", "f3" if E == 9 else "f2", src,
            f"field {E}; rel_a_soft_stress", prod, scale=100)
        add(f"bound_b_{fk}", b.loc[E, "rel_b_all_stress"], "%", "f2" if E == 9 else "f1", src,
            f"field {E}; rel_b_all_stress", prod, scale=100)
        add(f"bound_s_{fk}", b.loc[E, "frac_omega2_shift"], "1", "g2", src, f"field {E}; frac_omega2_shift", prod)
    add("bound_b_9_Pas", b.loc[9.0, "delta_eta_b_all_stress_Pas"], "10^-7 Pa s", "f1", src,
        "field 9; delta_eta_b_all_stress_Pas", prod, scale=1e7)
    p = read("polar_xz_estimate.csv")
    src, prod = "data/processed/polar_xz_estimate.csv", "scripts/estimate_polar_xz.py"
    low = p[(p.T_K < 300) & (p.case == "landau")]
    add("polar_breakeven_lowT_min", float(low.breakeven_Q44_m4_C2.min()), "m^4 C^-2", "f3", src,
        "T_K < 300, landau; min breakeven_Q44_m4_C2", prod)
    add("polar_breakeven_lowT_max", float(low.breakeven_Q44_m4_C2.max()), "m^4 C^-2", "f3", src,
        "T_K < 300, landau; max breakeven_Q44_m4_C2", prod)
    hi = p[(p.T_K == 300) & (p.case == "landau") & (p.field_kV_cm == 9.0)].set_index("reference")
    add("polar_breakeven_300K_a", float(hi.loc["300 K bound (a) soft manifold", "breakeven_Q44_m4_C2"]), "m^4 C^-2",
        "f2", src, "300 K, landau, 9 kV/cm, reference (a)", prod)
    add("polar_breakeven_300K_b", float(hi.loc["300 K bound (b) all modes", "breakeven_Q44_m4_C2"]), "m^4 C^-2",
        "f2", src, "300 K, landau, 9 kV/cm, reference (b)", prod)
    add("c44", float(p.c44_Pa.iloc[0]), "GPa", "f1", src, "c44_Pa", prod, scale=1e-9)


def symmetry():
    import symmetry_control_paper1 as sym
    rem = [r["remainder"] for r in sym.gamma_triplets()]
    src, prod = "data/paper1/mode_table_SrTiO3_300K_v6.csv", "scripts/symmetry_control_paper1.py (gamma_triplets)"
    add("sym_remainder_min", min(rem), "%", "pct2", src, "Gamma triplets, constructions B and C; min remainder", prod)
    add("sym_remainder_max", max(rem), "%", "pct2", src, "Gamma triplets, constructions B and C; max remainder", prod)


def grid():
    for name, v in (("E_3p4", 3.4), ("E_4p5", 4.5), ("E_6p8", 6.8), ("E_9", 9.0), ("E_25", 25.0), ("E_50", 50.0)):
        add(f"grid_{name}", v, "kV/cm", "g2", "scripts/field_sector_xy.py", "FIELDS (grid value)",
            "scripts/field_sector_xy.py")
    for T in (2, 15, 20, 25, 30, 40, 50, 105, 250, 300):
        add(f"grid_T_{T}", float(T), "K", "f0", "scripts/field_sector_xy.py", "TEMPERATURES (grid value)",
            "scripts/field_sector_xy.py")
    for name, v, src in (("band_lo", 100.0, "scripts/sector_weights_300K.py"), ("band_hi", 150.0,
                          "scripts/sector_weights_300K.py")):
        add(f"grid_{name}", v, "cm^-1", "f0", src, "EDGES (band edge)", src)
    add("grid_q_ratio_lo", 0.8, "1", "f1", "scripts/field_sector_xz.py", "Q_RATIO_BAND[0]", "scripts/field_sector_xz.py")
    add("grid_q_ratio_hi", 1.25, "1", "f2", "scripts/field_sector_xz.py", "Q_RATIO_BAND[1]", "scripts/field_sector_xz.py")
    add("grid_validity_threshold", 0.05, "%", "pct0", "scripts/field_sector_xy.py", "VALID_SPREAD",
        "scripts/field_sector_xy.py")


def main():
    for part in (anchors, shares, calibration, dispersion, xy_low_t, xz, bound_and_polar, symmetry, grid):
        part()
    frame = pd.DataFrame(rows)
    if frame.key.duplicated().any():
        raise SystemExit(f"duplicate keys: {frame.key[frame.key.duplicated()].tolist()}")
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write("# numbers_ledger - produced by scripts/build_numbers_ledger.py\n"
                     "# One row per number the paper quotes; generated only from data/processed and data/paper1.\n"
                     "# printed = the string as printed (Unicode minus); value = full precision in the stated unit "
                     "before scaling.\n")
        frame.to_csv(handle, index=False, float_format="%.10g")
    print(f"{len(frame)} keys -> {OUT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
