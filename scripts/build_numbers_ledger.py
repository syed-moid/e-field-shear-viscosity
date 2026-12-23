"""Numbers ledger: one row per number the paper quotes, generated only from data/processed and data/paper1.

Columns: key, value (full precision), unit, printed (the string as printed, Unicode minus), rounding (format rule),
source_file, selector (row/column), producer (script that wrote the source). A text source refers to a number by
``{{key}}``; scripts/check_manuscript_numbers.py checks placeholders and literal numbers against this file.
Quantities that are not determined (a point failing its cutoff test) have no value and the printed text
"not determined".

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
VS = {"J": "Jacobsen_D_central", "YS": "Yamada_Shirane_D"}
FIELDS = {"3p4": 3.4, "4p5": 4.5, "6p8": 6.8, "9": 9.0}
LOW_T = (15, 20, 25, 30, 40, 50)
ND = "not determined"

rows = []


def fmt(value, rule):
    """Format with rule 'f<n>' (fixed decimals), 'g<n>' (significant figures), 'pct<n>' (percent, n decimals) or
    'exact' (a grid setting, printed as set)."""
    if rule == "exact":
        text = f"{value:g}"
    elif rule.startswith("pct"):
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
    if printed is None and not np.isfinite(value):
        printed = ND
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
    c = read("coupling_constructions_SrTiO3.csv", P1)
    r = c[(c.surface == "hybrid") & (c.correction_mesh == 2) & (c.inner_mesh == 12)
          & (c.linewidths == "consistent")].iloc[0]
    src, prod = "data/paper1/coupling_constructions_SrTiO3.csv", "paper 1 scripts/export_coupling_constructions.py"
    sel = "hybrid, correction 2, inner 12, consistent linewidths"
    add("p1_ratio_BC", r.eta_B_Pas / r.eta_C_Pas, "1", "f2", src, f"{sel}; eta_B_Pas/eta_C_Pas", prod)
    add("p1_ratio_AC", r.eta_A_Pas / r.eta_C_Pas, "1", "f2", src, f"{sel}; eta_A_Pas/eta_C_Pas", prod)


def shares():
    s = read("sector_weights_300K.csv")
    col = s[s.grouping == "sector_column"].set_index("label").share
    band = s[s.grouping == "omega_r_band_cm1"].set_index("label").share
    src, prod = "data/processed/sector_weights_300K.csv", "scripts/sector_weights_300K.py"
    add("share_gamma_triplet", col["gamma_sector"], "%", "pct2", src, "sector_column gamma_sector; share", prod)
    b = float(sum(band[f"[{lo}-{lo + 10})"] for lo in range(100, 150, 10)))
    add("share_band_100_150", b, "%", "pct2", src,
        "omega_r_band_cm1 [100-110) ... [140-150) (rows with sector imaginary excluded); share summed", prod)
    d = read_mode_table().frame
    w = d.omega_r_cm1
    allrows = float(d.eta_contrib_Pas[(w >= 100) & (w < 150)].sum() / d.eta_contrib_Pas.sum())
    add("share_band_100_150_all", allrows, "%", "pct2", "data/paper1/mode_table_SrTiO3_300K_v6.csv",
        "100 <= omega_r_cm1 < 150, all rows; eta_contrib_Pas share", "efshear.paper1_modes")
    soft = float(col["gamma_sector"] + col["imaginary"])
    add("share_soft_manifold", soft, "%", "pct2", src, "sector_column gamma_sector + imaginary; share", prod)


def calibration():
    c = read("landau_qpe_calibration.csv").set_index("parameter")
    src, prod = "data/processed/landau_qpe_calibration.csv", "scripts/calibrate_landau_qpe.py"

    def par(key, name, rule, unit, scale=1.0, column="value"):
        add(key, float(c.loc[name, column]), unit, rule, src, f"{name}; {column}", prod, scale=scale)

    par("T1", "T1_K", "f1", "K")
    par("T1_err", "T1_K", "f1", "K", column="error")
    par("T0", "T0_K", "f1", "K")
    par("T0_err", "T0_K", "f1", "K", column="error")
    par("T1_half_minus_T0", "T1_half_minus_T0_K", "f3", "K")
    par("T1_half_minus_T0_err", "T1_half_minus_T0_K", "f3", "K", column="error")
    par("kappaA", "kappa_A_cm2_per_K", "f3", "cm^-2 K^-1")
    par("A_scale", "A_SI_per_K", "f3", "10^5 J m C^-2 K^-1", scale=1e-5)
    g9 = "10^9 J m^5 C^-4"
    par("a11", "a11_SI", "f2", g9, 1e-9)
    par("delta0_common", "delta0_common_meV", "f3", "meV")
    par("delta0_common_err", "delta0_common_meV", "f2", "meV", column="error")
    par("chi2_common", "chi2_common", "f2", "1")
    par("chi2_per_instrument", "chi2_per_instrument", "f2", "1")
    add("dof_common", 4.0, "1", "f0", src, "chi2_common note (4 degrees of freedom)", prod)
    add("dof_per_instrument", 2.0, "1", "f0", src, "chi2_per_instrument note (2 degrees of freedom)", prod)
    par("a11_profile_lo", "a11_profile_lo", "f2", g9, 1e-9)
    par("a11_profile_hi", "a11_profile_hi", "f2", g9, 1e-9)
    par("a11_zero_minus", "a11_if_common_delta0_minus_1sigma", "f2", g9, 1e-9)
    par("a11_zero_plus", "a11_if_common_delta0_plus_1sigma", "f2", g9, 1e-9)
    par("a11_TASP", "a11_TASP_SI", "f2", g9, 1e-9)
    par("a11_TASP_err", "a11_TASP_SI", "f2", g9, 1e-9, column="error")
    par("a11_EIGER", "a11_EIGER_SI", "f2", g9, 1e-9)
    par("a11_EIGER_err", "a11_EIGER_SI", "f2", g9, 1e-9, column="error")
    par("a11_ratio", "a11_TASP_over_EIGER", "f1", "1")
    par("a11_ratio_err", "a11_TASP_over_EIGER", "f1", "1", column="error")
    par("a11_TASP_reversed", "a11_TASP_reversed_zero", "f2", g9, 1e-9)
    par("a11_EIGER_reversed", "a11_EIGER_reversed_zero", "f2", g9, 1e-9)
    par("a11_Bai", "a11_Bai", "f2", g9, 1e-9)
    chk = read("landau_qpe_checks.csv")
    ys = chk[chk.series == "Yamada-Shirane 1969"]
    src2 = "data/processed/landau_qpe_checks.csv"
    for key, sel, fn in (("ys_ratio_min_ge60K", ys.T_K >= 60, "min"), ("ys_ratio_max_ge60K", ys.T_K >= 60, "max"),
                         ("ys_ratio_min_le24K", ys.T_K <= 24, "min"), ("ys_ratio_max_le24K", ys.T_K <= 24, "max")):
        add(key, float(getattr(ys[sel].model_over_measured, fn)()), "1", "f2", src2,
            f"Yamada-Shirane rows ({'T_K >= 60' if 'ge60' in key else 'T_K <= 24'}); {fn} model_over_measured",
            prod)


def dispersion():
    f = read("zero_field_dispersion_fits.csv")
    src, prod = "data/processed/zero_field_dispersion_fits.csv", "scripts/fit_zero_field_dispersion.py"
    jac = f[f.source.str.startswith("Jacobsen") & (f.fit == "C_fixed")].iloc[0]
    ys = f[f.source.str.startswith("Yamada") & (f.direction == "q_100_e_010") & (f.fit == "linear_limit")].iloc[0]
    ysc = f[f.source.str.startswith("Yamada") & (f.direction == "q_100_e_010") & (f.fit == "C_fixed")
            & f.fixed.str.endswith("TASP")].iloc[0]
    add("C_jacobsen", jac.C_meV, "meV", "f1", src, "Jacobsen C_fixed; C_meV", prod)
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
        add(f"v_{k}", v, "km/s", "f2", "data/processed/field_sector_xy.csv", f"v_source == {name}; v_m_s",
            "scripts/field_sector_xy.py", scale=1e-3)


def _nontrivial(frame, s_col):
    """Rows with a nonzero change (nonzero field, perpendicular case not 'zero' for xy-type quantities)."""
    return frame[(frame.field_kV_cm > 0) & frame[s_col].notna()]


def xy_low_t():
    xy = read("field_sector_xy.csv")
    val = read("field_sector_xy_validity.csv")
    src, prod = "data/processed/field_sector_xy.csv", "scripts/field_sector_xy.py"
    vsrc = "data/processed/field_sector_xy_validity.csv"
    occ = xy[xy.model == "occupation_diagonal"]
    for k, name in VS.items():
        for X in ("D", "R"):
            v = val[(val.v_source == name) & (val.model == "occupation_diagonal") & (val.quantity == X)]
            ok = v[v.valid].T_K
            add(f"xy_{X}_Tmax_{k}", float(ok.max()) if len(ok) else np.nan, "K", "f0", vsrc,
                f"{name}, occupation_diagonal, quantity {X}; max T_K with valid", prod)
            for T in LOW_T:
                r = v[v.T_K == T].iloc[0]
                add(f"xy_S{X}_{T}K_{k}", r.worst_S, "%", "pct1", vsrc, f"{name}, {X}, T {T}; worst_S", prod)
                rows_T = _nontrivial(occ[(occ.v_source == name) & (occ.T_K == T)], f"S_{X}")
                add(f"xy_n{X}_{T}K_{k}", float(len(rows_T)), "1", "f0", src,
                    f"{name}, T {T}, nonzero-change rows with S_{X} defined; count", prod)
                add(f"xy_p{X}_{T}K_{k}", float((rows_T[f"S_{X}"] <= 0.05).sum()), "1", "f0", src,
                    f"same rows; S_{X} <= 0.05; count", prod)
        prim = occ[(occ.kernel == "occupation") & (occ.v_source == name)]
        for T in LOW_T:
            for fk, field in FIELDS.items():
                sel = prim[(prim.T_K == T) & (prim.field_kV_cm == field)]
                for case in ("landau", "parallel"):
                    r = sel[sel.case == case].iloc[0]
                    base = f"xy_{T}K_{k}_{fk}_{case}"
                    add(base, r.delta_eta_rel, "%", "pct0", src,
                        f"occupation, {name}, T {T}, field {field}, {case}; delta_eta_rel (blank if invalid)", prod)
                    add(f"{base}_stress", occ[(occ.kernel == "stress") & (occ.v_source == name) & (occ.T_K == T)
                                              & (occ.field_kV_cm == field) & (occ.case == case)].delta_eta_rel.iloc[0],
                        "%", "pct1", src, f"stress (continuity column), {name}, T {T}, field {field}, {case}; "
                        "delta_eta_rel", prod)
                    if field == 9.0 and case == "landau":
                        for var in ("a11_zero_minus", "a11_zero_plus", "a11_TASP", "a11_EIGER", "iso_slope",
                                    "iso_curv"):
                            add(f"{base}_{var}", r[f"delta_eta_rel_{var}"], "%", "pct0", src,
                                f"same row; delta_eta_rel_{var}", prod)
    g = xy[(xy.model == "gaussian_pair") & xy.valid_R & (xy.field_kV_cm > 0) & (xy.case != "zero")]
    add("gauss_over_occ_min", float(g.gauss_over_occupation.min()), "1", "f3", src,
        "gaussian_pair valid_R nonzero rows; min gauss_over_occupation", prod)
    add("gauss_over_occ_max", float(g.gauss_over_occupation.max()), "1", "f3", src, "same; max", prod)
    add("gauss_over_stress_min", float(g.gauss_over_stress.min()), "1", "f4", src, "same; min gauss_over_stress", prod)
    add("gauss_over_stress_max", float(g.gauss_over_stress.max()), "1", "f4", src, "same; max", prod)
    two = read("field_sector_xy_2K_scenario.csv")
    r = two[(two.kernel == "occupation") & (two.v_source == VS["J"]) & (two.case == "landau")
            & (two.field_kV_cm == 3.4)].iloc[0]
    s2 = "data/processed/field_sector_xy_2K_scenario.csv"
    add("xy_2K_scenario_J_3p4_landau", float(r.delta_eta_rel), "%", "pct0", s2,
        "occupation, Jacobsen, landau, 3.4 kV/cm; delta_eta_rel", prod)
    add("xy_2K_scenario_eta0", float(r.eta_sector0_Pas), "10^-8 Pa s", "f2", s2, "same row; eta_sector0_Pas", prod,
        scale=1e8)
    add("gamma_2K_meV", 0.2, "meV", "f1", "scripts/field_sector_xy.py", "GAMMA_2K_MEV (fit setting of Jacobsen et al.)",
        prod)


def xz():
    z = read("field_sector_xz.csv")
    val = read("field_sector_xz_validity.csv")
    src, prod = "data/processed/field_sector_xz.csv", "scripts/field_sector_xz.py"
    vsrc = "data/processed/field_sector_xz_validity.csv"
    for k, name in VS.items():
        for X in ("D_xz", "A", "R_A", "R_xz"):
            v = val[(val.v_source == name) & (val.quantity == X)]
            ok = v[v.valid].T_K
            add(f"xz_{X}_Tmax_{k}", float(ok.max()) if len(ok) else np.nan, "K", "f0", vsrc,
                f"{name}, quantity {X} (Gaussian pair); max T_K with valid", prod)
        for T in LOW_T:
            for X in ("D_xz", "A", "R_A"):
                r = val[(val.v_source == name) & (val.quantity == X) & (val.T_K == T)].iloc[0]
                add(f"xz_S{X}_{T}K_{k}", r.worst_S, "%", "pct1", vsrc, f"{name}, {X}, T {T}; worst_S", prod)
    cl = z[(z.field_kV_cm > 0) & z.S_D_xz_cl.notna()]
    add("xz_cl_n_rows", float(len(cl)), "1", "f0", src, "nonzero-field rows with S_D_xz_cl defined; count", prod)
    add("xz_cl_n_pass", float((cl.S_D_xz_cl <= 0.05).sum()), "1", "f0", src, "same rows; S_D_xz_cl <= 0.05", prod)
    add("xz_cl_n_groups_valid", float(val[val.quantity == "D_xz_cl"].valid.sum()), "1", "f0", vsrc,
        "quantity D_xz_cl; valid groups", prod)
    add("xz_cl_n_groups", float((val.quantity == "D_xz_cl").sum()), "1", "f0", vsrc, "quantity D_xz_cl; groups",
        prod)
    r = z[(z.T_K == 15) & (z.v_source == VS["J"]) & (z.case == "landau") & (z.field_kV_cm == 9.0)].iloc[0]
    for key, col in (("xz_cubic_15K_J_9_xz", "delta_eta_xz_rel"), ("xz_cubic_15K_J_9_xy", "delta_eta_xy_rel"),
                     ("xz_cubic_15K_J_9_A", "anisotropy_rel")):
        add(key, float(r[col]), "%", "pct1", src, f"15 K, Jacobsen, landau, 9 kV/cm; {col} (Gaussian pair)", prod)


def tetragonal():
    t = read("field_sector_tetragonal.csv")
    val = read("field_sector_tetragonal_validity.csv")
    src, prod = "data/processed/field_sector_tetragonal.csv", "scripts/field_sector_tetragonal.py"
    t["f_c_par_E"] = t.f_c_par_E.astype(str)
    val["f_c_par_E"] = val.f_c_par_E.astype(str)
    sel = (t.T_K == 15) & (t.v_source == VS["J"]) & (t.field_kV_cm == 9.0)
    for fk, f in (("third", "1/3"), ("0", "0"), ("1", "1")):
        for case in ("landau", "zero", "parallel"):
            r = t[sel & (t.treatment == "free_scale") & (t.case == case) & (t.f_c_par_E == f)].iloc[0]
            base = f"tet_{fk}_{case}"
            if case == "landau":
                add(f"tet_{fk}_ratio0", float(r.xz0_over_xy0), "1", "f3", src,
                    f"15 K, Jacobsen, free_scale, f = {f}; xz0_over_xy0", prod)
            for key, col, rule in (("xy", "delta_eta_xy_rel", "pct1"), ("xz", "delta_eta_xz_rel", "pct1"),
                                   ("A", "anisotropy_rel", "pct1"), ("xzown", "delta_eta_xz_own_rel", "pct2")):
                add(f"{base}_{key}", float(r[col]), "%", rule, src,
                    f"15 K, Jacobsen, free_scale, {case}, 9 kV/cm, f = {f}; {col}", prod)
        for tr in ("free_scale", "shared_b", "tied_scale"):
            v = val[(val.treatment == tr) & (val.v_source == VS["J"]) & (val.f_c_par_E == f) & (val.quantity == "R_A")]
            ok = v[v.valid].T_K
            add(f"tet_{tr}_{fk}_RA_Tmax", float(ok.max()) if len(ok) else np.nan, "K", "f0",
                "data/processed/field_sector_tetragonal_validity.csv", f"Jacobsen, {tr}, f = {f}, R_A; max valid T",
                prod)
    for tr in ("free_scale", "shared_b", "tied_scale"):
        part = t[sel & (t.treatment == tr) & (t.case == "landau")]
        for fk, f in (("third", "1/3"), ("0", "0"), ("1", "1")):
            r = part[part.f_c_par_E == f].iloc[0]
            add(f"tet_{tr}_{fk}_A", float(r.anisotropy_rel), "%", "pct2", src,
                f"15 K, Jacobsen, {tr}, landau, 9 kV/cm, f = {f}; anisotropy_rel", prod)
            add(f"tet_{tr}_{fk}_Aabs", float(r.anisotropy_Pas), "10^-6 Pa s", "f2", src,
                f"same; anisotropy_Pas", prod, scale=1e6)
            add(f"tet_{tr}_{fk}_xy", float(r.delta_eta_xy_rel), "%", "pct1", src,
                f"same; delta_eta_xy_rel", prod)
        add(f"tet_{tr}_fstar", float(part.f_star.iloc[0]), "1", "f3", src,
            f"15 K, Jacobsen, {tr}, landau, 9 kV/cm; f_star (absolute anisotropies)", prod)


def revision():
    """Calibration controls, zero-field gap variants, transferred transverse ratio, cutoff against D and the
    Yamada-Shirane comparison."""
    c = read("landau_qpe_calibration.csv").set_index("parameter")
    src, prod = "data/processed/landau_qpe_calibration.csv", "scripts/calibrate_landau_qpe.py"
    g9 = "10^9 J m^5 C^-4"

    def par(key, name, rule, unit, scale=1.0, column="value"):
        add(key, float(c.loc[name, column]), unit, rule, src, f"{name}; {column}", prod, scale=scale)

    par("b_over_a3", "b_over_a3_SI", "f3", "10^-10 SI", 1e10)
    par("model_gap_2K", "model_gap_2K_meV", "f3", "meV")
    par("model_gap_2K_A2u", "model_gap_2K_A2u_meV", "f3", "meV")
    par("a11_tied", "a11_tied_scale_SI", "f3", g9, 1e-9)
    par("chi2_tied", "chi2_tied_scale", "f2", "1")
    par("a11_A2u_free", "a11_A2u_free_scale_SI", "f1", g9, 1e-9)
    par("a11_A2u_tied", "a11_A2u_tied_scale_SI", "f3", g9, 1e-9)
    par("chi2_A2u_tied", "chi2_A2u_tied_scale", "f2", "1")
    add("a11_A2u_over_Eu_free", float(c.loc["a11_A2u_free_scale_SI", "value"] / c.loc["a11_SI", "value"]), "1", "f1",
        src, "a11_A2u_free_scale_SI / a11_SI", prod)
    add("dof_tied", 5.0, "1", "f0", src, "chi2_tied_scale note (5 nominal degrees of freedom)", prod)
    par("a11_TASP_both_free", "a11_TASP_both_free_SI", "f2", g9, 1e-9)
    par("a11_EIGER_both_free", "a11_EIGER_both_free_SI", "f2", g9, 1e-9)
    par("delta0_TASP_both_free", "TASP_both_free_delta0_meV", "f3", "meV")
    par("delta0_EIGER_both_free", "EIGER_both_free_delta0_meV", "f3", "meV")
    par("a11_shared_two", "a11_shared_two_intercepts_SI", "f2", g9, 1e-9)
    par("chi2_shared_two", "chi2_shared_two_intercepts", "f2", "1")
    add("dof_shared_two", 3.0, "1", "f0", src, "chi2_shared_two_intercepts note (3 degrees of freedom)", prod)
    par("delta0_TASP_shared_two", "shared_two_intercepts_delta0_TASP_meV", "f3", "meV")
    par("delta0_EIGER_shared_two", "shared_two_intercepts_delta0_EIGER_meV", "f3", "meV")
    # zero-field gap variants, occupation kernel, central dispersion and case
    g = read("gap_sensitivity.csv")
    gsrc, gprod = "data/processed/gap_sensitivity.csv", "scripts/gap_sensitivity.py"
    g = g[(g.v_source == VS["J"]) & (g.case == "landau")]
    occ = g[g.kernel == "occupation"]
    for var in occ.variant.unique():
        for T in (15, 20, 24):
            for fk, field in (("3p4", 3.4), ("9", 9.0)):
                r = occ[(occ.variant == var) & (occ.T_K == T) & np.isclose(occ.field_kV_cm, field)]
                if len(r):
                    add(f"gv_{var}_{T}K_{fk}", float(r.delta_eta_rel.iloc[0]), "%", "pct0", gsrc,
                        f"{var}, {T} K, {field} kV/cm, landau, occupation, Jacobsen; delta_eta_rel", gprod)
        r = occ[(occ.variant == var) & (occ.T_K == 15)].iloc[0]
        add(f"gv_{var}_gap15", float(r.gap0_meV), "meV", "f2", gsrc, f"{var}, 15 K; gap0_meV", gprod)
        add(f"gv_{var}_a11", float(r.a11_SI), g9, "f2", gsrc, f"{var}, 15 K; a11_SI", gprod, scale=1e-9)
    three = occ[occ.variant.isin(["ys_gap_fixed_quartic", "ys_gap_fixed_shape", "ys_recalibrated"])
                & (occ.T_K == 15) & np.isclose(occ.field_kV_cm, 9.0)].delta_eta_rel
    add("gv_range_lo", float(three.max()), "%", "pct0", gsrc, "the three gap variants, 15 K, 9 kV/cm; max", gprod)
    add("gv_range_hi", float(three.min()), "%", "pct0", gsrc, "the three gap variants, 15 K, 9 kV/cm; min", gprod)
    r = occ[(occ.variant == "ys_gap_fixed_quartic") & (occ.T_K == 15) & np.isclose(occ.field_kV_cm, 9.0)].iloc[0]
    add("gv_quartic_ell", float(r.ell_cancel), "1", "f2", gsrc, "ys_gap_fixed_quartic, 15 K, 9; ell_cancel", gprod)
    # transferred transverse ratio
    x = read("field_sector_xy.csv")
    xs, xp = "data/processed/field_sector_xy.csv", "scripts/field_sector_xy.py"
    for T in (15, 20, 25, 30):
        for kernel in ("occupation", "stress"):
            r = x[(x.T_K == T) & (x.v_source == VS["J"]) & (x.kernel == kernel) & (x.case == "landau")
                  & (x.field_kV_cm == 9.0)].iloc[0]
            k = "" if kernel == "occupation" else "_stress"
            add(f"a12s_{T}K_9{k}", float(r.delta_eta_rel_a12_sheng), "%", "pct0" if not k else "pct2", xs,
                f"{kernel}, Jacobsen, landau, {T} K, 9 kV/cm; delta_eta_rel_a12_sheng", xp)
    t = read("transverse_coefficient.csv", REPO / "data" / "literature").set_index("a12")
    tsrc = "data/literature/transverse_coefficient.csv"
    for key, a12 in (("bai", 1.37), ("sheng", 4.85)):
        ratio = float(t.loc[a12, "ratio_a12_over_a11"])
        add(f"incr_ratio_{key}", ratio / 6, "1", "f4", tsrc, f"a12 = {a12}; ratio_a12_over_a11 / 6", "data file")
    # cutoff against the dispersion length
    cv = read("cutoff_vs_D.csv")
    csrc, cprod = "data/processed/cutoff_vs_D.csv", "scripts/cutoff_vs_D.py"
    c30 = cv[cv.T_K == 30].set_index("D_label")
    for lab, k in (("Jacobsen D - 1 sigma", "minus"), ("Jacobsen D (nominal)", "nom"),
                   ("Jacobsen D + 1 sigma", "plus")):
        r = c30.loc[lab]
        add(f"cvd_D_{k}", float(r.D_A), "A", "f3", csrc, f"30 K, {lab}; D_A", cprod)
        for X in ("D", "R", "B"):
            add(f"cvd_S{X}_{k}", float(r[f"worst_S_{X}"]), "%", "pct3" if k == "nom" else "pct2", csrc,
                f"30 K, {lab}; worst_S_{X}", cprod)
        add(f"cvd_R9_{k}", float(r.R_central_9kV_occupation), "%", "pct2", csrc,
            f"30 K, {lab}; R_central_9kV_occupation", cprod)
    add("cvd_SD_central", float(c30.loc["Jacobsen D (nominal)", "worst_S_D_central_case"]), "%", "pct3", csrc,
        "30 K, nominal; worst_S_D_central_case", cprod)
    add("cvd_D_cross", float(c30.D_cross_A.iloc[0]), "A", "f3", csrc, "30 K; D_cross_A", cprod)
    add("cvd_D_cross_gap", float(c30.loc["Jacobsen D (nominal)", "D_A"] - c30.D_cross_A.iloc[0]), "A", "f3", csrc,
        "30 K; nominal D_A - D_cross_A", cprod)
    # Yamada-Shirane comparison at low temperature (held out)
    chk = read("landau_qpe_checks.csv")
    ys = chk[(chk.series == "Yamada-Shirane 1969") & (chk.T_K <= 24)]
    mev = 0.12398419843320026
    for T, r in ys.set_index("T_K").iterrows():
        k = str(T).replace(".", "p")
        add(f"yscmp_{k}_model", r.model * mev, "meV", "f3", "data/processed/landau_qpe_checks.csv",
            f"Yamada-Shirane 1969, T {T}; model (cm^-1) x meV per cm^-1", prod)
        add(f"yscmp_{k}_meas", r.measured * mev, "meV", "f1", "data/processed/landau_qpe_checks.csv",
            f"same; measured", prod)
        add(f"yscmp_{k}_err", r.measured_err * mev, "meV", "f1", "data/processed/landau_qpe_checks.csv",
            f"same; measured_err", prod)
        add(f"yscmp_{k}_z", r.deviation_in_sigma, "1", "f2", "data/processed/landau_qpe_checks.csv",
            f"same; deviation_in_sigma", prod)
    # baseline spread of the xy sector (diagnostic)
    v = read("field_sector_xy_validity.csv")
    for k, name in VS.items():
        for T in LOW_T:
            r = v[(v.v_source == name) & (v.model == "occupation_diagonal") & (v.quantity == "B") & (v.T_K == T)]
            add(f"xy_SB_{T}K_{k}", float(r.worst_S.iloc[0]), "%", "pct1", "data/processed/field_sector_xy_validity.csv",
                f"{name}, occupation_diagonal, B, T {T}; worst_S", "scripts/field_sector_xy.py")


def cancellation():
    c = read("cancellation.csv")
    src, prod = "data/processed/cancellation.csv", "scripts/cancellation.py"
    low = c[(c.regime == "low_T_sector") & (c.v_source == VS["J"]) & (c.case == "landau") & (c.T_K == 15)]
    for fk, field in (("3p4", 3.4), ("9", 9.0)):
        for kernel in ("occupation", "stress"):
            r = low[(low.field_kV_cm == field) & (low.kernel == kernel)].iloc[0]
            add(f"cancel_ell_15K_{fk}_{kernel}", float(r.ell), "1", "f2", src,
                f"low T, 15 K, Jacobsen, landau, {field} kV/cm, {kernel}; ell", prod)
            add(f"cancel_width_15K_{fk}_{kernel}", float(r.width_ratio), "1", "f2", src, "same row; width_ratio", prod)
            add(f"cancel_ellpct_15K_{fk}_{kernel}", float(r.ell) - 1, "%", "pct0", src, "same row; ell - 1", prod)
            add(f"cancel_widthpct_15K_{fk}_{kernel}", float(r.width_ratio), "%", "pct0", src,
                "same row; width_ratio as a percentage of the zero-field width", prod)
    rp = c[(c.regime == "low_T_sector") & (c.v_source == VS["J"]) & (c.case == "parallel") & (c.T_K == 15)
           & (c.field_kV_cm == 9.0) & (c.kernel == "occupation")].iloc[0]
    add("cancel_ell_15K_9_parallel", float(rp.ell), "1", "f2", src, "15 K, Jacobsen, parallel, 9, occupation; ell",
        prod)
    hi = c[(c.regime == "300K_imposed_shift") & (c.field_kV_cm == 9.0) & (c.kernel == "occupation")].set_index("case")
    for case in ("a_soft", "b_all"):
        add(f"cancel_ell300_{case}", float(hi.loc[case, "ell_minus_1_percent"]), "%", "f3", src,
            f"300 K, {case}, 9 kV/cm, occupation; ell_minus_1_percent", prod)
        add(f"cancel_width300_{case}", 1 - float(hi.loc[case, "width_ratio"]), "%", "pct3", src,
            f"300 K, {case}, 9 kV/cm, occupation; 1 - width_ratio", prod)


def bound_and_polar():
    b = read("field_bound_mesh.csv").set_index("field_kV_cm")
    src, prod = "data/processed/field_bound_mesh.csv", "scripts/field_bound_mesh.py"
    for E, fk in ((9.0, "9"), (50.0, "50")):
        for k, kern in (("", "occupation"), ("_stress", "stress")):
            add(f"bound_a_{fk}{k}", b.loc[E, f"rel_a_soft_{kern}"], "%", "f4" if E == 9 else "f3", src,
                f"field {E}; rel_a_soft_{kern}", prod, scale=100)
            add(f"bound_b_{fk}{k}", b.loc[E, f"rel_b_all_{kern}"], "%", "f3" if E == 9 else "f2", src,
                f"field {E}; rel_b_all_{kern}", prod, scale=100)
        add(f"bound_s_{fk}", b.loc[E, "frac_omega2_shift"], "1", "g3", src, f"field {E}; frac_omega2_shift", prod)
    add("bound_b_9_Pas", b.loc[9.0, "delta_eta_b_all_stress_Pas"], "10^-7 Pa s", "f2", src,
        "field 9; delta_eta_b_all_stress_Pas (absolute change on the zero-field study's stress-kernel production "
        "anchor)", prod, scale=1e7)
    p = read("polar_xz_estimate.csv")
    src, prod = "data/processed/polar_xz_estimate.csv", "scripts/estimate_polar_xz.py"
    low = p[(p.T_K < 300) & (p.case == "landau")]
    add("polar_breakeven_lowT_min", float(low.breakeven_Q44_m4_C2.min()), "m^4 C^-2", "f3", src,
        "T_K < 300, landau; min breakeven_Q44_m4_C2", prod)
    add("polar_breakeven_lowT_max", float(low.breakeven_Q44_m4_C2.max()), "m^4 C^-2", "f3", src,
        "T_K < 300, landau; max breakeven_Q44_m4_C2", prod)
    add("polar_frac_lowT_min", float(low.polar_over_reference_Li.min()), "%", "pct0", src,
        "T_K < 300, landau; min polar_over_reference_Li", prod)
    add("polar_frac_lowT_max", float(low.polar_over_reference_Li.max()), "%", "pct0", src,
        "T_K < 300, landau; max polar_over_reference_Li", prod)
    r = low[(low.T_K == 15) & (low.field_kV_cm == 9.0)].iloc[0]
    add("polar_eta_15K_9", float(r.eta_polar_Li_Pas), "10^-5 Pa s", "f2", src, "15 K, 9, landau; eta_polar_Li_Pas",
        prod, scale=1e5)
    add("polar_frac_15K_9", float(r.polar_over_reference_Li), "%", "pct0", src,
        "15 K, 9, landau; polar_over_reference_Li", prod)
    hi = p[(p.T_K == 300) & (p.case == "landau") & (p.field_kV_cm == 9.0)].set_index("reference")
    ra, rb = hi.loc["300 K stress scenario (a) soft manifold"], hi.loc["300 K stress scenario (b) all modes"]
    add("polar_eta_300K_9", float(ra.eta_polar_Li_Pas), "10^-9 Pa s", "f2", src, "300 K, 9, landau; eta_polar_Li_Pas",
        prod, scale=1e9)
    add("polar_frac_300K_a", float(ra.polar_over_reference_Li), "%", "pct1", src, "300 K, 9, reference (a)", prod)
    add("polar_frac_300K_b", float(rb.polar_over_reference_Li), "%", "pct2", src, "300 K, 9, reference (b)", prod)
    add("polar_breakeven_300K_a", float(ra.breakeven_Q44_m4_C2), "m^4 C^-2", "f2", src,
        "300 K, landau, 9 kV/cm, reference (a)", prod)
    add("polar_breakeven_300K_b", float(rb.breakeven_Q44_m4_C2), "m^4 C^-2", "f2", src,
        "300 K, landau, 9 kV/cm, reference (b)", prod)
    add("polar_gamma_300K", float(ra.Gamma_hwhm_cm1), "cm^-1", "f4", src, "300 K; Gamma_hwhm_cm1", prod)
    add("c44", float(p.c44_Pa.iloc[0]), "GPa", "f1", src, "c44_Pa", prod, scale=1e-9)
    ap = read("anisotropy_polar.csv")
    ap["f_c_par_E"] = ap.f_c_par_E.astype(str)
    asrc, aprod = "data/processed/anisotropy_polar.csv", "scripts/anisotropy_polar.py"
    sel = ap[(ap.T_K == 15) & (ap.v_source == VS["J"]) & (ap.case == "landau") & (ap.field_kV_cm == 9.0)]
    for tr in ("free_scale", "shared_b", "tied_scale"):
        part = sel[sel.treatment == tr]
        for fk, f in (("third", "1/3"), ("0", "0"), ("1", "1")):
            r = part[part.f_c_par_E == f].iloc[0]
            add(f"apol_{tr}_{fk}_A", float(r.anisotropy_polar_rel), "%", "pct1", asrc,
                f"15 K, Jacobsen, {tr}, landau, 9 kV/cm, f = {f}; anisotropy_polar_rel (blank if invalid)", aprod)
            add(f"apol_{tr}_{fk}_eta", float(r.eta_polar_Pas), "10^-6 Pa s", "f1", asrc, "same row; eta_polar_Pas",
                aprod, scale=1e6)
        add(f"apol_{tr}_fstar", float(part.f_star_polar.iloc[0]), "1", "f3", asrc,
            f"15 K, Jacobsen, {tr}, landau, 9 kV/cm; f_star_polar (blank if invalid)", aprod)
    pv = read("polar_xz_variants.csv")
    vsrc, vprod = "data/processed/polar_xz_variants.csv", "scripts/anisotropy_polar.py"
    pv9 = pv[(pv.case == "landau") & (pv.field_kV_cm == 9.0)]
    for var in pv9.variant.unique():
        r = pv9[(pv9.variant == var) & (pv9.T_K == 15)].iloc[0]
        add(f"polvar_{var}_15K_9", float(r.polar_over_abs_delta_eta_xy), "%", "pct0", vsrc,
            f"{var}, 15 K, landau, 9 kV/cm; polar_over_abs_delta_eta_xy", vprod)
    lo = pv[(pv.case == "landau") & (pv.field_kV_cm >= 3.4) & pv.polar_over_abs_delta_eta_xy.notna()]
    add("polvar_min", float(lo.polar_over_abs_delta_eta_xy.min()), "%", "pct0", vsrc,
        "landau, all variants, measured fields 3.4-9 kV/cm, T with a valid reference; min "
        "polar_over_abs_delta_eta_xy", vprod)
    add("polvar_max", float(lo.polar_over_abs_delta_eta_xy.max()), "%", "pct0", vsrc, "same; max", vprod)
    lit = read("electrostriction.csv", REPO / "data" / "literature")
    lsrc = "data/literature/electrostriction.csv"
    for key, qty, unit, rule in (("Q44_cgs", "Q44", "cm^4 esu^-2", "f3"), ("Q44_SI", "Q44", "m^4 C^-2", "f6"),
                                 ("Q_eng", "Q_eng", "m^4 C^-2", "f5")):
        v = float(lit[(lit.quantity == qty) & (lit.unit == unit)].value.iloc[0])
        add(key, v, unit, rule, lsrc, f"{qty}, {unit}; value", "Li et al. (2006) Table II, converted",
            scale=1e13 if key == "Q44_cgs" else 1.0)


def symmetry():
    import symmetry_control_paper1 as sym
    rem = [r["remainder"] for r in sym.gamma_triplets()]
    src, prod = "data/paper1/mode_table_SrTiO3_300K_v6.csv", "scripts/symmetry_control_paper1.py (gamma_triplets)"
    add("sym_remainder_min", min(rem), "%", "pct2", src, "Gamma triplets, constructions B and C; min remainder", prod)
    add("sym_remainder_max", max(rem), "%", "pct2", src, "Gamma triplets, constructions B and C; max remainder", prod)


def grid():
    for name, v in (("E_1", 1.0), ("E_2", 2.0), ("E_3p4", 3.4), ("E_4p5", 4.5), ("E_6p8", 6.8), ("E_9", 9.0),
                    ("E_25", 25.0), ("E_50", 50.0)):
        add(f"grid_{name}", v, "kV/cm", "exact", "scripts/field_sector_xy.py", "FIELDS (grid value)",
            "scripts/field_sector_xy.py")
    for T in (2, 15, 20, 25, 30, 40, 50, 105, 110, 200, 250, 300):
        add(f"grid_T_{T}", float(T), "K", "f0", "scripts/field_sector_xy.py", "TEMPERATURES (grid value)",
            "scripts/field_sector_xy.py")
    for name, v, src in (("band_lo", 100.0, "scripts/sector_weights_300K.py"), ("band_hi", 150.0,
                          "scripts/sector_weights_300K.py")):
        add(f"grid_{name}", v, "cm^-1", "f0", src, "EDGES (band edge)", src)
    add("grid_validity_threshold", 0.05, "%", "pct0", "scripts/field_sector_xy.py", "VALID_SPREAD",
        "scripts/field_sector_xy.py")
    for name, v in (("cut_1", 1.0), ("cut_1p5", 1.5), ("cut_2", 2.0)):
        add(f"grid_{name}", v, "1", "exact", "scripts/field_sector_xy.py", "CUTOFF_FACTORS", "scripts/field_sector_xy.py")


def inputs():
    """Ranges and literal coefficients of the input table."""
    for T in (250, 300, 350, 400):
        add(f"anchor_T_{T}", float(T), "K", "f0", "data/paper1/eta_SrTiO3.csv", "T_K of the zero-field anchors",
            "paper 1 scripts/compute_eta_SrTiO3.py")
    s = read("softmode_inputs_SrTiO3.csv", P1)
    src = "data/paper1/softmode_inputs_SrTiO3.csv"
    add("vogt_T_min", float(s.T_K.min()), "K", "f0", src, "min T_K over all quantities", "paper 1 data")
    add("vogt_T_max", float(s.T_K.max()), "K", "f0", src, "max T_K over all quantities", "paper 1 data")
    y = read("omega_T.csv", REPO / "data" / "literature" / "STO" / "yamada_shirane_1969")
    y = y[y.material == "SrTiO3"]
    add("ys_T_max", float(y.T_K.max()), "K", "f0", "data/literature/STO/yamada_shirane_1969/omega_T.csv",
        "SrTiO3 rows; max T_K", "data file")
    chk = read("landau_qpe_checks.csv")
    add("ys_T_min", float(chk[chk.series == "Yamada-Shirane 1969"].T_K.min()), "K", "f1",
        "data/processed/landau_qpe_checks.csv", "Yamada-Shirane 1969 rows; min T_K (4.5 K in the original paper)",
        "scripts/calibrate_landau_qpe.py")
    t = read("transverse_coefficient.csv", REPO / "data" / "literature")
    tsrc = "data/literature/transverse_coefficient.csv"
    for key, row in (("bai", 0), ("sheng", 1)):
        add(f"coef_{key}_a12", float(t.a12.iloc[row]), "as listed", "f2", tsrc, f"row {row}; a12", "data file")
        add(f"coef_{key}_a11", float(t.a11.iloc[row]), "as listed", "f2", tsrc, f"row {row}; a11", "data file")
    add("extract_quantum_pt", 0.001, "pt", "exact", "scripts/extract_jacobsen_vector.py",
        "coordinate quantum of the published file (three decimals); QUANTA steps allowed", "scripts/extract_jacobsen_vector.py")
    t1 = pd.read_csv(P1 / "table1_convergence_SrTiO3.csv", comment="#", nrows=4)  # first block: mesh table
    m = t1[(t1.eta_300K_Pas - 4.749411e-04).abs() < 1e-10].mesh.iloc[0]  # mesh of the 300 K value
    add("p1_mesh_outer", float(str(m).split("^")[0]), "1", "f0", "data/paper1/table1_convergence_SrTiO3.csv",
        "mesh row whose eta equals the 300 K anchor (4.749411e-04 Pa s)", "paper 1")


def barrett_quoted():
    """Dielectric comparison values of Yamada and Shirane (1969), Eq. (5 prime)."""
    src, prod = "data/processed/landau_qpe_calibration.csv", "scripts/calibrate_landau_qpe.py"
    c = read("landau_qpe_calibration.csv").set_index("parameter").value
    for key, par in (("ys_eq5_T1", "T1_K_quoted"), ("ys_eq5_T0", "T0_K_quoted"), ("ys_eq5_Tmax", "T_max_K_quoted")):
        add(key, float(c[par]), "K", "f0", src, par, prod)


def baselines_300K():
    """Per-kernel zero-field denominators of the 300 K imposed-shift scenarios."""
    src, prod = "data/processed/field_bound_baselines.csv", "scripts/field_bound_mesh.py"
    b = read("field_bound_baselines.csv").set_index("kernel")
    add("eta300_occ", float(b.loc["occupation", "eta0_xy_300K_Pas"]), "10^-4 Pa s", "f5", src,
        "occupation; eta0_xy_300K_Pas / 1e-4", prod, scale=1e4)
    add("soft_share_occ", float(b.loc["occupation", "soft_share"]), "%", "pct2", src, "occupation; soft_share", prod)
    add("soft_share_stress", float(b.loc["stress", "soft_share"]), "%", "pct2", src, "stress; soft_share", prod)
    c = read("cutoff_vs_D.csv")
    c = c[c.T_K == 30].set_index("D_label").R_central_9kV_occupation
    add("cvd_R9_shift", abs(float(c["Jacobsen D - 1 sigma"]) - float(c["Jacobsen D (nominal)"])), "percentage points", "pct2", "data/processed/cutoff_vs_D.csv",
        "|R9(D - 1 se) - R9(D nominal)|, central occupation, 30 K, 9 kV/cm", "scripts/cutoff_vs_D.py")


def xz_coupling():
    """Electrostrictive versus lattice xz coupling (scripts/xz_coupling_consistency.py)."""
    src, prod = "data/processed/xz_coupling_consistency.csv", "scripts/xz_coupling_consistency.py"
    c = read("xz_coupling_consistency.csv").set_index("quantity").value
    add("xzc_k44", float(c["k44_lattice"]) / 1e5, "1e5 cm^-2", "f2", src, "k44_lattice / 1e5", prod)
    add("xzc_kel", float(c["k_el_electrostrictive"]) / 1e4, "1e4 cm^-2", "f1", src, "k_el_electrostrictive / 1e4", prod)
    add("xzc_ratio", float(c["ratio_k_el_over_k44"]), "1", "f2", src, "ratio_k_el_over_k44", prod)
    add("xzc_ratio_sq", float(c["ratio_squared"]), "1", "f2", src, "ratio_squared", prod)


def ys_marker():
    """Graphical-reading sensitivity of the Yamada-Shirane dispersion (scripts/ys_marker_sensitivity.py)."""
    src, prod = "data/processed/ys_marker_sensitivity.csv", "scripts/ys_marker_sensitivity.py"
    m = read("ys_marker_sensitivity.csv")
    add("ysm_D_min", float(m.D_A.min()), "A", "f2", src, "min D_A over sources", prod)
    add("ysm_D_max", float(m.D_A.max()), "A", "f2", src, "max D_A over sources", prod)
    r15 = m[m.T_K == 15].R9_central_occupation_pct
    add("ysm_R15_spread", float(r15.max() - r15.min()), "percentage points", "f2", src,
        "T_K 15; max - min R9_central_occupation_pct over sources", prod)
    for t in (20, 25):
        add(f"ysm_S{t}_max", float(m[m.T_K == t].max_S_change_pct.max()), "%", "f1", src,
            f"T_K {t}; max max_S_change_pct over sources", prod)


def main():
    for part in (anchors, shares, calibration, revision, inputs, xz_coupling, ys_marker, baselines_300K, barrett_quoted, dispersion, xy_low_t, xz, tetragonal, cancellation, bound_and_polar,
                 symmetry, grid):
        part()
    frame = pd.DataFrame(rows)
    if frame.key.duplicated().any():
        raise SystemExit(f"duplicate keys: {frame.key[frame.key.duplicated()].tolist()}")
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write("# numbers_ledger - produced by scripts/build_numbers_ledger.py\n"
                     "# One row per number the paper quotes; generated only from data/processed, data/paper1 and "
                     "data/literature.\n"
                     "# printed = the string as printed (Unicode minus); value = full precision in the stated unit "
                     "before scaling.\n")
        frame.to_csv(handle, index=False, float_format="%.10g")
    print(f"{len(frame)} keys -> {OUT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
