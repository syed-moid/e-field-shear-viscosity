"""Field-induced shear anisotropy with and without the direct polar xz term, and that term under calibration variants.

The direct polar term (scripts/estimate_polar_xz.py) is a separate mechanism, excluded from every occupation
coefficient, but under bias it adds to eta_xz and so to any measured xz - xy difference. It has no xy counterpart at
linear order (no mean P_x or P_y). Two tables:

1. data/processed/anisotropy_polar.csv: the tetragonal domain model of scripts/field_sector_tetragonal.py (three
   calibration treatments, domain fractions f = 1/3, 0, 1, Gaussian pair statistics in both channels). Within a domain
   the xz channel couples to the x polar mode and yz to the y mode, eta_polar = (c44 Q P_z)^2 Gamma / (kappa a^2) with
   a = omega^2 / kappa from the field-dressed gap of that mode and P_z from that domain's field-parallel stiffness; xz
   and yz are averaged and the domains weighted as in the sector model (f for c along E, (1 - f)/2 for each
   perpendicular orientation). Gamma is the sector's interpolated Vogt HWHM. Q is the literature scenario of
   estimate_polar_xz.py (Li et al. 2006, engineering shear); eta_polar_per_Q44sq gives the per-Q^2 value. Columns:
   anisotropy_Pas (A, without), anisotropy_polar_Pas (A + eta_polar), both also relative to the common denominator
   eta_xy(0) of the same domain average; f_star and f_star_polar from absolute values. The polar term is a q = 0 scale
   estimate without cutoff dependence; the spreads S_* of A + eta_polar use the per-cutoff A values.
2. data/processed/polar_xz_variants.csv: eta_polar for the cubic-like reference under the zero-field gap variants of
   scripts/gap_sensitivity.py (P_z depends on a1 and b/a^3), with its ratio to the variant's own |Delta eta_xy|
   (occupation kernel, central dispersion, valid points; a ratio of magnitudes).

Scale estimate: clamped-curvature polar response, electrical boundary condition of the ac strain not derived.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

import estimate_polar_xz as pol  # noqa: E402
import field_sector_tetragonal as tet  # noqa: E402
import field_sector_xy as xy  # noqa: E402
import gap_sensitivity as gs  # noqa: E402

from efshear import tetragonal as tg  # noqa: E402

OUT = REPO / "data" / "processed" / "anisotropy_polar.csv"
OUT_VAR = REPO / "data" / "processed" / "polar_xz_variants.csv"
OUT_VALIDITY = REPO / "data" / "processed" / "anisotropy_polar_validity.csv"
WEIGHTS = {"c_par_E": lambda f: f, "c_perp_E_x": lambda f: 0.5 * (1 - f), "c_perp_E_y": lambda f: 0.5 * (1 - f)}


def polar_domain_average(f, gaps, p_z, gamma, c44):
    """Domain-averaged xz/yz polar term per Q^2: sum_g w_g (eta_x + eta_y)/2 with the x and y gaps of each domain."""
    total = 0.0
    for g, w in WEIGHTS.items():
        weight = w(f)
        if weight:
            ex = pol.eta_polar_per_q44sq(p_z[g], gaps[g][0], gamma, c44)
            ey = pol.eta_polar_per_q44sq(p_z[g], gaps[g][1], gamma, c44)
            total += weight * 0.5 * (ex + ey)
    return total


def tetragonal_table(c44, q_eng):
    k, _ = xy.pair_L_cm2()
    rows = []
    for T in tet.TEMPERATURES:
        gamma = xy.gamma_cm1(T)
        if gamma is None:
            continue
        for vname, (v, _, _, _, dd) in xy.dispersions().items():
            for case in xy.CASES:
                for field in tet.FIELDS:
                    for treatment in tg.TREATMENTS:
                        a11_of = {g: tg.treatment_a11(treatment, g) for g in tg.GEOMETRIES}
                        per_f, _, gaps, _, f_star = tet.mixture(T, v, gamma, k, dd, case, field, a11_of)
                        p_z = {g: tg.polarisation_z(g, field, T, a11_of[g]) for g in tg.GEOMETRIES}
                        per_q2 = {lab: polar_domain_average(fv, gaps, p_z, gamma, c44)
                                  for lab, fv in (("1/3", 1 / 3), ("0", 0.0), ("1", 1.0))}
                        e_pol = {lab: c * q_eng**2 for lab, c in per_q2.items()}
                        a_pol = {lab: [a + e_pol[lab] for a in per_f[lab]["A"]] for lab in per_f}
                        fs_pol = [-x0 / (x1 - x0) for x0, x1 in zip(a_pol["0"], a_pol["1"])]
                        for lab, vals in per_f.items():
                            b = vals["B_xy"]
                            ra_pol = [x / y for x, y in zip(a_pol[lab], b)]
                            rows.append({"treatment": treatment, "T_K": T, "v_source": vname, "case": case,
                                         "field_kV_cm": field, "f_c_par_E": lab, "Gamma_hwhm_cm1": gamma,
                                         "P_z_c_par_E_C_m2": p_z["c_par_E"], "P_z_c_perp_E_C_m2": p_z["c_perp_E_x"],
                                         "eta_polar_per_Q44sq": per_q2[lab], "eta_polar_Pas": e_pol[lab],
                                         "eta_xy0_Pas": b[0], "delta_eta_xy_Pas": vals["D_xy"][0],
                                         "anisotropy_Pas": vals["A"][0], "anisotropy_polar_Pas": a_pol[lab][0],
                                         "anisotropy_rel": vals["R_A"][0], "anisotropy_polar_rel": ra_pol[0],
                                         "polar_over_abs_delta_eta_xy": (e_pol[lab] / abs(vals["D_xy"][0])
                                                                         if vals["D_xy"][0] else np.nan),
                                         "f_star": f_star[0], "f_star_polar": fs_pol[0],
                                         "S_A": xy.spread(vals["A"]), "S_A_pol": xy.spread(a_pol[lab]),
                                         "S_R_A": xy.spread(vals["R_A"]), "S_R_A_pol": xy.spread(ra_pol),
                                         "S_f_star": xy.spread(f_star), "S_f_star_polar": xy.spread(fs_pol)})
    frame = pd.DataFrame(rows)
    summary = xy.validity(frame, ["treatment", "T_K", "v_source", "f_c_par_E"], ("A", "A_pol", "R_A", "R_A_pol"),
                          ("case", "field_kV_cm"))
    blank = {"A": ["anisotropy_Pas"], "A_pol": ["anisotropy_polar_Pas"], "R_A": ["anisotropy_rel"],
             "R_A_pol": ["anisotropy_polar_rel"]}
    for X, cols in blank.items():
        frame.loc[~frame[f"valid_{X}"], cols] = np.nan
    key = ["treatment", "T_K", "v_source"]
    for col, X, s_col in (("f_star", "A", "S_f_star"), ("f_star_polar", "A_pol", "S_f_star_polar")):
        ends = frame[frame.f_c_par_E.isin(["0", "1"])].groupby(key)[f"valid_{X}"].all().rename("_ends")
        frame = frame.join(ends, on=key)
        frame.loc[~frame._ends | ~xy.passes(frame[s_col]), col] = np.nan
        frame = frame.drop(columns="_ends")
    return frame, summary


def variants_table(c44, q_eng):
    g = pd.read_csv(REPO / "data" / "processed" / "gap_sensitivity.csv", comment="#")
    g = g[(g.kernel == "occupation") & (g.v_source == "Jacobsen_D_central")]
    rows = []
    for variant in gs.LABELS:
        for T in gs.TEMPERATURES:
            spec = gs.model_at(variant, T)
            gamma = xy.gamma_cm1(T)
            if spec is None or gamma is None:
                continue
            gap, kappa, a11 = spec
            for case in xy.CASES:
                for field in xy.FIELDS[1:]:
                    p, _, perp = gs.ratios(field, gap, kappa, a11, case)
                    c = pol.eta_polar_per_q44sq(p, gap * np.sqrt(perp), gamma, c44)
                    ref = g[(g.variant == variant) & (g.T_K == T) & (g.case == case) & np.isclose(g.field_kV_cm, field)]
                    d = float(ref.delta_eta_Pas.iloc[0]) if len(ref) else np.nan
                    rows.append({"variant": variant, "T_K": T, "case": case, "field_kV_cm": field, "gap0_cm1": gap,
                                 "a11_SI": a11, "b_over_a3_SI": a11 / (gap**2 / kappa) ** 3, "P_z_C_m2": p,
                                 "omega_perp_cm1": gap * np.sqrt(perp), "Gamma_hwhm_cm1": gamma,
                                 "eta_polar_per_Q44sq": c, "eta_polar_Pas": c * q_eng**2,
                                 "delta_eta_xy_occupation_Pas": d,
                                 "polar_over_abs_delta_eta_xy": c * q_eng**2 / abs(d) if d else np.nan})
    return pd.DataFrame(rows)


def write(path, frame, note, name):
    doc = [b.replace("\n", " ") for b in __doc__.split("\n\n")]
    head = [f"{name} - produced by scripts/anisotropy_polar.py", *doc, note]
    with path.open("w", encoding="utf-8") as handle:
        handle.write("".join("# " + line + "\n" for line in head))
        frame.to_csv(handle, index=False, float_format="%.8g")


def main():
    c44, q_eng = pol.c44_pa(), pol.q_eng_li()
    frame, summary = tetragonal_table(c44, q_eng)
    write(OUT, frame, f"c44 = {c44:.6g} Pa, Q_eng = {q_eng:.6g} m^4 C^-2. Pa s; rel columns are fractions.",
          "anisotropy_polar")
    write(OUT_VALIDITY, summary, "Validity per (treatment, T, v_source, f) over cases and fields.",
          "anisotropy_polar_validity")
    var = variants_table(c44, q_eng)
    write(OUT_VAR, var, f"c44 = {c44:.6g} Pa, Q_eng = {q_eng:.6g} m^4 C^-2; cubic-like reference.",
          "polar_xz_variants")
    sel = frame[(frame.T_K == 15) & (frame.v_source == "Jacobsen_D_central") & (frame.case == "landau")
                & (frame.field_kV_cm == 9.0)]
    with pd.option_context("display.width", 250):
        print(sel[["treatment", "f_c_par_E", "eta_polar_Pas", "anisotropy_rel", "anisotropy_polar_rel",
                   "polar_over_abs_delta_eta_xy", "f_star", "f_star_polar"]].to_string(index=False))
        v = var[(var.case == "landau") & (var.field_kV_cm == 9.0)]
        print(v[["variant", "T_K", "P_z_C_m2", "eta_polar_Pas", "polar_over_abs_delta_eta_xy"]].to_string(index=False))


if __name__ == "__main__":
    main()
