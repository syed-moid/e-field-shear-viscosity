"""Field-induced shear-viscosity changes on a tetragonal zero-field reference with domain geometries (sector model).

Sector model of scripts/field_sector_xy.py and scripts/field_sector_xz.py (constant coupling |k| of the polar pair,
Jacobsen Eq. (2) dispersion form, the same Vogt (1995) damping on every branch, cutoff test over 1, 1.5, 2 times the
reference cutoff), with the zero-field branches split as in src/efshear/tetragonal.py: E_u perpendicular and A_2u
parallel to the tetragonal axis c (Vogt frequencies, interpolated, not extrapolated). Every channel in every geometry
is a pair term in the quantum Gaussian pair statistics (src/efshear/kernels.py), including xy, so that xy and xz are
compared in the same statistics. Field shift: the tetragonal model of src/efshear/tetragonal.py, with a11 re-fitted
per geometry; perpendicular case "landau" (central), "zero" (null test), "parallel" (deliberately strong control).
Variant columns *_a12_sheng: the transferred ratio a12/a11 = 4.85/2.10 of Sheng et al. (2010) in the central case
(transferred ratio, sensitivity), each blanked if its own cutoff spread exceeds 5 % or its parent point fails.

Geometries: c along E ("c_par_E", 4mm) and c perpendicular to E ("c_perp_E_x", "c_perp_E_y", mm2). Domain average:
fraction f of c_par_E domains, (1 - f)/2 of each perpendicular orientation, coefficients averaged arithmetically;
f = 1/3 (unbiased), 0 and 1 (single-orientation limits). The field-cooled domain population is not measured; Jacobsen
et al., Phys. Rev. B 110, 054302 (2024), report that the population of orthogonal domains is not affected by the field
when cooling through the transition and only weakly affected at 9 kV/cm, without giving f.

Quantities per (T, dispersion source, case, field, f): D_xy and D_xz (field-induced changes; xz is the average of xz and
yz, equal by the x/y orientation average), A = D_xz - D_xy (field-induced anisotropy), each also relative to the
zero-field xy value of the same domain average; xz0_over_xy0 is the zero-field ratio eta_xz(0)/eta_xy(0); share_xy =
-D_xy/A is the part of A carried by the xy change. A point is reported for a quantity only if that quantity passes the
5 % cutoff test (domain sensitivity only). Sector model result with stated inputs, not a full-zone viscosity.
"""

import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))

import field_sector_xy as xy  # noqa: E402
from efshear import landau_qpe as q  # noqa: E402
from efshear import tetragonal as tg  # noqa: E402
from efshear.paper1_modes import CM1_TO_RAD_S  # noqa: E402
from efshear.sector import sector_eta_gauss  # noqa: E402

OUT = REPO / "data" / "processed" / "field_sector_tetragonal.csv"
OUT_VALIDITY = REPO / "data" / "processed" / "field_sector_tetragonal_validity.csv"
OUT_GEOMETRY = REPO / "data" / "processed" / "field_sector_tetragonal_geometry.csv"
TEMPERATURES = (15.0, 20.0, 25.0, 30.0, 40.0, 50.0)
FIELDS = (3.4, 9.0)
FRACTIONS = {"1/3": 1.0 / 3.0, "0": 0.0, "1": 1.0}
BASE = ("D_xy", "D_xz", "A", "R_xy", "R_xz", "R_A")


@lru_cache(maxsize=None)
def pair_eta(da, db, v, gamma, k, T, factor, d):
    """Gaussian pair sector (Pa s) for gaps da, db (cm^-1), sine dispersion with slope scale v and D = d."""
    a = xy.branch(da, v, gamma, 1, "a", "sine", d)
    b = xy.branch(db, v, gamma, 1, "b", "sine", d)
    return sector_eta_gauss(a, b, k * CM1_TO_RAD_S**2, T, q_cut=factor * xy.Q_REF).eta


def channels(gaps, v, gamma, k, T, factor, d):
    """{channel: eta} for x, y, z gaps of one geometry."""
    return {ch: pair_eta(a, b, v, gamma, k, T, factor, d) for ch, (a, b) in tg.channel_pairs(None, gaps).items()}


def average(f, per_geometry):
    w = {"c_par_E": f, "c_perp_E_x": 0.5 * (1 - f), "c_perp_E_y": 0.5 * (1 - f)}
    out = {ch: sum(w[g] * per_geometry[g][ch] for g in w) for ch in ("xy", "xz", "yz")}
    out["xz"] = 0.5 * (out["xz"] + out["yz"])
    return out


def mixture(T, v, gamma, k, dd, case, field, a11_of=None, a12_over_a11=q.A12_OVER_A11):
    """Domain-averaged values over the cutoff factors: {f label: {quantity: [value per cutoff]}}, plus the zero-field
    and field gaps per geometry. ``a11_of`` maps a geometry to its a11 (None: the per-geometry common-gap fit)."""
    a11_of = a11_of or {}
    zero = {g: tg.field_gaps(g, 0.0, T, a11=a11_of.get(g)) for g in tg.GEOMETRIES}
    gaps = {g: tg.field_gaps(g, field, T, case, a11=a11_of.get(g), a12_over_a11=a12_over_a11) for g in tg.GEOMETRIES}
    per_f = {lab: {X: [] for X in BASE + ("B_xy", "B_xz")} for lab in FRACTIONS}
    e_ref = None
    for factor in xy.CUTOFF_FACTORS:
        e0 = {g: channels(zero[g], v, gamma, k, T, factor, dd) for g in tg.GEOMETRIES}
        e1 = {g: channels(gaps[g], v, gamma, k, T, factor, dd) for g in tg.GEOMETRIES}
        if e_ref is None:
            e_ref = (e0, e1)
        for lab, f in FRACTIONS.items():
            a0, a1 = average(f, e0), average(f, e1)
            dxy, dxz = a1["xy"] - a0["xy"], a1["xz"] - a0["xz"]
            vals = per_f[lab]
            for X, val in (("D_xy", dxy), ("D_xz", dxz), ("A", dxz - dxy), ("B_xy", a0["xy"]), ("B_xz", a0["xz"])):
                vals[X].append(val)
            for X in ("xy", "xz", "A"):
                vals["R_" + X].append(vals[X if X == "A" else "D_" + X][-1] / a0["xy"])
    return per_f, zero, gaps, e_ref


def table():
    k, _ = xy.pair_L_cm2()
    rows, geo_rows = [], []
    for T in TEMPERATURES:
        gamma = xy.gamma_cm1(T)
        if gamma is None:
            continue
        for vname, (v, cd, _, c_mev, dd) in xy.dispersions().items():
            for case in xy.CASES:
                for field in FIELDS:
                    per_f, zero, gaps, (e0, e1) = mixture(T, v, gamma, k, dd, case, field)
                    sheng = (mixture(T, v, gamma, k, dd, case, field, a12_over_a11=q.A12_OVER_A11_SHENG)[0]
                             if case == "landau" else per_f)
                    for g in tg.GEOMETRIES:
                        geo_rows.append({"T_K": T, "v_source": vname, "case": case, "field_kV_cm": field,
                                         "geometry": g, "a11_SI": tg.geometry_a11(g).a11,
                                         "P_z_C_m2": tg.polarisation_z(g, field, T),
                                         **{f"gap0_{a}_cm1": zero[g][i] for i, a in enumerate("xyz")},
                                         **{f"gap_{a}_cm1": gaps[g][i] for i, a in enumerate("xyz")},
                                         **{f"eta0_{ch}_Pas": e0[g][ch] for ch in e0[g]},
                                         **{f"delta_eta_{ch}_Pas": e1[g][ch] - e0[g][ch] for ch in e0[g]}})
                    for lab, vals in per_f.items():
                        row = {"T_K": T, "v_source": vname, "C_D_meV_A": cd, "D_A": dd * 1e10, "case": case,
                               "field_kV_cm": field, "f_c_par_E": lab, "Gamma_hwhm_cm1": gamma, "k_cm2": k,
                               "statistics": "gaussian_pair", "eta_xy0_Pas": vals["B_xy"][0],
                               "eta_xz0_Pas": vals["B_xz"][0], "xz0_over_xy0": vals["B_xz"][0] / vals["B_xy"][0],
                               "delta_eta_xy_Pas": vals["D_xy"][0], "delta_eta_xz_Pas": vals["D_xz"][0],
                               "anisotropy_Pas": vals["A"][0], "delta_eta_xy_rel": vals["R_xy"][0],
                               "delta_eta_xz_rel": vals["R_xz"][0], "anisotropy_rel": vals["R_A"][0],
                               "share_xy": -vals["D_xy"][0] / vals["A"][0] if vals["A"][0] else np.nan}
                        row.update({f"S_{X}": xy.spread(vals[X]) for X in BASE + ("B_xy",)})
                        alt = sheng[lab]
                        for X, col in (("R_xy", "delta_eta_xy_rel"), ("R_A", "anisotropy_rel")):
                            s_alt = xy.spread(alt[X])
                            row[f"{col}_a12_sheng"] = alt[X][0] if xy.passes(s_alt) else np.nan
                            row[f"S_{X}_a12_sheng"] = s_alt
                        rows.append(row)
    frame = pd.DataFrame(rows)
    summary = xy.validity(frame, ["T_K", "v_source", "f_c_par_E"], BASE, ("case", "field_kV_cm"))
    blank = {"D_xy": ["delta_eta_xy_Pas"], "D_xz": ["delta_eta_xz_Pas"], "A": ["anisotropy_Pas", "share_xy"],
             "R_xy": ["delta_eta_xy_rel", "delta_eta_xy_rel_a12_sheng"], "R_xz": ["delta_eta_xz_rel"],
             "R_A": ["anisotropy_rel", "anisotropy_rel_a12_sheng"]}
    for X, cols in blank.items():
        frame.loc[~frame[f"valid_{X}"], cols] = np.nan
    return frame, summary, pd.DataFrame(geo_rows)


def header(extra, name):
    doc = __doc__.split("\n\n")
    fits = "; ".join(f"{g}: a11 = {tg.geometry_a11(g).a11:.4g} J m^5 C^-4 (a1_par(2 K) = {tg.a1_par_2K(g):.4g})"
                     for g in tg.GEOMETRIES)
    lines = [f"{name} - produced by scripts/field_sector_tetragonal.py", *[b.replace("\n", " ") for b in doc],
             f"Per-geometry a11 (common-gap fit at the field-parallel 2 K stiffness): {fits}.", extra,
             "Units: SI (Pa s, C/m^2), cm^-1 for frequencies, kV/cm; S columns are fractions."]
    return "".join("# " + line + "\n" for line in lines)


def write(path, frame, extra, name):
    with path.open("w", encoding="utf-8") as handle:
        handle.write(header(extra, name))
        frame.to_csv(handle, index=False, float_format="%.6g")


def main():
    frame, summary, geo = table()
    write(OUT, frame, "Domain-averaged sector quantities.", "field_sector_tetragonal")
    write(OUT_VALIDITY, summary, "Validity summary per (T, v_source, f, quantity): worst S over cases and fields.",
          "field_sector_tetragonal_validity")
    write(OUT_GEOMETRY, geo, "Single-geometry values at the reference cutoff (no validity screening; diagnostic).",
          "field_sector_tetragonal_geometry")
    cols = ["T_K", "case", "field_kV_cm", "f_c_par_E", "xz0_over_xy0", "delta_eta_xy_rel", "delta_eta_xz_rel",
            "anisotropy_rel", "share_xy"]
    sel = frame[(frame.v_source == "Jacobsen_D_central") & (frame.T_K <= 20)]
    with pd.option_context("display.width", 200):
        print(sel[cols].round(4).to_string(index=False))
        print(summary[summary.v_source == "Jacobsen_D_central"].pivot_table(
            index=["T_K", "f_c_par_E"], columns="quantity", values="valid", aggfunc="first").to_string())
    print("q.A11 (cubic central) =", q.A11)


if __name__ == "__main__":
    main()
