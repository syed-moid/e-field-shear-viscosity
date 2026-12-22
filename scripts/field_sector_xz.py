"""Field-induced change of the near-Gamma xz soft sector (pair term) and the field-induced shear anisotropy.

Classical pair term, near-Gamma sector, constant k and Gamma, cubic (equal-gap) zero-field reference; the direct polar
(piezoelectric) contribution is excluded and estimated separately (scripts/estimate_polar_xz.py).

Model: under a [001] field the xz derivative couples the field-parallel singlet (gap Delta_par) to one member of the
perpendicular pair (gap Delta_perp) through an off-diagonal k44; it has no first-order diagonal shift. The xz sector
is the classical pair term of src/efshear/sector.py (``sector_eta_pair``), one pair per q, both branches with the
isotropic dispersion omega^2 = Delta^2 + v^2 q^2 and the same Gamma. At E = 0 the two gaps are equal and the pair term
equals the classical stress-kernel xy sector of the perpendicular pair for |k44| = |k66| (tested). This cubic
equal-gap reference is a consistency limit; the tetragonal reference is treated in scripts/field_sector_tetragonal.py.
Inputs as in scripts/field_sector_xy.py: |k44| = |k66| = rms of the two large Gamma-triplet eigenvalues of S. Moid,
Eur. Phys. J. B 99, 187 (2026), held fixed; Delta(0, T) = Omega(T) of the calibrated quantum-paraelectric model;
Gamma(T) = Vogt (1995) HWHM in that paper's reading, interpolated, not extrapolated; both velocities. Delta_par(E)
from the parallel ratio and Delta_perp(E) in the three perpendicular cases, with the calibration choice of
scripts/field_sector_xy.py applied to both gaps (column calibration; the other choice is a variant column).

Observables (decision of 22 Dec 2026; same statistics in both channels, here classical weights and the stress
kernel for xy): D_xz = eta_xz(E) - eta_xz(0); D_xy = eta_xy(E) - eta_xy(0) (classical); the field-induced
anisotropy A(E) = D_xz - D_xy, normalised by the single common denominator B_xy = eta_xy(0) (classical):
delta_eta_xz_rel = D_xz/B_xy, delta_eta_xy_cl_rel = D_xy/B_xy, anisotropy_rel = A/B_xy. Each is tested with the
cutoff test of scripts/field_sector_xy.py (S over q_c = 1, 1.5, 2 x the reference); a (T, v) point is valid for a
quantity if every row (fields, cases) passes; invalid values are left empty. The worst row and the number of passing
rows are in data/processed/field_sector_xz_validity.csv. Where the two gaps are equal (no detuning, e.g. the parallel
case) A = 0 by identity and D_xz = D_xy. For near cancellations abs_spread_anisotropy_rel gives the spread of
anisotropy_rel over the cutoffs in units of B_xy (a diagnostic alongside the relative test).

Output: data/processed/field_sector_xz.csv, data/processed/field_sector_xz_validity.csv
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import field_sector_xy as xy  # noqa: E402

from efshear import landau_qpe as q  # noqa: E402
from efshear.paper1_modes import CM1_TO_RAD_S  # noqa: E402
from efshear.sector import Branch, sector_eta, sector_eta_pair  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "data" / "processed" / "field_sector_xz.csv"
OUT_VALIDITY = REPO / "data" / "processed" / "field_sector_xz_validity.csv"
QUANTITIES = ("D_xz", "D_xy", "A", "R_xz", "R_xy", "R_A")


def eta_xz(d_par, d_perp, v, gamma, k, T, factor):
    a = Branch(d_par * CM1_TO_RAD_S, v, gamma * CM1_TO_RAD_S, 1, "parallel singlet")
    b = Branch(d_perp * CM1_TO_RAD_S, v, gamma * CM1_TO_RAD_S, 1, "perpendicular member")
    return sector_eta_pair(a, b, k * CM1_TO_RAD_S**2, T, q_cut=factor * xy.Q_REF).eta


def eta_xy(d_perp, v, gamma, k, T, factor, classical):
    branch = Branch(d_perp * CM1_TO_RAD_S, v, gamma * CM1_TO_RAD_S, 2, "perpendicular pair")
    return sector_eta([branch], k * CM1_TO_RAD_S**2, T, "stress", q_cut=factor * xy.Q_REF, classical=classical).eta


def point(d0, r2_par, r2_perp, v, gamma, k, T):
    """Observables at the reference cutoff and their S over the cutoff factors."""
    vals = {X: [] for X in QUANTITIES}
    base = []
    split = r2_par != 1 or r2_perp != 1
    for f in xy.CUTOFF_FACTORS:
        b_xy = eta_xy(d0, v, gamma, k, T, f, True)
        dpar, dperp = d0 * np.sqrt(r2_par), d0 * np.sqrt(r2_perp)
        d_xy = eta_xy(dperp, v, gamma, k, T, f, True) - b_xy if r2_perp != 1 else 0.0
        if r2_par == r2_perp:  # no detuning: the pair term equals the xy sector (identity, tested), A = 0 exactly
            d_xz = d_xy
        else:
            d_xz = eta_xz(dpar, dperp, v, gamma, k, T, f) - eta_xz(d0, d0, v, gamma, k, T, f) if split else 0.0
        base.append(b_xy)
        for X, val in (("D_xz", d_xz), ("D_xy", d_xy), ("A", d_xz - d_xy)):
            vals[X].append(val)
            vals["R_" + X.replace("D_", "")].append(val / b_xy)
    out = {X: v_[0] for X, v_ in vals.items()}
    out.update({f"S_{X}": xy.spread(v_) for X, v_ in vals.items()})
    out["B_xy"], out["S_B_xy"] = base[0], xy.spread(base)
    out["abs_spread_R_A"] = float(np.ptp(vals["R_A"]))  # near cancellation: spread of A in units of B_xy
    return out


def table():
    k, _ = xy.pair_L_cm2()
    vs = xy.velocities()
    measured = xy.measured_parallel_sq()
    var = xy.variants()
    rows = []
    for T in xy.TEMPERATURES:
        gamma = xy.gamma_cm1(T)
        if gamma is None:
            continue
        d0 = q.omega_cm1(T)
        for vname, (v, cd, cd_err) in vs.items():
            for case in xy.CASES:
                for field in xy.FIELDS:
                    r2_par, par_src = xy.ratio_sq(field, T, "parallel", q.A11, measured)
                    r2_perp, perp_src = xy.ratio_sq(field, T, case, q.A11, measured)
                    o = point(d0, r2_par, r2_perp, v, gamma, k, T)
                    row = {"T_K": T, "field_kV_cm": field, "case": case, "v_source": vname, "v_m_s": v,
                           "C_D_meV_A": cd, "Gamma_hwhm_cm1": gamma, "k_cm2": k, "delta0_cm1": d0,
                           "delta_par_cm1": d0 * np.sqrt(r2_par), "delta_perp_cm1": d0 * np.sqrt(r2_perp),
                           "calibration": xy.CALIBRATION, "par_ratio_source": par_src,
                           "perp_ratio_source": perp_src, "eta_xy0_classical_Pas": o["B_xy"],
                           "S_B_xy": o["S_B_xy"], "delta_eta_xz_Pas": o["D_xz"], "delta_eta_xy_cl_Pas": o["D_xy"],
                           "anisotropy_Pas": o["A"], "delta_eta_xz_rel": o["R_xz"],
                           "delta_eta_xy_cl_rel": o["R_xy"], "anisotropy_rel": o["R_A"],
                           "abs_spread_anisotropy_rel": o["abs_spread_R_A"]}
                    row.update({f"S_{X}": o[f"S_{X}"] for X in QUANTITIES})
                    for name, (a11, cal) in var.items():
                        r2p, _ = xy.ratio_sq(field, T, "parallel", a11, measured, cal)
                        r2q, _ = xy.ratio_sq(field, T, case, a11, measured, cal)
                        ov = point(d0, r2p, r2q, v, gamma, k, T)
                        for X, col in (("R_xz", "delta_eta_xz_rel"), ("R_A", "anisotropy_rel")):
                            row[f"{col}_{name}"] = ov[X] if xy.passes(ov[f"S_{X}"]) else np.nan
                            row[f"S_{X}_{name}"] = ov[f"S_{X}"]
                    rows.append(row)
    frame = pd.DataFrame(rows)
    summary = xy.validity(frame, ["T_K", "v_source"], QUANTITIES, ("case", "field_kV_cm"))
    blanks = {"D_xz": ["delta_eta_xz_Pas"], "D_xy": ["delta_eta_xy_cl_Pas"], "A": ["anisotropy_Pas"],
              "R_xz": [c for c in frame if c.startswith("delta_eta_xz_rel")], "R_xy": ["delta_eta_xy_cl_rel"],
              "R_A": [c for c in frame if c.startswith("anisotropy_rel")]}
    for X, cols in blanks.items():
        frame.loc[~frame[f"valid_{X}"], cols] = np.nan
    return frame, summary


def main():
    frame, summary = table()
    skipped = [T for T in xy.TEMPERATURES if xy.gamma_cm1(T) is None]
    doc = __doc__.split("\n\n")
    for path, name, data, extra in ((OUT, "field_sector_xz", frame, "Rows per (T, v, case, field)."),
                                    (OUT_VALIDITY, "field_sector_xz_validity", summary,
                                     "Validity summary per (T, v_source, quantity).")):
        head = [f"{name} - produced by scripts/field_sector_xz.py", *[b.replace("\n", " ") for b in doc[:4]],
                f"Skipped temperatures (outside the Vogt damping range, no extrapolation): {skipped or 'none'}.",
                extra, "Units: SI (Pa s, m/s), cm^-1 for frequencies and k, kV/cm; S columns are fractions."]
        with path.open("w", encoding="utf-8") as handle:
            handle.write("".join("# " + line + "\n" for line in head))
            data.to_csv(handle, index=False, float_format="%.6g")
    with pd.option_context("display.width", 250, "display.max_rows", 500, "display.max_colwidth", 50):
        print(summary.pivot_table(index=["T_K", "v_source"], columns="quantity", values="worst_S").round(4))
        print(summary[summary.quantity.isin(["D_xz", "A"])][["T_K", "v_source", "quantity", "worst_row", "n_pass",
                                                             "n_rows", "valid"]].to_string(index=False))


if __name__ == "__main__":
    main()
