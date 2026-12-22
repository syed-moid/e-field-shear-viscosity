"""Field-induced change of the near-Gamma xz soft sector (pair term) and the field-induced shear anisotropy.

Classical pair term, near-Gamma sector, constant k and Gamma; the quantum extension of the pair term is not
available; the direct polar (piezoelectric) contribution is excluded and estimated separately
(scripts/estimate_polar_xz.py).

Model: under a [001] field the xz derivative couples the field-parallel singlet (gap Delta_par) to one member of the
perpendicular pair (gap Delta_perp) through an off-diagonal k44; it has no first-order diagonal shift. The xz sector
is the classical pair term of src/efshear/sector.py (``sector_eta_pair``, theory Eq. (8)), one pair per q, both
branches with the isotropic dispersion omega^2 = Delta^2 + v^2 q^2 and the same Gamma. At E = 0 the two gaps are equal
and the pair term equals the classical stress-kernel xy sector of the perpendicular pair for |k44| = |k66| (tested).
Inputs as in scripts/field_sector_xy.py: |k44| = |k66| = rms of the two large Gamma-triplet eigenvalues of S. Moid,
Eur. Phys. J. B 99, 187 (2026) (cubic symmetry at E = 0), held fixed; Delta(0, T) = Omega(T) of the calibrated
quantum-paraelectric model; Gamma(T) = Vogt (1995) HWHM in that paper's reading, interpolated, not extrapolated;
both velocities. Delta_par(E) from the parallel ratio (measured TASP at 3.4 and 6.8, measured EIGER with its own zero
at 4.5 and 9 kV/cm, model at 1 and 2 kV/cm, carried to T by the model); Delta_perp(E) in the three perpendicular
cases (landau, zero, parallel).

Columns: delta_eta_xz_rel = [eta_xz(E) - eta_xz(0)] / eta_sector(0); delta_eta_xy_cl_rel the same for the xy sector
with classical weights and the stress kernel; anisotropy_rel = [eta_xz(E) - eta_xy(E)] / eta_sector(0) =
delta_eta_xz_rel - delta_eta_xy_cl_rel (both classical; equal at E = 0), with eta_sector(0) the common classical
zero-field value. q_ratio = Delta eta_xy(quantum weights) / Delta eta_xy(classical weights), stress kernel, at the same
point; classical_flag = q_ratio outside [0.8, 1.25]. xz is a classical model result and is not rescaled by q_ratio.
Validity: q_c = 1, 1.5, 2 x (1/11)(2 pi/a); a (T, v) point is valid if the largest relative cutoff spread of
Delta eta_xz, Delta eta_xy (classical) and Delta eta_xy (quantum) over all fields and cases is at most 5 %; invalid
points keep their inputs and have empty xz and anisotropy results. q_ratio and delta_eta_xy_cl_rel depend on xy only
and carry their own validity (q_ratio_valid: the same rule applied to the two xy spreads). Uncertainty rows (separate, never combined): a11 at the -1/+1 sigma
ends of the TASP zero-field gap, a11(EIGER), and the TASP-calibrated model ratio at 4.5 and 9 kV/cm
(parallel_model).

Output: data/processed/field_sector_xz.csv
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
Q_RATIO_BAND = (0.8, 1.25)


def eta_xz(d_par, d_perp, v, gamma, k, T, factor):
    a = Branch(d_par * CM1_TO_RAD_S, v, gamma * CM1_TO_RAD_S, 1, "parallel singlet")
    b = Branch(d_perp * CM1_TO_RAD_S, v, gamma * CM1_TO_RAD_S, 1, "perpendicular member")
    return sector_eta_pair(a, b, k * CM1_TO_RAD_S**2, T, q_cut=factor * xy.Q_REF).eta


def eta_xy(d_perp, v, gamma, k, T, factor, classical):
    branch = Branch(d_perp * CM1_TO_RAD_S, v, gamma * CM1_TO_RAD_S, 2, "perpendicular pair")
    return sector_eta([branch], k * CM1_TO_RAD_S**2, T, "stress", q_cut=factor * xy.Q_REF, classical=classical).eta


def _spread(d):
    d = np.asarray(d)
    return float((d.max() - d.min()) / abs(d[0])) if d[0] != 0 else np.nan


def point(d0, r2_par, r2_perp, v, gamma, k, T):
    """Changes at the reference cutoff and their spreads over the cutoff factors."""
    out = {"xz": [], "xy_cl": [], "xy_q": []}
    base = {}
    for f in xy.CUTOFF_FACTORS:
        e0_cl = eta_xy(d0, v, gamma, k, T, f, True)
        e0_q = eta_xy(d0, v, gamma, k, T, f, False)
        base.setdefault("cl", e0_cl)
        base.setdefault("q", e0_q)
        dpar, dperp = d0 * np.sqrt(r2_par), d0 * np.sqrt(r2_perp)
        out["xz"].append(eta_xz(dpar, dperp, v, gamma, k, T, f) - eta_xz(d0, d0, v, gamma, k, T, f)
                         if (r2_par != 1 or r2_perp != 1) else 0.0)
        out["xy_cl"].append(eta_xy(dperp, v, gamma, k, T, f, True) - e0_cl if r2_perp != 1 else 0.0)
        out["xy_q"].append(eta_xy(dperp, v, gamma, k, T, f, False) - e0_q if r2_perp != 1 else 0.0)
    return base, {key: (val[0], _spread(val)) for key, val in out.items()}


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
                    base, ch = point(d0, r2_par, r2_perp, v, gamma, k, T)
                    e0 = base["cl"]
                    row = {"T_K": T, "field_kV_cm": field, "case": case, "v_source": vname, "v_m_s": v,
                           "C_D_meV_A": cd, "Gamma_hwhm_cm1": gamma, "k_cm2": k, "delta0_cm1": d0,
                           "delta_par_cm1": d0 * np.sqrt(r2_par), "delta_perp_cm1": d0 * np.sqrt(r2_perp),
                           "par_ratio_source": par_src, "perp_ratio_source": perp_src,
                           "eta_sector0_classical_Pas": e0, "eta_sector0_quantum_Pas": base["q"],
                           "delta_eta_xz_Pas": ch["xz"][0], "delta_eta_xz_rel": ch["xz"][0] / e0,
                           "delta_eta_xy_cl_rel": ch["xy_cl"][0] / e0,
                           "anisotropy_rel": (ch["xz"][0] - ch["xy_cl"][0]) / e0,
                           "q_ratio": ch["xy_q"][0] / ch["xy_cl"][0] if ch["xy_cl"][0] else np.nan,
                           "spread_xz": ch["xz"][1], "spread_xy_cl": ch["xy_cl"][1], "spread_xy_q": ch["xy_q"][1]}
                    for name, (a11, eiger) in var.items():
                        r2p, _ = xy.ratio_sq(field, T, "parallel", a11, measured, eiger)
                        r2q, _ = xy.ratio_sq(field, T, case, a11, measured, eiger)
                        _, cv = point(d0, r2p, r2q, v, gamma, k, T)
                        own = np.nanmax([cv["xz"][1], cv["xy_cl"][1], 0.0])
                        ok = own <= xy.VALID_SPREAD
                        row[f"delta_eta_xz_rel_{name}"] = cv["xz"][0] / e0 if ok else np.nan
                        row[f"anisotropy_rel_{name}"] = (cv["xz"][0] - cv["xy_cl"][0]) / e0 if ok else np.nan
                        row[f"cutoff_spread_{name}"] = own
                    rows.append(row)
    frame = pd.DataFrame(rows)
    frame["row_spread"] = frame[["spread_xz", "spread_xy_cl", "spread_xy_q"]].max(axis=1, skipna=True).fillna(0.0)
    frame["point_spread"] = frame.groupby(["T_K", "v_source"]).row_spread.transform("max")
    frame["valid"] = frame.point_spread <= xy.VALID_SPREAD
    xy_spread = frame[["spread_xy_cl", "spread_xy_q"]].max(axis=1, skipna=True).fillna(0.0)
    frame["xy_point_spread"] = xy_spread.groupby([frame.T_K, frame.v_source]).transform("max")
    frame["q_ratio_valid"] = frame.xy_point_spread <= xy.VALID_SPREAD
    frame.loc[~frame.q_ratio_valid, ["q_ratio", "delta_eta_xy_cl_rel"]] = np.nan
    frame["classical_flag"] = ~frame.q_ratio.between(*Q_RATIO_BAND) & frame.q_ratio.notna()
    blank = [c for c in frame.columns if c.startswith(("delta_eta_xz", "anisotropy_rel"))]
    frame.loc[~frame.valid, blank] = np.nan
    return frame


def main():
    frame = table()
    skipped = [T for T in xy.TEMPERATURES if xy.gamma_cm1(T) is None]
    head = ["field_sector_xz - produced by scripts/field_sector_xz.py", *__doc__.split("\n\n")[:5],
            f"Skipped temperatures (outside the Vogt damping range, no extrapolation): {skipped or 'none'}.",
            "Units: SI (Pa s, m/s), cm^-1 for frequencies and k, kV/cm."]
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write("".join("# " + line + "\n" for block in head for line in block.split("\n")))
        frame.to_csv(handle, index=False, float_format="%.6g")
    print(frame.groupby(["T_K", "v_source"]).agg(point_spread=("point_spread", "first"),
                                                  valid=("valid", "first")).to_string())
    print(frame.groupby(["T_K", "v_source"]).agg(xy_point_spread=("xy_point_spread", "first"),
                                                  q_ratio_valid=("q_ratio_valid", "first")).to_string())
    sel = frame[frame.q_ratio_valid & frame.field_kV_cm.isin([3.4, 6.8, 9.0]) & (frame.case != "zero")]
    with pd.option_context("display.width", 250, "display.max_rows", 500):
        print(sel[["T_K", "v_source", "field_kV_cm", "case", "delta_eta_xz_rel", "delta_eta_xy_cl_rel",
                   "anisotropy_rel", "q_ratio", "classical_flag"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
