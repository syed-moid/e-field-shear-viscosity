"""Coupling and width changes that would cancel the field-induced frequency effect on eta_xy.

The field changes eta through the frequency (hardening), the coupling L and the linewidth Gamma, with no fixed sign
for the total. The frequency effect alone at fixed L and Gamma is R_fixed = eta(E)/eta(0) - 1. This script gives the
size of the competing changes that would cancel it exactly, one at a time:

- coupling multiplier ell: eta is quadratic in L, so ell^2 (1 + R_fixed) = 1, ell = (1 + R_fixed)^(-1/2);
- width ratio g = Gamma(E)/Gamma(0) for the occupation kernel tau = 1/(2 Gamma): eta scales as 1/Gamma, so g = 1 + R_fixed;
- width ratio g for the stress-correlator kernel tau = 1/(2 Gamma) + 2 Gamma/omega^2: recomputed (no simple scaling),
  the root of eta(E, g Gamma) = eta(0, Gamma). That kernel has its minimum at Gamma = omega/2, so eta(g) is not
  monotonic and a second, broadening root can exist (width_ratio_broad, deep in the overdamped range); width_ratio is
  the root nearest g = 1 on the side that restores eta (narrowing when R_fixed < 0);
- cancellation curve: ell(g) = [eta(0, Gamma)/eta(E, g Gamma)]^(1/2), the combinations of coupling and width change
  that leave eta unchanged (cancellation_curve.csv).
These are thresholds, not predictions: no field dependence of L or Gamma is computed here.

Low temperature (15-30 K): the near-Gamma xy sector of scripts/field_sector_xy.py (Jacobsen Eq. (2) dispersion, central
and Yamada-Shirane D; common-gap calibration; perpendicular cases landau and parallel; the zero case has no change), the
width scaled on the soft pair. Each quantity is evaluated at the three cutoffs; valid_R is the cutoff test of R_fixed
from field_sector_xy.csv, and S_ell, S_width_ratio are the spreads of the thresholds themselves; a threshold is reported
only if R_fixed and the threshold itself pass the 5 % test (valid_ell, valid_width_ratio). Failing rows are kept with
the values blanked.
300 K: the imposed-shift sensitivity calculations of scripts/field_bound_mesh.py on paper 1's finite-mesh mode table
(S. Moid, Eur. Phys. J. B 99, 187 (2026)), cases (a) soft manifold and (b) every mode, the width scaled on the same
rows.

Outputs: data/processed/cancellation.csv, data/processed/cancellation_curve.csv
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

import field_bound_mesh as fb  # noqa: E402
import field_sector_xy as xy  # noqa: E402
from efshear import landau_qpe as q  # noqa: E402
from efshear.paper1_modes import read_mode_table  # noqa: E402

OUT = REPO / "data" / "processed" / "cancellation.csv"
OUT_CURVE = REPO / "data" / "processed" / "cancellation_curve.csv"
LOW_T = (15.0, 20.0, 25.0, 30.0)
LOW_FIELDS = (3.4, 4.5, 6.8, 9.0)
LOW_CASES = ("landau", "parallel")
KERNELS = ("occupation", "stress")
HIGH_FIELDS = (3.4, 6.8, 9.0, 25.0, 50.0)
CURVE_G = np.round(np.arange(0.30, 1.501, 0.05), 2)


def width_roots(f_of_g, target, lo=1e-4, hi=1e4):
    """(root nearest g = 1 on the restoring side, broadening root or NaN) of f_of_g(g) = target."""
    h = lambda g: f_of_g(g) - target  # noqa: E731
    h1 = h(1.0)
    if h1 == 0:
        return 1.0, np.nan
    if h1 < 0:  # eta lowered by the shift: narrowing raises it; broadening may raise it again (stress kernel)
        near = brentq(h, lo, 1.0, xtol=1e-14, rtol=1e-12)
        broad = brentq(h, 1.0, hi, xtol=1e-14, rtol=1e-12) if h(hi) > 0 else np.nan
        return near, broad
    near = brentq(h, 1.0, hi, xtol=1e-14, rtol=1e-12) if h(hi) < 0 else np.nan
    return near, np.nan


def low_rows():
    L, _ = xy.pair_L_cm2()
    xyt = pd.read_csv(REPO / "data" / "processed" / "field_sector_xy.csv", comment="#")
    rows, curve = [], []
    for T in LOW_T:
        gamma = xy.gamma_cm1(T)
        d0 = q.omega_cm1(T)
        for vname, (v, _, _, _, dd) in xy.dispersions().items():
            for case in LOW_CASES:
                for field in LOW_FIELDS:
                    r2, _ = xy.ratio_sq(field, T, case, q.A11, None)
                    dE = d0 * np.sqrt(r2)
                    for kernel in KERNELS:
                        R, ell, g, gb = [], [], [], []
                        for f in xy.CUTOFF_FACTORS:
                            base = xy.eta(d0, v, gamma, L, T, kernel, f, "sine", dd)
                            fe = (lambda gg, f=f: xy.eta(dE, v, gamma * gg, L, T, kernel, f, "sine", dd))
                            R.append(fe(1.0) / base - 1)
                            ell.append((1 + R[-1]) ** -0.5)
                            near, broad = width_roots(fe, base)
                            g.append(near)
                            gb.append(broad)
                        sel = xyt[(xyt.T_K == T) & (xyt.v_source == vname) & (xyt.case == case)
                                  & np.isclose(xyt.field_kV_cm, field) & (xyt.kernel == kernel)]
                        valid = bool(sel.valid_R.iloc[0])
                        row = {"regime": "low_T_sector", "T_K": T, "v_source": vname, "case": case,
                               "field_kV_cm": field, "kernel": kernel, "R_fixed": R[0], "valid_R": valid,
                               "ell": ell[0], "width_ratio": g[0], "width_ratio_broad": gb[0], "S_R": xy.spread(R),
                               "S_ell": xy.spread(ell), "S_width_ratio": xy.spread(g)}
                        if kernel == "occupation":
                            row["width_ratio_check"] = 1 + R[0]
                        row["valid_ell"] = valid and bool(xy.passes(row["S_ell"]))
                        row["valid_width_ratio"] = valid and bool(xy.passes(row["S_width_ratio"]))
                        if not valid:
                            row["R_fixed"] = np.nan
                        if not row["valid_ell"]:
                            row["ell"] = np.nan
                        if not row["valid_width_ratio"]:
                            for c in ("width_ratio", "width_ratio_broad", "width_ratio_check"):
                                row[c] = np.nan
                        rows.append(row)
                        if valid and T == 15.0 and vname == "Jacobsen_D_central" and case == "landau":
                            base = xy.eta(d0, v, gamma, L, T, kernel, 1.0, "sine", dd)
                            for gg in CURVE_G:
                                e = xy.eta(dE, v, gamma * gg, L, T, kernel, 1.0, "sine", dd)
                                curve.append({"regime": "low_T_sector", "T_K": T, "v_source": vname, "case": case,
                                              "field_kV_cm": field, "kernel": kernel, "width_ratio": gg,
                                              "ell": np.sqrt(base / e)})
    return rows, curve


def high_rows():
    frame = read_mode_table().frame
    soft = frame.sector.isin(fb.SOFT).to_numpy()
    every = np.ones(len(frame), bool)
    rows, curve = [], []
    for kernel in KERNELS:
        base = fb.eta(frame, 0.0, every, kernel)
        for field in HIGH_FIELDS:
            s = q.shifts(field, fb.T_K).parallel_sq - 1.0
            for label, mask in (("a_soft", soft), ("b_all", every)):
                fe = (lambda gg, mask=mask: fb.eta(frame, s, mask, kernel, width_factor=gg))
                R = fe(1.0) / base - 1
                near, broad = width_roots(fe, base)
                row = {"regime": "300K_imposed_shift", "T_K": fb.T_K, "v_source": "finite_mesh", "case": label,
                       "field_kV_cm": field, "extrapolated_field": field > fb.MEASURED_MAX_KV_CM, "kernel": kernel,
                       "R_fixed": R, "ell": (1 + R) ** -0.5, "width_ratio": near, "width_ratio_broad": broad,
                       "ell_minus_1_percent": 100 * ((1 + R) ** -0.5 - 1)}
                if kernel == "occupation" and label == "b_all":
                    row["width_ratio_check"] = 1 + R
                rows.append(row)
                if field == 9.0 and label == "b_all":
                    for gg in CURVE_G:
                        curve.append({"regime": "300K_imposed_shift", "T_K": fb.T_K, "v_source": "finite_mesh",
                                      "case": label, "field_kV_cm": field, "kernel": kernel, "width_ratio": gg,
                                      "ell": np.sqrt(base / fe(gg))})
    return rows, curve


def write(path, frame, extra):
    doc = __doc__.split("\n\n")
    lines = [f"{path.name} - produced by scripts/cancellation.py", *[b.replace("\n", " ") for b in doc[:-1]], extra,
             f"Central a11 = {q.A11:.6g} J m^5 C^-4 (common-gap fit). Units: kV/cm, K; ratios dimensionless."]
    with path.open("w", encoding="utf-8") as handle:
        handle.write("".join("# " + line + "\n" for line in lines))
        frame.to_csv(handle, index=False, float_format="%.7g")


def main():
    lo, lo_curve = low_rows()
    hi, hi_curve = high_rows()
    table = pd.DataFrame(lo + hi)
    write(OUT, table, "One row per (regime, T, dispersion source, case, field, kernel).")
    write(OUT_CURVE, pd.DataFrame(lo_curve + hi_curve),
          "Cancellation curves: 15 K landau case (central dispersion) at every field, and 300 K case (b) at 9 kV/cm.")
    cols = ["regime", "T_K", "v_source", "case", "field_kV_cm", "kernel", "R_fixed", "ell", "width_ratio",
            "width_ratio_broad", "S_width_ratio"]
    with pd.option_context("display.width", 220):
        print(table[(table.v_source != "Yamada_Shirane_D") & table.field_kV_cm.isin([3.4, 9.0])][cols]
              .round(6).to_string(index=False))


if __name__ == "__main__":
    main()
