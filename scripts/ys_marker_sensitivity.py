"""Graphical-reading sensitivity of the Yamada-Shirane [100] dispersion length.

The central Yamada-Shirane dispersion uses the inherited coordinates (data/processed/ys_dispersion_4p5K.csv). An
independent manual reading of the plotted symbols (data/literature/STO/ys1969_marker_readings.csv) gives two further
[100] inputs: the symbol energies at the nominal wave vectors 0.05, 0.10, 0.15 A^-1, and the same energies at the
wave vectors read from the plot axes. For each input the dispersion length D of Jacobsen et al.'s Eq. (2) form is
refitted with the gap and C held fixed (gap = the inherited zone-centre energy, C = the central Jacobsen value), and
the xy sector of scripts/field_sector_xy.py is recomputed at 15-30 K: the central fraction at 9 kV/cm (occupation
relaxation) and the worst cutoff spreads of the change and of the fraction over the nonzero fields, the central and
parallel-like prescriptions and both kernels. The fit error is conditional on the gap and C and excludes graphical
errors. A sensitivity only: the inherited coordinates stay central.
Output: data/processed/ys_marker_sensitivity.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import e, hbar
from scipy.optimize import least_squares

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "src"), str(REPO / "scripts")]
import field_sector_xy as xy  # noqa: E402

READINGS = REPO / "data" / "literature" / "STO" / "ys1969_marker_readings.csv"
INHERITED = REPO / "data" / "processed" / "ys_dispersion_4p5K.csv"
OUT = REPO / "data" / "processed" / "ys_marker_sensitivity.csv"
TEMPERATURES = (15, 20, 25, 30)
DIRECTION = "q_100_e_010"


def fit_length(q, w, gap, c):
    """Least-squares D (A) of w = gap/2 + sqrt((gap/2)^2 + c^2 sin^2(q D)) and its conditional standard error."""
    def resid(u):
        return gap / 2 + np.hypot(gap / 2, c * np.sin(q * u[0])) - w
    sol = least_squares(resid, [2.1])
    dof = len(q) - 1
    return float(sol.x[0]), float(np.sqrt((sol.fun @ sol.fun) / dof / (sol.jac.T @ sol.jac)[0, 0]))


def inputs():
    inh = pd.read_csv(INHERITED)
    inh = inh[inh.condition_direction == DIRECTION].sort_values("q_inv_angstrom")
    gap = float(inh.loc[inh.q_inv_angstrom == 0, "omega_meV"].iloc[0])
    inh = inh[inh.q_inv_angstrom > 0]
    marks = pd.read_csv(READINGS, comment="#")
    marks = marks[(marks.direction == 100) & (marks.q_nominal > 0)]
    return gap, [("inherited", inh.q_inv_angstrom.to_numpy(float), inh.omega_meV.to_numpy(float)),
                 ("symbols_nominal_q", marks.q_nominal.to_numpy(float), marks.energy_read_meV.to_numpy(float)),
                 ("symbols_read_q", marks.q_read.to_numpy(float), marks.energy_read_meV.to_numpy(float))]


def table():
    c = xy.dispersions()["Jacobsen_D_central"][3]
    big_l = xy.pair_L_cm2()[0]
    gap, sets = inputs()
    rows = []
    for label, q, w in sets:
        d, err = fit_length(q, w, gap, c)
        v = c * d * 1e-13 * e / hbar
        for T in TEMPERATURES:
            gamma, d0 = xy.gamma_cm1(T), xy.q.omega_cm1(T)
            spreads, r9 = [], None
            for kernel in ("occupation", "stress"):
                def eta_of(delta, factor, kernel=kernel):
                    return xy.eta(delta, v, gamma, big_l, T, kernel, factor, "sine", d * 1e-10)
                for case in ("landau", "parallel"):
                    for field in xy.FIELDS[1:]:
                        ratio = xy.ratio_sq(field, T, case, xy.q.A11, None, "pure_model")[0]
                        o = xy.observables(eta_of, d0, ratio)
                        spreads.append([o["S_D"], o["S_R"]])
                        if case == "landau" and kernel == "occupation" and field == 9.0:
                            r9 = o["R"]
            worst = np.max(spreads, axis=0) * 100
            rows.append({"source": label, "gap_meV": gap, "C_meV": c, "D_A": d, "conditional_fit_se_A": err, "T_K": T,
                         "R9_central_occupation_pct": 100 * r9, "max_S_change_pct": worst[0],
                         "max_S_fraction_pct": worst[1]})
    return pd.DataFrame(rows)


def main():
    frame = table()
    header = ("# ys_marker_sensitivity.csv - produced by scripts/ys_marker_sensitivity.py\n"
              "# Yamada-Shirane [100] dispersion length refitted with the gap and C fixed, for the inherited coordinates\n"
              "# and two independent graphical readings of the plotted symbols (nominal and read wave vectors); xy sector\n"
              "# fraction at 9 kV/cm (central case, occupation) and worst cutoff spreads (nonzero fields, central and\n"
              "# parallel-like, both kernels). Fit errors are conditional and exclude graphical errors. Sensitivity only.\n")
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write(header)
        frame.to_csv(handle, index=False, float_format="%.10g")
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
