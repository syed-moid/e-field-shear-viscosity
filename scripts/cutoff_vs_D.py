"""Cutoff test of the low-temperature xy sector against the dispersion length D (sensitivity of the classification).

The sector model of scripts/field_sector_xy.py is recomputed with the Jacobsen et al. (2024) dispersion length D at its
fitted value and at -1 and +1 conditional standard error (C held at the TASP zero-field value, so the slope scale
v = C D/hbar follows D), and with the Yamada-Shirane D for comparison. For each (T, D) the group of the production test
(occupation and stress kernels, three perpendicular cases, all nonzero fields) gives the worst spreads S[D] (change),
S[R] (fraction) and S[B] (zero-field baseline, a diagnostic), the row that sets each worst value, the largest S[D] of
the central case alone and the central fraction at 9 kV/cm (occupation and stress). At 30 K the dispersion length at
which the worst S[D] crosses the 5 % threshold is located by root finding (D_cross_A). A failing value is a statement
about the integration domain, not about the dispersion fit.

Output: data/processed/cutoff_vs_D.csv
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

import field_sector_xy as xy  # noqa: E402

from efshear import landau_qpe as q  # noqa: E402

OUT = REPO / "data" / "processed" / "cutoff_vs_D.csv"
FITS = REPO / "data" / "processed" / "zero_field_dispersion_fits.csv"
TEMPERATURES = (15.0, 20.0, 25.0, 30.0)


def jacobsen_fit():
    fits = pd.read_csv(FITS, comment="#")
    r = fits[fits.source.str.startswith("Jacobsen") & (fits.fit == "C_fixed")].iloc[0]
    return float(r.C_meV), float(r.D_A), float(r.D_err_A)


def group(T, D_A, C_meV):
    """Rows of the production group at (T, D) with C fixed: list of dicts with S_B, S_D, S_R and labels."""
    L, _ = xy.pair_L_cm2()
    v0, _, _, _, d0_m = xy.dispersions()["Jacobsen_D_central"]
    v = v0 * D_A / (d0_m * 1e10)  # C fixed: the slope scale v = C D/hbar is proportional to D
    gamma, d0 = xy.gamma_cm1(T), q.omega_cm1(T)
    rows = []
    for kernel in xy.KERNELS:
        eta_of = lambda d, f, k=kernel: xy.eta(d, v, gamma, L, T, k, f, "sine", D_A * 1e-10)  # noqa: E731
        for case in xy.CASES:
            for field in xy.FIELDS[1:]:
                r2, _ = xy.ratio_sq(field, T, case, q.A11, {})
                o = xy.observables(eta_of, d0, r2)
                rows.append({"kernel": kernel, "case": case, "field_kV_cm": field, **o})
    return pd.DataFrame(rows)


def summarise(T, label, D_A, C_meV):
    g = group(T, D_A, C_meV)
    out = {"T_K": T, "D_label": label, "D_A": D_A, "C_meV": C_meV}
    for X in ("D", "R", "B"):
        s = g[f"S_{X}"]
        i = s.idxmax()
        out[f"worst_S_{X}"] = float(s.max())
        out[f"worst_row_{X}"] = f"{g.kernel[i]}, {g.case[i]}, {g.field_kV_cm[i]} kV/cm"
        out[f"n_pass_{X}"] = int(xy.passes(s).sum())
        out[f"n_rows_{X}"] = int(s.notna().sum()) if X != "B" else len(s)
    out["worst_S_D_central_case"] = float(g[g.case == "landau"].S_D.max())
    for kernel in xy.KERNELS:
        out[f"R_central_9kV_{kernel}"] = float(g[(g.case == "landau") & (g.field_kV_cm == 9.0) & (g.kernel == kernel)].R
                                               .iloc[0])
    out["valid_D"] = bool(out["worst_S_D"] <= xy.VALID_SPREAD)
    out["valid_R"] = bool(out["worst_S_R"] <= xy.VALID_SPREAD)
    return out


def main():
    C, D, D_err = jacobsen_fit()
    D_ys = xy.dispersions()["Yamada_Shirane_D"][4] * 1e10
    rows = []
    for T in TEMPERATURES:
        for label, d in (("Jacobsen D - 1 sigma", D - D_err), ("Jacobsen D (nominal)", D),
                         ("Jacobsen D + 1 sigma", D + D_err), ("Yamada-Shirane D", D_ys)):
            rows.append(summarise(T, label, d, C))
    frame = pd.DataFrame(rows)
    cross = brentq(lambda d: group(30.0, d, C).S_D.max() - xy.VALID_SPREAD, D - D_err, D + D_err, xtol=1e-7)
    frame["D_cross_A"] = np.where(frame.T_K == 30.0, cross, np.nan)
    doc = [b.replace("\n", " ") for b in __doc__.split("\n\n")]
    head = ["cutoff_vs_D - produced by scripts/cutoff_vs_D.py", *doc[:2],
            f"Jacobsen fit: C = {C:.6g} meV (fixed), D = {D:.6g} +- {D_err:.6g} A (conditional standard error); 30 K "
            f"worst S[D] crosses 5 % at D = {cross:.6g} A.",
            "Units: A, meV; S columns and R are fractions; counts per group of 36 rows (12 null-test rows of S_D and "
            "S_R are zero by identity and not counted)."]
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write("".join("# " + line + "\n" for line in head))
        frame.to_csv(handle, index=False, float_format="%.8g")
    with pd.option_context("display.width", 250, "display.max_colwidth", 40):
        print(frame[["T_K", "D_label", "D_A", "worst_S_D", "worst_row_D", "worst_S_R", "worst_row_R", "worst_S_B",
                     "worst_S_D_central_case", "R_central_9kV_occupation", "R_central_9kV_stress"]].round(5)
              .to_string(index=False))
    print("30 K crossing D (A):", cross)


if __name__ == "__main__":
    main()
