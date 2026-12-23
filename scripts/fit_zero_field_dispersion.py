"""Fit Eq. (2) of Jacobsen et al. (2024) to zero-field soft-TO dispersion data.

1. Inherited graphical dispersion estimates for SrTiO3, compared with Yamada and Shirane (1969), Figs. 2–3.
   Retain the copied source temperatures and record the corrected 4.5 K label separately. Delta fixed
   to the q = 0 value of the same series, C and D free. These points (|q| <= 0.17 1/Angstrom) do not reach the region
   where the sine bends, so C and D are degenerate (only C*D is constrained). The script therefore also writes the
   linear-limit fit (D fixed at D_LINEAR, C free; C*D is the small-q slope) and a profile of the misfit at fixed D
   values (C free at each). These are diagnostics of what the data constrain; no value is chosen from them.
2. The same with C fixed to each zero-field value of Jacobsen Fig. 5(b), if that file has data rows.
3. Jacobsen Fig. 4 zero-field points, if that file has data rows (Delta fixed to the matching Fig. 5(a) zero-field
   value when present, else free).

The Yamada-Shirane points carry no recorded uncertainty, so errors come from the residual scatter (unweighted fit).
D is in angstrom under the unit assumption of efshear.dispersion. The Yamada-Shirane D is measured on a different
sample at 4.5 K, compared with 2 K for Jacobsen et al.

Output: data/processed/zero_field_dispersion_fits.csv
"""

from pathlib import Path

import numpy as np
import pandas as pd

from efshear.dispersion import fit_dispersion, q_rlu_to_inv_angstrom

REPO = Path(__file__).resolve().parents[1]
YS = REPO / "data" / "literature" / "STO" / "yamada_shirane_1969" / "omega_T.csv"
JAC = REPO / "data" / "literature" / "STO" / "jacobsen_2024"
OUT = REPO / "data" / "processed" / "zero_field_dispersion_fits.csv"
#: D (Angstrom) small enough that sin(D |q|) = D |q| to better than 1e-8 on the data: the linear (C*D only) limit.
D_LINEAR = 1e-4
#: Fixed D values (Angstrom) for the misfit profile.
D_PROFILE = (1.0, 2.0, 3.0, 4.0, 6.0)

HEADER = (
    "# Fits of Eq. (2) of Jacobsen et al., Phys. Rev. B 110, 054302 (2024), to zero-field soft-TO dispersion points.\n"
    "# hbar omega = Delta/2 + sqrt((Delta/2)^2 + C^2 sin^2(D |q|)); |q| in 1/Angstrom, D in Angstrom (unit assumption,\n"
    "# not stated in the paper); energies in meV; C_D_meV_A = C*D = small-q slope hbar v for Delta -> 0.\n"
    "# Yamada-Shirane rows: Y. Yamada and G. Shirane, J. Phys. Soc. Jpn. 26, 396 (1969), 4.5 K (listed as 4 in the\n"
    "# copied table). Inherited curve readings, not exact coordinates of published symbols. Different sample from\n"
    "# Jacobsen et al. (2 K). Unweighted fits; errors from residual scatter with dof degrees of freedom.\n"
    "# Produced by scripts/fit_zero_field_dispersion.py.\n"
)


def _data_rows(path):
    frame = pd.read_csv(path, comment="#")
    return frame.dropna(how="all")


def _row(source, direction, kind, fixed, fit, n):
    v, e = fit.values, fit.errors
    cd = v["C"] * v["D"]
    if set(fit.free) >= {"C", "D"}:
        i, j = fit.free.index("C"), fit.free.index("D")
        var_cd = (v["D"] * e["C"]) ** 2 + (v["C"] * e["D"]) ** 2 + 2 * v["C"] * v["D"] * fit.covariance[i, j]
        corr = fit.corr("C", "D")
    else:
        var_cd = (v["D"] * e["C"]) ** 2 + (v["C"] * e["D"]) ** 2
        corr = np.nan
    return {
        "source": source, "direction": direction, "fit": kind, "fixed": fixed, "n_points": n, "dof": fit.dof,
        "delta_meV": v["delta"], "delta_err_meV": e["delta"], "C_meV": v["C"], "C_err_meV": e["C"],
        "D_A": v["D"], "D_err_A": e["D"], "C_D_meV_A": cd, "C_D_err_meV_A": float(np.sqrt(var_cd)),
        "corr_C_D": corr, "rms_residual_meV": float(np.sqrt(fit.rss / n)),
    }


def _zero(frame):
    """Zero-field rows: by the nominal field where the file has it (the plotted zero is not exactly 0)."""
    column = "field_nominal_kV_cm" if "field_nominal_kV_cm" in frame else "field_kV_cm"
    return np.isclose(frame[column].astype(float), 0.0)


def dispersion_inputs():
    """Preserve the checksummed import and normalise only the eight SrTiO3 dispersion rows."""
    source = pd.read_csv(YS)
    directions = ["q_100_e_010", "q_110_e_1-10"]
    ys = source.loc[(source.material == "SrTiO3") & source.condition_direction.isin(directions)].copy()
    counts = ys.groupby("condition_direction").size().to_dict()
    if counts != dict.fromkeys(directions, 4) or not ys.T_K.isin([4.0, 4.5]).all():
        raise ValueError("Check the dispersion series and temperatures against Yamada & Shirane, p. 398")
    if ys.duplicated(["condition_direction", "q_inv_angstrom"]).any():
        raise ValueError("Duplicate dispersion coordinates")
    ys.insert(3, "T_K_source", ys.T_K)
    ys["T_K"] = 4.5
    ys["temperature_source"] = "Yamada and Shirane (1969), p. 398, Figs. 2 and 3"
    ys["energy_source"] = "Inherited graphical estimate, not a verified symbol coordinate"
    # A zero placeholder in the imported table indicates no recorded dispersion uncertainty.
    ys["omega_uncertainty_meV"] = ys.omega_uncertainty_meV.replace(0.0, np.nan)
    return ys


def main():
    ys = dispersion_inputs()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    ys.to_csv(OUT.with_name("ys_dispersion_4p5K.csv"), index=False)
    rows = []
    jac_c = _data_rows(JAC / "fig5b_C_vs_field.csv")
    jac_c0 = jac_c[_zero(jac_c)] if len(jac_c) else jac_c
    for direction in ("q_100_e_010", "q_110_e_1-10"):
        series = ys[ys["condition_direction"] == direction].sort_values("q_inv_angstrom")
        delta = float(series.loc[series["q_inv_angstrom"] == 0, "omega_meV"].iloc[0])
        points = series.loc[series["q_inv_angstrom"] > 0, ["q_inv_angstrom", "omega_meV"]].to_numpy(float)
        source = "Yamada-Shirane 1969, 4.5 K"
        fit = fit_dispersion(points, fix={"delta": delta})
        rows.append(_row(source, direction, "free", "delta", fit, len(points)))
        fit = fit_dispersion(points, fix={"delta": delta, "D": D_LINEAR}, p0={"C": 50.0 / D_LINEAR})
        rows.append(_row(source, direction, "linear_limit", f"delta; D = {D_LINEAR:g}", fit, len(points)))
        for d_fixed in D_PROFILE:
            fit = fit_dispersion(points, fix={"delta": delta, "D": d_fixed}, p0={"C": 50.0 / d_fixed})
            rows.append(_row(source, direction, "profile_D", f"delta; D = {d_fixed:g}", fit, len(points)))
        for _, c0 in jac_c0.iterrows():
            fit = fit_dispersion(points, fix={"delta": delta, "C": float(c0["C_meV"])})
            rows.append(_row(source, direction, "C_fixed", f"delta; C = Jacobsen Fig. 5(b) 0 kV/cm "
                             f"{c0['instrument']}", fit, len(points)))
    if not len(jac_c0):
        print("Jacobsen Fig. 5(b) is still a template: fit with C fixed skipped")

    disp = _data_rows(JAC / "fig4_dispersion.csv")
    if len(disp):
        gaps = _data_rows(JAC / "fig5a_gap_vs_field.csv")
        zero = disp[disp["field_kV_cm"] == 0]
        for direction, group in zero.groupby("direction"):
            q = q_rlu_to_inv_angstrom(group["q_rlu"].to_numpy(float), direction)
            points = np.column_stack([q, group["energy_meV"].to_numpy(float)])
            instrument = "TASP" if direction == "H0_2" else "EIGER"
            match = gaps[_zero(gaps) & gaps["instrument"].astype(str).str.startswith(instrument)] \
                if len(gaps) else gaps
            fix = {"delta": float(match["delta_meV"].iloc[0])} if len(match) == 1 else None
            source = "Jacobsen 2024 Fig. 4 points, 2 K"
            fit = fit_dispersion(points, fix=fix)
            rows.append(_row(source, direction, "free", "delta" if fix else "none", fit, len(points)))
            same = jac_c0[jac_c0["instrument"].astype(str).str.startswith(instrument)] if len(jac_c0) else jac_c0
            if fix and len(same) == 1:
                fit = fit_dispersion(points, fix={**fix, "C": float(same["C_meV"].iloc[0])})
                rows.append(_row(source, direction, "C_fixed", f"delta; C = Fig. 5(b) 0 kV/cm {instrument}", fit,
                                 len(points)))
    else:
        print("Jacobsen Fig. 4 is still a template: Jacobsen zero-field fit skipped")

    table = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write(HEADER)
        table.to_csv(handle, index=False, float_format="%.6g")
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(table.to_string(index=False))


if __name__ == "__main__":
    main()
