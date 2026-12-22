"""Field-induced change of the near-Gamma xy soft sector at low temperature, where the sector model is valid.

xy channel, near-Gamma perpendicular soft pair only, constant L and Gamma, isotropic dispersion; field-induced
change; a model result with stated inputs, not a material prediction for the full crystal.

Model: src/efshear/sector.py (unchanged), one branch of degeneracy 2 (the perpendicular pair, split by +-k66 with equal
|L| at the analytic zone centre) with gap Delta_perp(E, T):
- Delta_perp(0, T) = Omega(T) of the calibrated quantum-paraelectric model (src/efshear/landau_qpe.py);
- Delta_perp(E, T)^2 / Delta_perp(0, T)^2 in three cases: "landau" 1 + a12 P^2/a1 (central), "zero" 1 (no
  hardening), "parallel" (parallel-like hardening). In the parallel case the limit is defined by measurement where
  one exists: Jacobsen's measured (Delta(E)/Delta(0))^2 at 2 K, TASP at 3.4 and 6.8 kV/cm and EIGER (with EIGER's
  own zero) at 4.5 and 9 kV/cm, carried to T by the calibrated model's T dependence of that ratio; at 1 and 2 kV/cm
  it is the model's 1 + 6 a11 P^2/a1 (column ratio_source). The TASP-calibrated model ratio at 4.5 and 9 kV/cm is
  given as the extra column delta_eta_rel_parallel_model.
Fixed inputs: |L| = rms of the two large Gamma-triplet eigenvalues of S. Moid, Eur. Phys. J. B 99, 187 (2026) at
300 K (mode table); Gamma(T) = Vogt (1995) HWHM in that paper's reading, linearly interpolated, never extrapolated
(temperatures outside 10.42-298.17 K are skipped and listed in the header); v = C D / hbar from Jacobsen's zero-field
Fig. 4 fit (central, D = 2.74 A with C fixed) and from Yamada-Shirane [100] (alternative); both kernels.
a11 rows: central TASP; uncertainty rows with a11 at the -1 and +1 sigma ends of the TASP zero-field gap and with
a11(EIGER) (instrument systematic). Each is reported separately, never combined.

Validity (decision of 22 Dec 2026): Delta eta is evaluated at q_c = 1, 1.5, 2 x the reference cutoff (1/11)(2 pi/a).
A (T, v) point is valid if the largest relative spread of the central Delta eta over all fields, cases and kernels
is at most 5 %. Invalid points keep their inputs, but Delta eta is left empty ("not determined by the sector model").
An uncertainty-row value is also left empty if its own spread exceeds 5 %.

Outputs: data/processed/field_sector_xy.csv (10-50 K) and data/processed/field_sector_xy_2K_scenario.csv (2 K, with
Gamma = 0.2 meV HWHM, the value Jacobsen et al. fixed in their fits from earlier neutron work, not a measured 2 K
damping).
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import e as E_CHARGE
from scipy.constants import hbar as HBAR

from efshear import landau_qpe as q
from efshear.paper1_modes import A_CELL_M, CM1_TO_RAD_S, MESH_N, read_mode_table
from efshear.sector import KERNELS, Branch, sector_eta

REPO = Path(__file__).resolve().parents[1]
VOGT = REPO / "data" / "paper1" / "softmode_inputs_SrTiO3.csv"
FITS = REPO / "data" / "processed" / "zero_field_dispersion_fits.csv"
OUT = REPO / "data" / "processed" / "field_sector_xy.csv"
OUT_2K = REPO / "data" / "processed" / "field_sector_xy_2K_scenario.csv"

TEMPERATURES = (10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0)
FIELDS = (0.0, 1.0, 2.0, 3.4, 4.5, 6.8, 9.0)
CASES = q.PERPENDICULAR_CASES
Q_REF = 2 * np.pi / A_CELL_M / MESH_N
CUTOFF_FACTORS = (1.0, 1.5, 2.0)
VALID_SPREAD = 0.05
GAMMA_2K_MEV = 0.2
T_JAC = 2.0


def pair_L_cm2():
    """rms of the two large-|L| eigenvalues of the Gamma triplet (the perpendicular pair for xy)."""
    frame = read_mode_table().frame
    fold = lambda x: x - np.round(x)  # noqa: E731
    n2 = np.round(sum((fold(frame[c]) * MESH_N) ** 2 for c in ("qa", "qb", "qc"))).astype(int)
    lam = np.sort(np.abs(frame[(n2 == 0) & (frame.sector == "gamma_sector")].Lambda_C_cm2.to_numpy()))
    assert len(lam) == 3 and lam[0] < 0.02 * lam[1], lam
    return float(np.sqrt(np.mean(lam[1:] ** 2))), float(lam[0])


def velocities():
    """{source: (v in m/s, C D in meV A, its error)}: central Jacobsen, alternative Yamada-Shirane [100]."""
    fits = pd.read_csv(FITS, comment="#")
    jac = fits[fits.source.str.startswith("Jacobsen") & (fits.fit == "C_fixed")].iloc[0]
    ys = fits[fits.source.str.startswith("Yamada") & (fits.direction == "q_100_e_010") & (fits.fit == "linear_limit")]
    ys = ys.iloc[0]
    to_v = 1e-3 * E_CHARGE * 1e-10 / HBAR
    return {"Jacobsen_D_central": (jac.C_D_meV_A * to_v, jac.C_D_meV_A, jac.C_D_err_meV_A),
            "Yamada_Shirane_100": (ys.C_D_meV_A * to_v, ys.C_D_meV_A, ys.C_D_err_meV_A)}


def gamma_cm1(T):
    """Vogt HWHM interpolated; None outside the digitised range (no extrapolation)."""
    v = pd.read_csv(VOGT, comment="#")
    g = v[v.quantity == "Gamma_HWHM_cm1"].sort_values("T_K")
    if not g.T_K.min() <= T <= g.T_K.max():
        return None
    return float(np.interp(T, g.T_K, g.value_cm1))


def measured_parallel_sq():
    """Jacobsen's (Delta(E)/Delta(0))^2 at 2 K, each instrument with its own zero, keyed by nominal field:
    {field: (plotted field, ratio, instrument)}."""
    out = {}
    for instrument in q.INSTRUMENTS:
        zero, rows = q.instrument_gaps(instrument)
        for _, r in rows.iterrows():
            out[float(r.field_nominal_kV_cm)] = (float(r.field_kV_cm), (r.delta_meV / zero.delta_meV) ** 2, instrument)
    return out


def ratio_sq(field, T, case, a11, measured, eiger_measured=True):
    """Delta(E)^2/Delta(0)^2 for the case and its source. ``eiger_measured=False`` uses the model ratio at the EIGER
    fields (extra column). Even in the field."""
    f = abs(field)
    if f == 0 or case == "zero":
        return 1.0, "none" if f == 0 else "zero case"
    s = q.shifts(f, T, a11=a11)
    if case == "landau":
        return s.perpendicular_sq, "model"
    m = measured.get(f)
    if m is not None and (m[2] == "TASP" or eiger_measured):
        plotted, meas, instrument = m
        model_T = q.shifts(plotted, T, a11=a11).parallel_sq
        model_2 = q.shifts(plotted, T_JAC, a11=a11).parallel_sq
        return meas * model_T / model_2, f"measured 2 K {instrument} x model T dependence"
    return s.parallel_sq, "model"


def eta(delta_cm1, v, gamma, L, T, kernel, factor):
    branch = Branch(delta_cm1 * CM1_TO_RAD_S, v, gamma * CM1_TO_RAD_S, 2, "perpendicular pair")
    return sector_eta([branch], L * CM1_TO_RAD_S**2, T, kernel, q_cut=factor * Q_REF).eta


def change(delta0, r2, v, gamma, L, T, kernel):
    """(eta(0), Delta eta, Delta eta/eta(0), spread) with the spread over the cutoff factors; Delta eta is exactly 0
    when r2 == 1."""
    base = [eta(delta0, v, gamma, L, T, kernel, f) for f in CUTOFF_FACTORS]
    if r2 == 1.0:
        return base[0], 0.0, 0.0, np.nan
    d = np.array([eta(delta0 * np.sqrt(r2), v, gamma, L, T, kernel, f) - b for f, b in zip(CUTOFF_FACTORS, base)])
    return base[0], float(d[0]), float(d[0] / base[0]), float((d.max() - d.min()) / abs(d[0]))


VARIANTS = {}  # filled in table(): name -> (a11, eiger_measured)


def variants():
    tasp = q.fit_a11("TASP")
    return {"a11_zero_minus": (tasp.a11_zero_minus, True), "a11_zero_plus": (tasp.a11_zero_plus, True),
            "a11_EIGER": (q.A11_EIGER, True), "parallel_model": (q.A11, False)}


def table(temperatures, fields, gamma_of, delta0_of):
    L, _ = pair_L_cm2()
    vs = velocities()
    VARIANTS.update(variants())
    measured = measured_parallel_sq()
    rows = []
    for T in temperatures:
        gamma = gamma_of(T)
        if gamma is None:
            continue
        d0 = delta0_of(T)
        for vname, (v, cd, cd_err) in vs.items():
            for kernel in KERNELS:
                for case in CASES:
                    for field in fields:
                        r2, source = ratio_sq(field, T, case, q.A11, measured)
                        e0, de, rel, spread = change(d0, r2, v, gamma, L, T, kernel)
                        row = {"T_K": T, "field_kV_cm": field, "case": case, "v_source": vname, "v_m_s": v,
                               "C_D_meV_A": cd, "C_D_err_meV_A": cd_err, "kernel": kernel, "Gamma_hwhm_cm1": gamma,
                               "L_pair_cm2": L, "delta_perp0_cm1": d0, "delta_perpE_cm1": d0 * np.sqrt(r2),
                               "ratio_source": source, "eta_sector0_Pas": e0, "delta_eta_Pas": de,
                               "delta_eta_rel": rel, "cutoff_spread": spread}
                        for name, (a11, eiger) in VARIANTS.items():
                            r2v, _ = ratio_sq(field, T, case, a11, measured, eiger)
                            _, dev, relv, spv = change(d0, r2v, v, gamma, L, T, kernel)
                            ok = not spv > VALID_SPREAD
                            row[f"delta_eta_rel_{name}"] = relv if ok else np.nan
                            row[f"cutoff_spread_{name}"] = spv
                        rows.append(row)
    frame = pd.DataFrame(rows)
    point = frame.groupby(["T_K", "v_source"]).cutoff_spread.transform(lambda s: s.max(skipna=True))
    frame["point_spread"] = point.fillna(0.0)
    frame["valid"] = frame.point_spread <= VALID_SPREAD
    blank = ["delta_eta_Pas", "delta_eta_rel"] + [f"delta_eta_rel_{n}" for n in VARIANTS]
    frame.loc[~frame.valid, blank] = np.nan
    return frame


def header(extra):
    skipped = [T for T in TEMPERATURES if gamma_cm1(T) is None]
    doc = __doc__.split("\n\n")
    lines = ["field_sector_xy - produced by scripts/field_sector_xy.py", doc[0].replace("\n", " "), doc[1], doc[2],
             doc[3], f"Skipped temperatures (outside the Vogt damping range, no extrapolation): {skipped or 'none'}.",
             extra,
             "Columns: delta_eta_rel = Delta eta / eta_sector(0); cutoff_spread = (max - min)/|Delta eta| over q_c "
             "factors 1, 1.5, 2 (empty where Delta eta is identically 0); point_spread = largest cutoff_spread of the "
             "(T, v_source) point; valid = point_spread <= 0.05. delta_eta_rel_a11_zero_minus/plus: a11 at the -1/+1 "
             "sigma ends of the TASP zero-field gap; delta_eta_rel_a11_EIGER: a11 from the EIGER series "
             "(instrument systematic); delta_eta_rel_parallel_model: TASP-calibrated model ratio at 4.5 and 9 kV/cm "
             "in the parallel case. Units: SI (Pa s, m/s), cm^-1 for frequencies, kV/cm."]
    return "".join("# " + line + "\n" for block in lines for line in block.split("\n"))


def write(path, frame, extra):
    with path.open("w", encoding="utf-8") as handle:
        handle.write(header(extra))
        frame.to_csv(handle, index=False, float_format="%.6g")


def main():
    low = table(TEMPERATURES, FIELDS, gamma_cm1, q.omega_cm1)
    write(OUT, low, "Temperatures 10-50 K. Sector quantities.")
    g2 = GAMMA_2K_MEV / q.MEV_PER_CM1
    two = table([T_JAC], FIELDS, lambda T: g2, q.omega_cm1)
    write(OUT_2K, two, f"2 K scenario: Gamma = {GAMMA_2K_MEV} meV HWHM ({g2:.4f} cm^-1), the value Jacobsen et al. "
          "fixed in their fits (from earlier neutron work), not a measured 2 K damping. Delta_perp(0) = model "
          "Omega(2 K). Scenario, not a reference result.")
    summary = low.groupby(["T_K", "v_source"]).agg(point_spread=("point_spread", "first"), valid=("valid", "first"))
    print(summary.to_string())
    sel = low[(low.kernel == "stress") & low.field_kV_cm.isin([3.4, 6.8, 9.0])]
    with pd.option_context("display.width", 250, "display.max_rows", 500):
        print(sel.pivot_table(index=["T_K", "v_source", "field_kV_cm"], columns="case", values="delta_eta_rel"))
        print(two[(two.kernel == "stress") & two.field_kV_cm.isin([3.4, 6.8, 9.0])][
            ["v_source", "field_kV_cm", "case", "delta_eta_rel", "point_spread", "valid"]].to_string(index=False))


if __name__ == "__main__":
    main()
