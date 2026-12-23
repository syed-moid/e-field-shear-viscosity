"""Field-induced change of the near-Gamma xy soft sector at low temperature, with a cutoff test on every observable.

xy channel, near-Gamma perpendicular soft pair only, constant L and Gamma, measured dispersion form; field-induced
change; a model result with stated inputs, not a material prediction for the full crystal.

Model: src/efshear/sector.py, one branch of degeneracy 2 (the perpendicular pair, split by +-k66 with equal |L| at the
analytic zone centre) with gap Delta_perp(E, T):
- Delta_perp(0, T) = Omega(T) of the calibrated quantum-paraelectric model (src/efshear/landau_qpe.py);
- Delta_perp(E, T)^2 / Delta_perp(0, T)^2 in three cases: "landau" 1 + a12 P^2/a1 (central), "zero" 1 (no
  hardening; null test), "parallel" (parallel-like hardening; deliberately strong control). Neither the zero nor the
  parallel case is a confidence limit.
- Calibration (column calibration): "pure_model", one continuous model over the whole field axis, a11 from the
  common-gap fit to both instruments (src/efshear/landau_qpe.py, fit_a11_common). Ratios to different zero-field
  points are not combined. The measured 2 K ratios (each instrument with its own zero) are written only as
  ratio-derived scenario points for plotting (data/processed/field_sector_xy_ratio_points.csv), carried to T in two
  stated ways (draft transport R_obs(2) R_model(T)/R_model(2); excess transport
  1 + [R_obs(2) - 1][R_model(T) - 1]/[R_model(2) - 1]); both are modelling choices.
Fixed inputs: |L| = rms of the two large Gamma-triplet eigenvalues of S. Moid, Eur. Phys. J. B 99, 187 (2026) at
300 K (mode table); Gamma(T) = Vogt (1995) HWHM in that paper's reading, linearly interpolated, never extrapolated
(temperatures outside 10.42-298.17 K are skipped and listed in the header). Dispersion (column dispersion): the form
of Jacobsen et al. (2024) Eq. (2), hbar omega = Delta/2 + sqrt(Delta^2/4 + C^2 sin^2(D q)), with the zero-field gap
replaced by Delta_perp; C and D from data/processed/zero_field_dispersion_fits.csv: central "Jacobsen_D_central"
(Fig. 4 points, C fixed to the TASP zero-field C, D = 2.74 A) and the sensitivity "Yamada_Shirane_D" (Yamada-Shirane
[100] points with the same C, D = 2.12 A). v = C D/hbar is the slope scale; v_m_s gives it. Kernels: the occupation
coefficient (paper 1's Eq. (2)) with the occupation time (the primary xy result, consistent with the relaxation
time of the occupation coefficient) and with the stress-correlator time (the continuity column of the zero-field study's
production kernel); model column "occupation_diagonal", and the quantum Gaussian pair model (kernel "gauss", model
"gaussian_pair": the doublet as one pair with identical spectra, src/efshear/kernels.py ``pair_quantum``), used for
any comparison with xz. On gauss rows gauss_over_stress and gauss_over_occupation are D(gauss)/D(kernel) at the same
point (a diagnostic, a ratio of absolute changes).
Variant columns (sensitivities, reported separately, never combined): a11 with the common zero-field gap fixed at its
-1 and +1 sigma ends (a11_zero_minus, a11_zero_plus); a11 from each instrument with its own zero (a11_TASP,
a11_EIGER; sensitivity to fixing the two inferred baselines); the isotropic dispersion omega^2 = Delta^2 + v^2 q^2
with hbar v = C D (iso_slope, matching the intermediate slope) and hbar v = sqrt(2) C D (iso_curv, matching the
small-q curvature); the transferred transverse ratio a12/a11 = 4.85/2.10 of Sheng et al. (2010) at the fitted a11
(a12_sheng; "transferred ratio, sensitivity"; it changes only the central perpendicular case, P_z and the parallel
gap are unchanged).

Cutoff test (applies to every reported observable): with c = q_c/q_ref at 1, 1.5, 2 (q_ref = (1/11)(2 pi/a)), the
zero-field sector value B(c), the change D(c) = eta(E, c) - eta(0, c) and the fraction R(c) = D(c)/B(c) are computed,
and S[X] = (max X - min X)/|X(1)| over c. A row passes for X if S[X] <= 5 %; an exactly vanishing change (zero field,
zero case) is zero by identity and passes. A (T, v) point is valid for X if every row of that point (fields, cases and,
for the occupation coefficient, both kernels; the Gaussian pair model separately) passes; the worst row and the number of passing rows are written to
data/processed/field_sector_xy_validity.csv. B is a diagnostic (its validity is reported, not required). This tests
sensitivity to the integration domain only; it does not validate the dispersion, polarisation, width or coupling.
Reported values: delta_eta_Pas (D) is left empty where the point is not valid for D, delta_eta_rel (R) where it is
not valid for R ("not determined by the sector model"); a variant value is left empty if its own S[R] exceeds 5 %.

Outputs: data/processed/field_sector_xy.csv (10-50 K), data/processed/field_sector_xy_validity.csv and
data/processed/field_sector_xy_2K_scenario.csv (2 K, with Gamma = 0.2 meV HWHM, the value Jacobsen et al. fixed in
their fits from earlier neutron work, not a measured 2 K damping).
"""

from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import e as E_CHARGE
from scipy.constants import hbar as HBAR

from efshear import landau_qpe as q
from efshear.paper1_modes import A_CELL_M, CM1_TO_RAD_S, MESH_N, read_mode_table
from efshear.sector import KERNELS, Branch, sector_eta, sector_eta_gauss

REPO = Path(__file__).resolve().parents[1]
VOGT = REPO / "data" / "paper1" / "softmode_inputs_SrTiO3.csv"
FITS = REPO / "data" / "processed" / "zero_field_dispersion_fits.csv"
OUT = REPO / "data" / "processed" / "field_sector_xy.csv"
OUT_VALIDITY = REPO / "data" / "processed" / "field_sector_xy_validity.csv"
OUT_2K = REPO / "data" / "processed" / "field_sector_xy_2K_scenario.csv"
OUT_POINTS = REPO / "data" / "processed" / "field_sector_xy_ratio_points.csv"

TEMPERATURES = (10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0)
FIELDS = (0.0, 1.0, 2.0, 3.4, 4.5, 6.8, 9.0)
CASES = q.PERPENDICULAR_CASES
XY_KERNELS = KERNELS + ("gauss",)
CALIBRATIONS = ("stitched", "pure_model")
CALIBRATION = "pure_model"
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


#: Dispersion forms: the central sine form (Jacobsen Eq. (2)) and the two isotropic matches (sensitivities).
FORMS = ("sine", "iso_slope", "iso_curv")


@lru_cache(maxsize=None)
def dispersions():
    """{source: (v = C D/hbar in m/s, C D in meV A, its error, C in meV, D in m)}: central Jacobsen Fig. 4 (C fixed to
    the TASP zero-field C), sensitivity Yamada-Shirane [100] with the same C."""
    fits = pd.read_csv(FITS, comment="#")
    jac = fits[fits.source.str.startswith("Jacobsen") & (fits.fit == "C_fixed")].iloc[0]
    ys = fits[fits.source.str.startswith("Yamada") & (fits.direction == "q_100_e_010") & (fits.fit == "C_fixed")
              & fits.fixed.str.endswith("TASP")].iloc[0]
    to_v = 1e-3 * E_CHARGE * 1e-10 / HBAR
    return {name: (r.C_D_meV_A * to_v, r.C_D_meV_A, r.C_D_err_meV_A, r.C_meV, r.D_A * 1e-10)
            for name, r in (("Jacobsen_D_central", jac), ("Yamada_Shirane_D", ys))}


def velocities():
    """{source: (v in m/s, C D in meV A, its error)} for the dispersion sources (slope scale v = C D/hbar)."""
    return {k: v[:3] for k, v in dispersions().items()}


def branch(delta_cm1, v, gamma, degeneracy, label, form="sine", d=None):
    """Sector branch in the given dispersion form (sine: Jacobsen Eq. (2) with slope scale v and D = d)."""
    if form == "sine":
        return Branch(delta_cm1 * CM1_TO_RAD_S, v, gamma * CM1_TO_RAD_S, degeneracy, label, sine_d=d)
    scale = {"iso_slope": 1.0, "iso_curv": np.sqrt(2.0)}[form]
    return Branch(delta_cm1 * CM1_TO_RAD_S, scale * v, gamma * CM1_TO_RAD_S, degeneracy, label)


@lru_cache(maxsize=None)
def _vogt_gamma():
    v = pd.read_csv(VOGT, comment="#")
    g = v[v.quantity == "Gamma_HWHM_cm1"].sort_values("T_K")
    return g.T_K.to_numpy(), g.value_cm1.to_numpy()


def gamma_cm1(T):
    """Vogt HWHM interpolated; None outside the digitised range (no extrapolation)."""
    t, g = _vogt_gamma()
    if not t.min() <= T <= t.max():
        return None
    return float(np.interp(T, t, g))


def measured_parallel_sq():
    """Jacobsen's (Delta(E)/Delta(0))^2 at 2 K, each instrument with its own zero, keyed by nominal field:
    {field: (plotted field, ratio, instrument)}. Used by the "stitched" calibration and for plot markers."""
    out = {}
    for instrument in q.INSTRUMENTS:
        zero, rows = q.instrument_gaps(instrument)
        for _, r in rows.iterrows():
            out[float(r.field_nominal_kV_cm)] = (float(r.field_kV_cm), (r.delta_meV / zero.delta_meV) ** 2, instrument)
    return out


def ratio_sq(field, T, case, a11, measured, calibration=CALIBRATION, a12=None):
    """Delta(E)^2/Delta(0)^2 for the case and its source, even in the field.

    calibration "pure_model": the calibrated model at every field; "stitched": measured 2 K ratios (TASP at 3.4 and
    6.8, EIGER with its own zero at 4.5 and 9 kV/cm) carried to T by the model in the parallel case; "stitched_tasp":
    measured TASP ratios only (model at the EIGER fields)."""
    f = abs(field)
    if f == 0 or case == "zero":
        return 1.0, "none" if f == 0 else "zero case"
    s = q.shifts(f, T, a11=a11, a12=a12)
    if case == "landau":
        return s.perpendicular_sq, "model"
    m = measured.get(f) if calibration != "pure_model" else None
    if m is not None and (m[2] == "TASP" or calibration == "stitched"):
        plotted, meas, instrument = m
        model_T = q.shifts(plotted, T, a11=a11).parallel_sq
        model_2 = q.shifts(plotted, T_JAC, a11=a11).parallel_sq
        return meas * model_T / model_2, f"measured 2 K {instrument} x model T dependence"
    return s.parallel_sq, "model"


@lru_cache(maxsize=None)
def eta(delta_cm1, v, gamma, L, T, kernel, factor, form="sine", d=None):
    """xy sector eta (Pa s): occupation coefficient (kernel occupation or stress, degeneracy 2) or the Gaussian pair
    model (kernel gauss: one pair with identical spectra); dispersion ``form`` with slope scale v and sine D = d."""
    if kernel == "gauss":
        one = branch(delta_cm1, v, gamma, 1, "perpendicular member", form, d)
        return sector_eta_gauss(one, one, L * CM1_TO_RAD_S**2, T, q_cut=factor * Q_REF).eta
    pair = branch(delta_cm1, v, gamma, 2, "perpendicular pair", form, d)
    return sector_eta([pair], L * CM1_TO_RAD_S**2, T, kernel, q_cut=factor * Q_REF).eta


def spread(values):
    """S[X] = (max - min)/|X(1)| over the cutoff factors; NaN only for an identically vanishing X (zero by identity).

    Any other non-finite value, or a vanishing reference with nonzero values at other cutoffs, is an error."""
    x = np.asarray(values, float)
    if not np.all(np.isfinite(x)):
        raise ValueError(f"non-finite value in a cutoff series: {values}")
    if x[0] == 0:
        if np.any(x != 0):
            raise ValueError(f"vanishing reference with nonzero values at other cutoffs: {values}")
        return np.nan
    return float((x.max() - x.min()) / abs(x[0]))


def observables(eta_of, d0, r2):
    """B, D, R at the reference cutoff and S[B], S[D], S[R]; ``eta_of(delta, factor)`` gives eta in Pa s.
    D and R are exactly zero (S NaN) when r2 == 1."""
    B = [eta_of(d0, f) for f in CUTOFF_FACTORS]
    if r2 == 1.0:
        D = [0.0] * len(B)
    else:
        D = [eta_of(d0 * np.sqrt(r2), f) - b for f, b in zip(CUTOFF_FACTORS, B)]
    R = [d / b for d, b in zip(D, B)]
    return {"B": B[0], "D": D[0], "R": R[0], "S_B": spread(B), "S_D": spread(D), "S_R": spread(R)}


def change(delta0, r2, v, gamma, L, T, kernel):
    """(eta(0), Delta eta, Delta eta/eta(0), S[D]) at the reference cutoff (kept for checks)."""
    o = observables(lambda d, f: eta(d, v, gamma, L, T, kernel, f), delta0, r2)
    return o["B"], o["D"], o["R"], o["S_D"]


def passes(s):
    return np.logical_not(np.greater(s, VALID_SPREAD))  # NaN (zero by identity) passes


def validity(frame, group, quantities, label_cols):
    """Add point_S_<X> and valid_<X> per group; return the summary (worst S, worst row, rows passing)."""
    summary = []
    for X in quantities:
        col = f"S_{X}"
        frame[f"point_S_{X}"] = frame.groupby(group)[col].transform(lambda s: s.max(skipna=True)).fillna(0.0)
        frame[f"valid_{X}"] = frame.groupby(group)[col].transform(lambda s: passes(s).all())
    for key, part in frame.groupby(group):
        for X in quantities:
            s = part[f"S_{X}"]
            worst = s.idxmax() if s.notna().any() else None
            summary.append({**dict(zip(group, key)), "quantity": X,
                            "worst_S": float(s.max()) if worst is not None else 0.0,
                            "worst_row": "; ".join(f"{c}={part.loc[worst, c]}" for c in label_cols)
                            if worst is not None else "zero by identity",
                            "n_rows": len(s), "n_pass": int(passes(s).sum()), "valid": bool(passes(s).all())})
    return pd.DataFrame(summary)


@lru_cache(maxsize=None)
def variants():
    """name -> (a11, calibration, dispersion form, a12) for the sensitivity columns (all pure model); a12 None keeps
    the central ratio a12/a11 = 1.37/1.70."""
    common = q.fit_a11_common()
    return {"a11_zero_minus": (common.a11_zero_minus, CALIBRATION, "sine", None),
            "a11_zero_plus": (common.a11_zero_plus, CALIBRATION, "sine", None),
            "a11_TASP": (q.A11_TASP, CALIBRATION, "sine", None), "a11_EIGER": (q.A11_EIGER, CALIBRATION, "sine", None),
            "iso_slope": (q.A11, CALIBRATION, "iso_slope", None), "iso_curv": (q.A11, CALIBRATION, "iso_curv", None),
            "a12_sheng": (q.A11, CALIBRATION, "sine", q.A11 * q.A12_OVER_A11_SHENG)}


def ratio_points(temperatures):
    """Ratio-derived scenario points: the measured 2 K parallel ratio of each instrument (own zero), carried to T with
    that instrument's own a11 in two stated ways, and the resulting xy sector fraction R (occupation kernel) if the whole
    perpendicular gap followed it (parallel-like case). For plotting as markers only."""
    L, _ = pair_L_cm2()
    own = {"TASP": q.A11_TASP, "EIGER": q.A11_EIGER}
    rows = []
    for nominal, (plotted, r_obs, inst) in sorted(measured_parallel_sq().items()):
        for T in temperatures:
            gamma = gamma_cm1(T)
            if gamma is None:
                continue
            m_T = q.shifts(plotted, T, a11=own[inst]).parallel_sq
            m_2 = q.shifts(plotted, T_JAC, a11=own[inst]).parallel_sq
            for transport, r2 in (("draft", r_obs * m_T / m_2), ("excess", 1 + (r_obs - 1) * (m_T - 1) / (m_2 - 1))):
                for vname, (v, _, _, _, dd) in dispersions().items():
                    o = observables(lambda d, f: eta(d, v, gamma, L, T, "occupation", f, "sine", dd), q.omega_cm1(T),
                                    r2)
                    rows.append({"T_K": T, "v_source": vname, "kernel": "occupation", "instrument": inst,
                                 "field_nominal_kV_cm": nominal, "field_kV_cm": plotted, "ratio_sq_2K": r_obs,
                                 "transport": transport, "ratio_sq_T": r2, "delta_eta_rel": o["R"], "S_R": o["S_R"]})
    return pd.DataFrame(rows)


def table(temperatures, fields, gamma_of, delta0_of):
    L, _ = pair_L_cm2()
    vs = dispersions()
    var = variants()
    measured = measured_parallel_sq()
    rows = []
    for T in temperatures:
        gamma = gamma_of(T)
        if gamma is None:
            continue
        d0 = delta0_of(T)
        for vname, (v, cd, cd_err, c_mev, dd) in vs.items():
            for kernel in XY_KERNELS:
                eta_of = lambda d, f, k=kernel, fm="sine": eta(d, v, gamma, L, T, k, f, fm, dd)  # noqa: E731
                for case in CASES:
                    for field in fields:
                        r2, source = ratio_sq(field, T, case, q.A11, measured)
                        o = observables(eta_of, d0, r2)
                        row = {"T_K": T, "field_kV_cm": field, "case": case, "v_source": vname, "v_m_s": v,
                               "C_D_meV_A": cd, "C_D_err_meV_A": cd_err, "dispersion": "sine", "C_meV": c_mev,
                               "D_A": dd * 1e10, "kernel": kernel, "Gamma_hwhm_cm1": gamma,
                               "model": "gaussian_pair" if kernel == "gauss" else "occupation_diagonal",
                               "L_pair_cm2": L, "delta_perp0_cm1": d0, "delta_perpE_cm1": d0 * np.sqrt(r2),
                               "calibration": CALIBRATION, "ratio_source": source, "eta_sector0_Pas": o["B"],
                               "delta_eta_Pas": o["D"], "delta_eta_rel": o["R"], "S_B": o["S_B"],
                               "S_D": o["S_D"], "S_R": o["S_R"]}
                        for name, (a11, cal, form, a12) in var.items():
                            r2v, _ = ratio_sq(field, T, case, a11, measured, cal, a12)
                            ov = observables(lambda d, f, fm=form: eta_of(d, f, fm=fm), d0, r2v)
                            row[f"delta_eta_rel_{name}"] = ov["R"] if passes(ov["S_R"]) else np.nan
                            row[f"S_R_{name}"] = ov["S_R"]
                        rows.append(row)
    frame = pd.DataFrame(rows)
    key = ["T_K", "v_source", "case", "field_kV_cm"]
    ref = frame[frame.kernel != "gauss"].pivot_table(index=key, columns="kernel", values="delta_eta_Pas")
    gauss = frame.kernel == "gauss"
    for k in KERNELS:
        d = frame[gauss].join(ref[k].rename("_ref"), on=key)
        frame.loc[gauss, f"gauss_over_{k}"] = np.where(d._ref != 0, d.delta_eta_Pas / d._ref.where(d._ref != 0), np.nan)
    summary = validity(frame, ["T_K", "v_source", "model"], ("B", "D", "R"), ("kernel", "case", "field_kV_cm"))
    frame.loc[~frame.valid_D, "delta_eta_Pas"] = np.nan
    blank = ["delta_eta_rel"] + [f"delta_eta_rel_{n}" for n in var]
    frame.loc[~frame.valid_R, blank] = np.nan
    return frame, summary


def header(extra, name="field_sector_xy"):
    skipped = [T for T in TEMPERATURES if gamma_cm1(T) is None]
    doc = __doc__.split("\n\n")
    lines = [f"{name} - produced by scripts/field_sector_xy.py", *[b.replace("\n", " ") for b in doc[:5]],
             f"Skipped temperatures (outside the Vogt damping range, no extrapolation): {skipped or 'none'}.", extra,
             "Units: SI (Pa s, m/s), cm^-1 for frequencies, kV/cm; S columns are fractions."]
    return "".join("# " + line + "\n" for line in lines)


def write(path, frame, extra, name):
    with path.open("w", encoding="utf-8") as handle:
        handle.write(header(extra, name))
        frame.to_csv(handle, index=False, float_format="%.6g")


def main():
    low, summary = table(TEMPERATURES, FIELDS, gamma_cm1, q.omega_cm1)
    write(OUT, low, "Temperatures 10-50 K. Sector quantities.", "field_sector_xy")
    write(OUT_VALIDITY, summary, "Validity summary per (T, v_source, quantity): worst S over rows (fields, cases, "
          "occupation and stress kernels), the worst row, rows passing and the point validity.",
          "field_sector_xy_validity")
    write(OUT_POINTS, ratio_points(TEMPERATURES), "Ratio-derived scenario points (markers only): measured 2 K "
          "parallel ratios of Jacobsen Fig. 5(a), each instrument with its own zero and its own a11, carried to T "
          "(transport draft or excess), applied to the whole perpendicular gap; occupation kernel. Not a reference result.",
          "field_sector_xy_ratio_points")
    g2 = GAMMA_2K_MEV / q.MEV_PER_CM1
    two, _ = table([T_JAC], FIELDS, lambda T: g2, q.omega_cm1)
    write(OUT_2K, two, f"2 K scenario: Gamma = {GAMMA_2K_MEV} meV HWHM ({g2:.4f} cm^-1), the value Jacobsen et al. "
          "fixed in their fits (from earlier neutron work), not a measured 2 K damping. Delta_perp(0) = model "
          "Omega(2 K). Scenario, not a reference result.", "field_sector_xy_2K_scenario")
    with pd.option_context("display.width", 250, "display.max_rows", 500, "display.max_colwidth", 60):
        print(summary.pivot_table(index=["T_K", "v_source", "model"], columns="quantity", values="worst_S").round(4))
        g = low[(low.kernel == "gauss") & low.field_kV_cm.isin([3.4, 9.0]) & (low.case == "landau")]
        print(g[["T_K", "v_source", "field_kV_cm", "delta_eta_rel", "gauss_over_stress",
                 "gauss_over_occupation"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
