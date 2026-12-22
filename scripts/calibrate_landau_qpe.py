"""Calibrate the quantum-paraelectric Landau model (src/efshear/landau_qpe.py) and check it against held-out data.

Fit set: Vogt (1995) Fig. 6 as read in S. Moid, Eur. Phys. J. B 99, 187 (2026) (F1u at T >= 110 K, Eu below 105 K)
and the 2 K zero-field TASP gap of Jacobsen et al. (2024), Fig. 5(a). Held out: Yamada-Shirane (1969) Omega(T) and the
EIGER field points of Jacobsen Fig. 5(a). SI scale from the 150-300 K mean of the Bai et al. (2015) a1. a11 from the
TASP gaps at 3.4 and 6.8 kV/cm.

Outputs:
  data/processed/landau_qpe_calibration.csv  parameters, errors and sensitivities
  data/processed/landau_qpe_checks.csv       per-point model against fitted and held-out data
Prints the values to paste into the constants of landau_qpe.py (the test suite checks that they agree).
"""

from pathlib import Path

import numpy as np
import pandas as pd

from efshear import landau, landau_qpe as q

REPO = Path(__file__).resolve().parents[1]
VOGT = REPO / "data" / "paper1" / "softmode_inputs_SrTiO3.csv"
JAC = REPO / "data" / "literature" / "STO" / "jacobsen_2024" / "fig5a_gap_vs_field.csv"
YS = REPO / "data" / "literature" / "STO" / "yamada_shirane_1969" / "omega_T.csv"
OUT_PAR = REPO / "data" / "processed" / "landau_qpe_calibration.csv"
OUT_CHK = REPO / "data" / "processed" / "landau_qpe_checks.csv"
F1U_MIN_K, EU_MAX_K, T_GAP_K = 110.0, 105.0, 2.0
#: Commonly quoted Barrett parameters T1 = 84 K, T0 = 38 K (M = 9e4 K) from the dielectric constant (Sawaguchi et al.
#: 1963, as quoted in the literature; not checked against the original here). Comparison only, not fitted to. The
#: fitted T1, T0 come from phonon frequencies, not from the dielectric constant, so they need not match.
BARRETT_QUOTED = {"T1_K": 84.0, "T0_K": 38.0}
BARRETT_QUOTED_NOTE = "commonly quoted Barrett value (Sawaguchi et al. 1963, as quoted in the literature; not checked against the original here)"

HEADER = f"""# Calibrated quantum-paraelectric Landau model (scripts/calibrate_landau_qpe.py).
# Scope: {q.SCOPE}.
# Fit: Omega^2 = kappa A [(T1/2) coth(T1/2T) - T0] to Vogt (1995) Fig. 6 as read in Moid, Eur. Phys. J. B 99, 187
# (2026) (F1u at T >= {F1U_MIN_K:g} K, Eu below {EU_MAX_K:g} K) and the {T_GAP_K:g} K zero-field TASP gap of Jacobsen et al.,
# Phys. Rev. B 110, 054302 (2024), Fig. 5(a); residual ln(Omega^2), unit weights. SI scale A: mean a1 over 150-300 K
# matched to Bai et al., J. Adv. Dielectr. 5, 1550031 (2015). a11 per instrument, each with its own zero-field point:
# TASP (3.4, 6.8 kV/cm; central, finer low-energy resolution) and EIGER (4.5, 9 kV/cm; instrument systematic).
# Commonly quoted Barrett T1 = 84 K, T0 = 38 K: Sawaguchi et al. 1963, as quoted in the literature; not checked against
# the original here; from the dielectric constant, so the phonon-fitted values need not match.
# Model with stated inputs, not a measurement.
"""


def load():
    v = pd.read_csv(VOGT, comment="#")
    f1u = v[(v.quantity == "omega_F1u_cm1") & (v.T_K >= F1U_MIN_K)]
    eu = v[(v.quantity == "omega_Eu_cm1") & (v.T_K < EU_MAX_K)]
    jac = pd.read_csv(JAC, comment="#")
    ys = pd.read_csv(YS, comment="#")
    ys = ys[(ys.material == "SrTiO3") & (ys.condition_direction == "q_0_TO_soft")]
    return f1u, eu, jac, ys


def barrett_fit(f1u, eu, gap0_meV):
    T = np.r_[f1u.T_K, eu.T_K, T_GAP_K]
    w = np.r_[f1u.value_cm1, eu.value_cm1, gap0_meV / q.MEV_PER_CM1]
    return q.fit_barrett(T, w), T, w


def main():
    f1u, eu, jac, ys = load()
    zero = jac[np.isclose(jac.field_nominal_kV_cm, 0)].set_index("instrument")
    d0, s0 = float(zero.loc["TASP", "delta_meV"]), float(zero.loc["TASP", "delta_err_meV"])
    d0_eiger = float(zero.loc["EIGER", "delta_meV"])
    fit, T_fit, w_fit = barrett_fit(f1u, eu, d0)
    err = np.sqrt(np.diag(fit.cov))
    gap = fit.t1 / 2 - fit.t0
    gap_err = float(np.sqrt(np.array([0.5, -1.0]) @ fit.cov[:2, :2] @ np.array([0.5, -1.0])))
    if not gap > 0:
        raise SystemExit(f"STOP: T1/2 - T0 = {gap:.3f} K <= 0; the fitted model is not paraelectric down to 0 K")
    A = q.match_bai_scale(fit.t1, fit.t0)
    kappa = fit.kappa_a / A
    a1_2 = A * q.barrett(T_GAP_K, fit.t1, fit.t0)

    # a1(2 K) uncertainty from the Barrett covariance (A follows T1, T0 through the Bai match), linearised
    def a1_of(p):
        return q.match_bai_scale(p[0], p[1]) * q.barrett(T_GAP_K, p[0], p[1])

    p = np.array([fit.t1, fit.t0])
    grad = np.array([(a1_of(p + h) - a1_of(p - h)) / (2 * h[i]) for i, h in enumerate(np.eye(2) * 1e-4)])
    a1_2_err = float(np.sqrt(grad @ fit.cov[:2, :2] @ grad))

    grid = np.linspace(0, 300, 3001)
    a1_grid = A * q.barrett(grid, fit.t1, fit.t0)
    if not np.all(a1_grid > 0):
        raise SystemExit("STOP: a1 <= 0 somewhere in 0-300 K")

    tasp = jac[(jac.instrument == "TASP") & (jac.field_nominal_kV_cm > 0)]
    a11, a11_err = q.fit_a11(tasp.field_kV_cm, tasp.delta_meV, tasp.delta_err_meV, d0, a1_2)
    eiger = q.fit_a11_instrument("EIGER", a1_value=a1_2, path=JAC)
    sens = {}
    for name, dd, aa in (("delta0_minus", d0 - s0, a1_2), ("delta0_plus", d0 + s0, a1_2),
                         ("a1_2K_minus", d0, a1_2 - a1_2_err), ("a1_2K_plus", d0, a1_2 + a1_2_err)):
        sens[name] = q.fit_a11(tasp.field_kV_cm, tasp.delta_meV, tasp.delta_err_meV, dd, aa)[0]

    rows = [
        ("T1_K", fit.t1, err[0], "K", "Barrett T1, fitted"),
        ("T0_K", fit.t0, err[1], "K", "Barrett T0, fitted"),
        ("T1_half_minus_T0_K", gap, gap_err, "K", "> 0 required (paraelectric to 0 K)"),
        ("kappa_A_cm2_per_K", fit.kappa_a, err[2], "cm^-2 K^-1", "fitted"),
        ("rms_ln_omega2", fit.rms_log, np.nan, "1", f"fit residual, {fit.n} points, errors scaled by it"),
        ("A_SI_per_K", A, np.nan, "J m C^-2 K^-1", "mean a1 over 150-300 K matched to Bai et al. (2015)"),
        ("kappa_cm2_per_SI", kappa, np.nan, "cm^-2 / (J m C^-2)", "(kappa A)/A"),
        ("a1_2K_SI", a1_2, a1_2_err, "J m C^-2", "error from the Barrett covariance through T1, T0"),
        ("a1_min_0_300K_SI", float(a1_grid.min()), np.nan, "J m C^-2", "minimum over 0-300 K; > 0 required"),
        ("a11_SI", a11, a11_err, "J m^5 C^-4", "TASP 3.4 and 6.8 kV/cm; error from the gap error bars only"),
        ("a11_if_delta0_minus_1sigma", sens["delta0_minus"], np.nan, "J m^5 C^-4", f"Delta(0) = {d0 - s0:.4f} meV"),
        ("a11_if_delta0_plus_1sigma", sens["delta0_plus"], np.nan, "J m^5 C^-4", f"Delta(0) = {d0 + s0:.4f} meV"),
        ("a11_if_a1_2K_minus_1sigma", sens["a1_2K_minus"], np.nan, "J m^5 C^-4", "a1(2 K) - 1 sigma"),
        ("a11_if_a1_2K_plus_1sigma", sens["a1_2K_plus"], np.nan, "J m^5 C^-4", "a1(2 K) + 1 sigma"),
        ("a11_EIGER_SI", eiger.a11, eiger.a11_err, "J m^5 C^-4",
         "EIGER 4.5 and 9 kV/cm with the EIGER zero; instrument systematic; error from the gap error bars only"),
        ("a11_EIGER_if_delta0_minus_1sigma", eiger.a11_zero_minus, np.nan, "J m^5 C^-4",
         f"Delta(0) = {eiger.delta0_meV - eiger.delta0_err_meV:.4f} meV"),
        ("a11_EIGER_if_delta0_plus_1sigma", eiger.a11_zero_plus, np.nan, "J m^5 C^-4",
         f"Delta(0) = {eiger.delta0_meV + eiger.delta0_err_meV:.4f} meV"),
        ("a11_TASP_over_EIGER", a11 / eiger.a11, a11 / eiger.a11 * np.hypot(a11_err / a11, eiger.a11_err / eiger.a11),
         "1", "instrument systematic; error from the two gap-error-bar errors"),
        ("a11_Bai", landau.A11, np.nan, "J m^5 C^-4", "Bai et al. (2015), comparison"),
        ("a12_SI", a11 * q.A12_OVER_A11, a11_err * q.A12_OVER_A11, "J m^5 C^-4", "a11 x 1.37/1.70 (Bai ratio)"),
        ("T1_K_quoted", BARRETT_QUOTED["T1_K"], np.nan, "K", BARRETT_QUOTED_NOTE),
        ("T0_K_quoted", BARRETT_QUOTED["T0_K"], np.nan, "K", BARRETT_QUOTED_NOTE),
    ]
    par = pd.DataFrame(rows, columns=["parameter", "value", "error", "unit", "note"])

    def omega(T):
        return float(np.sqrt(fit.kappa_a * q.barrett(T, fit.t1, fit.t0)))

    def gap_model(field, delta0):
        pz = q.polarisation(field, a1_2, a11)
        return delta0 * float(np.sqrt(1 + 6 * a11 * pz * pz / a1_2))

    chk = []
    for label, frame in (("Vogt F1u (fit)", f1u), ("Vogt Eu (fit)", eu)):
        for _, r in frame.iterrows():
            chk.append((label, "fit", r.T_K, 0.0, r.value_cm1, np.nan, omega(r.T_K), "cm^-1", ""))
    chk.append(("Jacobsen TASP zero-field gap (fit)", "fit", T_GAP_K, 0.0, d0 / q.MEV_PER_CM1, s0 / q.MEV_PER_CM1,
                omega(T_GAP_K), "cm^-1", ""))
    for _, r in ys.iterrows():
        chk.append(("Yamada-Shirane 1969", "held out", r.T_K, 0.0, r.omega_meV / q.MEV_PER_CM1,
                    r.omega_uncertainty_meV / q.MEV_PER_CM1, omega(r.T_K), "cm^-1", ""))
    for _, r in jac[jac.field_nominal_kV_cm > 0].iterrows():
        role = "fit" if r.instrument == "TASP" else "held out"
        chk.append((f"Jacobsen {r.instrument} parallel gap", role, T_GAP_K, r.field_kV_cm, r.delta_meV,
                    r.delta_err_meV, gap_model(r.field_kV_cm, d0), "meV", "Delta(0) = TASP zero"))
        if r.instrument == "EIGER":
            chk.append((f"Jacobsen {r.instrument} parallel gap", "held out", T_GAP_K, r.field_kV_cm, r.delta_meV,
                        r.delta_err_meV, gap_model(r.field_kV_cm, d0_eiger), "meV", "Delta(0) = EIGER zero"))
    chk = pd.DataFrame(chk, columns=["series", "role", "T_K", "field_kV_cm", "measured", "measured_err", "model",
                                     "unit", "reference_zero"])
    chk["model_over_measured"] = chk.model / chk.measured
    chk["deviation_in_sigma"] = (chk.model - chk.measured) / chk.measured_err

    for path, frame in ((OUT_PAR, par), (OUT_CHK, chk)):
        with path.open("w", encoding="utf-8") as handle:
            handle.write(HEADER)
            frame.to_csv(handle, index=False, float_format="%.6g")
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(par.to_string(index=False))
        print(chk[chk.role == "held out"].to_string(index=False))
    print("constants for landau_qpe.py:")
    print(f"T1 = {fit.t1!r}\nT0 = {fit.t0!r}\nKAPPA_A_CM2_PER_K = {fit.kappa_a!r}\nA = {A!r}\nKAPPA = {kappa!r}\n"
          f"A11 = {a11!r}\nA11_ERR = {a11_err!r}\nA11_EIGER = {eiger.a11!r}\nA11_EIGER_ERR = {eiger.a11_err!r}")


if __name__ == "__main__":
    main()
