"""Calibrate the quantum-paraelectric Landau model (src/efshear/landau_qpe.py) and check it against held-out data.

Fit set: Vogt (1995) Fig. 6 as read in S. Moid, Eur. Phys. J. B 99, 187 (2026) (F1u at T >= 110 K, Eu below 105 K)
and the 2 K zero-field TASP gap of Jacobsen et al. (2024), Fig. 5(a). Held out: Yamada-Shirane (1969) Omega(T) and the
Yamada-Shirane points are held out. SI scale from the 150-300 K mean of the Bai et al. (2015) a1. a11 (central):
one common zero-field gap and one a11 fitted to all six parallel gaps of Jacobsen Fig. 5(a), a1(2 K) held fixed;
per-instrument fits (each with its own zero-field point, and with the two zero-field points swapped) are
sensitivities.

Outputs:
  data/processed/landau_qpe_calibration.csv  parameters, errors and sensitivities
  data/processed/landau_qpe_checks.csv       per-point model against fitted and held-out data
Prints the values to paste into the constants of landau_qpe.py (the test suite checks that they agree).
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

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
# Phys. Rev. B 110, 054302 (2024), Fig. 5(a); unit-weight least squares in ln(Omega^2), covariance scaled by the
# residual variance. SI scale A: mean a1 over 150-300 K matched to Bai et al., J. Adv. Dielectr. 5, 1550031 (2015).
# a11 (central): common zero-field gap and one a11 for all six parallel gaps (TASP 0, 3.4, 6.8; EIGER 0, 4.5, 9 kV/cm),
# plotted errors as independent standard deviations, a1(2 K) fixed; chi^2 profile interval. Per-instrument fits
# (each with its own zero; also with the zero-field points swapped) are sensitivities to fixing the two inferred
# baselines, not a measured instrument systematic.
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
    eig = jac[(jac.instrument == "EIGER") & (jac.field_nominal_kV_cm > 0)]
    a11_t, a11_t_err = q.fit_a11(tasp.field_kV_cm, tasp.delta_meV, tasp.delta_err_meV, d0, a1_2)
    eiger = q.fit_a11_instrument("EIGER", a1_value=a1_2, path=JAC)
    common = q.fit_a11_common(a1_value=a1_2, path=JAC)
    a11, a11_err = common.a11, common.a11_err
    rev_t = q.fit_a11(tasp.field_kV_cm, tasp.delta_meV, tasp.delta_err_meV, d0_eiger, a1_2)[0]
    rev_e = q.fit_a11(eig.field_kV_cm, eig.delta_meV, eig.delta_err_meV, d0, a1_2)[0]
    tied = q.fit_a11_tied(a1_value=a1_2, kappa=kappa, path=JAC)
    from efshear import tetragonal as tg
    a1_a2u = tg.a1_par_2K("c_par_E")
    free_a2u = q.fit_a11_common(a1_value=a1_a2u, path=JAC)
    tied_a2u = q.fit_a11_tied(a1_value=a1_a2u, kappa=kappa, path=JAC)
    f_all, d_all, s_all = (jac[c].to_numpy(float) for c in ("field_kV_cm", "delta_meV", "delta_err_meV"))
    inst = jac.instrument.to_numpy()
    opts = dict(xtol=1e-15, ftol=1e-15, gtol=1e-15)
    free_each = {}
    for name in q.INSTRUMENTS:  # each instrument: its own intercept and its own a11, both free
        m = inst == name
        r = least_squares(lambda x: (q._gap_model(f_all[m], x[0], x[1] * 1e9, a1_2) - d_all[m]) / s_all[m],
                          [1.5, 2.0], bounds=([1e-6, 1e-6], [np.inf, np.inf]), **opts)
        free_each[name] = (float(r.x[0]), float(r.x[1]) * 1e9, float(r.fun @ r.fun))

    def two_zero(x):  # one shared a11, an intercept per instrument
        d0x = np.where(inst == "TASP", x[0], x[1])
        return (np.array([d0x[i] * q._gap_model([f_all[i]], 1.0, x[2] * 1e9, a1_2)[0] for i in range(len(f_all))])
                - d_all) / s_all

    shared = least_squares(two_zero, [1.4, 1.7, 2.0], bounds=([1e-6] * 3, [np.inf] * 3), **opts)
    sens = {}
    for name, aa in (("a1_2K_minus", a1_2 - a1_2_err), ("a1_2K_plus", a1_2 + a1_2_err)):
        sens[name] = q.fit_a11_common(a1_value=aa, path=JAC).a11
    for name, dd in (("delta0_minus", d0 - s0), ("delta0_plus", d0 + s0)):
        sens[name] = q.fit_a11(tasp.field_kV_cm, tasp.delta_meV, tasp.delta_err_meV, dd, a1_2)[0]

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
        ("a11_SI", a11, a11_err, "J m^5 C^-4",
         "central: common-gap fit to all six gaps; linearised error (strongly correlated with Delta0)"),
        ("delta0_common_meV", common.delta0_meV, common.delta0_err_meV, "meV", "common zero-field gap of that fit"),
        ("chi2_common", common.chi2, np.nan, "1", f"{common.dof} degrees of freedom; plotted errors as independent"),
        ("chi2_per_instrument", common.chi2_per_instrument, np.nan, "1",
         f"{common.dof_per_instrument} degrees of freedom; each instrument with its own Delta0 and a11"),
        ("a11_profile_criterion_delta_chi2", 1.0, np.nan, "1",
         "profile interval: Delta chi^2 = 1 for the one profiled parameter (Delta0 refitted at each a11); distinct "
         "from fixing Delta0 at its marginal -1/+1 sigma ends (the a11_if_common_delta0 rows)"),
        ("a11_profile_lo", common.a11_profile_lo, np.nan, "J m^5 C^-4", "chi^2 profile (Delta0 refitted), Delta chi^2 = 1"),
        ("a11_profile_hi", common.a11_profile_hi, np.nan, "J m^5 C^-4", "chi^2 profile (Delta0 refitted), Delta chi^2 = 1"),
        ("a11_if_common_delta0_minus_1sigma", common.a11_zero_minus, np.nan, "J m^5 C^-4",
         f"common Delta0 fixed at {common.delta0_meV - common.delta0_err_meV:.4f} meV, a11 refitted"),
        ("a11_if_common_delta0_plus_1sigma", common.a11_zero_plus, np.nan, "J m^5 C^-4",
         f"common Delta0 fixed at {common.delta0_meV + common.delta0_err_meV:.4f} meV, a11 refitted"),
        ("a11_if_a1_2K_minus_1sigma", sens["a1_2K_minus"], np.nan, "J m^5 C^-4", "common fit, a1(2 K) - 1 sigma"),
        ("a11_if_a1_2K_plus_1sigma", sens["a1_2K_plus"], np.nan, "J m^5 C^-4", "common fit, a1(2 K) + 1 sigma"),
        ("a11_TASP_SI", a11_t, a11_t_err, "J m^5 C^-4",
         "sensitivity: TASP 3.4 and 6.8 kV/cm with the TASP zero; error from the gap error bars only"),
        ("a11_if_delta0_minus_1sigma", sens["delta0_minus"], np.nan, "J m^5 C^-4",
         f"TASP fit, Delta(0) = {d0 - s0:.4f} meV"),
        ("a11_if_delta0_plus_1sigma", sens["delta0_plus"], np.nan, "J m^5 C^-4",
         f"TASP fit, Delta(0) = {d0 + s0:.4f} meV"),
        ("a11_TASP_reversed_zero", rev_t, np.nan, "J m^5 C^-4",
         f"sensitivity: TASP field points with the other zero-field point ({d0_eiger:.4f} meV)"),
        ("a11_EIGER_reversed_zero", rev_e, np.nan, "J m^5 C^-4",
         f"sensitivity: EIGER field points with the other zero-field point ({d0:.4f} meV)"),
        ("a11_EIGER_SI", eiger.a11, eiger.a11_err, "J m^5 C^-4",
         "sensitivity: EIGER 4.5 and 9 kV/cm with the EIGER zero; error from the gap error bars only"),
        ("a11_EIGER_if_delta0_minus_1sigma", eiger.a11_zero_minus, np.nan, "J m^5 C^-4",
         f"Delta(0) = {eiger.delta0_meV - eiger.delta0_err_meV:.4f} meV"),
        ("a11_EIGER_if_delta0_plus_1sigma", eiger.a11_zero_plus, np.nan, "J m^5 C^-4",
         f"Delta(0) = {eiger.delta0_meV + eiger.delta0_err_meV:.4f} meV"),
        ("a11_TASP_over_EIGER", a11_t / eiger.a11,
         a11_t / eiger.a11 * np.hypot(a11_t_err / a11_t, eiger.a11_err / eiger.a11),
         "1", "sensitivity to fixing the two inferred baselines; error from the two gap-error-bar errors"),
        ("b_over_a3_SI", a11 / a1_2**3, np.nan, "SI",
         "a11/a1(2 K)^3: the field-response shape fixed by the free-intercept fit (a shape calibration; the value of "
         "a11 follows from the assumed stiffness a1(2 K))"),
        ("model_gap_2K_meV", float(np.sqrt(kappa * a1_2)) * q.MEV_PER_CM1, np.nan, "meV",
         "Barrett model zero-field gap at 2 K; the free-intercept field fit uses its own nuisance scale "
         "delta0_common_meV"),
        ("a11_tied_scale_SI", tied.a11, tied.a11_err, "J m^5 C^-4",
         "control: field-fit intercept tied to the model 2 K gap, a11 alone fitted to all six gaps"),
        ("chi2_tied_scale", tied.chi2, np.nan, "1", f"{tied.dof} nominal degrees of freedom (conditional diagnostic)"),
        ("a1_2K_A2u_SI", a1_a2u, np.nan, "J m C^-2", "A2u Barrett fit (tetragonal.a2u_barrett) at 2 K / kappa"),
        ("model_gap_2K_A2u_meV", float(np.sqrt(kappa * a1_a2u)) * q.MEV_PER_CM1, np.nan, "meV", "A2u model gap at 2 K"),
        ("a11_A2u_free_scale_SI", free_a2u.a11, free_a2u.a11_err, "J m^5 C^-4",
         f"free-intercept fit at the A2u stiffness; same b/a^3 = {free_a2u.a11 / a1_a2u**3:.6g} and chi^2 "
         f"{free_a2u.chi2:.4f}: not an independent measurement"),
        ("a11_A2u_tied_scale_SI", tied_a2u.a11, tied_a2u.a11_err, "J m^5 C^-4",
         "control: intercept tied to the A2u model 2 K gap"),
        ("chi2_A2u_tied_scale", tied_a2u.chi2, np.nan, "1", f"{tied_a2u.dof} nominal degrees of freedom"),
        ("a11_TASP_both_free_SI", free_each["TASP"][1], np.nan, "J m^5 C^-4",
         f"TASP alone, intercept and a11 both free: intercept {free_each['TASP'][0]:.4f} meV, chi^2 "
         f"{free_each['TASP'][2]:.4f}"),
        ("a11_EIGER_both_free_SI", free_each["EIGER"][1], np.nan, "J m^5 C^-4",
         f"EIGER alone, intercept and a11 both free: intercept {free_each['EIGER'][0]:.4f} meV, chi^2 "
         f"{free_each['EIGER'][2]:.4f}"),
        ("TASP_both_free_delta0_meV", free_each["TASP"][0], np.nan, "meV", "TASP alone, both free: intercept"),
        ("EIGER_both_free_delta0_meV", free_each["EIGER"][0], np.nan, "meV", "EIGER alone, both free: intercept"),
        ("chi2_both_free_total", free_each["TASP"][2] + free_each["EIGER"][2], np.nan, "1",
         "sum over the two instruments, each with intercept and a11 free; 2 degrees of freedom"),
        ("chi2_shared_two_intercepts", float(shared.fun @ shared.fun), np.nan, "1",
         f"one a11 and an intercept per instrument; {len(f_all) - 3} degrees of freedom"),
        ("shared_two_intercepts_delta0_TASP_meV", float(shared.x[0]), np.nan, "meV", "same fit; TASP intercept"),
        ("shared_two_intercepts_delta0_EIGER_meV", float(shared.x[1]), np.nan, "meV", "same fit; EIGER intercept"),
        ("a11_shared_two_intercepts_SI", float(shared.x[2]) * 1e9, np.nan, "J m^5 C^-4",
         f"one a11, an intercept per instrument (TASP {shared.x[0]:.4f}, EIGER {shared.x[1]:.4f} meV); chi^2 "
         f"{float(shared.fun @ shared.fun):.4f} for {len(f_all) - 3} degrees of freedom"),
        ("a11_Bai", landau.A11, np.nan, "J m^5 C^-4", "Bai et al. (2015), comparison"),
        ("a12_SI", a11 * q.A12_OVER_A11, a11_err * q.A12_OVER_A11, "J m^5 C^-4", "a11 x 1.37/1.70 (Bai ratio)"),
        ("T1_K_quoted", BARRETT_QUOTED["T1_K"], np.nan, "K", BARRETT_QUOTED_NOTE),
        ("T0_K_quoted", BARRETT_QUOTED["T0_K"], np.nan, "K", BARRETT_QUOTED_NOTE),
    ]
    par = pd.DataFrame(rows, columns=["parameter", "value", "error", "unit", "note"])

    def omega(T):
        return float(np.sqrt(fit.kappa_a * q.barrett(T, fit.t1, fit.t0)))

    def gap_model(field, delta0, a11_value=a11):
        pz = q.polarisation(field, a1_2, a11_value)
        return delta0 * float(np.sqrt(1 + 6 * a11_value * pz * pz / a1_2))

    chk = []
    for label, frame in (("Vogt F1u (fit)", f1u), ("Vogt Eu (fit)", eu)):
        for _, r in frame.iterrows():
            chk.append((label, "fit", r.T_K, 0.0, r.value_cm1, np.nan, omega(r.T_K), "cm^-1", ""))
    chk.append(("Jacobsen TASP zero-field gap (fit)", "fit", T_GAP_K, 0.0, d0 / q.MEV_PER_CM1, s0 / q.MEV_PER_CM1,
                omega(T_GAP_K), "cm^-1", ""))
    for _, r in ys.iterrows():
        chk.append(("Yamada-Shirane 1969", "held out", r.T_K, 0.0, r.omega_meV / q.MEV_PER_CM1,
                    r.omega_uncertainty_meV / q.MEV_PER_CM1, omega(r.T_K), "cm^-1", ""))
    for _, r in jac.iterrows():
        chk.append((f"Jacobsen {r.instrument} parallel gap", "fit (common gap)", T_GAP_K, r.field_kV_cm,
                    r.delta_meV, r.delta_err_meV, gap_model(r.field_kV_cm, common.delta0_meV), "meV",
                    "common Delta0"))
    for _, r in jac[jac.field_nominal_kV_cm > 0].iterrows():
        own = d0 if r.instrument == "TASP" else d0_eiger
        a_own = a11_t if r.instrument == "TASP" else eiger.a11
        chk.append((f"Jacobsen {r.instrument} parallel gap", "per-instrument sensitivity", T_GAP_K, r.field_kV_cm,
                    r.delta_meV, r.delta_err_meV, gap_model(r.field_kV_cm, own, a_own), "meV",
                    f"Delta(0) = {r.instrument} zero"))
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
        print(chk[chk.role != "fit"].to_string(index=False))
    print("constants for landau_qpe.py:")
    print(f"T1 = {fit.t1!r}\nT0 = {fit.t0!r}\nKAPPA_A_CM2_PER_K = {fit.kappa_a!r}\nA = {A!r}\nKAPPA = {kappa!r}\n"
          f"A11 = {a11!r}\nA11_ERR = {a11_err!r}\nDELTA0_COMMON_MEV = {common.delta0_meV!r}\n"
          f"DELTA0_COMMON_ERR_MEV = {common.delta0_err_meV!r}\nA11_TASP = {a11_t!r}\nA11_TASP_ERR = {a11_t_err!r}\n"
          f"A11_EIGER = {eiger.a11!r}\nA11_EIGER_ERR = {eiger.a11_err!r}")


if __name__ == "__main__":
    main()
