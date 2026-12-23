"""Zero-field gap sensitivity of the low-temperature xy sector: three labelled variants and two auxiliary refits.

The calibrated model (src/efshear/landau_qpe.py) gives a 15 K zero-field gap of about 1.35 meV, below the neutron peak
energies of Y. Yamada and G. Shirane, J. Phys. Soc. Jpn. 26, 396 (1969), Table II (1.9 +- 0.3 meV at 15 K, 1.8 +- 0.3
at 20 K, 2.1 +- 0.2 at 24 K). A neutron peak, a hyper-Raman oscillator frequency and a single-domain branch need not
coincide, so each variant states what it holds fixed. Variants (column variant):

(i)   "ys_gap_fixed_quartic": the model gap replaced by the Yamada-Shirane peak energy at the same temperature (15, 20,
      24 K), a1 = Delta0^2/kappa recomputed, a11 and a12/a11 fixed. This combines the Yamada-Shirane gap with a quartic
      coefficient fitted to a different sample's field data, so it changes the field-response shape (b/a^3) that the
      neutron field data fix. A diagnostic, never quoted alone.
(ii)  "ys_gap_fixed_shape": the same substituted gap with b/a^3 held at its fitted value (a11 rescaled by
      (a1_new/a1_model)^3 at that temperature), which keeps the fitted field-response shape.
(iii) "ys_recalibrated": the whole model refitted to the Yamada-Shirane temperature series (Barrett fit, the same
      high-temperature scale match, a11 from the common-gap field fit at the new a1(2 K)); this consumes the held-out
      data. "tied_scale": the central temperature model with the field-fit intercept tied to the model 2 K gap
      (landau_qpe.fit_a11_tied) instead of a free nuisance scale.
Auxiliary refits: "no_neutron_anchor" (Barrett fit without the 2 K neutron gap) and "higher_zero" (with the higher,
EIGER zero-field point as the 2 K anchor), each followed by the same scale match and common-gap a11 fit.

Everything else is as in scripts/field_sector_xy.py: |L|, Vogt Gamma(T), both dispersion fits, the three
perpendicular cases (central a12/a11 = 1.37/1.70; null test; parallel-like control), occupation and stress kernels, all
nonzero fields. The full group cutoff test of that script is applied per (variant, T, dispersion): a value is used only
if its group passes for that quantity; failing values are left empty. P_z is written for the direct polar estimate.
"""

import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

import field_sector_xy as xy  # noqa: E402
from calibrate_landau_qpe import load  # noqa: E402

from efshear import landau_qpe as q  # noqa: E402

OUT = REPO / "data" / "processed" / "gap_sensitivity.csv"
OUT_VALIDITY = REPO / "data" / "processed" / "gap_sensitivity_validity.csv"
TEMPERATURES = (15.0, 20.0, 24.0, 25.0, 30.0)
YS_DIRECT = ("ys_gap_fixed_quartic", "ys_gap_fixed_shape")
LABELS = {"central": "central calibration",
          "ys_gap_fixed_quartic": "(i) substituted gap, fixed quartic coefficients (diagnostic)",
          "ys_gap_fixed_shape": "(ii) substituted gap, b/a^3 held at its fitted value",
          "ys_recalibrated": "(iii) full recalibration on the Yamada-Shirane temperature series",
          "tied_scale": "(iii) field-fit intercept tied to the model 2 K gap",
          "no_neutron_anchor": "auxiliary: Barrett fit without the 2 K neutron gap",
          "higher_zero": "auxiliary: higher (EIGER) zero-field point as the 2 K anchor"}


class Model:
    """Temperature model: gap(T) in cm^-1, kappa (cm^-2 per SI a1) and a11 (SI)."""

    def __init__(self, gap, kappa, a11, note=""):
        self.gap, self.kappa, self.a11, self.note = gap, kappa, a11, note

    def a1(self, T):
        return self.gap(T) ** 2 / self.kappa


def refit(T, w, note):
    fit = q.fit_barrett(np.asarray(T, float), np.asarray(w, float))
    A = q.match_bai_scale(fit.t1, fit.t0)
    kappa = fit.kappa_a / A
    a2 = A * q.barrett(2.0, fit.t1, fit.t0)
    common = q.fit_a11_common(a1_value=a2)
    gap = lambda t, f=fit: float(np.sqrt(f.kappa_a * q.barrett(t, f.t1, f.t0)))  # noqa: E731
    return Model(gap, kappa, common.a11, f"{note}; T1 = {fit.t1:.2f} K, T0 = {fit.t0:.2f} K, a11 = {common.a11:.4g}")


@lru_cache(maxsize=None)
def models():
    f1u, eu, jac, ys = load()
    zero = jac[np.isclose(jac.field_nominal_kV_cm, 0)].set_index("instrument")
    tv, wv = np.r_[f1u.T_K, eu.T_K], np.r_[f1u.value_cm1, eu.value_cm1]
    ys_gap = dict(zip(ys.T_K.astype(float), ys.omega_meV / q.MEV_PER_CM1))
    tied = q.fit_a11_tied()
    out = {"central": Model(q.omega_cm1, q.KAPPA, q.A11, "calibrated model"),
           "tied_scale": Model(q.omega_cm1, q.KAPPA, tied.a11,
                               f"intercept {tied.delta0_meV:.4f} meV, a11 = {tied.a11:.4g}, chi2 = {tied.chi2:.3f}/"
                               f"{tied.dof}"),
           "ys_recalibrated": refit(ys.T_K, ys.omega_meV / q.MEV_PER_CM1, "Barrett fit to Yamada-Shirane Table II"),
           "no_neutron_anchor": refit(tv, wv, "Barrett fit to Vogt F1u and Eu only"),
           "higher_zero": refit(np.r_[tv, 2.0], np.r_[wv, zero.loc["EIGER", "delta_meV"] / q.MEV_PER_CM1],
                                "Barrett fit with the EIGER zero-field point")}
    return out, ys_gap


def model_at(variant, T):
    """(gap0 cm^-1, kappa, a11) for the variant at T; None where the variant is not defined."""
    mods, ys_gap = models()
    if variant in YS_DIRECT:
        if T not in ys_gap:
            return None
        c = mods["central"]
        gap = float(ys_gap[T])
        a11 = c.a11 if variant == "ys_gap_fixed_quartic" else c.a11 * (gap**2 / c.gap(T) ** 2) ** 3
        return gap, c.kappa, a11
    m = mods[variant]
    return m.gap(T), m.kappa, m.a11


def ratios(field, gap, kappa, a11, case):
    """(P_z, parallel and perpendicular squared-frequency ratios) for a1 = gap^2/kappa."""
    a = gap**2 / kappa
    p = q.polarisation(field, a, a11)
    par = 1 + 6 * a11 * p * p / a
    perp = {"landau": 1 + a11 * q.A12_OVER_A11 * p * p / a, "zero": 1.0, "parallel": par}[case]
    return p, par, perp


def table():
    L, _ = xy.pair_L_cm2()
    rows = []
    for variant in LABELS:
        for T in TEMPERATURES:
            spec = model_at(variant, T)
            gamma = xy.gamma_cm1(T)
            if spec is None or gamma is None:
                continue
            gap, kappa, a11 = spec
            a = gap**2 / kappa
            for vname, (v, _, _, _, dd) in xy.dispersions().items():
                for kernel in xy.KERNELS:
                    eta_of = lambda d, f, k=kernel: xy.eta(d, v, gamma, L, T, k, f, "sine", dd)  # noqa: E731
                    for case in xy.CASES:
                        for field in xy.FIELDS[1:]:
                            p, par, perp = ratios(field, gap, kappa, a11, case)
                            o = xy.observables(eta_of, gap, perp)
                            rows.append({"variant": variant, "label": LABELS[variant], "T_K": T, "v_source": vname,
                                         "kernel": kernel, "case": case, "field_kV_cm": field, "gap0_cm1": gap,
                                         "gap0_meV": gap * q.MEV_PER_CM1, "kappa": kappa, "a1_SI": a, "a11_SI": a11,
                                         "b_over_a3_SI": a11 / a**3, "P_z_C_m2": p, "ratio_sq_par": par,
                                         "ratio_sq_perp": perp, "eta_sector0_Pas": o["B"], "delta_eta_Pas": o["D"],
                                         "delta_eta_rel": o["R"], "S_B": o["S_B"], "S_D": o["S_D"], "S_R": o["S_R"]})
    frame = pd.DataFrame(rows)
    summary = xy.validity(frame, ["variant", "T_K", "v_source"], ("B", "D", "R"), ("kernel", "case", "field_kV_cm"))
    frame["ell_cancel"] = 1 / np.sqrt(1 + frame.delta_eta_rel)
    frame.loc[~frame.valid_D, "delta_eta_Pas"] = np.nan
    frame.loc[~frame.valid_R, ["delta_eta_rel", "ell_cancel"]] = np.nan
    return frame, summary


def main():
    frame, summary = table()
    mods, _ = models()
    doc = [b.replace("\n", " ") for b in __doc__.split("\n\n")]
    notes = "; ".join(f"{k}: {m.note}" for k, m in mods.items())
    for path, name, data, extra in ((OUT, "gap_sensitivity", frame, "Rows per (variant, T, dispersion, kernel, case, "
                                     "field)."), (OUT_VALIDITY, "gap_sensitivity_validity", summary,
                                                  "Validity per (variant, T, dispersion, quantity).")):
        head = [f"{name} - produced by scripts/gap_sensitivity.py", *doc, f"Models: {notes}.", extra,
                "Units: SI (Pa s, C/m^2), cm^-1 and meV for gaps, kV/cm; S columns are fractions."]
        with path.open("w", encoding="utf-8") as handle:
            handle.write("".join("# " + line + "\n" for line in head))
            data.to_csv(handle, index=False, float_format="%.8g")
    sel = frame[(frame.v_source == "Jacobsen_D_central") & (frame.case == "landau") & frame.field_kV_cm.isin([3.4, 9.0])]
    with pd.option_context("display.width", 200):
        print(sel.pivot_table(index=["T_K", "field_kV_cm", "kernel"], columns="variant", values="delta_eta_rel")
              .mul(100).round(3).to_string())
        print(summary[summary.quantity == "R"].pivot_table(index=["variant", "T_K"], columns="v_source",
                                                            values="worst_S").round(4).to_string())


if __name__ == "__main__":
    main()
