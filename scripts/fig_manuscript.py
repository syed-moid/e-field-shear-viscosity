"""Draft manuscript figures (PNG and PDF, not committed); Fig. 2 is drawn by scripts/fig_selection_rules.py.

Fig. 1  (a) measured parallel gap at 2 K vs field (Jacobsen et al. 2024, Fig. 5(a)) with the common-gap model (one
        zero-field gap and one a11 for both instruments, central) and the per-instrument fits (sensitivity); zero-field
        points are open (their instrument assignment is a reading of the figures). (b) Omega(T): calibrated model,
        fitted and held-out data. (c) model/measured for the fitted and held-out low-temperature points.
Fig. 3  low-temperature near-Gamma sector, central dispersion (Jacobsen Eq. (2) form, Jacobsen D), occupation kernel:
        (a) continuous central curves at the temperatures where the fraction passes the cutoff test; (b) 15 K
        perpendicular-gap cases (zero shift, central, parallel-like model) and the ratio-derived scenario points
        (measured 2 K ratios of each instrument with its own zero, open symbols); (c) cutoff test: worst relative
        spread over fields and cases for the xz change (Gaussian pair; classical pair as diagnostic), the xy fraction
        and the xy change.
Fig. 4  300 K imposed-shift sensitivity calculations on the finite-mesh model of the zero-field study, 0-9 kV/cm.
Fig. 5  cancellation curves: coupling multiplier ell against the width ratio that leave eta unchanged (occupation
        kernel solid, stress-correlator kernel dotted).
Fig. S1 the 300 K imposed-shift calculations extended to 50 kV/cm (beyond the measured field range).

Usage: python scripts/fig_manuscript.py [OUTDIR] (default figures/).
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

import field_bound_mesh as fb  # noqa: E402
import field_sector_xy as xy  # noqa: E402
from efshear import landau_qpe as q  # noqa: E402
from efshear.paper1_modes import read_mode_table  # noqa: E402

P = REPO / "data" / "processed"
JAC = REPO / "data" / "literature" / "STO" / "jacobsen_2024" / "fig5a_gap_vs_field.csv"
VOGT = REPO / "data" / "paper1" / "softmode_inputs_SrTiO3.csv"
YS = REPO / "data" / "literature" / "STO" / "yamada_shirane_1969" / "omega_T.csv"
BLUE, RED, GREEN, PURPLE, GREY = "#1b4f7a", "#b0472a", "#1b7a5a", "#5b4a8b", "#5f6b76"
COL = {"TASP": BLUE, "EIGER": RED}
CENTRAL = "Jacobsen_D_central"
#: Relaxation kernel(s) drawn in each figure; captions must name exactly these (checked when the documents are built).
FIGURE_KERNELS = {
    "fig1_gap_model": (),
    "fig2_selection_rules": (),
    "fig3_lowT_sector": ("occupation",),
    "fig4_imposed_shift_300K": ("occupation",),
    "figS1_imposed_shift_50kV": ("occupation",),
    "fig5_cancellation": ("occupation", "stress"),
}
plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8, "mathtext.fontset": "dejavuserif"})


def tidy(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def save(fig, out, name):
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"{name}.{ext}", dpi=300)
    plt.close(fig)


def gap_curve(fields, a11, delta0):
    a1 = q.a1(2.0)
    return np.array([delta0 * np.sqrt(1 + 6 * a11 * q.polarisation(f, a1, a11) ** 2 / a1) for f in fields])


def fig1(out):
    jac = pd.read_csv(JAC, comment="#")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.2, 2.6))
    fields = np.linspace(0, 10, 201)
    ax1.plot(fields, gap_curve(fields, q.A11, q.DELTA0_COMMON_MEV), "-", color="k", lw=1.3,
             label="common-gap fit (central)")
    for inst, a11, mk in (("TASP", q.A11_TASP, "o"), ("EIGER", q.A11_EIGER, "s")):
        zero, _ = q.instrument_gaps(inst)
        sub = jac[jac.instrument == inst]
        fz = sub[sub.field_nominal_kV_cm == 0]
        fe = sub[sub.field_nominal_kV_cm > 0]
        ax1.errorbar(fe.field_kV_cm, fe.delta_meV, fe.delta_err_meV, fmt=mk, ms=4, capsize=2, color=COL[inst],
                     label=f"{inst}")
        ax1.errorbar(fz.field_kV_cm.clip(lower=0), fz.delta_meV, fz.delta_err_meV, fmt=mk, ms=4, capsize=2,
                     mfc="none", color=COL[inst])
        ax1.plot(fields, gap_curve(fields, a11, zero.delta_meV), "--", color=COL[inst], lw=0.9,
                 label=f"{inst} only (sensitivity)")
    ax1.set_xlabel("Field $E$ (kV/cm)")
    ax1.set_ylabel(r"$\Delta_\parallel$ at 2 K (meV)")
    ax1.legend(fontsize=6, frameon=False, loc="lower right")
    ax1.set_title("(a)", loc="left", fontsize=9)
    v = pd.read_csv(VOGT, comment="#")
    f1u = v[(v.quantity == "omega_F1u_cm1") & (v.T_K >= 110)]
    eu = v[(v.quantity == "omega_Eu_cm1") & (v.T_K < 105)]
    ys = pd.read_csv(YS, comment="#")
    ys = ys[(ys.material == "SrTiO3") & (ys.condition_direction == "q_0_TO_soft")]
    T = np.linspace(0.5, 300, 400)
    zero_t = q.instrument_gaps("TASP")[0].delta_meV / q.MEV_PER_CM1
    ax2.plot(T, q.omega_cm1(T), "k-", lw=1, label="model")
    ax2.plot(f1u.T_K, f1u.value_cm1, "s", ms=3, color=BLUE, label=r"Vogt F$_{1u}$ (fit)")
    ax2.plot(eu.T_K, eu.value_cm1, "^", ms=3, color=BLUE, mfc="none", label=r"Vogt E$_u$ (fit)")
    ax2.plot([2.0], [zero_t], "o", ms=4, color=BLUE, label="neutron 2 K (fit)")
    ax2.errorbar(ys.T_K, ys.omega_meV / q.MEV_PER_CM1, ys.omega_uncertainty_meV / q.MEV_PER_CM1, fmt="o", ms=3,
                 mfc="none", color=RED, capsize=1.5, label="Yamada–Shirane (held out)")
    ax2.set_xlabel("Temperature $T$ (K)")
    ax2.set_ylabel(r"$\Omega$ (cm$^{-1}$)")
    ax2.legend(fontsize=6, frameon=False, loc="upper left")
    ax2.set_title("(b)", loc="left", fontsize=9)
    ax3.axhline(1, color="0.6", lw=0.8, ls=":")
    ax3.plot(eu.T_K, q.omega_cm1(eu.T_K.to_numpy()) / eu.value_cm1, "^", ms=3, color=BLUE, mfc="none",
             label=r"Vogt E$_u$ (fit)")
    ax3.plot([2.0], [q.omega_cm1(2.0) / zero_t], "o", ms=4, color=BLUE, label="neutron 2 K (fit)")
    ysl = ys[ys.T_K <= 105]
    ax3.plot(ysl.T_K, q.omega_cm1(ysl.T_K.to_numpy()) / (ysl.omega_meV / q.MEV_PER_CM1), "o", ms=3, mfc="none",
             color=RED, label="Yamada–Shirane (held out)")
    ax3.set_xlabel("Temperature $T$ (K)")
    ax3.set_ylabel("model / measured")
    ax3.set_ylim(0.5, 1.15)
    ax3.legend(fontsize=6, frameon=False, loc="lower right")
    ax3.set_title("(c)", loc="left", fontsize=9)
    for ax in (ax1, ax2, ax3):
        tidy(ax)
    save(fig, out, "fig1_gap_model")


def sector_curve(T, case, fields, a11=None):
    """Central-dispersion occupation-kernel xy fraction R(E) on a field grid, pure model."""
    L, _ = xy.pair_L_cm2()
    v, _, _, _, dd = xy.dispersions()[CENTRAL]
    gamma, d0 = xy.gamma_cm1(T), q.omega_cm1(T)
    a11 = q.A11 if a11 is None else a11
    kernel = FIGURE_KERNELS["fig3_lowT_sector"][0]
    base = xy.eta(d0, v, gamma, L, T, kernel, 1.0, "sine", dd)
    out = []
    for f in fields:
        r2, _ = xy.ratio_sq(f, T, case, a11, None, "pure_model")
        out.append(xy.eta(d0 * np.sqrt(r2), v, gamma, L, T, kernel, 1.0, "sine", dd) / base - 1 if f else 0.0)
    return np.array(out)


def fig3(out):
    val = pd.read_csv(P / "field_sector_xy_validity.csv", comment="#")
    occ = val[(val.model == "occupation_diagonal") & (val.v_source == CENTRAL)]
    temps = sorted(occ[(occ.quantity == "R") & occ.valid].T_K)
    fields = np.linspace(0, 9, 91)
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.2, 2.6))
    styles = {15.0: ("-", BLUE), 20.0: ("--", GREEN), 25.0: ("-.", PURPLE), 30.0: (":", RED)}
    for T in reversed(temps):
        ls, c = styles.get(T, ("-", "k"))
        ax1.plot(fields, 100 * sector_curve(T, "landau", fields), ls, color=c, lw=1.4, label=f"{T:g} K")
    ax1.set_xlabel("Field $E$ (kV/cm)")
    ax1.set_ylabel(r"$100\,\Delta\eta^{S}_{xy}/\eta^{S}_{xy}(0)$ (%)")
    ax1.set_xticks([0, 3, 6, 9])
    ax1.legend(fontsize=7, frameon=False, loc="lower left")
    ax1.set_title(r"(a)  $xy$ sector, central model", loc="left", fontsize=9)
    ax2.axhline(0, color=GREY, lw=0.9, ls=":")
    ax2.text(8.9, 2.5, "No shift", ha="right", fontsize=7, color=GREY)
    ax2.plot(fields, 100 * sector_curve(15.0, "landau", fields), "-", color=BLUE, lw=1.4, label="Central")
    ax2.plot(fields, 100 * sector_curve(15.0, "parallel", fields), "--", color=RED, lw=1.4,
             label="Parallel-like model")
    pts = pd.read_csv(P / "field_sector_xy_ratio_points.csv", comment="#")
    pts = pts[(pts.T_K == 15) & (pts.v_source == CENTRAL)]
    for inst, mk in (("TASP", "o"), ("EIGER", "s")):
        for transport, size in (("excess", 5), ("draft", 3)):
            s = pts[(pts.instrument == inst) & (pts.transport == transport)]
            ax2.plot(s.field_nominal_kV_cm, 100 * s.delta_eta_rel, mk, ms=size, mfc="none", color=COL[inst],
                     label=f"{inst} ratio" if transport == "excess" else None)
    ax2.set_xlabel("Field $E$ (kV/cm)")
    ax2.set_ylabel("Sector change (%)")
    ax2.set_xticks([0, 3, 6, 9])
    ax2.legend(fontsize=6, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.93))
    ax2.set_title("(b)  Gap scenarios at 15 K", loc="left", fontsize=9)
    xzv = pd.read_csv(P / "field_sector_xz_validity.csv", comment="#")
    xzv = xzv[xzv.v_source == CENTRAL]
    series = [(xzv[xzv.quantity == "D_xz"], "s-", RED, r"$xz$ change (quantum pair)", RED),
              (xzv[xzv.quantity == "D_xz_cl"], "s:", RED, r"$xz$ change (classical pair)", "none"),
              (occ[occ.quantity == "R"], "o-", BLUE, r"$xy$ fraction", BLUE),
              (occ[occ.quantity == "D"], "^--", GREEN, r"$xy$ change", GREEN)]
    for frame, style, c, lab, mfc in series:
        frame = frame.sort_values("T_K")
        ax3.semilogy(frame.T_K, 100 * frame.worst_S, style, color=c, ms=4, mfc=mfc, lw=1.2, label=lab)
    ax3.axhline(5, color=GREY, lw=0.9, ls=":")
    ax3.text(15, 5.6, "5%", fontsize=7, color=GREY)
    d30 = occ[(occ.quantity == "D") & (occ.T_K == 30)].worst_S
    if len(d30) and 0.045 < float(d30.iloc[0]) <= 0.05:  # marginal pass: annotate the endpoint
        y = 100 * float(d30.iloc[0])
        ax3.plot([30], [y], "o", ms=8, mfc="none", color=GREY, lw=0.8)
        ax3.annotate("marginal", (30, y), xytext=(31.5, y * 0.55), fontsize=6, color=GREY)
    ax3.set_xticks([15, 20, 25, 30, 40, 50])
    ax3.set_xlabel("Temperature $T$ (K)")
    ax3.set_ylabel("Maximum relative spread (%)")
    ax3.yaxis.set_major_formatter(ticker.FormatStrFormatter("%g"))
    ax3.legend(fontsize=6, frameon=False, loc="lower right")
    ax3.set_title("(c)  Cutoff test", loc="left", fontsize=9)
    for ax in (ax1, ax2, ax3):
        tidy(ax)
    save(fig, out, "fig3_lowT_sector")


def imposed_shift(fields, kernel="occupation"):
    frame = read_mode_table().frame
    soft = frame.sector.isin(fb.SOFT).to_numpy()
    every = np.ones(len(frame), bool)
    base = fb.eta(frame, 0.0, every, kernel=kernel)
    a, b = [], []
    for f in fields:
        s = q.shifts(f, fb.T_K).parallel_sq - 1.0 if f else 0.0
        a.append(fb.eta(frame, s, soft, kernel=kernel) / base - 1)
        b.append(fb.eta(frame, s, every, kernel=kernel) / base - 1)
    return np.array(a), np.array(b)


def shift_panel(fields, out, name, shade=False):
    (kernel,) = FIGURE_KERNELS[name]
    a, b = imposed_shift(fields, kernel=kernel)
    fig, ax = plt.subplots(figsize=(3.4, 2.6))
    ax.plot(fields, 100 * a, "-", color=BLUE, lw=1.4, label="Soft manifold")
    ax.plot(fields, 100 * b, "--", color=RED, lw=1.4, label="Every mode")
    ax.axhline(0, color=GREY, lw=0.8, ls=":")
    if shade:
        ax.axvspan(fb.MEASURED_MAX_KV_CM, fields.max(), color="0.92", lw=0)
        ax.text(30, 100 * b.min() * 0.35, "beyond the\nmeasured range", ha="center", fontsize=7, color=GREY)
    else:
        ax.set_xticks([0, 3, 6, 9])
    ax.set_xlabel("Field $E$ (kV/cm)")
    ax.set_ylabel(r"$\Delta\eta_{xy}/\eta_{xy}(0)$ at 300 K (%)")
    ax.legend(fontsize=7, frameon=False, loc="lower left")
    tidy(ax)
    save(fig, out, name)


def fig4(out):
    shift_panel(np.linspace(0, 9, 46), out, "fig4_imposed_shift_300K")
    shift_panel(np.linspace(0, 50, 51), out, "figS1_imposed_shift_50kV", shade=True)


def fig5(out):
    cur = pd.read_csv(P / "cancellation_curve.csv", comment="#")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.6))
    low = cur[cur.regime == "low_T_sector"]
    for field, c in ((3.4, BLUE), (9.0, RED)):
        for kernel, ls in zip(FIGURE_KERNELS["fig5_cancellation"], ("-", ":")):
            s = low[(low.field_kV_cm == field) & (low.kernel == kernel)].sort_values("width_ratio")
            ax1.plot(s.width_ratio, s.ell, ls, color=c, lw=1.3, label=f"{field:g} kV/cm, {kernel}")
    ax1.axhline(1, color=GREY, lw=0.8, ls=":")
    ax1.axvline(1, color=GREY, lw=0.8, ls=":")
    ax1.set_xlabel(r"Width ratio $\Gamma(E)/\Gamma(0)$")
    ax1.set_ylabel(r"Coupling multiplier $\ell$")
    ax1.legend(fontsize=6, frameon=False, loc="upper left")
    ax1.set_title(r"(a)  $xy$ sector, 15 K, central", loc="left", fontsize=9)
    hi = cur[cur.regime == "300K_imposed_shift"]
    for kernel, ls in zip(FIGURE_KERNELS["fig5_cancellation"], ("-", ":")):
        s = hi[hi.kernel == kernel].sort_values("width_ratio")
        ax2.plot(s.width_ratio, 100 * (s.ell - 1), ls, color=PURPLE, lw=1.3, label=kernel)
    ax2.axhline(0, color=GREY, lw=0.8, ls=":")
    ax2.axvline(1, color=GREY, lw=0.8, ls=":")
    ax2.set_xlabel(r"Width ratio $\Gamma(E)/\Gamma(0)$ (every mode)")
    ax2.set_ylabel(r"$100(\ell-1)$ (%)")
    ax2.legend(fontsize=6, frameon=False, loc="upper left")
    ax2.set_title("(b)  300 K, every mode, 9 kV/cm", loc="left", fontsize=9)
    for ax in (ax1, ax2):
        tidy(ax)
    save(fig, out, "fig5_cancellation")


def main(argv):
    out = Path(argv[1]) if len(argv) > 1 else REPO / "figures"
    out.mkdir(parents=True, exist_ok=True)
    for fig in (fig1, fig3, fig4, fig5):
        fig(out)
    print(out)


if __name__ == "__main__":
    main(sys.argv)
