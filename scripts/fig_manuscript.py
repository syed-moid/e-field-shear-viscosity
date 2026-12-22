"""Draft manuscript figures, one script for all four (PNG, not committed).

Fig. 1  measured parallel gap vs field (Jacobsen et al. 2024, Fig. 5(a)) with the calibrated quantum-paraelectric
        model per instrument, and Omega(T) with the fitted and held-out data.
Fig. 2  shear selection rules under a [001] field: the allowed derivative forms in the polar triplet (schematic).
Fig. 3  low-temperature near-Gamma sector: xy change at valid points (perpendicular cases as a band, both
        velocities) and the validity test (cutoff spread) for xy and xz.
Fig. 4  300 K bound from the finite-mesh model of the zero-field study.

Inputs: data/literature/STO/jacobsen_2024, data/paper1/softmode_inputs_SrTiO3.csv,
data/literature/STO/yamada_shirane_1969/omega_T.csv and data/processed (field_sector_xy.csv, field_sector_xz.csv,
field_bound_mesh.csv). Usage: python scripts/fig_manuscript.py [OUTDIR] (default figures/).
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from efshear import landau_qpe as q  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
P = REPO / "data" / "processed"
JAC = REPO / "data" / "literature" / "STO" / "jacobsen_2024" / "fig5a_gap_vs_field.csv"
VOGT = REPO / "data" / "paper1" / "softmode_inputs_SrTiO3.csv"
YS = REPO / "data" / "literature" / "STO" / "yamada_shirane_1969" / "omega_T.csv"
COL = {"TASP": "#1f5fa8", "EIGER": "#c4572c"}
VNAME = {"Jacobsen_D_central": "Jacobsen $v$", "Yamada_Shirane_100": "Yamada–Shirane $v$"}
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.linewidth": 0.8})


def gap_curve(fields, a11, delta0):
    a1 = q.a1(2.0)
    return np.array([delta0 * np.sqrt(1 + 6 * a11 * q.polarisation(f, a1, a11) ** 2 / a1) for f in fields])


def fig1(out):
    jac = pd.read_csv(JAC, comment="#")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.9))
    fields = np.linspace(0, 10, 201)
    for inst, a11, ls in (("TASP", q.A11, "-"), ("EIGER", q.A11_EIGER, "--")):
        zero, rows = q.instrument_gaps(inst)
        sub = jac[jac.instrument == inst]
        ax1.errorbar(sub.field_kV_cm.clip(lower=0), sub.delta_meV, sub.delta_err_meV, fmt="o", ms=4, capsize=2,
                     color=COL[inst], label=f"{inst} (measured)")
        ax1.plot(fields, gap_curve(fields, a11, zero.delta_meV), ls, color=COL[inst], lw=1,
                 label=f"model, $a_{{11}}$({inst}), own zero")
    ax1.plot(fields, gap_curve(fields, q.A11, float(q.instrument_gaps("TASP")[0].delta_meV)), ":", color="0.4",
             lw=0)  # keeps the axis range identical between variants
    ax1.set_xlabel("$E$ (kV/cm)")
    ax1.set_ylabel(r"$\Delta_\parallel$ (meV), 2 K")
    ax1.legend(fontsize=7, frameon=False, loc="lower right")
    ax1.set_title("(a)", loc="left", fontsize=9)
    v = pd.read_csv(VOGT, comment="#")
    f1u = v[(v.quantity == "omega_F1u_cm1") & (v.T_K >= 110)]
    eu = v[(v.quantity == "omega_Eu_cm1") & (v.T_K < 105)]
    ys = pd.read_csv(YS, comment="#")
    ys = ys[(ys.material == "SrTiO3") & (ys.condition_direction == "q_0_TO_soft")]
    T = np.linspace(0.5, 300, 400)
    ax2.plot(T, q.omega_cm1(T), "k-", lw=1, label="calibrated model")
    ax2.plot(f1u.T_K, f1u.value_cm1, "s", ms=3, color="#1f5fa8", label="Vogt F$_{1u}$ (fit)")
    ax2.plot(eu.T_K, eu.value_cm1, "^", ms=3, color="#1f5fa8", mfc="none", label="Vogt E$_u$ (fit)")
    zero = q.instrument_gaps("TASP")[0]
    ax2.plot([2.0], [zero.delta_meV / q.MEV_PER_CM1], "o", ms=4, color="#1f5fa8", label="Jacobsen 2 K (fit)")
    ax2.errorbar(ys.T_K, ys.omega_meV / q.MEV_PER_CM1, ys.omega_uncertainty_meV / q.MEV_PER_CM1, fmt="o", ms=3,
                 mfc="none", color="#c4572c", capsize=1.5, label="Yamada–Shirane (held out)")
    ax2.set_xlabel("$T$ (K)")
    ax2.set_ylabel(r"$\Omega$ (cm$^{-1}$)")
    ax2.legend(fontsize=7, frameon=False, loc="lower right")
    ax2.set_title("(b)", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "fig1_gap_model.png", dpi=300)


def fig2(out):
    fig, axes = plt.subplots(1, 2, figsize=(6.0, 2.2))
    mats = {r"$K_{xy}^{\rm soft}=k_{66}$": [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
            r"$K_{xz}^{\rm soft}=k_{44}$": [[0, 0, 1], [0, 0, 0], [1, 0, 0]]}
    notes = [r"splits $\perp$ pair: slopes $\pm k_{66}$", r"couples $\parallel$ singlet to one $\perp$ member"]
    for ax, (title, m), note in zip(axes, mats.items(), notes):
        ax.imshow(np.abs(np.array(m)), cmap="Greys", vmin=0, vmax=1.6)
        for i in range(3):
            for j in range(3):
                ax.text(j, i, str(m[i][j]), ha="center", va="center", fontsize=10)
        ax.set_xticks(range(3), [r"$x\,(\perp)$", r"$y\,(\perp)$", r"$z\,(\parallel)$"])
        ax.set_yticks(range(3), [r"$x$", r"$y$", r"$z$"])
        ax.set_title(title, fontsize=9)
        ax.set_xlabel(note, fontsize=8)
    fig.suptitle(r"Polar triplet under $E\parallel[001]$ ($C_{4v}$); schematic, draft", fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "fig2_selection_rules.png", dpi=300)


def fig3(out):
    xy = pd.read_csv(P / "field_sector_xy.csv", comment="#")
    xz = pd.read_csv(P / "field_sector_xz.csv", comment="#")
    good = xy[xy.valid & (xy.kernel == "stress")]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.9))
    temps = sorted(good.T_K.unique())
    colors = plt.cm.viridis(np.linspace(0, 0.9, len(temps)))
    for c, T in zip(colors, temps):
        for vs, ls in (("Jacobsen_D_central", "-"), ("Yamada_Shirane_100", "--")):
            sub = good[(good.T_K == T) & (good.v_source == vs)]
            if sub.empty:
                continue
            piv = sub.pivot_table(index="field_kV_cm", columns="case", values="delta_eta_rel")
            ax1.plot(piv.index, 100 * piv["landau"], ls, color=c, lw=1, label=f"{T:g} K" if ls == "-" else None)
            if ls == "-":
                ax1.fill_between(piv.index, 100 * piv["zero"], 100 * piv["parallel"], color=c, alpha=0.12, lw=0)
    ax1.set_xlabel("$E$ (kV/cm)")
    ax1.set_ylabel(r"$\Delta\eta_{xy}/\eta_{\rm sector}(0)$ (%)")
    ax1.legend(fontsize=7, frameon=False, title="solid: Jacobsen $v$\ndashed: Yamada–Shirane $v$",
               title_fontsize=6, loc="lower left")
    ax1.set_title("(a) xy sector, valid points", loc="left", fontsize=9)
    for frame, label, marker in ((xy, "xy", "o"), (xz, "xz (pair term)", "s")):
        pts = frame.groupby(["T_K", "v_source"]).point_spread.first().reset_index()
        for vs, ls in (("Jacobsen_D_central", "-"), ("Yamada_Shirane_100", "--")):
            s = pts[pts.v_source == vs]
            ax2.semilogy(s.T_K, 100 * s.point_spread, marker + ls, ms=3, lw=1,
                         color="#1f5fa8" if label == "xy" else "#c4572c", label=f"{label}, {VNAME[vs]}")
    ax2.axhline(5, color="k", lw=0.8, ls=":")
    ax2.text(15, 5.4, "validity threshold 5 %", fontsize=7)
    ax2.set_xlabel("$T$ (K)")
    ax2.set_ylabel("cutoff spread of $\\Delta\\eta$ (%)")
    ax2.yaxis.set_major_formatter(ticker.FormatStrFormatter("%g"))
    ax2.legend(fontsize=6, frameon=False, loc="lower right")
    ax2.set_title("(b) validity test", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "fig3_lowT_sector.png", dpi=300)


def fig4(out):
    b = pd.read_csv(P / "field_bound_mesh.csv", comment="#")
    b = b[b.field_kV_cm > 0]
    fig, ax = plt.subplots(figsize=(3.4, 2.7))
    for col, m, lab in (("rel_a_soft_stress", "o", "(a) soft manifold"), ("rel_b_all_stress", "s", "(b) all modes")):
        meas, extra = b[~b.extrapolated_field], b[b.extrapolated_field]
        line, = ax.loglog(meas.field_kV_cm, 100 * meas[col].abs(), m + "-", ms=4, lw=1, label=lab)
        ax.loglog(extra.field_kV_cm, 100 * extra[col].abs(), m, ms=4, mfc="none", color=line.get_color())
    ax.set_xticks(list(b.field_kV_cm))
    ax.xaxis.set_major_formatter(ticker.FormatStrFormatter("%g"))
    ax.xaxis.set_minor_formatter(ticker.NullFormatter())
    ax.yaxis.set_major_formatter(ticker.FormatStrFormatter("%g"))
    ax.set_xlabel("$E$ (kV/cm)")
    ax.set_ylabel(r"$|\Delta\eta_{xy}/\eta_{xy}|$ (%), 300 K")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(out / "fig4_bound_300K.png", dpi=300)


def main(argv):
    out = Path(argv[1]) if len(argv) > 1 else REPO / "figures"
    out.mkdir(parents=True, exist_ok=True)
    for fig in (fig1, fig2, fig3, fig4):
        fig(out)
    print(out)


if __name__ == "__main__":
    main(sys.argv)
