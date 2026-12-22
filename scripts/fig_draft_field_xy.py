"""Draft figure: field-induced change of eta_xyxy in the two regimes where this repository determines it.

Left: low-temperature near-Gamma xy sector (data/processed/field_sector_xy.csv), valid points only, stress kernel;
line = "landau" (central) case, band = from the "zero" to the "parallel" perpendicular case; solid = Jacobsen
velocity (central), dashed = Yamada-Shirane velocity. Right: 300 K bound from the finite-mesh model of the zero-field
study (data/processed/field_bound_mesh.csv), |Delta eta / eta| for (a) soft manifold and (b) all modes; open markers
beyond the measured field range. 50-250 K is not determined (data/processed/README.md).

Output: figures/draft_field_xy.png (not committed).
"""

from pathlib import Path

import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
LOW = REPO / "data" / "processed" / "field_sector_xy.csv"
HIGH = REPO / "data" / "processed" / "field_bound_mesh.csv"
OUT = REPO / "figures" / "draft_field_xy.png"
STYLE = {"Jacobsen_D_central": "-", "Yamada_Shirane_100": "--"}


def main():
    low = pd.read_csv(LOW, comment="#")
    low = low[low.valid & (low.kernel == "stress")]
    high = pd.read_csv(HIGH, comment="#")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.2))
    temps = sorted(low.T_K.unique())
    colors = plt.cm.viridis([i / max(len(temps) - 1, 1) for i in range(len(temps))])
    for color, T in zip(colors, temps):
        for vsrc, ls in STYLE.items():
            sub = low[(low.T_K == T) & (low.v_source == vsrc)]
            if sub.empty:
                continue
            piv = sub.pivot_table(index="field_kV_cm", columns="case", values="delta_eta_rel")
            ax1.plot(piv.index, 100 * piv["landau"], ls, color=color,
                     label=f"{T:g} K" if vsrc == "Jacobsen_D_central" else None)
            if vsrc == "Jacobsen_D_central":
                ax1.fill_between(piv.index, 100 * piv["zero"], 100 * piv["parallel"], color=color, alpha=0.15, lw=0)
    ax1.set_xlabel("E (kV/cm)")
    ax1.set_ylabel(r"$\Delta\eta/\eta_{\rm sector}(0)$ (%)")
    ax1.set_title("xy sector, low T (valid points; stress kernel)", fontsize=10)
    ax1.legend(fontsize=8, title="solid: Jacobsen v; dashed: YS v", title_fontsize=7)
    for col, marker, label in (("rel_a_soft_stress", "o", "(a) soft manifold"), ("rel_b_all_stress", "s", "(b) all modes")):
        sub = high[high.field_kV_cm > 0]
        meas = sub[~sub.extrapolated_field]
        extra = sub[sub.extrapolated_field]
        line, = ax2.loglog(meas.field_kV_cm, 100 * meas[col].abs(), marker + "-", label=label)
        ax2.loglog(extra.field_kV_cm, 100 * extra[col].abs(), marker, mfc="none", color=line.get_color())
    ax2.set_xticks(list(high.field_kV_cm[high.field_kV_cm > 0]))
    ax2.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax2.set_xlabel("E (kV/cm)")
    ax2.set_ylabel(r"$|\Delta\eta/\eta|$ (%)")
    ax2.set_title("300 K bound, finite-mesh model (open: beyond measured E)", fontsize=10)
    ax2.legend(fontsize=8)
    fig.tight_layout()
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT, dpi=150)
    print(OUT)


if __name__ == "__main__":
    main()
