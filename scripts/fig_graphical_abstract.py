"""Graphical abstract: how xy and xz shear act on the polar soft modes under a [001] field (schematic).

Two panels with the same algebra as Fig. 2 (scripts/fig_selection_rules.py), drawn without panel labels or text
annotations so that the image reads at small size:
- xy shear splits the perpendicular doublet linearly, Delta_perp^2 +- k66 h_xy; the field-parallel mode is unchanged
  (dashed);
- xz shear mixes the x and z modes, lambda_pm = (A + B)/2 +- sqrt((A - B)^2/4 + k44^2 h_xz^2), with zero slope at
  h_xz = 0; the y mode is unchanged (dashed).
Arbitrary scales; no quadratic-in-strain entries. The image is 473 x 258 pixels at 100 dpi.

Usage: python scripts/fig_graphical_abstract.py [OUTDIR] (default figures/); writes graphical_abstract.png and .pdf.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fig_selection_rules import A, B, K66, REPO, eigen_xz  # noqa: E402

NAVY, RED, GREY, LIGHT = "#113856", "#b23e20", "#576978", "#95a6b2"
SIZE_IN, DPI = (4.73, 2.58), 100


def draw(out):
    """Write graphical_abstract.png and .pdf into out; return the PNG path."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    h = np.linspace(-0.8, 0.8, 401)
    fig = plt.figure(figsize=SIZE_IN, dpi=DPI)
    fig.text(0.5, 0.897, "Soft modes under a [001] electric field", ha="center", fontsize=14, weight="bold",
             color=NAVY)
    panels = (
        (r"$xy$ shear splits", B, (A + K66 * h, A - K66 * h)),
        (r" $xz$ shear mixes", A, eigen_xz(h)),
    )
    for n, (title, spectator, (low, high)) in enumerate(panels):
        ax = fig.add_axes([0.117 + 0.45 * n, 0.21, 0.398, 0.495])
        ax.set(xlim=(-0.8, 0.8), ylim=(0.46, 2.55), xticks=[-0.72, 0, 0.72], yticks=[])
        ax.set_xticklabels(["−", "0", "+"], color=GREY, fontsize=10)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(GREY)
        ax.axvline(0, ls=":", color=LIGHT)
        ax.axhline(spectator, ls="--", color=GREY, lw=1.4)
        ax.plot(h, low, color=NAVY, lw=2.2)
        ax.plot(h, high, color=RED, lw=2.2)
        ax.set_title(title, fontsize=12.5, pad=9, color=NAVY)
        ax.tick_params(axis="x", length=2)
        if n == 0:
            ax.set_ylabel("Squared frequency", color=NAVY, fontsize=10.5, labelpad=6)
    fig.text(0.54, 0.036, "Engineering shear", fontsize=11, color=NAVY, ha="center")
    png = out / "graphical_abstract.png"
    fig.savefig(png, dpi=DPI)
    fig.savefig(out / "graphical_abstract.pdf")
    plt.close(fig)
    return png


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "figures"
    print(draw(out))


if __name__ == "__main__":
    main()
