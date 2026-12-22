"""Shear selection rules in the analytic polar subspace under a [001] field (schematic figure).

Squared polar-mode frequencies versus engineering shear at fixed bias, for a dynamical matrix linear in strain with the
symmetry-allowed forms of src/efshear/symmetry.py (C4v):
(a) xy: the perpendicular doublet splits linearly, Delta_perp^2 +- k66 h_xy; z is unchanged (spectator, dashed).
(b) xz: the x, z block with squared frequencies A = Delta_perp^2, B = Delta_par^2 and off-diagonal k44 h_xz has
    lambda_pm = (A + B)/2 +- sqrt((A - B)^2/4 + k44^2 h_xz^2); both slopes vanish at h_xz = 0; y is unchanged
    (spectator, dashed).
Arbitrary scales; no quadratic-in-strain entries.

Usage: python scripts/fig_selection_rules.py [OUTDIR] (default figures/); writes fig2_selection_rules.png and .pdf.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
BLUE, RED, GREY = "#1b4f7a", "#b0472a", "#5f6b76"
A, B, K, K66 = 1.0, 2.0, 1.0, 0.6  # Delta_perp^2, Delta_par^2, couplings (arbitrary units)


def eigen_xz(h, a=A, b=B, k=K):
    """Squared frequencies of the x, z block under xz shear."""
    mean, half = 0.5 * (a + b), np.sqrt(0.25 * (a - b) ** 2 + (k * h) ** 2)
    return mean - half, mean + half


def draw(out):
    plt.rcParams.update({"font.size": 10, "axes.linewidth": 0.9, "mathtext.fontset": "dejavuserif"})
    h = np.linspace(-0.75, 0.75, 301)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 2.7), sharey=True)
    ax1.axhline(B, color=GREY, ls="--", lw=1.6)
    ax1.text(-0.7, B + 0.07, r"$z$  unchanged", color=GREY, fontsize=9)
    ax1.plot(h, A + K66 * h, color=BLUE, lw=2)
    ax1.plot(h, A - K66 * h, color=RED, lw=2)
    ax1.text(0.42, A + K66 * 0.42 + 0.12, r"$+k_{66}$", color=BLUE, fontsize=10)
    ax1.text(0.42, A - K66 * 0.42 - 0.27, r"$-k_{66}$", color=RED, fontsize=10)
    ax1.set_title(r"(a)  $xy$ shear splits the doublet", loc="left", fontsize=10)
    ax1.set_xlabel(r"Engineering shear $h_{xy}$")
    ax1.set_ylabel(r"Squared frequency $\omega^2$")
    lo, hi = eigen_xz(h)
    ax2.axhline(A, color=GREY, ls="--", lw=1.6)
    ax2.text(-0.7, A + 0.07, r"$y$  unchanged", color=GREY, fontsize=9)
    ax2.plot(h, hi, color=RED, lw=2)
    ax2.plot(h, lo, color=BLUE, lw=2)
    ax2.plot([0], [B], "o", ms=5, color=RED)
    ax2.plot([0], [A], "o", ms=5, color=BLUE)
    ax2.text(0, B + 0.38, r"$z$ at zero shear", color=RED, ha="center", fontsize=9)
    ax2.text(0, A - 0.55, r"$x$ at zero shear", color=BLUE, ha="center", fontsize=9)
    ax2.text(0, 0.5 * (A + B) + 0.05, r"Both slopes vanish at $h_{xz}=0$", ha="center", fontsize=9)
    ax2.set_title(r"(b)  $xz$ shear mixes two levels", loc="left", fontsize=10)
    ax2.set_xlabel(r"Engineering shear $h_{xz}$")
    for ax in (ax1, ax2):
        ax.axvline(0, color="0.7", lw=0.8, ls=":")
        ax.set_xticks([-0.6, 0, 0.6], ["−", "0", "+"])
        ax.set_yticks([A, B], [r"$\Delta_\perp^2$", r"$\Delta_\parallel^2$"])
        ax.set_ylim(A - 0.75, B + 0.6)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"fig2_selection_rules.{ext}", dpi=300)
    plt.close(fig)


def main(argv):
    out = Path(argv[1]) if len(argv) > 1 else REPO / "figures"
    out.mkdir(parents=True, exist_ok=True)
    draw(out)
    print(out)


if __name__ == "__main__":
    main(sys.argv)
