"""Read Jacobsen et al., Phys. Rev. B 110, 054302 (2024), Fig. 4 and Fig. 5(a,b) from their vector drawings.

The figure files of the arXiv source (references/jacobsen_2024/src/Fig4.pdf, Fig5.pdf) and the same figures on page 4
of the published PDF (references/jacobsen_2024/published/) contain no raster images: markers, error bars, tick marks
and curves are drawing paths with exact page coordinates. This script

1. builds a linear data-to-page transform per axis from the tick marks (paths) and their labels, and checks the
   residual of every tick (< 0.2 % of the axis span);
2. identifies the data markers by fill or stroke colour and shape, and the error bars as the line segments that
   start at the marker position (each error bar is drawn as two halves from the data point, so the shared start
   point is the data point itself);
3. writes the values into data/literature/STO/jacobsen_2024/*.csv (method = vector_extraction), compares the arXiv
   and published extractions point by point, and draws overlay checks to figures/check_jacobsen_overlay_*.png.

Tick labels: Fig. 4 has them as text in both versions. Fig. 5 draws them as glyph outlines in both versions, so the
label values (0, 2, 4, 6, 8 kV/cm; 0, 2, 4, 6 meV; 17 ... 21 meV) are taken from the rendered figure and checked for
internal consistency through the glyph shapes (equal digits must have identical outlines on both axes).

The upper (H,H,2) axis of Fig. 4 has tick marks at the lower-axis positions but no labels. The 9 kV/cm points are
therefore stored with their reading on the lower-axis scale and flagged; no (H,H,2) scale is assumed.

Run with the optional dependency group: uv run --group extract python scripts/extract_jacobsen_vector.py
"""

import hashlib
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pymupdf  # noqa: E402
from scipy.optimize import curve_fit  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SRC = REPO / "references" / "jacobsen_2024" / "src"
PUB_DIR = REPO / "references" / "jacobsen_2024" / "published"
OUT_DIR = REPO / "data" / "literature" / "STO" / "jacobsen_2024"
LOG = REPO / "data" / "processed" / "jacobsen_vector_extraction_log.csv"
CURVES = REPO / "data" / "processed" / "jacobsen_fig4_curve_fits.csv"
FIGS = REPO / "figures"

GRAY = (0.149, 0.149, 0.149)
BLUE = (0.0, 0.447, 0.741)
GREEN = (0.467, 0.674, 0.188)
RED = (0.635, 0.078, 0.184)
BLACK = (0.0, 0.0, 0.0)
SERIES = {  # Fig. 4: colour, marker test, field (kV/cm), direction
    "0": (BLUE, lambda d: d["type"] == "f" and _col(d.get("fill"), BLUE) and len(d["items"]) == 8, 0.0, "H0_2"),
    "3.4": (GREEN, lambda d: _col(d.get("color"), GREEN) and ((d["type"] == "fs" and len(d["items"]) == 4)
                                                          or (d["type"] == "s" and d["items"][0][0] == "re")),
            3.4, "H0_2"),  # square: closed path (arXiv) or stroked rectangle (published)
    "6.8": (RED, lambda d: d["type"] == "fs" and _col(d.get("color"), RED) and len(d["items"]) == 3, 6.8, "H0_2"),
    "9": (BLACK, lambda d: d["type"] == "fs" and _col(d.get("fill"), BLACK) and len(d["items"]) == 3, 9.0, "HH_2"),
}
FIG5_LABELS = {"a": [0, 2, 4, 6], "b": [17, 18, 19, 20, 21], "x": [0, 2, 4, 6, 8]}
TICK_TOL = 0.002  # fraction of axis span
QUANTA = 3  # published-file coordinate quanta (0.001 pt) allowed in the arXiv/published comparison
INSTRUMENT = {3.4: "TASP", 4.5: "EIGER", 6.8: "TASP", 9.0: "EIGER"}
NOMINAL = (0.0, 3.4, 4.5, 6.8, 9.0)  # field values named in the text; the plotted abscissa is V/d (e.g. 2 kV / 2.2 mm)


def nominal(field):
    best = min(NOMINAL, key=lambda f: abs(f - field))
    if abs(best - field) > 0.2:
        raise SystemExit(f"STOP: plotted field {field:.3f} kV/cm matches no field named in the text")
    return best


def _col(c, ref, tol=0.01):
    return c is not None and len(c) == 3 and all(abs(a - b) < tol for a, b in zip(c, ref))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _segments(drawings, colour=None):
    out = []
    for d in drawings:
        if len(d["items"]) == 1 and d["items"][0][0] == "l" and (colour is None or _col(d.get("color"), colour)):
            p, q = d["items"][0][1], d["items"][0][2]
            out.append((p.x, p.y, q.x, q.y))
    return out


def _inside(d, clip):
    # coordinate test: horizontal and vertical lines have degenerate (empty) rectangles, which Rect.intersects rejects
    r = d["rect"]
    return clip is None or (r.x1 >= clip.x0 and r.x0 <= clip.x1 and r.y1 >= clip.y0 and r.y0 <= clip.y1)


class Axis:
    """Linear map value = a + b * page_coordinate from tick positions and values; residual as fraction of span."""

    def __init__(self, positions, values, name):
        self.positions, self.values, self.name = np.asarray(positions, float), np.asarray(values, float), name
        if len(self.positions) != len(self.values) or len(self.values) < 2:
            raise SystemExit(f"STOP: axis {name}: {len(self.positions)} ticks for {len(self.values)} labels")
        self.b, self.a = np.polyfit(self.positions, self.values, 1)
        span = np.ptp(self.values)
        self.residual = float(np.max(np.abs(self.a + self.b * self.positions - self.values)) / span)
        if self.residual > TICK_TOL:
            raise SystemExit(f"STOP: axis {name}: tick residual {self.residual:.2e} of span exceeds {TICK_TOL}")

    def __call__(self, x):
        return self.a + self.b * np.asarray(x, float)

    def inverse(self, v):
        return (np.asarray(v, float) - self.a) / self.b


# ---------------------------------------------------------------------------------------------------------- Fig. 5

def _glyphs_near(drawings, axis_positions, coord, side_limit, clip):
    """Number of path items of the gray filled glyph nearest to each tick (signature of the label outline)."""
    sig = []
    glyphs = [d for d in drawings if d["type"] == "f" and _col(d.get("fill"), GRAY) and _inside(d, clip)
              and side_limit(d["rect"])]
    for pos in axis_positions:
        best = min(glyphs, key=lambda d: abs((d["rect"].y0 + d["rect"].y1) / 2 - pos) if coord == "y"
                   else abs((d["rect"].x0 + d["rect"].x1) / 2 - pos))
        sig.append(len(best["items"]))
    return sig


def extract_fig5(page, clip, label):
    drawings = [d for d in page.get_drawings() if _inside(d, clip)]
    gray = _segments(drawings, GRAY)
    width = max(abs(x1 - x0) for x0, y0, x1, y1 in gray)
    frames = sorted({round(y0, 2) for x0, y0, x1, y1 in gray if abs(y1 - y0) < 1e-6 and abs(x1 - x0) > 0.8 * width})
    if len(frames) != 6:
        raise SystemExit(f"STOP: {label} Fig. 5: {len(frames)} frame lines, expected 6 (three panels)")
    panels = {"a": frames[0:2], "b": frames[2:4], "c": frames[4:6]}
    # x labels sit under panel c: glyph signatures for the 0, 2, 4, 6, 8 labels
    left_c = min(min(x0, x1) for x0, y0, x1, y1 in gray if abs(y1 - y0) < 1e-6 and abs(round(y0, 2) - frames[5]) < 0.01)
    xt_c = sorted(x0 for x0, y0, x1, y1 in gray if abs(x1 - x0) < 1e-6 and abs(y1 - y0) < 0.05 * width
                  and abs(max(y0, y1) - frames[5]) < 0.02)
    x_sig = _glyphs_near(drawings, xt_c, "x", lambda r: r.y0 > frames[5], clip)
    rows, log, axes = [], [], {}
    for name in ("a", "b"):
        top, bottom = panels[name]
        horiz = [s for s in gray if abs(s[1] - s[3]) < 1e-6]
        left = min(min(s[0], s[2]) for s in horiz if abs(s[1] - bottom) < 0.01 and abs(s[2] - s[0]) > 0.8 * width)
        yt = sorted({round(s[1], 3) for s in horiz if abs(abs(s[2] - s[0])) < 0.05 * width
                     and abs(min(s[0], s[2]) - left) < 0.02 and top - 0.02 <= s[1] <= bottom + 0.02}, reverse=True)
        xt = sorted({round(s[0], 3) for s in gray if abs(s[0] - s[2]) < 1e-6 and abs(s[1] - s[3]) < 0.05 * width
                     and abs(max(s[1], s[3]) - bottom) < 0.02})
        xaxis = Axis(xt, FIG5_LABELS["x"], f"{label} 5({name}) x")
        yaxis = Axis(yt, FIG5_LABELS[name], f"{label} 5({name}) y")
        axes[name] = (xaxis, yaxis)
        y_sig = _glyphs_near(drawings, yt[:len(FIG5_LABELS[name]) - (name == "b")], "y", lambda r: r.x1 < left, clip)
        markers = [d for d in drawings if d["type"] == "f" and _col(d.get("fill"), BLUE) and len(d["items"]) == 4
                   and top < (d["rect"].y0 + d["rect"].y1) / 2 < bottom]
        black = [s for s in _segments(drawings, BLACK) if abs(s[0] - s[2]) < 1e-6]
        if len(markers) != 6:
            raise SystemExit(f"STOP: {label} Fig. 5({name}): {len(markers)} markers, expected 6")
        for m in markers:
            cx, cy = (m["rect"].x0 + m["rect"].x1) / 2, (m["rect"].y0 + m["rect"].y1) / 2
            size = m["rect"].width
            halves, clipped = [], []
            for s in black:
                if abs(s[0] - cx) < 0.02 * size and abs(s[1] - cy) < 0.02 * size:
                    half = abs(s[3] - s[1])
                    end = s[3]
                    (clipped if min(abs(end - top), abs(end - bottom)) < 0.05 else halves).append(half)
            if not halves:
                raise SystemExit(f"STOP: {label} Fig. 5({name}): marker at {cx:.2f},{cy:.2f} without error bar")
            err = float(np.mean(halves)) * abs(yaxis.b)
            note = "upper half of error bar clipped at axis frame; error from the lower half" if clipped else ""
            rows.append({"panel": name, "field_kV_cm": float(xaxis(cx)), "value_meV": float(yaxis(cy)),
                         "err_meV": err, "note": note, "px": cx, "py": cy,
                         "half_asym": float(np.ptp(halves)) * abs(yaxis.b) if len(halves) > 1 else np.nan})
        log += [{"source": label, "panel": f"5({name})", "axis": "x", "ticks": len(xt),
                 "residual_frac_span": xaxis.residual, "label_source": "glyph outlines; values read from render",
                 "glyph_signature": " ".join(map(str, x_sig)), "points": 6},
                {"source": label, "panel": f"5({name})", "axis": "y", "ticks": len(yt),
                 "residual_frac_span": yaxis.residual, "label_source": "glyph outlines; values read from render",
                 "glyph_signature": " ".join(map(str, y_sig)), "points": 6}]
        if name == "a" and y_sig != x_sig[:4]:
            raise SystemExit(f"STOP: {label} Fig. 5: label glyphs 0,2,4,6 differ between axes ({y_sig} vs {x_sig})")
    return pd.DataFrame(rows), log, axes


# ---------------------------------------------------------------------------------------------------------- Fig. 4

def _numeric_words(page, clip):
    out = {}
    for w in page.get_text("words", clip=clip):
        try:
            out[(round(w[0], 1), round(w[1], 1))] = (float(w[4].replace("−", "-")), w)
        except ValueError:
            pass
    return list(out.values())


def extract_fig4(page, clip, label):
    drawings = [d for d in page.get_drawings() if _inside(d, clip)]
    gray = _segments(drawings, GRAY)
    width = max(abs(s[2] - s[0]) for s in gray)
    horiz = [s for s in gray if abs(s[1] - s[3]) < 1e-6]
    vert = [s for s in gray if abs(s[0] - s[2]) < 1e-6]
    frame_y = sorted({round(s[1], 3) for s in horiz if abs(s[2] - s[0]) > 0.8 * width})
    top, bottom = frame_y[0], frame_y[-1]
    height = bottom - top
    left = min(s[0] for s in vert if abs(s[3] - s[1]) > 0.8 * height)
    xt = sorted({round(s[0], 3) for s in vert if abs(s[3] - s[1]) < 0.05 * height and abs(max(s[1], s[3]) - bottom) < 0.02})
    xt_top = sorted({round(s[0], 3) for s in vert if abs(s[3] - s[1]) < 0.05 * height and abs(min(s[1], s[3]) - top) < 0.02})
    yt = sorted({round(s[1], 3) for s in horiz if abs(s[2] - s[0]) < 0.05 * width and abs(min(s[0], s[2]) - left) < 0.02},
                reverse=True)
    words = _numeric_words(page, clip)
    xlab = sorted((w[0] + w[2]) / 2 for v, w in words if w[1] > bottom)
    xval = [v for v, w in sorted(((v, w) for v, w in words if w[1] > bottom), key=lambda vw: vw[1][0])]
    ylab = {}
    for v, w in words:
        if w[2] < left and top - 5 < (w[1] + w[3]) / 2 < bottom + 5:
            ylab[round((w[1] + w[3]) / 2, 1)] = v
    yval = [ylab[k] for k in sorted(ylab, reverse=True)]
    upper_labels = [v for v, w in words if w[3] < top]
    xaxis = Axis(xt, xval, f"{label} 4 x")
    yaxis = Axis(yt[:len(yval)], yval, f"{label} 4 y")
    if np.max(np.abs(np.asarray(xlab) - np.asarray(xt))) > 0.15 * np.mean(np.diff(xt)):
        raise SystemExit(f"STOP: {label} Fig. 4: x labels not aligned with ticks")
    rows = []
    for key, (colour, is_marker, field, direction) in SERIES.items():
        segs = [s for s in _segments(drawings, colour) if abs(s[1] - s[3]) < 1e-6 and abs(s[2] - s[0]) < 0.2 * width]
        groups = []  # cluster start points within 0.01 pt (the published file rounds coordinates to about 1e-3 pt)
        for s in segs:
            for g in groups:
                if abs(g[0] - s[0]) < 0.01 and abs(g[1] - s[1]) < 0.01:
                    g[2].append(abs(s[2] - s[0]))
                    break
            else:
                groups.append((s[0], s[1], [abs(s[2] - s[0])]))
        anchors = {(g[0], g[1]): g[2] for g in groups if len(g[2]) == 2}
        markers = [d for d in drawings if is_marker(d)]
        if len(markers) != len(anchors):
            raise SystemExit(f"STOP: {label} Fig. 4 {key} kV/cm: {len(markers)} markers vs {len(anchors)} error-bar anchors")
        for (ax, ay), halves in anchors.items():
            hit = [m for m in markers if pymupdf.Rect(m["rect"]).contains(pymupdf.Point(ax, ay))]
            if len(hit) != 1:
                raise SystemExit(f"STOP: {label} Fig. 4 {key} kV/cm: anchor {ax},{ay} matches {len(hit)} markers")
            note = ""
            if direction == "HH_2":
                note = ("upper (H,H,2) axis has ticks at the lower-axis positions but no labels; q_rlu is the reading on "
                        "the lower (H,0,2) axis scale; the (H,H,2) scale is not stated in the figure")
            rows.append({"field_kV_cm": field, "direction": direction, "q_rlu": float(xaxis(ax)),
                         "energy_meV": float(yaxis(ay)), "q_err_rlu": float(np.mean(halves)) * abs(xaxis.b),
                         "note": note, "px": ax, "py": ay, "half_asym": abs(halves[0] - halves[1]) * abs(xaxis.b)})
    curves = {}
    for key, (colour, *_rest) in SERIES.items():
        poly = [d for d in drawings if d["type"] == "s" and _col(d.get("color"), colour) and len(d["items"]) > 100]
        if poly:
            d = max(poly, key=lambda d: len(d["items"]))
            pts = np.array([[it[1].x, it[1].y] for it in d["items"]] + [[d["items"][-1][2].x, d["items"][-1][2].y]])
            curves[key] = np.column_stack([xaxis(pts[:, 0]), yaxis(pts[:, 1])])
    log = [{"source": label, "panel": "4", "axis": "x", "ticks": len(xt), "residual_frac_span": xaxis.residual,
            "label_source": "text", "glyph_signature": "", "points": len(rows)},
           {"source": label, "panel": "4", "axis": "y", "ticks": len(yt), "residual_frac_span": yaxis.residual,
            "label_source": "text", "glyph_signature": "", "points": len(rows)},
           {"source": label, "panel": "4", "axis": "x upper (H,H,2)", "ticks": len(xt_top),
            "residual_frac_span": np.nan, "label_source": f"none ({len(upper_labels)} labels)",
            "glyph_signature": "tick positions equal lower axis" if np.allclose(xt_top, xt, atol=0.01) else "differ",
            "points": 0}]
    return pd.DataFrame(rows), log, curves, (xaxis, yaxis)


# ---------------------------------------------------------------------------------------------------- curve fits

def _eq2(h, delta, C, Dk):
    return delta / 2 + np.sqrt((delta / 2) ** 2 + (C * np.sin(Dk * np.abs(h))) ** 2)


def fit_curves(curves, label):
    """Fit Eq. (2) to the drawn fit curves. Dk = D * 2 pi / a per unit of the plotted abscissa (r.l.u.)."""
    rows = []
    for key, xy in curves.items():
        popt, pcov = curve_fit(_eq2, xy[:, 0], xy[:, 1], p0=[2.0, 18.0, 20.0])
        resid = _eq2(xy[:, 0], *popt) - xy[:, 1]
        rows.append({"source": label, "curve_kV_cm": float(key), "n_vertices": len(xy),
                     "h_min": xy[:, 0].min(), "h_max": xy[:, 0].max(), "delta_meV": popt[0], "C_meV": abs(popt[1]),
                     "C_err_meV": float(np.sqrt(pcov[1, 1])), "Dk_per_rlu": popt[2],
                     "Dk_err_per_rlu": float(np.sqrt(pcov[2, 2])), "Dk_over_sqrt2_pi": popt[2] / (np.sqrt(2) * np.pi),
                     "D_A_if_lower_axis": popt[2] * 3.89 / (2 * np.pi),
                     "max_abs_resid_meV": float(np.max(np.abs(resid)))})
    return rows


# ------------------------------------------------------------------------------------------------------- overlay

def overlay(page, clip, points, axes_list, out):
    zoom = 4
    pix = page.get_pixmap(matrix=pymupdf.Matrix(zoom, zoom), clip=clip)
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    ox, oy = (clip.x0, clip.y0) if clip is not None else (0, 0)
    fig, ax = plt.subplots(figsize=(pix.width / 200, pix.height / 200), dpi=200)
    ax.imshow(img)
    for px, py in points:
        ax.plot((px - ox) * zoom, (py - oy) * zoom, "+", color="magenta", ms=10, mew=1.2)
    ax.set_axis_off()
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------------------------------------- main

def _published():
    files = sorted(PUB_DIR.glob("*.pdf"))
    return files[0] if len(files) == 1 else None


def main():
    FIGS.mkdir(exist_ok=True)
    fig4_file, fig5_file = SRC / "Fig4.pdf", SRC / "Fig5.pdf"
    p4, p5 = pymupdf.open(fig4_file)[0], pymupdf.open(fig5_file)[0]
    f5, log5, ax5 = extract_fig5(p5, None, "arXiv")
    f4, log4, curves, ax4 = extract_fig4(p4, None, "arXiv")
    overlay(p5, None, f5[["px", "py"]].to_numpy(), None, FIGS / "check_jacobsen_overlay_fig5_arxiv.png")
    overlay(p4, None, f4[["px", "py"]].to_numpy(), None, FIGS / "check_jacobsen_overlay_fig4_arxiv.png")
    logs = log5 + log4
    curve_rows = fit_curves(curves, "arXiv")

    pub = _published()
    f5p = f4p = ax5p = ax4p = None
    if pub is not None:
        page = pymupdf.open(pub)[3]
        clip4, clip5 = pymupdf.Rect(330, 50, 560, 222), pymupdf.Rect(330, 440, 560, 712)
        f5p, l5p, ax5p = extract_fig5(page, clip5, "published")
        f4p, l4p, curves_p, ax4p = extract_fig4(page, clip4, "published")
        logs += l5p + l4p
        curve_rows += fit_curves(curves_p, "published")
        overlay(page, clip5, f5p[["px", "py"]].to_numpy(), None, FIGS / "check_jacobsen_overlay_fig5_published.png")
        overlay(page, clip4, f4p[["px", "py"]].to_numpy(), None, FIGS / "check_jacobsen_overlay_fig4_published.png")

    log = pd.DataFrame(logs)

    def tolerance(arx, pub):
        """Agreement tolerance in data units for one axis: the larger of the axis-fit residuals of the two files and
        QUANTA coordinate quanta (0.001 pt) of the published file, which stores coordinates to three decimals."""
        literal = max(arx.residual, pub.residual) * np.ptp(arx.values)
        return literal, max(literal, QUANTA * 0.001 * abs(pub.b))

    def compare(a, b, keys, cols, axis_of, panel):
        a = a.sort_values(keys).reset_index(drop=True)
        if b is None:
            return a, [""] * len(a), {}, 0
        b = b.sort_values(keys).reset_index(drop=True)
        if len(a) != len(b):
            raise SystemExit(f"STOP: {panel}: {len(a)} arXiv points vs {len(b)} published points")
        ok = np.ones(len(a), bool)
        literal_ok = np.ones(len(a), bool)
        diffs = {}
        for c in cols:
            lit, tol = tolerance(*axis_of[c])
            d = np.abs(a[c] - b[c]).to_numpy()
            ok &= d <= tol
            literal_ok &= d <= lit
            diffs[c] = (float(d.max()), lit, tol)
        verdict = np.where(ok, "vector_match", "differs")
        return a, verdict, diffs, int((~literal_ok).sum())

    out = {}
    comparisons = {}
    for name, fname, col, err in (("a", "fig5a_gap_vs_field.csv", "delta_meV", "delta_err_meV"),
                                  ("b", "fig5b_C_vs_field.csv", "C_meV", "C_err_meV")):
        a = f5[f5.panel == name]
        b = f5p[f5p.panel == name] if f5p is not None else None
        axis_of = None
        if ax5p is not None:
            (xa, ya), (xp, yp) = ax5[name], ax5p[name]
            axis_of = {"field_kV_cm": (xa, xp), "value_meV": (ya, yp), "err_meV": (ya, yp)}
        a, verdict, diffs, n_literal = compare(a, b, ["field_kV_cm", "value_meV"], ["field_kV_cm", "value_meV", "err_meV"],
                                               axis_of, f"5({name})")
        comparisons[f"5({name})"] = (diffs, n_literal)
        table = pd.DataFrame({"field_kV_cm": a.field_kV_cm, col: a.value_meV, err: a.err_meV})
        inst, notes = [], []
        zero = a[np.isclose(a.field_kV_cm, 0, atol=0.05)].sort_values("value_meV")
        for i, r in a.iterrows():
            if abs(r.field_kV_cm) < 0.05:
                if name == "a":
                    tag = "TASP" if r.value_meV == zero.value_meV.min() else "EIGER"
                    why = ("zero-field instrument inferred, not stated: the 0 kV/cm curve of Fig. 4 (TASP points) has "
                           "its minimum at the lower value")
                else:
                    tag = "TASP" if r.value_meV == zero.value_meV.max() else "EIGER"
                    why = ("zero-field instrument inferred, not stated: the connecting line of Fig. 5(b) starts at "
                           "this point as the line of Fig. 5(a) starts at the inferred TASP point; see also "
                           "data/processed/jacobsen_fig4_curve_fits.csv")
                inst.append(tag)
                notes.append(f"{tag}? {why}" + (f"; {r.note}" if r.note else ""))
            else:
                inst.append(INSTRUMENT[nominal(r.field_kV_cm)])
                notes.append(r.note)
        table.insert(1, "field_nominal_kV_cm", [nominal(f) for f in table.field_kV_cm])
        table["instrument"], table["note"] = inst, notes
        table["method"] = "vector_extraction"
        table["verified_against_published"] = verdict
        out[fname] = table

    a = f4.copy()
    b = f4p
    axis_of = None
    if ax4p is not None:
        axis_of = {"q_rlu": (ax4[0], ax4p[0]), "q_err_rlu": (ax4[0], ax4p[0]), "energy_meV": (ax4[1], ax4p[1])}
    a, verdict, diffs, n_literal = compare(a, b, ["field_kV_cm", "energy_meV", "q_rlu"], ["q_rlu", "energy_meV", "q_err_rlu"],
                                           axis_of, "4")
    comparisons["4"] = (diffs, n_literal)
    table = a[["field_kV_cm", "direction", "q_rlu", "energy_meV", "q_err_rlu", "note"]].copy()
    table["field_kV_cm"] = table.field_kV_cm.map(nominal)  # legend value; Fig. 4 gives no field axis
    table["method"] = "vector_extraction"
    table["verified_against_published"] = verdict
    out["fig4_dispersion.csv"] = table

    headers = {
        "fig5a_gap_vs_field.csv": "Fig. 5(a): TO gap Delta (polarisation parallel to E) vs [001] field, T = 2 K.",
        "fig5b_C_vs_field.csv": "Fig. 5(b): dispersion amplitude C of Eq. (2) vs [001] field, T = 2 K.",
        "fig4_dispersion.csv": "Fig. 4: TO dispersion, polarisation parallel to E, T = 2 K (points only).",
    }
    extra = {
        "fig5a_gap_vs_field.csv": "# field_kV_cm: plotted abscissa (V/d); field_nominal_kV_cm: value named in the text.\n# delta_err_meV: half length of the plotted error bar. instrument: README mapping; zero-field rows inferred (see note).\n",
        "fig5b_C_vs_field.csv": "# field_kV_cm: plotted abscissa (V/d); field_nominal_kV_cm: value named in the text.\n# C_err_meV: half length of the plotted error bar. instrument: README mapping; zero-field rows inferred (see note).\n",
        "fig4_dispersion.csv": ("# Points are approximate peak positions from two-Gaussian fits (figure caption), not the global-fit curves.\n"
                                "# direction: H0_2 = (H,0,2) (0, 3.4, 6.8 kV/cm, TASP); HH_2 = (H,H,2) (9 kV/cm, EIGER), read on the\n"
                                "# lower-axis scale because the upper axis is unlabelled (see note). q_err_rlu: half length of the error bar.\n"),
    }
    for fname, table in out.items():
        path = OUT_DIR / fname
        with path.open("w", encoding="utf-8") as handle:
            handle.write(f"# Jacobsen et al., Phys. Rev. B 110, 054302 (2024), {headers[fname]}\n")
            handle.write("# Read from the vector drawing of the arXiv figure file by scripts/extract_jacobsen_vector.py;\n"
                         "# verified_against_published: same extraction on the published PDF (README.md).\n")
            handle.write(extra[fname])
            table.to_csv(handle, index=False, float_format="%.6g")

    log.to_csv(LOG, index=False, float_format="%.3g")
    pd.DataFrame(curve_rows).to_csv(CURVES, index=False, float_format="%.6g")
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(log.to_string(index=False))
        for fname, table in out.items():
            print(fname)
            print(table.drop(columns=["note"]).to_string(index=False))
        print("arXiv vs published: per column (max |difference|, axis-residual tolerance, tolerance used); points"
              " outside the axis-residual tolerance alone:")
        for k, (d, n) in comparisons.items():
            print(k, {c: tuple(f"{v:.2e}" for v in t) for c, t in d.items()}, n)
        print(pd.DataFrame(curve_rows).to_string(index=False))
    print("figure files:", fig4_file.name, sha256(fig4_file), fig5_file.name, sha256(fig5_file))
    if pub is not None:
        print("published:", pub.name, sha256(pub))


if __name__ == "__main__":
    sys.exit(main())
