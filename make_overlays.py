"""Overlay the generated values on Figure 5c of the article PDF (page 8).

Left: the figure as published. Right: the same figure with
  - every marker that replay.py reproduces circled in red,
  - the generated value (real and imaginary part of the R set.seed(123) program) drawn as a
    black cross; its page position comes from the same tick-mark calibration as replay.py,
  - markers that are not reproduced circled in grey (there are none in this figure),
  - each panel (St1-St7) labelled with its stream positions and constants.

Writes overlays/figure_5_overlay.png and overlays/figure_5_zoom_st5.png.
Needs PyMuPDF, NumPy and matplotlib. Reads the files that replay.py reads and writes
(axis_ticks.csv, the points CSV, compare.csv), so run replay.py first if compare.csv is missing.
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
NAME = "Microbial-Ecology-2024-PMC11082002-10.1007--s00248-024-02365-4-jacobian-eigenvalue-figure"
PDF = HERE / "sources" / "10.1007--s00248-024-02365-4.pdf"
PAGE = 7                       # page 8 of the PDF (0-based index)
OUT = HERE / "overlays"
ZOOM = 6                       # render scale (pixels per pt)
TOL = 3e-4                     # axis units, as in replay.py
RED = "#d62728"

# replay.py's constants per stage: real parts lo + (hi - lo) * u, imaginary parts 0.5 * z
LO = [-2.5, -1.0, -0.7, -2.3, -2.0, -1.5, -2.5]
HI = [1.5, 2.5, 4.0, 2.0, 1.5, 1.0, 1.5]
SD_IMAG = 0.5


def read_csv(name):
    return list(csv.DictReader(open(HERE / name, encoding="utf-8")))


def label(panel):
    """Stream positions (0-based draws after seeding; 12 uniforms, then 12 normals = 24 uniforms) and constants."""
    st = int(panel[2:]) - 1
    return (f"draws {36 * st}-{36 * st + 35}\n"
            f"real {LO[st]:g} + {HI[st] - LO[st]:g} u\n"
            f"imag {SD_IMAG:g} z")


def render(page, clip):
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def load():
    """One dict per extracted marker: page position, generated position, reproduced flag."""
    cal = {}
    ticks = read_csv("axis_ticks.csv")
    for key in sorted({(t["axis"], t["panel"]) for t in ticks}):
        sel = [t for t in ticks if (t["axis"], t["panel"]) == key]
        s, c = np.polyfit([float(t["value"]) for t in sel], [float(t["position_pt"]) for t in sel], 1)
        cal[key] = (c, s)                         # position_pt = c + s * value
    gen = {(r["panel"], int(r["point"])): r for r in read_csv("compare.csv")}
    rows = []
    for r in read_csv(f"{NAME}.csv"):
        k = (r["panel"], int(r["point"]))
        g = gen.get(k)
        row = {"panel": r["panel"], "point": k[1], "x": float(r["marker_x_pt"]), "y": float(r["marker_y_pt"]),
               "ok": False, "xg": None, "yg": None, "diff": None}
        if g is not None:
            dre = float(g["real_published"]) - float(g["real_generated"])
            dim = float(g["imag_published"]) - float(g["imag_generated"])
            row["ok"] = abs(dre) <= TOL and abs(dim) <= TOL
            cx, sx = cal[("real", "all")]
            cy, sy = cal[("imaginary", r["panel"])]
            row["xg"] = cx + sx * float(g["real_generated"])
            row["yg"] = cy + sy * float(g["imag_generated"])
            row["diff"] = max(abs(dre), abs(dim))
        rows.append(row)
    return rows


def main():
    OUT.mkdir(exist_ok=True)
    rows = load()
    sim = [r for r in rows if r["ok"]]
    other = [r for r in rows if not r["ok"]]
    page = fitz.open(PDF)[PAGE]

    # crop: all seven panels with axes, tick labels, "Imaginary"/"Real" titles; free page margin on the right for labels
    clip = fitz.Rect(368, 52, 560, 488)
    img = render(page, clip)
    ext = [clip.x0, clip.x1, clip.y1, clip.y0]

    w_in = 4.4
    h_in = w_in * clip.height / clip.width
    fig, axes = plt.subplots(1, 2, figsize=(2 * w_in + 0.2, h_in + 1.0), dpi=200)
    for ax in axes:
        ax.imshow(img, extent=ext, interpolation="lanczos")
        ax.set_xlim(clip.x0, clip.x1)
        ax.set_ylim(clip.y1, clip.y0)
        ax.axis("off")
    axes[0].set_title("Figure 5c as published", fontsize=10)
    axes[1].set_title(f"Figure 5c: {len(sim)} of {len(rows)} markers reproduced\n"
                      f"by R set.seed(123); runif(), rnorm()", fontsize=10)
    ax = axes[1]
    if other:
        ax.scatter([r["x"] for r in other], [r["y"] for r in other], s=60, facecolors="none",
                   edgecolors="0.45", linewidths=0.8)
    ax.scatter([r["x"] for r in sim], [r["y"] for r in sim], s=75, facecolors="none", edgecolors=RED, linewidths=1.0)
    ax.scatter([r["xg"] for r in sim], [r["yg"] for r in sim], s=34, marker="+", color="black", linewidths=0.8)
    for p in sorted({r["panel"] for r in sim}):
        grp = [r for r in sim if r["panel"] == p]
        ax.annotate(label(p), (516, float(np.mean([r["y"] for r in grp]))), ha="left", va="center",
                    fontsize=5.6, color=RED, linespacing=1.3,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=RED, lw=0.4, alpha=0.95))
    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec=RED, label="published marker, reproduced"),
        Line2D([], [], ls="", marker="+", color="black", label="generated value (real and imaginary part)"),
    ]
    if other:
        handles.append(Line2D([], [], ls="", marker="o", mfc="none", mec="0.45", label="published marker, not reproduced"))
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), fontsize=8, frameon=False,
               bbox_to_anchor=(0.5, 0.025))
    fig.text(0.5, 0.012, f"largest |published - generated| in this figure: {max(r['diff'] for r in sim):.2e} axis units; "
                         "markers 13-24 of each panel mirror 1-12 (imaginary part negated)",
             ha="center", fontsize=7, color="0.3")
    fig.subplots_adjust(left=0.005, right=0.995, top=0.93, bottom=0.06, wspace=0.02)
    fig.savefig(OUT / "figure_5_overlay.png")
    plt.close(fig)

    # close-up of one dense panel (St5), to show that the crosses sit in the rings
    grp = [r for r in sim if r["panel"] == "St5"]
    zc = fitz.Rect(min(r["x"] for r in grp) - 8, min(r["y"] for r in grp) - 10,
                   max(r["x"] for r in grp) + 8, max(r["y"] for r in grp) + 10)
    zimg = render(page, zc)
    zw = 6.0
    fz, axz = plt.subplots(figsize=(zw, zw * zc.height / zc.width + 0.7), dpi=200)
    axz.imshow(zimg, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
    axz.scatter([r["x"] for r in grp], [r["y"] for r in grp], s=330, facecolors="none", edgecolors=RED, linewidths=1.2)
    axz.scatter([r["xg"] for r in grp], [r["yg"] for r in grp], s=150, marker="+", color="black", linewidths=1.0)
    axz.set_xlim(zc.x0, zc.x1)
    axz.set_ylim(zc.y1, zc.y0)
    axz.axis("off")
    axz.set_title("Figure 5c, panel St5 (close-up)\nred ring = published marker, black + = generated value "
                  f"({label('St5').splitlines()[0]})", fontsize=8)
    fz.tight_layout()
    fz.savefig(OUT / "figure_5_zoom_st5.png")
    plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")), f"{len(sim)} of {len(rows)} reproduced")


if __name__ == "__main__":
    main()
