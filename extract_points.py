"""Read the Figure 5c marker positions and axis ticks from the article PDF (page 8).

Needs PyMuPDF (`pip install pymupdf`) and the article PDF in sources/ (kept out of git).
Writes the three transcriptions the other scripts use. Positions are PDF page coordinates in
points, measured from the top-left corner of the page (the y axis points down).

    python extract_points.py [path/to/article.pdf]
"""
import csv
import sys
from pathlib import Path

import fitz  # PyMuPDF

HERE = Path(__file__).resolve().parent
NAME = "Microbial-Ecology-2024-PMC11082002-10.1007--s00248-024-02365-4-jacobian-eigenvalue-figure"
PDF = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "sources" / "10.1007--s00248-024-02365-4.pdf"

page = fitz.open(PDF)[7]          # printed page 8
draw = page.get_drawings()
GREY, TEAL = (0.8, 0.8, 0.8), (0.0, 0.741, 0.804)


def close(a, b, tol=0.002):
    return a is not None and all(abs(p - q) < tol for p, q in zip(a, b))


def centre(r):
    return (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2


points, means, xticks, yticks = [], [], [], []
for d in draw:
    r = d["rect"]
    if r.x0 < 380:                 # panels (a) and (b) are to the left of x = 380
        continue
    if close(d["fill"], GREY) and 3.6 < r.width < 3.7:
        points.append(centre(r))                                   # grey eigenvalue markers
    elif close(d["fill"], TEAL) and 4.5 < r.width < 4.6:
        means.append(centre(r))                                    # blue "average" circles
    elif r.width < 1.2 and r.height < 0.5 and 391 < r.x0 < 392:
        yticks.append(centre(r)[1])                                # y-axis tick marks
    elif r.width < 0.6 and 0.8 < r.height < 1.5 and 460 < r.y0 < 462:
        xticks.append(centre(r)[0])                                # x-axis tick marks

assert len(points) == 168 and len(means) == 7 and len(yticks) == 35 and len(xticks) == 6, \
    (len(points), len(means), len(yticks), len(xticks))

with open(HERE / f"{NAME}.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["panel", "point", "marker_x_pt", "marker_y_pt"])
    for k, (x, y) in enumerate(points):
        w.writerow([f"St{k // 24 + 1}", k % 24 + 1, f"{x:.4f}", f"{y:.4f}"])
with open(HERE / "mean_markers.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["panel", "marker_x_pt", "marker_y_pt"])
    for k, (x, y) in enumerate(sorted(means, key=lambda p: p[1])):
        w.writerow([f"St{k + 1}", f"{x:.4f}", f"{y:.4f}"])
with open(HERE / "axis_ticks.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["axis", "panel", "value", "position_pt"])
    for v, x in zip(range(-2, 4), sorted(xticks)):
        w.writerow(["real", "all", v, f"{x:.4f}"])
    ys = sorted(yticks)
    for k, y in enumerate(ys):
        w.writerow(["imaginary", f"St{k // 5 + 1}", [1.0, 0.5, 0.0, -0.5, -1.0][k % 5], f"{y:.4f}"])
print("wrote", NAME + ".csv, mean_markers.csv, axis_ticks.csv")
