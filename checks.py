"""Consistency checks on Figure 5c that need no generator beyond replay.py's recipe.

Run:  python checks.py      (needs only numpy)
"""
import math
from pathlib import Path

import numpy as np

import replay as R

cal = R.calibration()
cx, sx = cal[("real", "all")]
pts = R.read_csv(f"{R.NAME}.csv")
gen = R.generate()

# published coordinates in axis units, shape (7, 24, 2)
pub = np.zeros((7, 24, 2))
for r in pts:
    st, k = int(r["panel"][2:]) - 1, int(r["point"]) - 1
    cy, sy = cal[("imaginary", r["panel"])]
    pub[st, k] = ((float(r["marker_x_pt"]) - cx) / sx, (float(r["marker_y_pt"]) - cy) / sy)
G = np.array(gen)

print("1. Noise of the PDF coordinates (axis tick marks sit on an exact grid)")
res_x = max(abs(np.polyval(np.polyfit(range(-2, 4), [float(t["position_pt"]) for t in R.read_csv("axis_ticks.csv") if t["axis"] == "real"], 1), range(-2, 4))
                - [float(t["position_pt"]) for t in R.read_csv("axis_ticks.csv") if t["axis"] == "real"]))
res_y = 0.0
for p in range(1, 8):
    t = [(float(a["value"]), float(a["position_pt"])) for a in R.read_csv("axis_ticks.csv") if a["panel"] == f"St{p}"]
    v, pos = np.array(t).T
    res_y = max(res_y, np.abs(np.polyval(np.polyfit(v, pos, 1), v) - pos).max())
print(f"   largest tick deviation from a straight line: {res_x:.4f} pt on the real axis "
      f"({res_x / abs(sx):.1e} axis units), {res_y:.4f} pt on the imaginary axes "
      f"({res_y / 18.177:.1e} axis units); replay tolerance {R.TOL:g} axis units")

print("2. Conjugate structure of the published markers (points 13-24 mirror points 1-12)")
dre = np.abs(pub[:, :12, 0] - pub[:, 12:, 0]).max()
dim = np.abs(pub[:, :12, 1] + pub[:, 12:, 1]).max()
print(f"   largest |real(k) - real(k+12)| = {dre:.1e}, largest |imag(k) + imag(k+12)| = {dim:.1e} axis units")

print("3. Free fit of the real parts against the stream's uniforms (not the round recipe)")
for st in range(7):
    u = (G[st, :12, 0] - R.LO[st]) / (R.HI[st] - R.LO[st])
    s, c = np.polyfit(u, pub[st, :12, 0], 1)
    print(f"   St{st + 1}: real = {c:+.4f} + {s:.4f} * u  (recipe: lo {R.LO[st]:+.1f}, width {R.HI[st] - R.LO[st]:.1f}); "
          f"largest residual {np.abs(c + s * u - pub[st, :12, 0]).max():.1e}")

print("4. Free fit of the imaginary parts against the stream's normals")
for st in range(7):
    z = G[st, :12, 1] / R.SD_IMAG
    s, c = np.polyfit(z, pub[st, :12, 1], 1)
    print(f"   St{st + 1}: imag = {c:+.5f} + {s:.5f} * z  (recipe: 0 + 0.5 * z)")

print("5. Blue 'average' circles (Fig. 5 caption) against the mean of the plotted real parts")
means = R.read_csv("mean_markers.csv")
worst = 0.0
for st, m in enumerate(means):
    cyy, syy = cal[("imaginary", m["panel"])]
    mx = (float(m["marker_x_pt"]) - cx) / sx
    my = (float(m["marker_y_pt"]) - cyy) / syy
    avg = pub[st, :, 0].mean()
    worst = max(worst, abs(mx - avg))
    print(f"   {m['panel']}: circle at real {mx:+.4f}, imag {my:+.5f}; mean of the 24 plotted real parts {avg:+.4f}; "
          f"mean of generated real parts {G[st, :, 0].mean():+.4f}")
print(f"   largest |circle - mean| = {worst:.1e} axis units")

print("6. Sign of the mean real part per stage (Results: 'negative in stage1 ... positive values in stage2-stage3 ... negative values in stage4-stage7')")
signs = ["+" if pub[st, :, 0].mean() > 0 else "-" for st in range(7)]
print("   St1-St7:", " ".join(signs), "| share of markers with a positive real part:",
      " ".join(f"{(pub[st, :, 0] > 0).mean():.2f}" for st in range(7)))

print("7. Stream use")
print("   per stage 12 uniforms (runif) + 12 normals (24 uniforms) = 36 uniforms; 7 stages = 252 uniforms,")
print("   one set.seed(123), no uniforms skipped between the 7 stages")

print("8. How unlikely is a chance match at this tolerance (rough, treating every coordinate as independent)")
lg = 0.0
for st in range(7):
    width = R.HI[st] - R.LO[st]
    lg += 12 * math.log10(2 * R.TOL / width)                       # real part: uniform density 1/width
    for v in pub[st, :12, 1]:                                      # imaginary part: normal(0, 0.5) density
        lg += math.log10(2 * R.TOL * math.exp(-0.5 * (v / 0.5) ** 2) / (0.5 * math.sqrt(2 * math.pi)))
print(f"   log10 of the chance that 168 independent values (the 12 real and 12 imaginary parts of each of the 7 stages; mirrored points are not counted) "
      f"all fall within +-{R.TOL:g} of the recipe: {lg:.0f}")
print("   caution: 14 range limits and the scale 0.5 were read off the figure (they are round numbers); "
      "the seed 123 and the stream start were not fitted")
