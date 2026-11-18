"""Regenerate the 168 plotted eigenvalue markers of Figure 5c from R's set.seed(123).

Paper: Hu et al., "Sediment DNA Records the Critical Transition of Bacterial Communities in the
Arid Lake", Microbial Ecology 87, article 68 (2024). https://doi.org/10.1007/s00248-024-02365-4

The grey markers of Figure 5c (panels St1-St7, 24 per panel) were read from the PDF by
extract_points.py (marker_x_pt, marker_y_pt, in page points) and are converted to axis units
with the axis tick marks of the same figure (axis_ticks.csv): a straight-line fit of tick
position against tick value, per axis and per panel. This script regenerates, with NumPy only,
what the R program below would draw:

    set.seed(123)
    for (st in 1:7) {
      real <- runif(12, lo[st], hi[st])     # one stream, panels drawn in order
      imag <- rnorm(12, 0, 0.5)
      # markers: (real, imag) for points 1-12 and (real, -imag) for points 13-24
    }

R's generator is implemented from its documented algorithm (set.seed scrambling, Mersenne
Twister, 32-bit word * 2^-32 uniforms, two uniforms per normal, Wichura's AS241 inverse normal);
`Rscript replay.R` gives the same numbers from R itself.

The figure carries no printed digits. Positions in the PDF are stored with a noise of about
0.001 pt (the axis tick marks, which sit on an exact grid, deviate from a straight line by up to
0.0017 pt = 0.00009 axis units on the real axis; see checks.py), so a coordinate counts as
reproduced when it is within TOL = 3e-4 axis units of the generated one.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NAME = "Microbial-Ecology-2024-PMC11082002-10.1007--s00248-024-02365-4-jacobian-eigenvalue-figure"
TOL = 3e-4            # axis units

# range of the real parts (uniform) in each stage St1-St7, and the sd of the imaginary parts
LO = [-2.5, -1.0, -0.7, -2.3, -2.0, -1.5, -2.5]
HI = [1.5, 2.5, 4.0, 2.0, 1.5, 1.0, 1.5]
N_PAIRS, SD_IMAG = 12, 0.5


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        out[k] = qnorm((float(int(big * u1)) + u2) / big)
    return out


def generate():
    """Per stage: runif(12, lo, hi) then rnorm(12, 0, 0.5), one stream. Returns 24 (real, imag) pairs."""
    rs = r_set_seed(123)
    out = []
    for st in range(7):
        real = LO[st] + (HI[st] - LO[st]) * unif_rand(rs, N_PAIRS)
        imag = 0.0 + SD_IMAG * rnorm_std(rs, N_PAIRS)
        out.append(np.column_stack([np.r_[real, real], np.r_[imag, -imag]]))   # conjugate pairs
    return out


# ---------------------------------------------------------------- calibration -------------
def read_csv(name):
    return list(csv.DictReader(open(HERE / name, encoding="utf-8")))


def calibration():
    """Axis-unit conversion from the tick marks: value = (position - c) / s, per axis and panel."""
    cal = {}
    ticks = read_csv("axis_ticks.csv")
    for key in sorted({(t["axis"], t["panel"]) for t in ticks}):
        sel = [t for t in ticks if (t["axis"], t["panel"]) == key]
        v = np.array([float(t["value"]) for t in sel])
        p = np.array([float(t["position_pt"]) for t in sel])
        s, c = np.polyfit(v, p, 1)          # position = c + s * value
        cal[key] = (c, s)
    return cal


def main():
    gen = generate()
    cal = calibration()
    pts = read_csv(f"{NAME}.csv")
    rows, n_ok, n_all, worst = [], 0, 0, 0.0
    for r in pts:
        st = int(r["panel"][2:]) - 1
        k = int(r["point"]) - 1
        cx, sx = cal[("real", "all")]
        cy, sy = cal[("imaginary", r["panel"])]
        pub_re = float((float(r["marker_x_pt"]) - cx) / sx)
        pub_im = float((float(r["marker_y_pt"]) - cy) / sy)      # page y grows downward: sy is negative
        g_re, g_im = (float(v) for v in gen[st][k])
        row = {"panel": r["panel"], "point": k + 1}
        for nm, pub, g in (("real", pub_re, g_re), ("imag", pub_im, g_im)):
            d = pub - g
            ok = abs(d) <= TOL
            n_ok += ok
            n_all += 1
            worst = max(worst, abs(d))
            row[f"{nm}_published"] = repr(pub)
            row[f"{nm}_generated"] = repr(g)
            row[f"{nm}_diff"] = "0" if d == 0 else f"{d:.2e}"
        rows.append(row)
    cols = ["panel", "point", "real_published", "real_generated", "real_diff",
            "imag_published", "imag_generated", "imag_diff"]
    with open(HERE / "compare.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f"largest |published - generated| = {worst:.2e} axis units (tolerance {TOL:g})")
    print(f"{n_ok} of {n_all} plotted coordinates reproduced within {TOL:g} axis units "
          f"(168 markers x real and imaginary part)")
    return 0 if n_ok == n_all else 1


if __name__ == "__main__":
    sys.exit(main())
