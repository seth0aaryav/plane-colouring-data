"""known_answers.py checker : eleven small tilings whose clash rate is known without the border formula (closed form for
stripes, 30-digit quadrature for rectangles, a sweep over the angle for the others); the checker (the compiled
clash_intervals.cpp) has to enclose the known value for eps 1e-13, 1e-15 and 1e-17."""

import sys, json, os, re, subprocess, tempfile, time
from truth import *

D = 1 << 16
OUT = {}
DIR = tempfile.mkdtemp() + "/"


def emit(name, D, U, V, pm, tiles, closed=None, rectmp=True, sub=True):
    t0 = time.time()
    if sub:
        tiles = subdivide(D, U, V, tiles)
    save(DIR + "%s.six" % name, D, U, V, pm, [(c, p) for c, p, _ in tiles])
    ts = truth_sweep(D, U, V, pm, tiles)
    ts2 = truth_sweep(D, U, V, pm, tiles, K=9)  # second run with a much larger range of lattice shifts
    r = {"sweep": repr(ts), "sweep_bigK": repr(ts2)}
    if rectmp:
        r["rect_mp"] = mp.nstr(truth_rect_mp(D, U, V, pm, tiles), 20)
    if closed is not None:
        r["closed"] = mp.nstr(closed, 20)
    tot = sum(area2(p) for c, p, _ in tiles)
    bl = sum(area2(p) for c, p, _ in tiles if c < 0)
    r["blank"] = bl / (2 * (U[0] * V[1] - U[1] * V[0]))
    assert tot == 2 * (U[0] * V[1] - U[1] * V[0]), name
    OUT[name] = r
    print(name, r, "%.1fs" % (time.time() - t0), flush=True)


ID = [0, 1, 2, 3, 4, 5]
# S1 stripes, width w, height h (same colour above and below: tiles touch)
w, h = 24000, 40001
emit(
    "s1_stripes",
    D,
    (6 * w, 0),
    (0, h),
    ID,
    [(k, rect(k * w, 0, (k + 1) * w, h), [rect(k * w, 0, (k + 1) * w, h)]) for k in range(6)],
    closed=stripes_closed(mp.mpf(w) / D),
)
# S1b same stripes described with a slanted lattice and the colour rule c -> c+1
emit(
    "s1b_stripes_slanted_perm",
    D,
    (6 * w, 0),
    (w, h),
    [1, 2, 3, 4, 5, 0],
    [(k, rect(k * w, 0, (k + 1) * w, h), [rect(k * w, 0, (k + 1) * w, h)]) for k in range(6)],
    closed=stripes_closed(mp.mpf(w) / D),
)
# S1c tall stripe tiles (diameter 1.35 > 1), slanted the other way with the inverse rule
h2 = 85197
emit(
    "s1c_stripes_tall_invperm",
    D,
    (6 * w, 0),
    (-w, h2),
    [5, 0, 1, 2, 3, 4],
    [(k, rect(k * w, 0, (k + 1) * w, h2), [rect(k * w, 0, (k + 1) * w, h2)]) for k in range(6)],
    closed=stripes_closed(mp.mpf(w) / D),
)
# S1d narrow stripes: same colour comes back at distance 5w = 0.84 < 1 (tiles of the same colour closer than 1, corners farther than 0.8)
w3, h3 = 11010, 30011
emit(
    "s1d_stripes_narrow",
    D,
    (6 * w3, 0),
    (0, h3),
    ID,
    [(k, rect(k * w3, 0, (k + 1) * w3, h3), [rect(k * w3, 0, (k + 1) * w3, h3)]) for k in range(6)],
    closed=stripes_closed(mp.mpf(w3) / D),
)
# S2 bricks a x b, row shift 2a+r (not a multiple of a -> T junctions, removed by extra corners)
a, b, r = 19001, 28001, 7001
emit(
    "s2_bricks",
    D,
    (6 * a, 0),
    (2 * a + r, b),
    ID,
    [(k, rect(k * a, 0, (k + 1) * a, b), [rect(k * a, 0, (k + 1) * a, b)]) for k in range(6)],
)
# S3 big bricks 0.47 x 1.23 (diameter 1.32), three per row, colour rule c -> c+3
a, b, r = 30803, 80609, 12007
emit(
    "s3_tall_bricks_perm3",
    D,
    (3 * a, 0),
    (r, b),
    [3, 4, 5, 0, 1, 2],
    [(k, rect(k * a, 0, (k + 1) * a, b), [rect(k * a, 0, (k + 1) * a, b)]) for k in range(3)],
)
# S4 small bricks 0.17 x 0.21: same colours at gaps 0.85 (horizontal) and others
a, b, r = 11141, 13763, 3 * 11141 + 2001
emit(
    "s4_small_bricks",
    D,
    (6 * a, 0),
    (r, b),
    ID,
    [(k, rect(k * a, 0, (k + 1) * a, b), [rect(k * a, 0, (k + 1) * a, b)]) for k in range(6)],
)
# S5 slanted lattice, parallelograms cut into triangles, 6-cycle colour rule
U = (3 * 20011, 3 * 3001)
V = (-9001, 33013)
u = (U[0] // 3, U[1] // 3)
T = []
for k in range(3):
    o = (k * u[0], k * u[1])
    A_ = o
    B_ = (o[0] + u[0], o[1] + u[1])
    C_ = (B_[0] + V[0], B_[1] + V[1])
    E_ = (o[0] + V[0], o[1] + V[1])
    T.append((k, [A_, B_, C_], [[A_, B_, C_]]))
    T.append(((k + 1) % 3 + 3 if k < 2 else 3, [A_, C_, E_], [[A_, C_, E_]]))
emit("s5_slanted_triangles_perm6", D, U, V, [3, 4, 5, 1, 2, 0], T, rectmp=False)
# S6 bricks with blank strips and one blank brick
a, b, g = 21001, 30011, 1501
T = []
for k in range(6):
    T.append(
        (k if k != 4 else -1, rect(k * (a + g), 0, k * (a + g) + a, b), [rect(k * (a + g), 0, k * (a + g) + a, b)])
    )
    T.append((-1, rect(k * (a + g) + a, 0, (k + 1) * (a + g), b), [rect(k * (a + g) + a, 0, (k + 1) * (a + g), b)]))
emit("s6_bricks_blank", D, (6 * (a + g), 0), (2 * (a + g) + 5003, b), ID, T)
# S7 L-shaped (not convex) tiles: two L of three squares fill a 2x3 block; colour rule (0 1)(2 3 4) along W
s = 14407
sq = lambda i, j: rect(i * s, j * s, (i + 1) * s, (j + 1) * s)
T = []
for k in range(3):
    ox = 2 * k * s
    L1 = [(ox, 0), (ox + 2 * s, 0), (ox + 2 * s, s), (ox + s, s), (ox + s, 2 * s), (ox, 2 * s)]
    L2 = [(ox + s, s), (ox + 2 * s, s), (ox + 2 * s, 3 * s), (ox, 3 * s), (ox, 2 * s), (ox + s, 2 * s)]
    sh = lambda P: [(x + ox, y) for x, y in P]
    T.append((k, L1, [sh(sq(0, 0)), sh(sq(1, 0)), sh(sq(0, 1))]))
    T.append((k + 3 if k < 2 else 5, L2, [sh(sq(1, 1)), sh(sq(0, 2)), sh(sq(1, 2))]))
emit("s7_L_tiles_perm", D, (6 * s, 0), (s, 3 * s), [1, 0, 3, 4, 2, 5], T)
# S8 one single huge-ish stripe period: 2 colours only used (others absent), fine unit 2^30, offsets at large coordinates
D2 = 1 << 30
w = 377777777
h = 1234567891
emit(
    "s8_stripes_fine_unit",
    D2,
    (6 * w, 0),
    (0, h),
    ID,
    [
        (
            k,
            rect(k * w + 40 * D2, -50 * D2, (k + 1) * w + 40 * D2, h - 50 * D2),
            [rect(k * w + 40 * D2, -50 * D2, (k + 1) * w + 40 * D2, h - 50 * D2)],
        )
        for k in range(6)
    ],
    closed=stripes_closed(mp.mpf(w) / D2),
)
from fractions import Fraction

mp.mp.dps = 30
binary = os.path.abspath(sys.argv[1])
epss = ["1e-13", "1e-15", "1e-17"]
files = None
TR = OUT
bad = 0
for name, r in TR.items():
    if files and name not in files:
        continue
    truth = mp.mpf(r.get("closed") or r.get("rect_mp") or r["sweep"].replace("np.float64(", "").rstrip(")"))
    tol = mp.mpf(10) ** -17 if (r.get("closed") or r.get("rect_mp")) else abs(truth) * mp.mpf(10) ** -12
    for e in epss:
        o = subprocess.run([binary, DIR + "%s.six" % name, e, "2"], capture_output=True, text=True)
        out = o.stdout + o.stderr
        m = re.search(r"clash between (\S+) and (\S+)", out)
        bm = re.search(r"blank = (\d+) / (\d+)", out)
        if not m:
            print("%-28s eps %-6s NO RESULT: %s" % (name, e, out.strip().replace("\n", " | ")[:200]))
            bad += 1
            continue
        lo, hi = mp.mpf(m.group(1)), mp.mpf(m.group(2))
        # printed values are rounded to 10 digits: allow half a unit of the last printed digit
        slack = lambda v: abs(v) * mp.mpf(10) ** -9 * mp.mpf("0.5")
        ok = (lo - slack(lo) <= truth + tol) and (truth - tol <= hi + slack(hi))
        strict = lo <= truth <= hi
        bl = Fraction(int(bm.group(1)), int(bm.group(2)))
        blok = abs(float(bl) - r["blank"]) < 1e-15
        nb = re.search(r"(\d+) tile pairs, (\d+) boxes, ([\d.]+)s", out)
        print(
            "%-28s eps %-6s [%s, %s] truth %s  width/truth %.1e  pos %.3f  %s%s  blank %s  pairs %s boxes %s %ss"
            % (
                name,
                e,
                m.group(1),
                m.group(2),
                mp.nstr(truth, 16),
                float((hi - lo) / truth),
                float((truth - lo) / (hi - lo)) if hi > lo else -1,
                "CONTAINS" if ok else "*** TRUTH OUTSIDE ***",
                "" if strict else " (only within print rounding)",
                "ok" if blok else "*** BLANK WRONG ***",
                nb.group(1),
                nb.group(2),
                nb.group(3),
            ),
            flush=True,
        )
        if not ok or not blok:
            bad += 1
print("failures:", bad)
