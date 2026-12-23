"""tiling_exact_2.py file.six : second exact whole-number proof that the polygon copies tile the plane, written separately.

(i)   every polygon has distinct corners, is simple and counter-clockwise;
(ii)  on every side of a base polygon the signed sum of all sides of polygon copies on the same line is zero;
(iii) the areas of the polygons add up to the area of the cell.
At the end 3000 random points are located as a plausibility test (no part of the proof).
"""

import sys, math, time, random
from math import gcd
from collections import defaultdict

t0 = time.time()
path = sys.argv[1]
L = open(path).read().split("\n")
assert L[0].strip() == "SIX1"
D = int(L[1].split()[1])
U = tuple(map(int, L[2].split()[1:]))
W = tuple(map(int, L[3].split()[1:]))
PERM = list(map(int, L[4].split()[1:]))
N = int(L[5].split()[1])
polys = []
for i in range(N):
    t = list(map(int, L[6 + i].split()))
    col, k = t[0], t[1]
    assert len(t) == 2 + 2 * k and k >= 3 and -1 <= col <= 5
    polys.append((col, [(t[2 + 2 * j], t[3 + 2 * j]) for j in range(k)]))
assert sorted(PERM) == [0, 1, 2, 3, 4, 5]
ok = True


def orient(a, b, c):
    v = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return (v > 0) - (v < 0)


def onseg(a, b, c):  # c collinear with ab; is c within closed segment ab
    return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])


def seg_intersect(p1, p2, p3, p4):  # closed segments share a point?
    d1 = orient(p3, p4, p1)
    d2 = orient(p3, p4, p2)
    d3 = orient(p1, p2, p3)
    d4 = orient(p1, p2, p4)
    if d1 * d2 < 0 and d3 * d4 < 0:
        return True
    if d1 == 0 and onseg(p3, p4, p1):
        return True
    if d2 == 0 and onseg(p3, p4, p2):
        return True
    if d3 == 0 and onseg(p1, p2, p3):
        return True
    if d4 == 0 and onseg(p1, p2, p4):
        return True
    return False


# (i) simple + CCW
tot2 = 0
for i, (col, pts) in enumerate(polys):
    k = len(pts)
    assert len(set(pts)) == k, ("repeated corner", i)
    a2 = sum(pts[j][0] * pts[(j + 1) % k][1] - pts[(j + 1) % k][0] * pts[j][1] for j in range(k))
    if a2 <= 0:
        ok = False
        print("NOT CCW", i)
    tot2 += a2
    # adjacent edges: must not fold back (collinear and reversing)
    for j in range(k):
        a, b, c = pts[j], pts[(j + 1) % k], pts[(j + 2) % k]
        if orient(a, b, c) == 0:
            dot = (b[0] - a[0]) * (c[0] - b[0]) + (b[1] - a[1]) * (c[1] - b[1])
            if dot <= 0:
                ok = False
                print("fold-back at", i, j)
    # non-adjacent edges: closed segments disjoint.  bbox prefilter, exact test
    segs = [(pts[j], pts[(j + 1) % k]) for j in range(k)]
    bb = [(min(a[0], b[0]), max(a[0], b[0]), min(a[1], b[1]), max(a[1], b[1])) for a, b in segs]
    bad = 0
    tested = 0
    for j in range(k):
        bj = bb[j]
        for m in range(j + 2, k):
            if j == 0 and m == k - 1:
                continue
            bm = bb[m]
            if bj[1] < bm[0] or bm[1] < bj[0] or bj[3] < bm[2] or bm[3] < bj[2]:
                continue
            tested += 1
            if seg_intersect(segs[j][0], segs[j][1], segs[m][0], segs[m][1]):
                bad += 1
    if bad:
        ok = False
    print(f"poly {i:2d}: k={k} 2*area={a2} simple-check exact pairs tested={tested} intersections={bad}")
A2 = abs(U[0] * W[1] - U[1] * W[0])
print("(iii) sum of 2*areas =", tot2, " 2*cell =", 2 * A2, " equal:", tot2 == 2 * A2)
if tot2 != 2 * A2:
    ok = False
print("(i) all polygons simple and CCW:", ok, f"  [{time.time()-t0:.1f}s]")


# (ii) boundary cancellation
def bbox(pts):
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    return (min(xs), max(xs), min(ys), max(ys))


bbs = [bbox(p) for _, p in polys]
RA, RB = 6, 4
need = set()
for qi in range(N):
    q = bbs[qi]
    for a in range(-RA, RA + 1):
        for b in range(-RB, RB + 1):
            sx = a * U[0] + b * W[0]
            sy = a * U[1] + b * W[1]
            qq = (q[0] + sx, q[1] + sx, q[2] + sy, q[3] + sy)
            for pi in range(N):
                p = bbs[pi]
                if not (qq[1] < p[0] or p[1] < qq[0] or qq[3] < p[2] or p[3] < qq[2]):
                    need.add((qi, a, b))
                    break
amax = max(abs(a) for _, a, b in need)
bmax = max(abs(b) for _, a, b in need)
print("copies whose bounding box meets a base polygon bounding box:", len(need), " max|a|", amax, " max|b|", bmax)
assert amax < RA and bmax < RB, "search range too small"


def linekey(a, b):
    dx = b[0] - a[0]
    dy = b[1] - a[1]
    g = gcd(abs(dx), abs(dy))
    dx //= g
    dy //= g
    s = 1
    if dx < 0 or (dx == 0 and dy < 0):
        dx, dy, s = -dx, -dy, -1
    c = dx * a[1] - dy * a[0]
    ta = dx * a[0] + dy * a[1]
    tb = dx * b[0] + dy * b[1]
    if s == 1:
        assert ta < tb
    else:
        assert tb < ta
        ta, tb = tb, ta
    return (dx, dy, c), ta, tb, s


lines = defaultdict(list)
nedges = 0
for qi, a, b in need:
    sx = a * U[0] + b * W[0]
    sy = a * U[1] + b * W[1]
    pts = [(x + sx, y + sy) for x, y in polys[qi][1]]
    k = len(pts)
    for j in range(k):
        key, ta, tb, s = linekey(pts[j], pts[(j + 1) % k])
        lines[key].append((ta, tb, s))
        nedges += 1
print("edges of all those copies:", nedges, " distinct lines:", len(lines))
unmatched = 0
nbase = 0
maxmult = 0
tjunction_edges = 0
for i, (col, pts) in enumerate(polys):
    k = len(pts)
    for j in range(k):
        key, ta, tb, s = linekey(pts[j], pts[(j + 1) % k])
        nbase += 1
        ev = lines[key]
        cuts = sorted(set([ta, tb] + [t for e in ev for t in (e[0], e[1]) if ta < t < tb]))
        if len(cuts) > 2:
            tjunction_edges += 1
        for u, v in zip(cuts[:-1], cuts[1:]):
            ssum = 0
            mult = 0
            for ea, eb, es in ev:
                if ea <= u and v <= eb:
                    ssum += es
                    mult += 1
            maxmult = max(maxmult, mult)
            if ssum != 0 or mult != 2:
                unmatched += 1
                if unmatched <= 10:
                    print("  UNMATCHED piece: poly", i, "edge", j, "signed sum", ssum, "multiplicity", mult)
print(
    f"(ii) base edges checked: {nbase}; pieces with non-zero signed sum or multiplicity != 2: {unmatched}; max multiplicity {maxmult}; base edges subdivided by other corners (T-junctions): {tjunction_edges}"
)
if unmatched:
    ok = False
print("TILING (exact):", "PROVEN" if ok else "FAILED", f"  [{time.time()-t0:.1f}s]")


# sanity sample (not a proof): random points with whole-number coordinates, exact point-in-polygon counts
def inside_exact(pt, pts):
    # returns 1 inside, 0 outside, -1 on boundary  (exact, crossing number with half-open rule)
    x, y = pt
    c = 0
    k = len(pts)
    for j in range(k):
        a = pts[j]
        b = pts[(j + 1) % k]
        if orient(a, b, pt) == 0 and onseg(a, b, pt):
            return -1
        if (a[1] > y) != (b[1] > y):
            # x-coordinate of intersection > x ?   sign of (b-a) x (pt-a) relative to direction
            o = orient(a, b, pt)
            if (b[1] > a[1]) == (o > 0):
                c ^= 1
    return c


random.seed(12345)
cnt = defaultdict(int)
allc = [(qi, a, b) for qi in range(N) for a in range(-3, 4) for b in range(-2, 3)]
for it in range(3000):
    s = random.random()
    t = random.random()
    x = int(s * U[0] + t * W[0])
    y = int(s * U[1] + t * W[1])
    n_in = 0
    onb = False
    for qi, a, b in allc:
        sx = a * U[0] + b * W[0]
        sy = a * U[1] + b * W[1]
        q = bbs[qi]
        if not (q[0] + sx <= x <= q[1] + sx and q[2] + sy <= y <= q[3] + sy):
            continue
        r = inside_exact((x - sx, y - sy), polys[qi][1])
        if r == -1:
            onb = True
        elif r == 1:
            n_in += 1
    cnt[(n_in, onb)] += 1
print(
    "sanity sample, 3000 random points of the cell: (number of copies containing the point, on a side?) ->", dict(cnt)
)
