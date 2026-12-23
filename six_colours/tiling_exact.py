"""tiling_exact.py file.six : exact whole-number proof that the polygon copies tile the plane.

T1  every polygon is a simple closed polygon (no zero-length side, no two sides meet except consecutive sides at
    their common corner) with positive signed area (counter-clockwise);
T2  the areas of the polygons add up to |det(U, W)|, the area of the cell;
T3  boundary cancellation: for every side e of every base polygon, the sides of all polygon copies that lie on the
    same line and overlap e in positive length are e itself and oppositely directed sides that cover e exactly once.

Why this is enough: by T3 the number of copies that contain a point does not change when the point crosses a side
away from the corners, so it is the same for all points off the sides. By T2 its mean over a cell is 1.
"""

import sys
from math import gcd
from collections import defaultdict
from sixio import load, area2


def sgn(x):
    return (x > 0) - (x < 0)


def orient(a, b, c):
    return sgn((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))


def on_seg(a, b, c):
    """c collinear with ab assumed; is c within the closed segment ab"""
    return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])


def seg_intersect(p1, p2, p3, p4):
    """closed segments p1p2 and p3p4 have a common point (exact)"""
    d1 = orient(p3, p4, p1)
    d2 = orient(p3, p4, p2)
    d3 = orient(p1, p2, p3)
    d4 = orient(p1, p2, p4)
    if d1 * d2 < 0 and d3 * d4 < 0:
        return True
    if d1 == 0 and on_seg(p3, p4, p1):
        return True
    if d2 == 0 and on_seg(p3, p4, p2):
        return True
    if d3 == 0 and on_seg(p1, p2, p3):
        return True
    if d4 == 0 and on_seg(p1, p2, p4):
        return True
    return False


def check_simple(pts):
    n = len(pts)
    for i in range(n):
        if pts[i] == pts[(i + 1) % n]:
            return "zero-length side %d" % i
    # bounding boxes of sides for a quick exact reject
    bb = []
    for i in range(n):
        a = pts[i]
        b = pts[(i + 1) % n]
        bb.append((min(a[0], b[0]), max(a[0], b[0]), min(a[1], b[1]), max(a[1], b[1])))
    for i in range(n):
        a = pts[i]
        b = pts[(i + 1) % n]
        bi = bb[i]
        for j in range(i + 1, n):
            bj = bb[j]
            if bi[1] < bj[0] or bj[1] < bi[0] or bi[3] < bj[2] or bj[3] < bi[2]:
                continue
            c = pts[j]
            d = pts[(j + 1) % n]
            adjacent = (j == i + 1) or (i == 0 and j == n - 1)
            if adjacent:
                # they share exactly one corner; must not overlap beyond it
                if j == i + 1:
                    p, q, r = a, b, d  # a->b, b->d
                else:
                    p, q, r = c, a, b  # c->a (=side j), a->b (=side i)
                ex, ey = q[0] - p[0], q[1] - p[1]
                fx, fy = r[0] - q[0], r[1] - q[1]
                cr = ex * fy - ey * fx
                if cr == 0 and ex * fx + ey * fy < 0:
                    return "sides %d,%d fold back on each other" % (i, j)
                if n == 3:
                    continue
            else:
                if seg_intersect(a, b, c, d):
                    return "sides %d,%d meet" % (i, j)
    return None


def main(path):
    D, U, W, perm, polys = load(path)
    N = len(polys)
    print("file", path)
    print("D =", D, " U =", U, " W =", W, " PERM =", perm, " N =", N)
    det = U[0] * W[1] - U[1] * W[0]
    assert det != 0
    ok = True
    # T1
    tot2 = 0
    for k, (col, pts) in enumerate(polys):
        msg = check_simple(pts)
        a2 = area2(pts)
        tot2 += a2
        print(
            "poly %2d colour %d corners %3d  2*area=%d  simple=%s ccw=%s" % (k, col, len(pts), a2, msg is None, a2 > 0)
        )
        if msg is not None or a2 <= 0:
            ok = False
            print("   FAIL T1:", msg)
    # T2
    print("sum of 2*area =", tot2, "  2*|det(U,W)| =", 2 * abs(det), "  equal:", tot2 == 2 * abs(det))
    if tot2 != 2 * abs(det):
        ok = False
    # T3
    xs = [p[0] for _, pts in polys for p in pts]
    ys = [p[1] for _, pts in polys for p in pts]
    wx = max(xs) - min(xs)
    wy = max(ys) - min(ys)
    # a copy shifted by s = i*U + j*W can meet the base polygons only if |s_x| <= wx and |s_y| <= wy;
    # i = (W_y s_x - W_x s_y)/det, j = (-U_y s_x + U_x s_y)/det
    Ri = (abs(W[1]) * wx + abs(W[0]) * wy) // abs(det)
    Rj = (abs(U[1]) * wx + abs(U[0]) * wy) // abs(det)
    print("global bounding box size", wx, wy, " shift range |i|<=%d |j|<=%d" % (Ri, Rj))

    def linekey(a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        g = gcd(abs(dx), abs(dy))
        dx //= g
        dy //= g
        if dx < 0 or (dx == 0 and dy < 0):
            dx, dy = -dx, -dy
        return (dx, dy, a[0] * dy - a[1] * dx)

    table = defaultdict(list)
    for i in range(-Ri, Ri + 1):
        for j in range(-Rj, Rj + 1):
            sx = i * U[0] + j * W[0]
            sy = i * U[1] + j * W[1]
            for k, (col, pts) in enumerate(polys):
                n = len(pts)
                for m in range(n):
                    a = (pts[m][0] + sx, pts[m][1] + sy)
                    b = (pts[(m + 1) % n][0] + sx, pts[(m + 1) % n][1] + sy)
                    table[linekey(a, b)].append((a, b, k, m, i, j))
    nbad = 0
    nsplit = 0
    nedges = 0
    same_colour_shared = 0
    for k, (col, pts) in enumerate(polys):
        n = len(pts)
        for m in range(n):
            nedges += 1
            a = pts[m]
            b = pts[(m + 1) % n]
            ex, ey = b[0] - a[0], b[1] - a[1]
            L2 = ex * ex + ey * ey
            ivs = []
            bad = False
            for c, d, k2, m2, i, j in table[linekey(a, b)]:
                tc = (c[0] - a[0]) * ex + (c[1] - a[1]) * ey
                td = (d[0] - a[0]) * ex + (d[1] - a[1]) * ey
                lo = max(min(tc, td), 0)
                hi = min(max(tc, td), L2)
                if lo >= hi:
                    continue  # no overlap of positive length
                if td > tc:
                    # same direction
                    if (k2, m2, i, j) == (k, m, 0, 0):
                        continue
                    bad = True
                    print("   FAIL T3: side", (k, m), "overlaps same-direction side", (k2, m2, i, j))
                else:
                    ivs.append((lo, hi, k2))
                    # colour of the neighbour copy: PERM applied j times
                    c2 = polys[k2][0]
                    for _ in range(j % 6 if j >= 0 else 0):
                        c2 = perm[c2]
                    if perm == list(range(6)) and c2 == col:
                        same_colour_shared += 1
            ivs.sort()
            pos = 0
            for lo, hi, _ in ivs:
                if lo != pos:
                    bad = True
                pos = hi
            if pos != L2:
                bad = True
            if len(ivs) > 1:
                nsplit += 1
            if bad:
                nbad += 1
                ok = False
                if nbad < 20:
                    print("   FAIL T3: side", (k, m), "opposite cover", ivs, "of", L2)
    print(
        "sides checked:",
        nedges,
        " sides with bad cover:",
        nbad,
        " sides matched by more than one opposite side:",
        nsplit,
    )
    print("sides shared between two polygon copies of the same colour (identity PERM):", same_colour_shared)
    print("TILING", "VERIFIED (T1, T2, T3 all hold exactly)" if ok else "NOT verified")
    return ok


if __name__ == "__main__":
    main(sys.argv[1])
