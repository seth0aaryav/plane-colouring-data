#!/usr/bin/env python3
"""check6.py file.til ... : exact check of a six-colouring of the plane given as a doubly periodic polygon tiling.
Independent of the search programs: whole-number arithmetic only, nothing is rounded.
File: scale D, ends lo hi of the claimed range, period vectors (4 numbers), number of tiles, then per tile: colour, number of corners, corners. All lengths are integers in units of 1/D.
Proves: (1) the tiles cover the plane without overlap, (2) colours 1-5 contain no two points at distance 1, (3) colour 6 contains no two points at any distance d with lo <= d <= hi.
Tiles are taken closed, so it does not matter which colour the border points get."""

import sys
from math import isqrt


def read(f):
    t = list(map(int, open(f).read().split()))
    D, lo, hi = t[:3]
    G = ((t[3], t[4]), (t[5], t[6]))
    n = t[7]
    i = 8
    P = []
    for _ in range(n):
        c, m = t[i], t[i + 1]
        P.append((c, [(t[i + 2 + 2 * j], t[i + 3 + 2 * j]) for j in range(m)]))
        i += 2 + 2 * m
    if i != len(t):
        raise ValueError("file has extra numbers")
    return D, lo, hi, G, P


def area2(p):
    return sum(p[i - 1][0] * p[i][1] - p[i][0] * p[i - 1][1] for i in range(len(p)))


def orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def onseg(a, b, c):
    return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])


def meet(a, b, c, d):
    sg = lambda z: (z > 0) - (z < 0)
    o1, o2, o3, o4 = sg(orient(a, b, c)), sg(orient(a, b, d)), sg(orient(c, d, a)), sg(orient(c, d, b))
    return (
        (o1 != o2 and o3 != o4)
        or (o1 == 0 and onseg(a, b, c))
        or (o2 == 0 and onseg(a, b, d))
        or (o3 == 0 and onseg(c, d, a))
        or (o4 == 0 and onseg(c, d, b))
    )


def simple(p):
    n = len(p)
    if len(set(p)) != n:
        return False
    for i in range(n):
        for j in range(i + 1, n):
            a, b, c, d = p[i], p[(i + 1) % n], p[j], p[(j + 1) % n]
            if j == i + 1 or (i == 0 and j == n - 1):
                q, s, r = (a, b, d) if j == i + 1 else (c, a, b)  # neighbours share s; they must not fold back
                if orient(q, s, r) == 0 and (q[0] - s[0]) * (r[0] - s[0]) + (q[1] - s[1]) * (r[1] - s[1]) > 0:
                    return False
            elif meet(a, b, c, d):
                return False
    return True


def far(
    p, q, T
):  # every point of polygon p is further than T from every point of polygon q (polygons known to have disjoint interiors)
    T2 = T * T
    for a, b in ((p, q), (q, p)):
        m = len(b)
        E = [(b[j], b[(j + 1) % m]) for j in range(m)]
        E = [(u, v, v[0] - u[0], v[1] - u[1]) for u, v in E]
        for x, y in a:
            for u, v, ex, ey in E:
                dx, dy = x - u[0], y - u[1]
                t = dx * ex + dy * ey
                L = ex * ex + ey * ey
                if t <= 0:
                    if dx * dx + dy * dy <= T2:
                        return False
                elif t >= L:
                    if (x - v[0]) ** 2 + (y - v[1]) ** 2 <= T2:
                        return False
                elif (dx * ey - dy * ex) ** 2 <= T2 * L:
                    return False
    return True


def near(p, q, T):
    T2 = T * T
    return all((a - c) ** 2 + (b - d) ** 2 < T2 for a, b in p for c, d in q)


def check(f, say=print):
    D, lo, hi, G, P = read(f)
    (gx, gy), (hx, hy) = G
    det = gx * hy - gy * hx
    if det < 0:
        gx, gy, hx, hy = hx, hy, gx, gy
        det = -det
    if not det or not 0 < lo <= hi:
        return False, "bad header"
    P = [(c, p if area2(p) > 0 else p[::-1]) for c, p in P]
    if any(c not in (1, 2, 3, 4, 5, 6) or len(p) < 3 for c, p in P):
        return False, "bad tile"
    if not all(simple(p) for _, p in P):
        return False, "a tile crosses itself"
    if sum(area2(p) for _, p in P) != 2 * det:
        return False, "areas do not add up to the cell"
    key = lambda q: ((q[0] * hy - q[1] * hx) % det, (q[1] * gx - q[0] * gy) % det)
    E = {}
    for _, p in P:
        for i in range(len(p)):
            a, b = p[i], p[(i + 1) % len(p)]
            k = (key(a), b[0] - a[0], b[1] - a[1])
            if k in E:
                return False, "a side is used twice"
            E[k] = key(b)
    for (a, x, y), b in E.items():
        if (b, -x, -y) not in E:
            return False, "a side has no partner"
    # sides cancel and the total area is one cell, all tiles counterclockwise: every point is covered exactly once
    C = []
    for c, p in P:
        x0, x1, y0, y1 = min(a for a, _ in p), max(a for a, _ in p), min(b for _, b in p), max(b for _, b in p)
        cx, cy = (x0 + x1) // 2, (y0 + y1) // 2
        C.append((cx, cy, max(isqrt((a - cx) ** 2 + (b - cy) ** 2) + 1 for a, b in p)))
    pairs = 0
    for i, (c, p) in enumerate(P):
        for j, (k, q) in enumerate(P):
            if k != c or j < i:
                continue
            A, B = (D, D) if c < 6 else (lo, hi)
            R = C[i][2] + C[j][2] + B + 2
            ux, uy = C[i][0] - C[j][0], C[i][1] - C[j][1]
            # all translates a*G+b*H with |u-aG-bH|<=R; coordinates of a vector v are (v x H)/det, (G x v)/det
            fa, fb = ux * hy - uy * hx, gx * uy - gy * ux
            ra, rb = R * (isqrt(hx * hx + hy * hy) + 1), R * (isqrt(gx * gx + gy * gy) + 1)
            for a in range(-((ra - fa) // det) - 1, (fa + ra) // det + 2):
                for b in range(-((rb - fb) // det) - 1, (fb + rb) // det + 2):
                    if i == j and (a, b) < (0, 0):
                        continue
                    sx, sy = a * gx + b * hx, a * gy + b * hy
                    if (ux - sx) ** 2 + (uy - sy) ** 2 > R * R:
                        continue
                    r = q if not (a or b) else [(x + sx, y + sy) for x, y in q]
                    pairs += 1
                    if near(p, r, A):
                        continue
                    if (i == j and not (a or b)) or not far(p, r, B):
                        return False, "colour %d: tiles %d and %d shifted by (%d,%d) contain a forbidden distance" % (
                            c,
                            i,
                            j,
                            a,
                            b,
                        )
    return True, "%d tiles, cell %.6f, %d pairs of tiles checked" % (len(P), det / D / D, pairs)


if __name__ == "__main__":
    bad = 0
    for f in sys.argv[1:]:
        ok, m = check(f)
        D, lo, hi, _, _ = read(f)
        bad += not ok
        print(
            "%s  d from %.13f to %.13f  %s: %s" % ("PASS" if ok else "FAIL", lo / D, hi / D, f.split("/")[-1], m),
            flush=True,
        )
    sys.exit(bad > 0)
