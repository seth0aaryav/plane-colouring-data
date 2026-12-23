#!/usr/bin/env python3
"""famcheck.py family.fam ... : exact check of a one-parameter family of six-colourings of the plane (five colours avoid distance 1, the sixth avoids d), for EVERY real d in a range.
Whole-number arithmetic only; shares no code with the programs that found the patterns.
File: pieces. Piece: N ; d1 d2 ; periods Ux Uy Vx Vy ; number of tiles ; per tile: colour, number of corners m, then m times  x1 y1 x2 y2.
Lengths are integers in units of 1/N. For d = (1-s) d1 + s d2, 0<=s<=1, a corner is (1-s)(x1,y1) + s(x2,y2); the periods stay fixed within a piece.
What is proved for every s in [0,1]:
 (1) the closed tiles cover the plane, interiors disjoint;
 (2) two points of closed tiles of the same colour 1..5 are at distance 1 only if both are corners from a finite list of exact contacts, same for colour 6 and distance d;
 (3) the corners on that list can be given colours (each one of a tile it belongs to, same choice in every cell) so that no exact contact has both ends in the same colour.
All other border points may take the colour of any tile they lie on. So every d in the range has a six-colouring of the plane of the wanted kind.
"""

import sys
from math import isqrt
from fractions import Fraction


def read(f):
    t = list(map(int, open(f).read().split()))
    i = 0
    out = []
    while i < len(t):
        N, d1, d2, ux, uy, vx, vy, n = t[i : i + 8]
        i += 8
        T = []
        for _ in range(n):
            c, m = t[i], t[i + 1]
            i += 2
            T.append((c, [tuple(t[i + 4 * j : i + 4 * j + 4]) for j in range(m)]))
            i += 4 * m
        out.append((N, d1, d2, (ux, uy), (vx, vy), T))
    return out


# a function linear in s is a pair (value at 0, value at 1); a product of two of them has Bernstein coefficients (b0,b1,b2), here doubled to stay whole
def mul(p, q):
    return (2 * p[0] * q[0], p[0] * q[1] + p[1] * q[0], 2 * p[1] * q[1])


def add3(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub3(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def dot(p, q):
    return add3(mul((p[0], p[2]), (q[0], q[2])), mul((p[1], p[3]), (q[1], q[3])))


def diff(p, q):
    return (p[0] - q[0], p[1] - q[1], p[2] - q[2], p[3] - q[3])


def positive(R, depth=40):
    """R[i][j], Bernstein coefficients (degree len-1 in t, 2 in s): is the function > 0 on the whole square? Exact, by subdivision"""
    if all(x > 0 for r in R for x in r):
        return True
    n = len(R) - 1
    if any(R[i][j] <= 0 for i in (0, n) for j in (0, 2)) or depth == 0:
        return False  # corner values are values of the function
    if depth % 2:  # halve s
        A = [(4 * r[0], 2 * r[0] + 2 * r[1], r[0] + 2 * r[1] + r[2]) for r in R]
        B = [(r[0] + 2 * r[1] + r[2], 2 * r[1] + 2 * r[2], 4 * r[2]) for r in R]
    elif n == 2:  # halve t
        A = [[4 * x for x in R[0]], [2 * x + 2 * y for x, y in zip(R[0], R[1])], [x + 2 * y + z for x, y, z in zip(*R)]]
        B = [A[2], [2 * y + 2 * z for y, z in zip(R[1], R[2])], [4 * z for z in R[2]]]
    else:
        A = [[2 * x for x in R[0]], [x + y for x, y in zip(*R)]]
        B = [A[1], [2 * y for y in R[1]]]
    return positive(A, depth - 1) and positive(B, depth - 1)


def side(p, q, r, T2):
    """corner p against the side q-r: 'far' if the distance is always > T, 'contact' if p-q is exactly T for every s and the rest of the side is further away, else None"""
    w = diff(p, q)
    e = diff(r, q)
    ww = sub3(dot(w, w), T2)
    we = dot(w, e)
    ee = dot(e, e)  # |w - t e|^2 - T^2 = ww - 2 t we + t^2 ee
    if ww == (0, 0, 0):
        g0 = tuple(-2 * x for x in we)
        return "contact" if positive([g0, add3(g0, ee)]) else None
    return "far" if positive([ww, sub3(ww, we), add3(sub3(ww, tuple(2 * x for x in we)), ee)]) else None


def orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def cross_sides(a, b, c, d):  # proper crossing
    sg = lambda z: (z > 0) - (z < 0)
    return sg(orient(a, b, c)) * sg(orient(a, b, d)) < 0 and sg(orient(c, d, a)) * sg(orient(c, d, b)) < 0


def piece(P):
    N, d1, d2, (ux, uy), (vx, vy), T = P
    det = ux * vy - uy * vx
    if not (N > 0 and 0 < d1 <= d2 and det > 0):
        return "bad header", None
    if any(not 1 <= c <= 6 or len(p) < 3 for c, p in T):
        return "bad tile", None
    zero = (0, 0, 0)
    # (1a) simple at s=0 and no corner ever touches a side it does not belong to: simple for all s
    for k, (c, p) in enumerate(T):
        m = len(p)
        for i in range(m):
            for j in range(m):
                if j == i or (j + 1) % m == i:
                    continue
                if side(p[i], p[j], p[(j + 1) % m], zero) != "far":
                    return "tile %d is not simple" % k, None
            for j in range(i + 2, m):
                if (j + 1) % m != i and cross_sides(p[i][:2], p[i + 1][:2], p[j][:2], p[(j + 1) % m][:2]):
                    return "tile %d crosses itself" % k, None
        if sum(p[i - 1][0] * p[i][1] - p[i][0] * p[i - 1][1] for i in range(m)) <= 0:
            return "tile %d runs clockwise" % k, None

    # (1b) sides cancel in pairs on the torus, for all s at once
    def key(q):
        a, b = (q[0] * vy - q[1] * vx) // det, (ux * q[1] - uy * q[0]) // det
        return (q[0] - a * ux - b * vx, q[1] - a * uy - b * vy, q[2] - a * ux - b * vx, q[3] - a * uy - b * vy)

    E = {}
    for c, p in T:
        for i in range(len(p)):
            a, b = p[i], p[(i + 1) % len(p)]
            k = (key(a), diff(b, a))
            if k in E:
                return "a side is used twice", None
            E[k] = key(b)
    for (a, v), b in E.items():
        if (b, tuple(-x for x in v)) not in E:
            return "a side has no partner", None
    # (1c) total area is one cell for all s (compare Bernstein coefficients)
    A = zero
    for c, p in T:
        for i in range(len(p)):
            a, b = p[i - 1], p[i]
            A = add3(A, sub3(mul((a[0], a[2]), (b[1], b[3])), mul((b[0], b[2]), (a[1], a[3]))))
    if A != (4 * det,) * 3:
        return "areas do not add up", None
    # (2) distances
    C = []
    for c, p in T:
        xs = [q[0] for q in p] + [q[2] for q in p]
        ys = [q[1] for q in p] + [q[3] for q in p]
        cx, cy = (min(xs) + max(xs)) // 2, (min(ys) + max(ys)) // 2
        C.append((cx, cy, 1 + isqrt(max((x - cx) ** 2 + (y - cy) ** 2 for x, y in zip(xs, ys)))))
    contacts = []
    pairs = 0
    Ul, Vl = isqrt(ux * ux + uy * uy) + 1, isqrt(vx * vx + vy * vy) + 1
    for i, (c, p) in enumerate(T):
        D = (N, N) if c < 6 else (d1, d2)
        T2 = mul(D, D)
        for j, (k, q) in enumerate(T):
            if k != c or j < i:
                continue
            R = C[i][2] + C[j][2] + max(D) + 2
            wx, wy = C[i][0] - C[j][0], C[i][1] - C[j][1]
            fa, fb = wx * vy - wy * vx, ux * wy - uy * wx
            for a in range((fa - R * Vl) // det - 1, (fa + R * Vl) // det + 2):
                for b in range((fb - R * Ul) // det - 1, (fb + R * Ul) // det + 2):
                    if i == j and (a, b) < (0, 0):
                        continue
                    sx, sy = a * ux + b * vx, a * uy + b * vy
                    if (wx - sx) ** 2 + (wy - sy) ** 2 > R * R:
                        continue
                    r = [(x + sx, y + sy, z + sx, w + sy) for x, y, z, w in q]
                    pairs += 1
                    new = []
                    if (
                        i == j
                        and not (a or b)
                        or (C[i][0] - C[j][0] - sx) ** 2 + (C[i][1] - C[j][1] - sy) ** 2 < (N // 4) ** 2
                        and c < 6
                    ):  # within one tile: every pair of corners closer than D, or an exact contact
                        for g in range(len(p)):
                            for h in range(g):
                                w = diff(p[g], r[h])
                                z = sub3(dot(w, w), T2)
                                if z == zero:
                                    new.append((p[g], r[h]))
                                elif not positive([tuple(-x for x in z)] * 2):
                                    return "colour %d, tile %d: corners %d and %d too far apart" % (c, i, g, h), None
                    else:
                        for X, Y in ((p, r), (r, p)):
                            m = len(Y)
                            for g in X:
                                for h in range(m):
                                    v = side(g, Y[h], Y[(h + 1) % m], T2)
                                    if v == "contact":
                                        new.append((g, Y[h]))
                                    elif v is None:
                                        if side(g, Y[(h + 1) % m], Y[h], T2) == "contact":
                                            new.append((g, Y[(h + 1) % m]))
                                        else:
                                            return (
                                                "colour %d: tile %d and tile %d shifted by (%d,%d) come too close"
                                                % (c, i, j, a, b),
                                                None,
                                            )
                        new = list(set(tuple(sorted(x)) for x in new))
                        if len(new) > 1:
                            return "two exact contacts between the same two tiles", None
                    contacts += [(key(x), key(y), c) for x, y in new]
    # (3) colours for the corners in exact contacts
    opt = {}
    for x, y, c in contacts:
        opt.setdefault(x, set())
        opt.setdefault(y, set())
    for c, p in T:
        for q in p:
            if key(q) in opt:
                opt[key(q)].add(c)
    V = list(opt)
    choice = {}

    def solve(n):
        if n == len(V):
            return True
        for c in sorted(opt[V[n]]):
            choice[V[n]] = c
            if all(
                not (k == c and ((x == V[n] and choice.get(y) == c) or (y == V[n] and choice.get(x) == c)))
                for x, y, k in contacts
            ) and solve(n + 1):
                return True
        choice.pop(V[n], None)
        return False

    if not solve(0):
        return "the corners in contact cannot be coloured", None
    return None, (len(T), pairs, len(contacts), len(V))


def main(files):
    bad = 0
    for f in files:
        L = read(f)
        lo = lambda p: Fraction(p[1], p[0])
        hi = lambda p: Fraction(p[2], p[0])
        L.sort(key=lo)
        ok = True
        info = []
        top = None
        for n, P in enumerate(L):
            err, i = piece(P)
            if err:
                print(
                    "FAIL %s piece %d (d from %.12f to %.12f): %s" % (f.split("/")[-1], n, lo(P), hi(P), err),
                    flush=True,
                )
                ok = False
                break
            info.append(i)
            if n and lo(P) > top:
                print("FAIL %s: hole between pieces %d and %d" % (f.split("/")[-1], n - 1, n))
                ok = False
                break
            top = hi(P) if top is None else max(top, hi(P))
        if ok:
            print(
                "PASS %s: every d from %.15f to %.15f, %d pieces, %d tiles per cell, %d pairs of tiles, %d exact contacts between %d corners coloured without conflict (first piece)"
                % (f.split("/")[-1], lo(L[0]), top, len(L), *info[0])
            )
        bad += not ok
    return bad


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    sys.exit(main(sys.argv[1:]) > 0)
