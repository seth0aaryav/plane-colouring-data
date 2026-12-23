"""independent truth values for small synthetic tilings.
sweep(): p = 1/(2 pi A) * sum over same-colour ordered pairs of  integral_0^2pi area(P cap (Q + o - e(theta))) dtheta   (no logarithm formula; convex clipping + Gauss-Legendre between exact break angles)
rect_mp(): the same for axis-parallel rectangles with mpmath (30 digits);  stripes_closed(): closed form for vertical stripes.
"""

import math, sys, itertools
import numpy as np, mpmath as mp
from sixlib import *

GLX, GLW = np.polynomial.legendre.leggauss(12)


def clip_area(P, Q):
    """area of intersection of convex ccw polygons (Sutherland-Hodgman)"""
    out = Q
    n = len(P)
    for k in range(n):
        ax, ay = P[k]
        bx, by = P[(k + 1) % n]
        dx, dy = bx - ax, by - ay
        inp = out
        out = []
        m = len(inp)
        if m == 0:
            return 0.0
        sprev = dx * (inp[-1][1] - ay) - dy * (inp[-1][0] - ax)
        prev = inp[-1]
        for cur in inp:
            s = dx * (cur[1] - ay) - dy * (cur[0] - ax)
            if s >= 0:
                if sprev < 0:
                    t = sprev / (sprev - s)
                    out.append((prev[0] + t * (cur[0] - prev[0]), prev[1] + t * (cur[1] - prev[1])))
                out.append(cur)
            elif sprev >= 0:
                t = sprev / (sprev - s)
                out.append((prev[0] + t * (cur[0] - prev[0]), prev[1] + t * (cur[1] - prev[1])))
            prev = cur
            sprev = s
    m = len(out)
    if m < 3:
        return 0.0
    return 0.5 * sum(out[i][0] * out[(i + 1) % m][1] - out[i][1] * out[(i + 1) % m][0] for i in range(m))


def sweep(P, Q):
    """integral over theta of area(P cap (Q - e(theta)))"""
    bp = set(k * math.pi / 4 for k in range(9))

    def add(nx, ny, c):
        L = math.hypot(nx, ny)
        if abs(c) <= L:
            ph = math.atan2(ny, nx)
            d = math.acos(max(-1.0, min(1.0, c / L)))
            for t in (ph + d, ph - d):
                bp.add(t % (2 * math.pi))

    n = len(P)
    m = len(Q)
    for k in range(n):
        p0 = P[k]
        p1 = P[(k + 1) % n]
        nx, ny = -(p1[1] - p0[1]), p1[0] - p0[0]
        for q in Q:
            add(nx, ny, nx * (q[0] - p0[0]) + ny * (q[1] - p0[1]))
    for l in range(m):
        q0 = Q[l]
        q1 = Q[(l + 1) % m]
        nx, ny = -(q1[1] - q0[1]), q1[0] - q0[0]
        for p in P:
            add(nx, ny, nx * (q0[0] - p[0]) + ny * (q0[1] - p[1]))
    b = sorted(bp)
    tot = 0.0
    for i in range(len(b) - 1):
        lo, hi = b[i], b[i + 1]
        if hi - lo < 1e-15:
            continue
        h = (hi - lo) / 2
        c = (hi + lo) / 2
        s = 0.0
        for x, w in zip(GLX, GLW):
            t = c + h * x
            ex, ey = math.cos(t), math.sin(t)
            s += w * clip_area(P, [(qx - ex, qy - ey) for qx, qy in Q])
        tot += s * h
    return tot


def bbox(p):
    xs = [a for a, b in p]
    ys = [b for a, b in p]
    return min(xs), max(xs), min(ys), max(ys)


def pairs(D, U, V, pm, tiles, K=None):
    """all (i,j,a,b) with matching colour and bounding boxes not farther than 1 (brute force over a generous range)"""
    A = (U[0] * V[1] - U[1] * V[0]) / D / D
    nu = math.hypot(*U) / D
    nv = math.hypot(*V) / D
    bb = [bbox([(x / D, y / D) for x, y in t[1]]) for t in tiles]
    R = 3 + 2 * max(math.hypot(b[1] - b[0], b[3] - b[2]) for b in bb)
    if K is None:
        K = int(R * max(nu, nv) / A) + 3
    out = []
    for i, ti in enumerate(tiles):
        if ti[0] < 0:
            continue
        for j, tj in enumerate(tiles):
            if tj[0] < 0:
                continue
            for b in range(-K, K + 1):
                c = tj[0]
                if b >= 0:
                    for _ in range(b):
                        c = pm[c]
                else:
                    inv = [pm.index(x) for x in range(6)]
                    for _ in range(-b):
                        c = inv[c]
                if c != ti[0]:
                    continue
                for a in range(-K, K + 1):
                    ox = (a * U[0] + b * V[0]) / D
                    oy = (a * U[1] + b * V[1]) / D
                    gx = max(bb[j][0] + ox - bb[i][1], bb[i][0] - bb[j][1] - ox, 0)
                    gy = max(bb[j][2] + oy - bb[i][3], bb[i][2] - bb[j][3] - oy, 0)
                    if gx * gx + gy * gy > 1.0000001:
                        continue
                    out.append((i, j, a, b))
    return out


def truth_sweep(D, U, V, pm, tiles, K=None):
    """tiles: list of (colour, polygon, [convex pieces]) in whole numbers"""
    A = (U[0] * V[1] - U[1] * V[0]) / D / D
    tot = 0.0
    for i, j, a, b in pairs(D, U, V, pm, tiles, K):
        ox = (a * U[0] + b * V[0]) / D
        oy = (a * U[1] + b * V[1]) / D
        for P in tiles[i][2]:
            Pr = [(x / D, y / D) for x, y in P]
            for Q in tiles[j][2]:
                Qr = [(x / D + ox, y / D + oy) for x, y in Q]
                tot += sweep(Pr, Qr)
    return tot / (2 * math.pi * A)


def truth_rect_mp(D, U, V, pm, tiles, K=None):
    """all convex pieces must be axis-parallel rectangles; mpmath quadrature of products of interval overlaps"""
    mp.mp.dps = 30
    A = mp.mpf(U[0] * V[1] - U[1] * V[0]) / D / D
    tot = mp.mpf(0)
    for i, j, a, b in pairs(D, U, V, pm, tiles, K):
        ox = mp.mpf(a * U[0] + b * V[0]) / D
        oy = mp.mpf(a * U[1] + b * V[1]) / D
        for P in tiles[i][2]:
            x0, x1, y0, y1 = [mp.mpf(z) / D for z in bbox(P)]
            assert len(P) == 4
            for Q in tiles[j][2]:
                u0, u1, v0, v1 = [mp.mpf(z) / D for z in bbox(Q)]
                u0 += ox
                u1 += ox
                v0 += oy
                v1 += oy
                assert len(Q) == 4
                f = lambda t: max(mp.mpf(0), min(x1, u1 - mp.cos(t)) - max(x0, u0 - mp.cos(t))) * max(
                    mp.mpf(0), min(y1, v1 - mp.sin(t)) - max(y0, v0 - mp.sin(t))
                )
                bp = set([mp.mpf(0), 2 * mp.pi, mp.pi / 2, mp.pi, 3 * mp.pi / 2])
                for c in (u1 - x1, u0 - x0, u1 - x0, u0 - x1):
                    if abs(c) <= 1:
                        bp.add(mp.acos(c))
                        bp.add(2 * mp.pi - mp.acos(c))
                for s in (v1 - y1, v0 - y0, v1 - y0, v0 - y1):
                    if abs(s) <= 1:
                        z = mp.asin(s)
                        bp.add(z % (2 * mp.pi))
                        bp.add((mp.pi - z) % (2 * mp.pi))
                bl = sorted(bp)
                bl = [bl[0]] + [bl[k] for k in range(1, len(bl)) if bl[k] - bl[k - 1] > mp.mpf(10) ** -25]
                tot += mp.quad(f, bl)
    return tot / (2 * mp.pi * A)


def stripes_closed(w, period=6):
    """vertical stripes of width w, colours repeating with the given period: p = sum_k (H(m+w)-2H(m)+H(m-w))/w, m = period*k*w"""
    mp.mp.dps = 40
    w = mp.mpf(w)

    def H(c):
        if c <= -1:
            return mp.mpf(0)
        if c >= 1:
            return mp.mpf(c)
        return c - (c * mp.acos(c) - mp.sqrt(1 - c * c)) / mp.pi

    tot = mp.mpf(0)
    k = 0
    while period * k * w - w < 1:
        for m in ([0] if k == 0 else [period * k * w, -period * k * w]):
            tot += (H(m + w) - 2 * H(m) + H(m - w)) / w
        k += 1
    return tot


def subdivide(D, U, V, tiles, K=3):
    """adds corners on sides wherever a corner of another tile copy lies in the interior of the side (so that sides match exactly)"""
    pts = set()
    for c, p, _ in tiles:
        for x, y in p:
            for a in range(-K, K + 1):
                for b in range(-K, K + 1):
                    pts.add((x + a * U[0] + b * V[0], y + a * U[1] + b * V[1]))
    out = []
    for c, p, pc in tiles:
        q = []
        m = len(p)
        for i in range(m):
            s = p[i]
            e = p[(i + 1) % m]
            q.append(s)
            on = []
            for z in pts:
                if (e[0] - s[0]) * (z[1] - s[1]) - (e[1] - s[1]) * (z[0] - s[0]) == 0:
                    d = (z[0] - s[0]) * (e[0] - s[0]) + (z[1] - s[1]) * (e[1] - s[1])
                    L = (e[0] - s[0]) ** 2 + (e[1] - s[1]) ** 2
                    if 0 < d < L:
                        on.append((d, z))
            q += [z for d, z in sorted(on)]
        out.append((c, q, pc))
    return out


def rect(x0, y0, x1, y1):
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
