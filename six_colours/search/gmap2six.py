#!/usr/bin/env python
"""gmap2six.py in.gmap out.six [bits] [tiny]
Robust converter:  .gmap (float foam of borders)  ->  clean whole-number partition (.six) for the checker.

Method (all decisions in exact whole-number arithmetic):
 1. round every junction, border point and the two period vectors to the grid 2^-bits;
 2. NODE the borders on the grid, modulo the period lattice: wherever two border pieces cross, touch or overlap, the
    (rounded) meeting point is inserted in both; repeat until border pieces meet only in common end points;
 3. the noded borders form a graph drawn on the torus; its cells are traced; for every cell the covering number
    w_f of every face f of the foam is found exactly (jump relation across sides + the area identity
    sum_cells w_f * area = signed area of f).   sum_f w_f = 1 in every cell;
 4. a cell with w = (one face once) keeps that face; a defect cell (folded sliver: some w_f < 0, or > 1) or a tiny
    cell (area < tiny) is given to a neighbouring face (longest common border first; faces with w_f > 0 preferred);
 5. every face is re-traced as simple polygons (split at pinch points); sides of neighbours agree automatically
    because every polygon side is a side of the same noded graph.
Any assignment in step 4 gives a partition; the checker proves that independently (sides matched, tiles simple, areas add up).
"""

import sys, os, re
from fractions import Fraction
from functools import cmp_to_key
from collections import defaultdict, deque


def read(fn):
    t = [l.split() for l in open(fn).read().split("#")[0].split("\n") if l.strip()]
    h = t[0]
    k, s = int(h[0]), int(h[1])
    G = [float(x) for x in h[2:6]]
    nv, ne = int(h[6]), int(h[7])
    V = [(float(l[0]), float(l[1])) for l in t[1 : 1 + nv]]
    E = []
    for l in t[1 + nv : 1 + nv + ne]:
        f = list(map(int, l[:9]))
        E.append((f, [(float(l[9 + 2 * i]), float(l[10 + 2 * i])) for i in range(f[8])]))
    return k, s, G, V, E


def perm(k, s):
    if s < 10:
        return [(c + s) % k for c in range(k)]
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gap.hpp")
    t = open(src).read()
    t = t[t.index("PERMS[20][6] = {") + len("PERMS[20][6] = ") :]
    t = t[: t.index(";")]
    L = re.findall(r"\{([0-9, ]*)\}", t)
    p = [int(x) for x in L[s - 10].split(",")]
    assert sorted(p) == list(range(6))
    return p


def orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def inbox(a, b, p):
    return min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= p[1] <= max(a[1], b[1])


def rdiv(n, d):
    """nearest whole number to n/d (ties up), exact"""
    if d < 0:
        n, d = -n, -d
    return (2 * n + d) // (2 * d)


def classify(a, b, c, d):
    """what must be inserted so that segments ab and cd meet only in common end points: list of (0|1, point)"""
    o1 = orient(a, b, c)
    o2 = orient(a, b, d)
    if o1 == 0 and o2 == 0:
        ins = []
        for p in (c, d):
            if p != a and p != b and inbox(a, b, p):
                ins.append((0, p))
        for p in (a, b):
            if p != c and p != d and inbox(c, d, p):
                ins.append((1, p))
        return ins
    if (o1 > 0 and o2 > 0) or (o1 < 0 and o2 < 0):
        return []
    o3 = orient(c, d, a)
    o4 = orient(c, d, b)
    if (o3 > 0 and o4 > 0) or (o3 < 0 and o4 < 0):
        return []
    if o1 == 0:
        return [(0, c)] if (inbox(a, b, c) and c != a and c != b) else []
    if o2 == 0:
        return [(0, d)] if (inbox(a, b, d) and d != a and d != b) else []
    if o3 == 0:
        return [(1, a)] if (inbox(c, d, a) and a != c and a != d) else []
    if o4 == 0:
        return [(1, b)] if (inbox(c, d, b) and b != c and b != d) else []
    # proper crossing: X = a + (b-a) * o3/(o3-o4)
    den = o3 - o4
    X = (a[0] + rdiv((b[0] - a[0]) * o3, den), a[1] + rdiv((b[1] - a[1]) * o3, den))
    ins = []
    if X != a and X != b:
        ins.append((0, X))
    if X != c and X != d:
        ins.append((1, X))
    return ins


def convert(fin, fout, bits=32, tiny=2e-9, verbose=True):
    say = (lambda *a: print(*a)) if verbose else (lambda *a: None)
    D = 2**bits
    r = lambda x: round(x * D)
    k, s, G, V, E = read(fin)
    assert k == 6
    U = (r(G[0]), r(G[1]))
    W = (r(G[2]), r(G[3]))
    det = U[0] * W[1] - U[1] * W[0]
    assert det > 0
    V = [(r(a), r(b)) for a, b in V]

    def coef(p):
        return ((p[0] * W[1] - p[1] * W[0]) // det, (U[0] * p[1] - U[1] * p[0]) // det)

    def canon(p):
        al, be = coef(p)
        return (p[0] - al * U[0] - be * W[0], p[1] - al * U[1] - be * W[1])

    ne = len(E)
    B = []
    H = {}
    for e, (q, pts) in enumerate(E):
        u, v, a, b, c1, c2, n1, n2, m = q
        sx, sy = a * U[0] + b * W[0], a * U[1] + b * W[1]
        full = [V[u]] + [(r(x), r(y)) for x, y in pts] + [(V[v][0] + sx, V[v][1] + sy)]
        g = [full[0]]
        for z in full[1:]:
            if z != g[-1]:
                g.append(z)
        assert len(g) > 1, "border %d shrank to a point" % e
        B.append(g)
        H[2 * e] = (c1, n1, a, b)
        H[2 * e + 1] = (c2, n2, -a, -b)
    # faces of the foam (orbits of the half-borders)
    face = {}
    fcol = []
    forb = []
    for h0 in sorted(H):
        if h0 in face:
            continue
        h = h0
        orb = []
        while True:
            face[h] = len(fcol)
            orb.append(h)
            h = H[h][1]
            if h == h0:
                break
        cs = {max(-1, H[h][0]) for h in orb}
        assert len(cs) == 1, "face with two colours"
        fcol.append(cs.pop())
        forb.append(orb)
    nf = len(fcol)

    def facepoly(f):
        """closed walk of face f in the plane (first corner of its first half-border in the frame of that border)"""
        h0 = forb[f][0]
        e = h0 // 2
        p = B[e][0] if h0 % 2 == 0 else B[e][-1]
        P = []
        # frame: half-border 2e+1 starts at V[v] (unshifted) = B[e][-1] - shift
        if h0 % 2:
            a, b = E[e][0][2], E[e][0][3]
            p = (p[0] - a * U[0] - b * W[0], p[1] - a * U[1] - b * W[1])
        for h in forb[f]:
            e = h // 2
            g = B[e] if h % 2 == 0 else B[e][::-1]
            for i in range(len(g) - 1):
                P.append(p)
                p = (p[0] + g[i + 1][0] - g[i][0], p[1] + g[i + 1][1] - g[i][1])
        assert p == P[0], "face %d does not close" % f
        return P

    def area2(P):
        return sum(P[i][0] * P[(i + 1) % len(P)][1] - P[i][1] * P[(i + 1) % len(P)][0] for i in range(len(P)))

    ref = []  # reference position of every face (bbox centre of the raw face) for the colour rule
    for f in range(nf):
        P = facepoly(f)
        xs = [p[0] for p in P]
        ys = [p[1] for p in P]
        ref.append(((min(xs) + max(xs)) // 2, (min(ys) + max(ys)) // 2))
    # ---------- 2. noding modulo the lattice ----------
    # bring every border near the fundamental cell (a lattice shift of a whole border changes nothing on the torus)
    for e in range(ne):
        g = B[e]
        xs = [p[0] for p in g]
        ys = [p[1] for p in g]
        al, be = coef(((min(xs) + max(xs)) // 2, (min(ys) + max(ys)) // 2))
        tx, ty = al * U[0] + be * W[0], al * U[1] + be * W[1]
        B[e] = [(x - tx, y - ty) for x, y in g]
    CS = max(1, D >> 8)
    TR = [(a * U[0] + b * W[0], a * U[1] + b * W[1]) for a in (-2, -1, 0, 1, 2) for b in (-1, 0, 1)]
    rounds = 0
    totins = 0
    while True:
        rounds += 1
        assert rounds < 60, "noding does not settle"
        segs = []  # (border, index)
        grid = defaultdict(list)
        for e in range(ne):
            g = B[e]
            for i in range(len(g) - 1):
                sid = len(segs)
                segs.append((e, i))
                a, b = g[i], g[i + 1]
                for ti, (tx, ty) in enumerate(TR):
                    x0, x1 = sorted((a[0] + tx, b[0] + tx))
                    y0, y1 = sorted((a[1] + ty, b[1] + ty))
                    for cx in range(x0 // CS, x1 // CS + 1):
                        for cy in range(y0 // CS, y1 // CS + 1):
                            grid[(cx, cy)].append((sid, ti))
        ins = defaultdict(set)
        done = set()
        for e in range(ne):
            g = B[e]
            for i in range(len(g) - 1):
                a, b = g[i], g[i + 1]
                x0, x1 = sorted((a[0], b[0]))
                y0, y1 = sorted((a[1], b[1]))
                cand = set()
                for cx in range(x0 // CS, x1 // CS + 1):
                    for cy in range(y0 // CS, y1 // CS + 1):
                        cand.update(grid.get((cx, cy), ()))
                for sid, ti in cand:
                    e2, i2 = segs[sid]
                    tx, ty = TR[ti]
                    if e2 == e and i2 == i and tx == 0 and ty == 0:
                        continue
                    g2 = B[e2]
                    c = (g2[i2][0] + tx, g2[i2][1] + ty)
                    d = (g2[i2 + 1][0] + tx, g2[i2 + 1][1] + ty)
                    if max(c[0], d[0]) < x0 or min(c[0], d[0]) > x1 or max(c[1], d[1]) < y0 or min(c[1], d[1]) > y1:
                        continue
                    for which, X in classify(a, b, c, d):
                        if which == 0:
                            ins[(e, i)].add(X)
                        else:
                            ins[(e2, i2)].add((X[0] - tx, X[1] - ty))
        if not ins:
            break
        totins += sum(len(v) for v in ins.values())
        for e in range(ne):
            g = B[e]
            ng = []
            for i in range(len(g) - 1):
                a, b = g[i], g[i + 1]
                ng.append(a)
                if (e, i) in ins:
                    dx, dy = b[0] - a[0], b[1] - a[1]
                    for X in sorted(ins[(e, i)], key=lambda X: (X[0] - a[0]) * dx + (X[1] - a[1]) * dy):
                        ng.append(X)
            ng.append(g[-1])
            h = [ng[0]]
            for z in ng[1:]:
                if z != h[-1]:
                    h.append(z)
            B[e] = h
    say("noding: %d rounds, %d points inserted" % (rounds, totins))
    # ---------- 3. graph on the torus ----------
    edges = {}
    for e in range(ne):
        fl, fr = face[2 * e], face[2 * e + 1]
        g = B[e]
        for i in range(len(g) - 1):
            p, q = g[i], g[i + 1]
            d = (q[0] - p[0], q[1] - p[1])
            L, R = fl, fr
            if d < (0, 0):
                p = q
                d = (-d[0], -d[1])
                L, R = R, L
            key = (canon(p), d)
            c = edges.setdefault(key, defaultdict(int))
            c[L] += 1
            c[R] -= 1
    EK = []
    EN = []
    for key, c in edges.items():
        c = {f: n for f, n in c.items() if n}
        if c:
            EK.append(key)
            EN.append(c)
    nE = len(EK)
    org = [None] * (2 * nE)
    dr = [None] * (2 * nE)
    out = defaultdict(list)
    for i, (cs, d) in enumerate(EK):
        org[2 * i] = cs
        dr[2 * i] = d
        org[2 * i + 1] = canon((cs[0] + d[0], cs[1] + d[1]))
        dr[2 * i + 1] = (-d[0], -d[1])
        out[org[2 * i]].append(2 * i)
        out[org[2 * i + 1]].append(2 * i + 1)

    def half(d):
        return 0 if (d[1] > 0 or (d[1] == 0 and d[0] > 0)) else 1

    def cmpdir(h1, h2):
        a, b = dr[h1], dr[h2]
        ha, hb = half(a), half(b)
        if ha != hb:
            return -1 if ha < hb else 1
        c = a[0] * b[1] - a[1] * b[0]
        if c > 0:
            return -1
        if c < 0:
            return 1
        raise AssertionError("two sides in the same direction at one corner (noding incomplete)")

    pos = {}
    for v, L in out.items():
        L.sort(key=cmp_to_key(cmpdir))
        for i, h in enumerate(L):
            pos[h] = i

    def nxt(h):
        t = h ^ 1
        v = org[t]
        L = out[v]
        return L[(pos[t] - 1) % len(L)]

    cell = [-1] * (2 * nE)
    carea = []
    corb = []
    for h0 in range(2 * nE):
        if cell[h0] >= 0:
            continue
        h = h0
        x = y = 0
        a2 = 0
        orb = []
        while True:
            cell[h] = len(carea)
            orb.append(h)
            d = dr[h]
            a2 += x * (y + d[1]) - y * (x + d[0])
            x += d[0]
            y += d[1]
            h = nxt(h)
            if h == h0:
                break
        assert (x, y) == (0, 0), "a cell winds around the torus"
        assert a2 > 0, "cell with area <= 0"
        carea.append(a2)
        corb.append(orb)
    nC = len(carea)
    nV = len(out)
    assert sum(carea) == 2 * det, "cells do not fill the torus"
    assert nV - nE + nC == 0, "Euler characteristic %d" % (nV - nE + nC)
    # covering numbers: relative by the jump relation, absolute by the area identity
    w = [None] * nC
    w[0] = [0] * nf
    Q = deque([0])
    adj = defaultdict(list)
    for i in range(nE):
        adj[cell[2 * i]].append((cell[2 * i + 1], i, -1))
        adj[cell[2 * i + 1]].append((cell[2 * i], i, 1))
    while Q:
        c = Q.popleft()
        for c2, i, sg in adj[c]:
            v = list(w[c])
            for f, n in EN[i].items():
                v[f] += sg * n  # w(left cell) = w(right cell) + n
            if w[c2] is None:
                w[c2] = v
                Q.append(c2)
            else:
                assert w[c2] == v, "covering numbers inconsistent"
    assert all(x is not None for x in w)
    for f in range(nf):
        A = area2(noded_face(f, forb, B))
        rest = A - sum(w[c][f] * carea[c] for c in range(nC))
        assert rest % (2 * det) == 0, "area identity fails"
        cf = rest // (2 * det)
        for c in range(nC):
            w[c][f] += cf
    assert all(sum(v) == 1 for v in w), "covering numbers do not add up to 1"
    # ---------- 4. one face per cell ----------
    tiny2 = int(2 * tiny * D * D)
    label = [-1] * nC
    free = []
    for c in range(nC):
        nz = [(f, n) for f, n in enumerate(w[c]) if n]
        if len(nz) == 1 and nz[0][1] == 1 and carea[c] >= tiny2:
            label[c] = nz[0][0]
        else:
            free.append(c)

    def elen(i):
        d = EK[i][1]
        return (d[0] * d[0] + d[1] * d[1]) ** 0.5

    nd = nt = 0
    aD = aT = 0
    dbl = 0
    pending = sorted(free, key=lambda c: -carea[c])
    while pending:
        best = None
        for c in pending:
            sc = defaultdict(float)
            for c2, i, sg in adj[c]:
                if label[c2] >= 0:
                    sc[label[c2]] += elen(i)
            if not sc:
                continue
            f = max(sc, key=lambda f: (w[c][f] > 0, sc[f]))
            key = (w[c][f] > 0, sc[f])
            if best is None or key > best[0]:
                best = (key, c, f)
        assert best is not None, "cells without a labelled neighbour"
        _, c, f = best
        label[c] = f
        pending.remove(c)
        unit = [(g, n) for g, n in enumerate(w[c]) if n]
        if len(unit) == 1:
            nt += 1
            aT += carea[c]
            if fcol[unit[0][0]] < 0 and fcol[f] >= 0:
                dbl -= carea[c]
            if fcol[unit[0][0]] >= 0 and fcol[f] < 0:
                dbl += carea[c]
        else:
            nd += 1
            aD += carea[c]
        if verbose and (nd + nt) <= 400:
            say(
                "   cell area %.3e  cover %s  -> face %d (colour %d)"
                % (carea[c] / 2 / D / D, " ".join("%+d*f%d(c%d)" % (n, g, fcol[g]) for g, n in unit), f, fcol[f])
            )
    say(
        "cells %d (corners %d, sides %d): folded cells %d (area %.3e), tiny cells merged %d (area %.3e)"
        % (nC, nV, nE, nd, aD / 2 / D / D, nt, aT / 2 / D / D)
    )
    # ---------- 5. trace every face as simple polygons ----------
    used = [False] * (2 * nE)
    polys = []

    def isb(h):
        return label[cell[h]] != label[cell[h ^ 1]]

    for h0 in range(2 * nE):
        if used[h0] or not isb(h0):
            continue
        f = label[cell[h0]]
        h = h0
        p = org[h0]
        P = []
        while True:
            used[h] = True
            P.append(p)
            d = dr[h]
            p = (p[0] + d[0], p[1] + d[1])
            t = h ^ 1
            v = org[t]
            L = out[v]
            j = pos[t]
            while True:
                j = (j - 1) % len(L)
                g = L[j]
                assert label[cell[g]] == f
                if label[cell[g ^ 1]] != f:
                    break
            h = g
            if h == h0:
                break
        assert p == P[0], "a polygon winds around the torus"
        assert area2(P) > 0, "a face has a hole"
        # put the polygon next to the raw face (needed for the colour rule along W)
        xs = [q[0] for q in P]
        ys = [q[1] for q in P]
        cx, cy = (min(xs) + max(xs)) // 2, (min(ys) + max(ys)) // 2
        dx, dy = ref[f][0] - cx, ref[f][1] - cy
        al = rdiv(dx * W[1] - dy * W[0], det)
        be = rdiv(U[0] * dy - U[1] * dx, det)
        tx, ty = al * U[0] + be * W[0], al * U[1] + be * W[1]
        polys.append((fcol[f], [(x + tx, y + ty) for x, y in P], f))
    assert sum(area2(P) for _, P, _ in polys) == 2 * det
    polys.sort(key=lambda t: (t[2], -area2(t[1])))
    with open(fout, "w") as o:
        o.write(
            "SIX1\nD %d\nU %d %d\nW %d %d\nPERM %s\nN %d\n"
            % (D, U[0], U[1], W[0], W[1], " ".join(map(str, perm(k, s))), len(polys))
        )
        for c, P, _ in polys:
            o.write("%d %d %s\n" % (c, len(P), " ".join("%d %d" % z for z in P)))
    bl = sum(area2(P) for c, P, _ in polys if c < 0)
    say(
        "tiles %d (foam faces %d), corners %d, blank tiles %d, blank share %.9e"
        % (len(polys), nf, sum(len(P) for _, P, _ in polys), sum(1 for c, _, _ in polys if c < 0), bl / (2 * det))
    )
    return dict(tiles=len(polys), blank=Fraction(bl, 2 * det), folded=nd, merged=nt)


def noded_face(f, forb, B):
    P = []
    p = (0, 0)
    for h in forb[f]:
        e = h // 2
        g = B[e] if h % 2 == 0 else B[e][::-1]
        for i in range(len(g) - 1):
            P.append(p)
            p = (p[0] + g[i + 1][0] - g[i][0], p[1] + g[i + 1][1] - g[i][1])
    assert p == (0, 0)
    return P


if __name__ == "__main__":
    fin, fout = sys.argv[1:3]
    bits = int(sys.argv[3]) if len(sys.argv) > 3 else 32
    tiny = float(sys.argv[4]) if len(sys.argv) > 4 else 2e-9
    convert(fin, fout, bits, tiny)
