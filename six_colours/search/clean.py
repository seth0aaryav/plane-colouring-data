"""clean.py in.gmap out.gmap : removes the tiny folded slivers (a tile crossing itself next to a junction) so that map2six.py and the checker accept the map.
A crossing of two sides of one tile whose short loop holds exactly one junction: the junction is moved to the crossing point, the border points of the
loop are dropped and the old junction place becomes a point of the third border. A loop without a junction (inside one border) is cut out.
Coordinates are compared after rounding to 2^-32 (as map2six does)."""

import sys, numpy as np
from mapio import read, write

D = 2**32


def ori(a, b, c):
    z = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return (z > 0) - (z < 0)


def ons(a, b, c):
    return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])


def meet(a, b, c, d):
    p, q, r, s = ori(a, b, c), ori(a, b, d), ori(c, d, a), ori(c, d, b)
    return (
        (p != q and r != s)
        or (p == 0 and ons(a, b, c))
        or (q == 0 and ons(a, b, d))
        or (r == 0 and ons(c, d, a))
        or (s == 0 and ons(c, d, b))
    )


def walk(G, V, E):
    """faces: list of dicts with per-vertex: kind ('v', junction) or ('e', edge, index), coordinates, edge of the side that starts there"""
    U = np.array(G[0:2])
    W = np.array(G[2:4])
    ne = len(E)
    org = []
    nxt = []
    wa = []
    wb = []
    for e in E:
        org += [e["u"], e["v"]]
        wa += [e["a"], -e["a"]]
        wb += [e["b"], -e["b"]]
        nxt += [e["n1"], e["n2"]]
    F = []
    seen = set()
    for h0 in range(2 * ne):
        if h0 in seen:
            continue
        h = h0
        a = b = 0
        idn = []
        q = []
        side = []
        while True:
            seen.add(h)
            o = a * U + b * W
            e = h // 2
            idn.append(("v", org[h]))
            q.append(np.array(V[org[h]]) + o)
            side.append(e)
            m = len(E[e]["P"])
            rng = range(m) if h % 2 == 0 else range(m - 1, -1, -1)
            sh = 0 if h % 2 == 0 else wa[h] * U + wb[h] * W
            for i in rng:
                idn.append(("e", e, i))
                q.append(np.array(E[e]["P"][i]) + sh + o)
                side.append(e)
            a += wa[h]
            b += wb[h]
            h = nxt[h]
            if h == h0:
                break
        F.append(dict(id=idn, q=np.array(q), side=side))
    return F


def crossings(q):
    p = [(round(x * D), round(y * D)) for x, y in q]
    m = len(p)
    out = []
    bx = [
        (
            min(p[i][0], p[(i + 1) % m][0]),
            max(p[i][0], p[(i + 1) % m][0]),
            min(p[i][1], p[(i + 1) % m][1]),
            max(p[i][1], p[(i + 1) % m][1]),
        )
        for i in range(m)
    ]
    order = sorted(range(m), key=lambda i: bx[i][0])
    act = []
    for i in order:
        A = bx[i]
        act = [j for j in act if bx[j][1] >= A[0]]
        for j in act:
            B = bx[j]
            if A[3] < B[2] or B[3] < A[2]:
                continue
            lo, hi = min(i, j), max(i, j)
            if hi - lo < 2 or (lo == 0 and hi == m - 1):
                continue
            if meet(p[lo], p[(lo + 1) % m], p[hi], p[(hi + 1) % m]):
                out.append((lo, hi))
        act.append(i)
    return out


def xpoint(a, b, c, d):
    r = b - a
    s = d - c
    den = r[0] * s[1] - r[1] * s[0]
    if abs(den) < 1e-30:
        return (a + b + c + d) / 4
    t = ((c[0] - a[0]) * s[1] - (c[1] - a[1]) * s[0]) / den
    t = min(1.0, max(0.0, t))
    return a + t * r


def clean(G, V, E, verbose=True):
    U = np.array(G[0:2])
    W = np.array(G[2:4])
    V = [np.array(v, float) for v in V]
    E = [dict(e, P=[np.array(p, float) for p in e["P"]]) for e in E]
    fixes = 0
    for it in range(200):
        F = walk(G, V, E)
        done = True
        for f in F:
            cr = crossings(f["q"])
            if not cr:
                continue
            done = False
            n = len(f["q"])
            i, j = min(cr, key=lambda c: min(c[1] - c[0], n - (c[1] - c[0])))
            if j - i > n - (j - i):
                i, j = j, i + n  # loop = vertices i+1 .. j (cyclic)
            L = [(k % n) for k in range(i + 1, j + 1)]
            junc = [k for k in L if f["id"][k][0] == "v"]
            X = xpoint(f["q"][i % n], f["q"][(i + 1) % n], f["q"][j % n], f["q"][(j + 1) % n])
            dele = {}
            for k in L:
                if f["id"][k][0] == "e":
                    dele.setdefault(f["id"][k][1], set()).add(f["id"][k][2])
            if len(junc) > 1:
                print("cannot clean: loop with %d junctions at (%.5f,%.5f)" % (len(junc), *X))
                return None
            if len(junc) == 1:
                k = junc[0]
                c = f["id"][k][1]
                old = V[c].copy()
                offs = f["q"][k] - V[c]
                eA = f["side"][(k - 1) % n]
                eB = f["side"][k]
                third = [e for e in range(len(E)) if (E[e]["u"] == c or E[e]["v"] == c) and e not in (eA, eB)]
                if len(third) != 1:
                    print("cannot clean: junction %d has no single third border" % c)
                    return None
                e3 = third[0]
                for e, s in dele.items():
                    E[e]["P"] = [p for t, p in enumerate(E[e]["P"]) if t not in s]
                V[c] = X - offs
                if E[e3]["u"] == c:
                    E[e3]["P"].insert(0, old)
                else:
                    E[e3]["P"].append(old + E[e3]["a"] * U + E[e3]["b"] * W)
                if verbose:
                    print(
                        "sliver at junction %d (%.6f,%.6f): moved by %.2e, %d border points dropped"
                        % (c, *old, np.hypot(*(V[c] - old)), sum(len(s) for s in dele.values()))
                    )
            else:
                for e, s in dele.items():
                    E[e]["P"] = [p for t, p in enumerate(E[e]["P"]) if t not in s]
                if verbose:
                    print("loop inside a border near (%.6f,%.6f): %d points dropped" % (*X, len(L)))
            fixes += 1
            break
        if done:
            break
    else:
        print("cannot clean: too many passes")
        return None
    for e in E:
        if not e["P"]:
            a = V[e["u"]]
            b = V[e["v"]] + e["a"] * U + e["b"] * W
            e["P"] = [(a + b) / 2]
    return [tuple(v) for v in V], [dict(e, P=[tuple(p) for p in e["P"]]) for e in E], fixes


if __name__ == "__main__":
    k, s, G, V, E = read(sys.argv[1])
    r = clean(G, V, E)
    if r is None:
        sys.exit(1)
    V2, E2, fixes = r
    write(sys.argv[2], k, s, G, V2, E2, "cleaned (%d fixes) %s" % (fixes, sys.argv[1].split("/")[-1]))
    print("fixes", fixes, "->", sys.argv[2])
