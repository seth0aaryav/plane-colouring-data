"""walls2map.py in.wall out.gmap : row pattern (walls B,F of one tile) -> planar map for the free-form engine; gaps are found automatically"""

import sys, numpy as np


def polys_to_map(P, G, out, T=1e-9, k=6, s=0, verb=True):
    """P: list of (colour, polygon) covering one period (up to gaps); G: period vectors as rows"""
    G = np.array(G, float)
    inv = np.linalg.inv(G)
    area = lambda p: 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])
    P = [(c, np.array(p) if area(np.array(p)) > 0 else np.array(p)[::-1]) for c, p in P]
    pts = []
    cellmap = {}

    def idx(q):
        t = q @ inv
        f = t - np.floor(t)
        key = tuple(np.round(f * 1e7).astype(int) % 10**7)
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                for i in cellmap.get(((key[0] + a) % 10**7, (key[1] + b) % 10**7), ()):
                    d = t - pts[i] @ inv
                    r = np.round(d)
                    if np.abs((d - r) @ G).max() < T:
                        return i, int(r[0]), int(r[1])
        pts.append(np.array(q))
        cellmap.setdefault(key, []).append(len(pts) - 1)
        return len(pts) - 1, 0, 0

    for _, p in P:
        for q in p:
            idx(q)
    S = [(i, a, b) for i in range(len(pts)) for a in range(-3, 5) for b in range(-3, 4)]
    SX = np.array([pts[i] + a * G[0] + b * G[1] for i, a, b in S])
    polys = []
    for c, p in P:
        L = []
        n = len(p)
        lo = p.min(0) - 1e-6
        hi = p.max(0) + 1e-6
        Q = SX[((SX > lo) & (SX < hi)).all(1)]
        for j in range(n):
            A, Z = p[j], p[(j + 1) % n]
            e = Z - A
            l = np.hypot(*e)
            if l < T:
                continue
            t = ((Q - A) @ e) / l**2
            d = abs((Q[:, 0] - A[0]) * e[1] - (Q[:, 1] - A[1]) * e[0]) / l
            m = [(0, A)] + [(t[q], Q[q]) for q in np.where((d < T) & (t * l > 2 * T) & ((1 - t) * l > 2 * T))[0]]
            L += [x[1] for x in sorted(m, key=lambda x: x[0])]
        L = [idx(q) + (q,) for q in L]
        L = [x for i, x in enumerate(L) if x[:3] != L[i - 1][:3]]
        polys.append((c, L))
    H = {}
    for fa, (c, L) in enumerate(polys):
        n = len(L)
        for j in range(n):
            (u, a, b, _), (v, a2, b2, _) = L[j], L[(j + 1) % n]
            assert (u, v, a2 - a, b2 - b) not in H, ("double side", pts[u], pts[v])
            H[(u, v, a2 - a, b2 - b)] = (fa, j)
    # borders of gaps = reversed sides without partner
    free = {(v, u, -a, -b) for (u, v, a, b) in H if (v, u, -a, -b) not in H}
    outg = {}
    for e in free:
        outg.setdefault(e[0], []).append(e)
    ngap = 0
    while free:
        e0 = min(free)
        cur = e0
        pa = pb = 0
        L = []
        while True:
            free.discard(cur)
            outg[cur[0]].remove(cur)
            L.append((cur[0], pa, pb, pts[cur[0]] + pa * G[0] + pb * G[1]))
            pa += cur[2]
            pb += cur[3]
            if cur[1] == e0[0] and (pa, pb) == (0, 0):
                break
            c = outg[cur[1]]
            if len(c) > 1:  # turn: the next side clockwise from the reversed incoming one (gap on the left)
                d0 = np.array(pts[cur[0]]) - np.array(pts[cur[1]]) - cur[2] * G[0] - cur[3] * G[1]
                ang = lambda e: np.arctan2(
                    *(
                        (lambda v: (d0[0] * v[1] - d0[1] * v[0], d0 @ v))(
                            pts[e[1]] + e[2] * G[0] + e[3] * G[1] - pts[e[0]]
                        )
                    )
                ) % (2 * np.pi)
                c = sorted(c, key=ang, reverse=True)
            cur = c[0]
        ar = 0.5 * sum(
            L[i][3][0] * L[(i + 1) % len(L)][3][1] - L[(i + 1) % len(L)][3][0] * L[i][3][1] for i in range(len(L))
        )
        polys.append((-1, L))
        ngap += 1
        n = len(L)
        fa = len(polys) - 1
        for j in range(n):
            (u, a, b, _), (v, a2, b2, _) = L[j], L[(j + 1) % n]
            H[(u, v, a2 - a, b2 - b)] = (fa, j)
        assert ar > 0, ("gap area", ar)
    bad = [k_ for k_ in H if (k_[1], k_[0], -k_[2], -k_[3]) not in H]
    assert not bad
    deg = {}
    for u, v, a, b in H:
        deg.setdefault(u, set()).add((v, a, b))
    corner = {u for u in deg if len(deg[u]) >= 3}
    vid = {u: i for i, u in enumerate(sorted(corner))}
    E = []
    done = {}
    for fa, (c, L) in enumerate(polys):
        n = len(L)
        st = [j for j in range(n) if L[j][0] in corner]
        for si, j in enumerate(st):
            e = st[(si + 1) % len(st)]
            m = (e - j) % n or n
            ch = [L[(j + i) % n] for i in range(m + 1)]
            (u, a, b, _), (v, a2, b2, _) = ch[0], ch[-1]
            if j + m >= n and m == n:
                a2, b2 = ch[0][1], ch[0][2]
            path = [pts[x[0]] + (x[1] - a) * G[0] + (x[2] - b) * G[1] for x in ch]
            key = tuple((x[0], x[1] - a, x[2] - b) for x in ch)
            rk = tuple((x[0], x[1] - a2, x[2] - b2) for x in ch[::-1])
            if rk in done:
                hh = done[rk] ^ 1
            else:
                hh = 2 * len(E)
                E.append([vid[u], vid[v], a2 - a, b2 - b, None, None, None, None, path[1:-1]])
            done[key] = hh
            E[hh // 2][4 + (hh & 1)] = (c, b)
            E[hh // 2].append((hh, fa, si, len(st)))
    nxt = {}
    byf = {}
    for e in E:
        for t in e[9:]:
            byf[(t[1], t[2])] = (t[0], t[3])
    for (fa, si), (hh, n) in byf.items():
        nxt[hh] = byf[(fa, (si + 1) % n)][0]
    cw = sum(area(np.array([x[3] for x in L])) for c, L in polys) / np.linalg.det(G)
    if verb:
        print(
            "points",
            len(pts),
            "corners",
            len(corner),
            "edges",
            len(E),
            "tiles",
            len(P),
            "gaps",
            ngap,
            "V-E+F",
            len(corner) - len(E) + len(polys),
            "area sum/cell %.12f" % cw,
        )
    with open(out, "w") as o:
        o.write("%d %d %.17g %.17g %.17g %.17g %d %d\n" % (k, s, *G[0], *G[1], len(vid), len(E)))
        for u in sorted(corner):
            o.write("%.17g %.17g\n" % tuple(pts[u]))
        for i, e in enumerate(E):
            o.write(
                "%d %d %d %d %d %d %d %d %d"
                % (e[0], e[1], e[2], e[3], e[4][0], e[5][0], nxt[2 * i], nxt[2 * i + 1], len(e[8]))
                + "".join(" %.17g %.17g" % tuple(q) for q in e[8])
                + "\n"
            )
        o.write("# blank 0\n")


if __name__ == "__main__":
    z = np.load(sys.argv[1] + ".npz")
    w, H, d0 = float(z["w"]), float(z["H"]), float(z["d0"])
    h = w / 2
    tile = np.vstack([np.c_[z["xb"], z["B"]], np.c_[z["xf"], z["F"]][::-1]])
    P = []
    for r in (0, 1):
        for k in range(3):
            for s in (1, -1):
                e = s if r == 0 else -s
                P.append(
                    (
                        (k + 1) % 3 + (0 if s > 0 else 3),
                        np.c_[3 * r * h + k * w + (w + d0 if e < 0 else 0) + e * tile[:, 0], r * H + s * tile[:, 1]],
                    )
                )
    polys_to_map(P, [[3 * w, 0], [0, 2 * H]], sys.argv[2])
