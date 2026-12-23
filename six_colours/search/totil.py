"""totil.py out.gmap : Levy Ezra's pattern as an exact map for the engine: 12 tiles (colours 0-5) and 18 gaps per cell"""

import sys, numpy as np
from prof import B, F, w, H, d0

h = w / 2
B = B.copy()
F = F.copy()
B[0, 1] = B[-1, 1] = (B[0, 1] + B[-1, 1]) / 2
F[0, 1] = F[-1, 1] = (F[0, 1] + F[-1, 1]) / 2  # the two ends differ by 3e-7 only


def ext(K, a, b):
    """knots of the periodic wall between a and b"""
    o = []
    for m in range(-2, 3):
        for i, (x, y) in enumerate(K):
            if i == len(K) - 1:
                continue
            o.append((x + m * w, y))
    o = sorted(o)
    return [(x, y) for x, y in o if a - 1e-12 <= x <= b + 1e-12]


f = lambda x: np.interp(np.mod(x, w), F[:, 0], F[:, 1])
P = []  # colour, polygon in the plane
tile = np.vstack([B, F[::-1]])
for r in (0, 1):
    for k in range(3):
        for s in (1, -1):
            e = s if r == 0 else -s
            q = np.c_[3 * r * h + k * w + (w + d0 if e < 0 else 0) + e * tile[:, 0], r * H + s * tile[:, 1]]
            P.append(((k + 1) % 3 + (0 if s > 0 else 3), q))


def put(r, k, q):
    q = np.array(q)
    P.append((-1, np.c_[k * w + q[:, 0], q[:, 1]] if r == 0 else np.c_[3 * h + k * w + w + d0 - q[:, 0], H + q[:, 1]]))


tl, tr = 0.495287833184 - w, 0.026277701846
top = ext(B, tl, tr)
bot = [(d0 - x, -y) for x, y in ext(B, d0 - tr, d0 - tl)][::-1]
wl = 0.495069652127 - w
wr = 0.007582506344
low = ext(F, wl, wr)
up = [(x - h, H - y) for x, y in ext(F, wl + h, wr + h)]
lo2 = ext(F, h + wl, h + wr)
up2 = [(x - h, H - y) for x, y in ext(F, 2 * h + wl, 2 * h + wr)]
g0 = bot[:] + top[::-1]
g1 = low + up[::-1]
g2 = lo2 + up2[::-1]


def clean(q):
    o = []
    for p in q:
        if not o or np.hypot(p[0] - o[-1][0], p[1] - o[-1][1]) > 1e-10:
            o.append(p)
    if np.hypot(o[0][0] - o[-1][0], o[0][1] - o[-1][1]) < 1e-10:
        o.pop()
    return o


for r in (0, 1):
    for k in range(3):
        for g in (g0, g1, g2):
            put(r, k, clean(g))
G = np.array([[3 * w, 0], [0, 2 * H]])
inv = np.linalg.inv(G)
area = lambda p: 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])
print(
    "sum of areas / cell",
    sum(abs(area(p)) for c, p in P) / np.linalg.det(G),
    "gaps",
    sum(abs(area(p)) for c, p in P if c < 0) / np.linalg.det(G),
)
P = [(c, p if area(p) > 0 else p[::-1]) for c, p in P]
pts = []
T = 1e-9


def idx(q):
    if pts:
        t = (q - np.array(pts)) @ inv
        k = np.round(t)
        d = abs((t - k) @ G).max(1)
        i = d.argmin()
        if d[i] < T:
            return int(i), int(k[i, 0]), int(k[i, 1])
    pts.append(np.array(q))
    return len(pts) - 1, 0, 0


for _, p in P:
    for q in p:
        idx(q)
S = [(i, a, b) for i in range(len(pts)) for a in range(-2, 4) for b in range(-2, 3)]
SX = np.array([pts[i] + a * G[0] + b * G[1] for i, a, b in S])
polys = []
for c, p in P:
    n = len(p)
    L = []
    for j in range(n):
        A, Z = p[j], p[(j + 1) % n]
        e = Z - A
        l = np.hypot(*e)
        t = ((SX - A) @ e) / l**2
        d = abs((SX[:, 0] - A[0]) * e[1] - (SX[:, 1] - A[1]) * e[0]) / l
        m = [(0, A)] + [(t[q], SX[q]) for q in np.where((d < T) & (t * l > 2 * T) & ((1 - t) * l > 2 * T))[0]]
        L += [x[1] for x in sorted(m, key=lambda x: x[0])]
    polys.append((c, [idx(q) + (q,) for q in L]))
H2 = {}
for fa, (c, L) in enumerate(polys):
    n = len(L)
    for j in range(n):
        (u, a, b, _), (v, a2, b2, _) = L[j], L[(j + 1) % n]
        assert (u, v, a2 - a, b2 - b) not in H2, (u, v)
        H2[(u, v, a2 - a, b2 - b)] = (fa, j)
deg = {}
for u, v, a, b in H2:
    deg.setdefault(u, set()).add((v, a, b))
bad = [k for k in H2 if (k[1], k[0], -k[2], -k[3]) not in H2]
print("unmatched sides", len(bad))
assert not bad, [(pts[k[0]], pts[k[1]]) for k in bad[:4]]
corner = {u for u in deg if len(deg[u]) >= 3}
print(
    "points",
    len(pts),
    "corners",
    len(corner),
    "degrees",
    set(len(x) for u, x in deg.items() if u in corner),
    "faces",
    len(polys),
)
vid = {u: i for i, u in enumerate(sorted(corner))}
E = []
done = {}
for fa, (c, L) in enumerate(polys):
    n = len(L)
    st = [j for j in range(n) if L[j][0] in corner]
    for s, j in enumerate(st):
        e = st[(s + 1) % len(st)]
        m = (e - j) % n or n
        ch = [L[(j + i) % n] for i in range(m + 1)]
        (u, a, b, _), (v, a2, b2, _) = ch[0], ch[-1]
        path = [pts[x[0]] + (x[1] - a) * G[0] + (x[2] - b) * G[1] for x in ch]
        key = tuple((x[0], x[1] - a, x[2] - b) for x in ch)
        rk = tuple((x[0], x[1] - a2, x[2] - b2) for x in ch[::-1])
        if rk in done:
            hh = done[rk] ^ 1
        else:
            hh = 2 * len(E)
            E.append([vid[u], vid[v], a2 - a, b2 - b, None, None, None, None, path[1:-1]])
        done[key] = hh
        E[hh // 2][4 + (hh & 1)] = c
        E[hh // 2].append((hh, fa, s, len(st)))
nxt = {}
byf = {}
for e in E:
    for t in e[9:]:
        byf[(t[1], t[2])] = (t[0], t[3])
for (fa, s), (hh, n) in byf.items():
    nxt[hh] = byf[(fa, (s + 1) % n)][0]
with open(sys.argv[1], "w") as o:
    o.write("6 0 %.15f %.15f %.15f %.15f %d %d\n" % (*G[0], *G[1], len(vid), len(E)))
    for u in sorted(corner):
        o.write("%.15f %.15f\n" % tuple(pts[u]))
    for i, e in enumerate(E):
        o.write(
            "%d %d %d %d %d %d %d %d %d" % (e[0], e[1], e[2], e[3], e[4], e[5], nxt[2 * i], nxt[2 * i + 1], len(e[8]))
            + "".join(" %.15f %.15f" % tuple(q) for q in e[8])
            + "\n"
        )
    o.write("# blank 0\n")
print("edges", len(E), "V-E+F", len(corner) - len(E) + len(polys))
