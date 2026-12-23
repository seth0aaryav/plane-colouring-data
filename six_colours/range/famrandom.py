"""famrandom.py file.fam [pairs] : a second test that has nothing to do with the exact checker. Random points of the plane, coloured by looking up the tile they lie in;
random partners at distance exactly 1 and exactly d. No pair at distance 1 may be equal in colours 1-5, no pair at distance d may be 6-6. Control: the same count for slightly wrong distances must find conflicts.
"""

import sys, numpy as np

rng = np.random.default_rng(12345)
t = open(sys.argv[1]).read().split()
M = int(float(sys.argv[2])) if len(sys.argv) > 2 else 400000
i = 0
L = []
while i < len(t):
    N = int(t[i])
    d1, d2, ux, uy, vx, vy = [int(x) / N for x in t[i + 1 : i + 7]]
    n = int(t[i + 7])
    i += 8
    T = []
    for _ in range(n):
        c, m = int(t[i]), int(t[i + 1])
        T.append((c, np.array([int(x) / N for x in t[i + 2 : i + 2 + 4 * m]]).reshape(m, 4)))
        i += 2 + 4 * m
    L.append((d1, d2, np.array([[ux, uy], [vx, vy]]), T))


def colour(P, G, T, s):
    """colour of every point; also checks that each point lies in exactly one tile"""
    col = np.zeros(len(P), int)
    hits = np.zeros(len(P), int)
    Gi = np.linalg.inv(G)
    for c, q in T:
        q = (1 - s) * q[:, :2] + s * q[:, 2:]
        o = q.mean(0)
        f = (P - o) @ Gi
        b = f - np.round(f)
        for a in (-1, 0, 1):
            for e in (-1, 0, 1):
                X = (b + [a, e]) @ G + o
                inb = np.where(
                    (X[:, 0] > q[:, 0].min())
                    & (X[:, 0] < q[:, 0].max())
                    & (X[:, 1] > q[:, 1].min())
                    & (X[:, 1] < q[:, 1].max())
                )[0]
                if len(inb) == 0:
                    continue
                x, y = X[inb].T
                ins = np.zeros(len(inb), bool)
                r = np.roll(q, -1, 0)
                for (x0, y0), (x1, y1) in zip(q, r):
                    k = (y0 > y) != (y1 > y)
                    if k.any():
                        ins[k] ^= x[k] < x0 + (y[k] - y0) * (x1 - x0) / (y1 - y0)
                col[inb[ins]] = c
                hits[inb[ins]] += 1
    return col, hits


tot = np.zeros(6, int)
npairs = 0
for k in range(max(6, min(len(L), 40))):
    d1, d2, G, T = L[rng.integers(len(L))] if k >= len(L) else L[k]
    s = rng.random()
    d = (1 - s) * d1 + s * d2
    P = (rng.random((M, 2)) * 8 - 4) @ G
    th = rng.random(M) * 2 * np.pi
    u = np.c_[np.cos(th), np.sin(th)]
    c0, h = colour(P, G, T, s)
    assert (h == 1).mean() > 1 - 1e-5, h
    c1, _ = colour(P + u, G, T, s)
    c2, _ = colour(P + d * u, G, T, s)
    c3, _ = colour(P + 1.01 * u, G, T, s)
    c4, _ = colour(P + 0.99 * u, G, T, s)
    c5, _ = colour(P + 1.1 * d * u, G, T, s)
    c6, _ = colour(P + 0.9 * d * u, G, T, s)
    npairs += M
    tot += [
        ((c0 == c1) & (c0 < 6)).sum(),
        ((c0 == c2) & (c0 == 6)).sum(),
        ((c0 == c3) & (c0 < 6)).sum(),
        ((c0 == c4) & (c0 < 6)).sum(),
        ((c0 == c5) & (c0 == 6)).sum(),
        ((c0 == c6) & (c0 == 6)).sum(),
    ]
print(
    "%s: %d random pairs per distance. Conflicts at distance 1: %d, at distance d: %d. Controls (must be > 0): distance 1.01: %d, 0.99: %d, 1.1d: %d, 0.9d: %d"
    % (sys.argv[1].split("/")[-1], npairs, *tot)
)
