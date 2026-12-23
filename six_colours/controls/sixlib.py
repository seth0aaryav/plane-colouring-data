"""helpers for .six files (exact whole numbers)"""

import math


def load(fn):
    t = open(fn).read().split()
    assert t[0] == "SIX1"
    D = int(t[2])
    U = (int(t[4]), int(t[5]))
    W = (int(t[7]), int(t[8]))
    pm = list(map(int, t[10:16]))
    n = int(t[17])
    i = 18
    T = []
    for _ in range(n):
        c, m = int(t[i]), int(t[i + 1])
        T.append((c, [(int(t[i + 2 + 2 * j]), int(t[i + 3 + 2 * j])) for j in range(m)]))
        i += 2 + 2 * m
    return D, U, W, pm, T


def save(fn, D, U, W, pm, T):
    with open(fn, "w") as o:
        o.write(
            "SIX1\nD %d\nU %d %d\nW %d %d\nPERM %s\nN %d\n"
            % (D, U[0], U[1], W[0], W[1], " ".join(map(str, pm)), len(T))
        )
        for c, p in T:
            o.write("%d %d %s\n" % (c, len(p), " ".join("%d %d" % tuple(z) for z in p)))


def area2(p):
    return sum(p[i][0] * p[(i + 1) % len(p)][1] - p[i][1] * p[(i + 1) % len(p)][0] for i in range(len(p)))
