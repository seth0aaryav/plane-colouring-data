"""selfx.py file.six : where do tiles cross themselves?"""

import sys


def load(fn):
    t = open(fn).read().split()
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


def crossings(p):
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
    for i in range(m):
        A = bx[i]
        for j in range(i + 2, m):
            if i == 0 and j == m - 1:
                continue
            B = bx[j]
            if A[1] < B[0] or B[1] < A[0] or A[3] < B[2] or B[3] < A[2]:
                continue
            if meet(p[i], p[(i + 1) % m], p[j], p[(j + 1) % m]):
                out.append((i, j))
    return out


if __name__ == "__main__":
    D, U, W, pm, T = load(sys.argv[1])
    for k, (c, p) in enumerate(T):
        for i, j in crossings(p):
            m = len(p)
            print(
                "tile",
                k,
                "colour",
                c,
                "sides",
                i,
                j,
                "of",
                m,
                *["(%.6f,%.6f)" % (p[q % m][0] / D, p[q % m][1] / D) for q in (i, i + 1, j, j + 1)]
            )
