"""chain.py seed.gmap out.fam dtop dbottom [spacing] [ratio] : pieces of the family between dtop and dbottom, written with whole-number corners"""

import sys

sys.path.insert(0, ".")
from fam import *
from fractions import Fraction as Q


def ratcircle(c, s, den):  # rational point near (c,s) on the unit circle
    t = Q(s / (1 + c)).limit_denominator(den)
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def fixed(fr, z, d, X, w, it=14, tr=0.004, sm=2e-5):
    """best margin at distance d for a frame that is kept fixed"""
    z = z.copy()
    z[0] = X
    z[1] = w
    m, _ = margin(fr, z, [d])
    for k in range(it):
        A = STEP(fr, z, [d], tr, sm)
        if A[0] is None:
            tr /= 2
            continue
        dz = A[0]
        m2, _ = margin(fr, z + dz, [d])
        if m2 > m:
            done = m2 - m < 1e-3 * abs(m2)
            z = z + dz
            m = m2
            tr = min(0.01, tr * 1.3)
        else:
            tr *= 0.4
            done = False
        if done or tr < 1e-7:
            break
    return z, m


import fam


def STEP(fr, z, ds, tr, sm):  # like fam.step with the two frame variables frozen
    old = fam.linprog

    def lp(c, **k):
        b = list(k["bounds"])
        b[0] = b[1] = (0, 0)
        k["bounds"] = b
        return old(c, **k)

    fam.linprog = lp
    try:
        return fam.step(fr, z, ds, tr, sm)
    finally:
        fam.linprog = old


def writepiece(fr, o, lo, hi, X, y, w, v, z1, z2, dec):
    """exact corners of one piece; lo, hi, X, y, w, v are fractions; free corners are rounded to the grid 1/N"""
    from math import lcm

    N = 2 * dec
    for q in (X, y, w, v):
        N = lcm(N, q.denominator)
    I = lambda q: (lambda r: (r.numerator if r.denominator == 1 else 1 / 0))(q * N)
    S = fr.S
    P = [None] * len(S.P)
    for i in fr.free:
        k = fr.idx[i]
        P[i] = tuple(round(Q(float(a)) * N) for a in (z1[k], z1[k + 1], z2[k], z2[k + 1]))
    U = (I(2 * w), 0)
    V = (I(w), I(v))
    for i, (name, a, b) in fr.sp.items():
        r = []
        a, b = int(a), int(b)
        for d in (lo, hi):
            h = d / 2
            T = {
                "A": (h, y),
                "A2": (-h, y),
                "B": (-h, -y),
                "B2": (h, -y),
                "E": (X - h, 0),
                "F": (X + h, 0),
                "C": (h - X, 0),
                "C2": (-h - X, 0),
            }[name]
            r += [I(Q(T[0])) - a * U[0] - b * V[0], I(Q(T[1])) - a * U[1] - b * V[1]]
        P[i] = tuple(r)
    o.write("%d\n%d %d\n%d %d %d %d\n%d\n" % (N, I(lo), I(hi), *U, *V, len(S.F)))
    for c, p in S.F:
        q = [
            (
                P[i][0] + a * U[0] + b * V[0],
                P[i][1] + a * U[1] + b * V[1],
                P[i][2] + a * U[0] + b * V[0],
                P[i][3] + a * U[1] + b * V[1],
            )
            for i, a, b in ((i, int(a), int(b)) for i, a, b in p)
        ]
        A = sum(q[j - 1][0] * q[j][1] - q[j][0] * q[j - 1][1] for j in range(len(q)))
        if A < 0:
            q = q[::-1]
        o.write("%d %d %s\n" % (6 if c < 0 else c + 1, len(q), " ".join("%d %d %d %d" % t for t in q)))


if __name__ == "__main__":
    f, out, dt, db = sys.argv[1], sys.argv[2], Q(sys.argv[3]), Q(sys.argv[4])
    h = float(sys.argv[5]) if len(sys.argv) > 5 else 0.07
    ratio = float(sys.argv[6]) if len(sys.argv) > 6 else 1.5
    dm = float(sys.argv[7]) if len(sys.argv) > 7 else 0.294337
    DEC = 10**12
    d0 = float(open(f).read().split()[-1])
    S = Pat(f)
    fr = Frame(S, d0)
    fr.S = S.resample(h)
    fr.reindex()
    z = fr.start()
    z, m = optimise(fr, z, [d0], 40, 0.02, 2e-5, False)
    d = dt
    t0 = time.time()
    n = 0
    o = open(out, "w")
    z, m = optimise(fr, z, [float(d)], 40, 0.01, 2e-5, False)
    print("top d", float(d), "margin %.3e" % m)
    while d > db:
        lo = max(db, Q(round((dm + (float(d) - dm) / ratio) * DEC), DEC))
        tries = 0
        while True:
            mid = float(lo + d) / 2
            zm, mm = optimise(fr, z, [mid], 14, min(0.004, float(d) - dm), 2e-5, False)
            den = int(max(300, (max(mm, 1e-9) * 0.003) ** -0.5))
            X, y = ratcircle(zm[0], np.sqrt(1 - zm[0] ** 2), den)
            dc, ds = ratcircle(np.sqrt(1 - (zm[1] - zm[0]) ** 2), zm[1] - zm[0], den)
            w = X + ds
            v = y + dc
            z1, m1 = fixed(fr, zm, float(lo), float(X), float(w))
            z2, m2 = fixed(fr, z1, float(d), float(X), float(w))
            if min(m1, m2) > 0.12 * mm and min(m1, m2) > 0:
                break
            tries += 1
            if tries > 12:
                print("stuck at", float(d), float(lo), m1, m2, mm)
                o.close()
                sys.exit(1)
            lo = Q(round((lo + d) / 2 * DEC), DEC)
        n += 1
        writepiece(fr, o, lo, d, X, y, w, v, z1, z2, DEC)
        o.flush()
        print(
            "piece %d: d %.9f .. %.9f  margins %.2e %.2e (best at the middle %.2e)  %.0fs"
            % (n, float(lo), float(d), m1, m2, mm, time.time() - t0),
            flush=True,
        )
        z = z1
        d = lo
