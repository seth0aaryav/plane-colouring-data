"""super.py in.gmap out.gmap K L            : the K x L super-cell of a map (K copies along U, L along W)
   super.py in.gmap out.gmap m11 m12 m21 m22 : general sub-lattice, new periods U' = m11 U + m12 W, W' = m21 U + m22 W (index |det|)
Only for colour rule s = 0 (colours do not change along W). Copies of junctions and borders get index offsets
(copy c of junction v -> v + nv*c, copy c of border e -> e + ne*c); wrap numbers and next-pointers are recomputed.
"""

import sys
from fractions import Fraction
from math import floor


def read(fn):
    t = open(fn).read().split("#")[0].split("\n")
    h = t[0].split()
    k, s = int(h[0]), int(h[1])
    G = [float(x) for x in h[2:6]]
    nv, ne = int(h[6]), int(h[7])
    V = [[float(x) for x in l.split()] for l in t[1 : 1 + nv]]
    E = []
    for l in t[1 + nv : 1 + nv + ne]:
        f = l.split()
        u, v, a, b, c1, c2, n1, n2, m = map(int, f[:9])
        P = [float(x) for x in f[9:]]
        assert len(P) == 2 * m
        E.append(dict(u=u, v=v, a=a, b=b, c1=c1, c2=c2, n1=n1, n2=n2, P=[(P[2 * i], P[2 * i + 1]) for i in range(m)]))
    return k, s, G, V, E


def write(fn, k, s, G, V, E, note=""):
    with open(fn, "w") as o:
        o.write("%d %d %s %d %d\n" % (k, s, " ".join(repr(float(g)) for g in G), len(V), len(E)))
        for x, y in V:
            o.write("%r %r\n" % (float(x), float(y)))
        for e in E:
            o.write(
                "%d %d %d %d %d %d %d %d %d"
                % (e["u"], e["v"], e["a"], e["b"], e["c1"], e["c2"], e["n1"], e["n2"], len(e["P"]))
            )
            for x, y in e["P"]:
                o.write(" %r %r" % (float(x), float(y)))
            o.write("\n")
        o.write("# %s\n" % note)


def supercell(k, s, G, V, E, M):
    """M = ((m11,m12),(m21,m22)) integer rows: new periods in terms of the old ones."""
    assert s == 0, "colour rule must be 0"
    (m11, m12), (m21, m22) = M
    det = m11 * m22 - m12 * m21
    assert det != 0
    n = abs(det)

    def red(p, q):
        # (p,q) = rep + a'*(m11,m12) + b'*(m21,m22), with (alpha,beta) = (p,q) M^-1, a' = floor(alpha), b' = floor(beta)
        al = Fraction(p * m22 - q * m21, det)
        be = Fraction(-p * m12 + q * m11, det)
        a, b = floor(al), floor(be)
        return (p - a * m11 - b * m21, q - a * m12 - b * m22), a, b

    # coset representatives
    reps = []
    seen = {}
    R = abs(m11) + abs(m12) + abs(m21) + abs(m22) + 1
    for p in range(-R, R + 1):
        for q in range(-R, R + 1):
            r, a, b = red(p, q)
            if r not in seen:
                seen[r] = len(reps)
                reps.append(r)
    assert len(reps) == n, (len(reps), n)
    nv, ne = len(V), len(E)
    U = (G[0], G[1])
    W = (G[2], G[3])
    G2 = [m11 * U[0] + m12 * W[0], m11 * U[1] + m12 * W[1], m21 * U[0] + m22 * W[0], m21 * U[1] + m22 * W[1]]
    V2 = []
    for i, j in reps:
        for x, y in V:
            V2.append((x + i * U[0] + j * W[0], y + i * U[1] + j * W[1]))

    def half(h, cell):
        # index of the copy of half-border h whose origin junction sits in the copy 'cell' (a coset representative)
        e = h // 2
        if h & 1:
            r, _, _ = red(cell[0] - E[e]["a"], cell[1] - E[e]["b"])
            return 2 * (e + ne * seen[r]) + 1
        return 2 * (e + ne * seen[cell])

    E2 = []
    for c, (i, j) in enumerate(reps):
        for e in E:
            r, a2, b2 = red(i + e["a"], j + e["b"])  # where the end junction sits
            d = dict(
                u=e["u"] + nv * c,
                v=e["v"] + nv * seen[r],
                a=a2,
                b=b2,
                c1=e["c1"],
                c2=e["c2"],
                n1=half(e["n1"], r),
                n2=half(e["n2"], (i, j)),
                P=[(x + i * U[0] + j * W[0], y + i * U[1] + j * W[1]) for x, y in e["P"]],
            )
            E2.append(d)
    return k, s, G2, V2, E2


if __name__ == "__main__":
    a = sys.argv
    k, s, G, V, E = read(a[1])
    if len(a) == 5:
        M = ((int(a[3]), 0), (0, int(a[4])))
    else:
        M = ((int(a[3]), int(a[4])), (int(a[5]), int(a[6])))
    k, s, G2, V2, E2 = supercell(k, s, G, V, E, M)
    write(a[2], k, s, G2, V2, E2, "super-cell %s of %s" % (M, a[1].split("/")[-1]))
    print("wrote", a[2], "junctions", len(V2), "borders", len(E2), "cell", G2)
