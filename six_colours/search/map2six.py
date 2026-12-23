"""map2six.py in.gmap out.six [bits] : exact tiling with whole-number coordinates (units 2^-bits). Every corner is rounded once, so neighbouring tiles still share the same sides."""

import sys
from selfx import ori, meet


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


PERMS = [
    [1, 0, 2, 3, 4, 5],
    [1, 0, 3, 2, 4, 5],
    [1, 2, 0, 3, 4, 5],
    [1, 2, 3, 0, 4, 5],
    [1, 2, 0, 4, 3, 5],
    None,
    None,
    None,
    None,
    None,
]


def perm(k, s, src="gap.hpp"):
    if s < 10:
        return [(c + s) % k for c in range(k)]
    import re, os

    t = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), src)).read()
    t = t[t.index("PERMS[20][6] = {") + len("PERMS[20][6] = ") :]
    t = t[: t.index(";")]
    L = re.findall(r"\{([0-9, ]*)\}", t)
    p = [int(x) for x in L[s - 10].split(",")]
    assert sorted(p) == list(range(6))
    return p


def main():
    f, out = sys.argv[1:3]
    bits = int(sys.argv[3]) if len(sys.argv) > 3 else 32
    D = 2**bits
    r = lambda x: round(x * D)
    k, s, G, V, E = read(f)
    assert k == 6
    G = [r(x) for x in G]
    V = [(r(a), r(b)) for a, b in V]
    H = {}
    for e, (q, p) in enumerate(E):
        u, v, a, b, c1, c2, n1, n2, m = q
        p = [(r(x), r(y)) for x, y in p]
        sx, sy = a * G[0] + b * G[2], a * G[1] + b * G[3]
        full = [V[u]] + p + [(V[v][0] + sx, V[v][1] + sy)]
        g = [full[0]]
        for z in full[1:]:
            if z != g[-1]:
                g.append(z)
        assert len(g) > 1, "side shrank to a point"
        again = True
        while again:  # cut out loops and spikes of this border
            again = False
            for i in range(len(g) - 2):
                g0, g1, g2 = g[i], g[i + 1], g[i + 2]
                if ori(g0, g1, g2) == 0 and (g0[0] - g1[0]) * (g2[0] - g1[0]) + (g0[1] - g1[1]) * (g2[1] - g1[1]) > 0:
                    del g[i + 1]
                    again = True
                    print("spike removed on border", e)
                    break
                for j in range(i + 2, len(g) - 1):
                    if meet(g[i], g[i + 1], g[j], g[j + 1]):
                        del g[i + 1 : j + 1]
                        again = True
                        print("loop removed on border", e)
                        break
                if again:
                    break
        inner = g[1:-1]
        H[2 * e] = (u, a, b, c1, n1, [V[u]] + inner)
        H[2 * e + 1] = (v, -a, -b, c2, n2, [V[v]] + [(x - sx, y - sy) for x, y in inner[::-1]])
    P = []
    seen = set()
    for h0 in H:
        if h0 in seen:
            continue
        h = h0
        a = b = 0
        p = []
        while 1:
            seen.add(h)
            u, da, db, c, n, q = H[h]
            p += [(x + a * G[0] + b * G[2], y + a * G[1] + b * G[3]) for x, y in q]
            a += da
            b += db
            h = n
            if h == h0:
                break
        assert (a, b) == (0, 0)
        P.append((max(-1, H[h0][3]), p))
    with open(out, "w") as o:
        o.write("SIX1\nD %d\nU %d %d\nW %d %d\nPERM %s\nN %d\n" % (D, *G, " ".join(map(str, perm(k, s))), len(P)))
        for c, p in P:
            o.write("%d %d %s\n" % (c, len(p), " ".join("%d %d" % z for z in p)))
    print("tiles", len(P), "corners", sum(len(p) for _, p in P), "colours", sorted(c for c, _ in P))


if __name__ == "__main__":
    main()
