"""
From Parts' lattice M to the Moser ring R_2 = Z[omega, omega_3, 1/3] (1 Dec 2026).

omega = e^{i pi/3}, eta = e^{i phi} = (sqrt33 + i sqrt3)/6 with phi = arcsin(1/sqrt12), omega_3 = eta^2 = (5 + i sqrt11)/6.
K = Q(sqrt-3, sqrt33), O_K = Z[omega, beta] with beta = (1 + sqrt-11)/2, and R_2 = O_K[1/3]. M is the Z-span of the
54 unit vectors omega^a eta^j (|j| <= 4); M_m is the span of omega^a eta^j (|j| <= m).

Facts checked here exactly (with the classification of the 4-colourings of M, they give the 4-colourings of R_2 and
of every M_m, m >= 4):
 (R1) O_K is contained in M: 1, omega, beta, omega*beta lie in M.
      Hence M/8M -> R_2/8R_2 is onto (O_K/8O_K = R_2/8R_2 since 3 is invertible mod 8) and both have order 8^4, so it is
      an isomorphism; the same holds for M_m/8M_m.
 (R2) The classes modulo 8R_2 of all unit vectors omega^a eta^b (all b; these are all the unit vectors of R_2, see the
      paper) are exactly the 36 classes of the 54 unit vectors of H_4. Also reports the multiplicative order of eta mod 8.
 (R3) Orbits of the 9120 colourings under colour permutations, translations, rotations by omega and by eta, and
      reflection (Hubai reported 22 essentially different colourings of R_2).

Usage: python -I structure/moser_ring.py
"""
import itertools, os, sys, time
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import check_ring_rigidity as RR
from check_lattice_colourings import lattices, ZERO, add

DEN = RR.DEN
# elements of K as (a, b, c, d): (a + b sqrt33) + i (c sqrt3 + d sqrt11), rationals


def mul(z, w):
    a, b, c, d = z; e, f, g, h = w
    return (a * e + 33 * b * f - 3 * c * g - 11 * d * h,
            a * f + e * b - c * h - g * d,
            a * g + 11 * b * h + e * c + 11 * f * d,
            a * h + 3 * b * g + e * d + 3 * f * c)


def conjz(z):
    a, b, c, d = z
    return (a, b, -c, -d)


ONE = (Fr(1), Fr(0), Fr(0), Fr(0))
OMEGA = (Fr(1, 2), Fr(0), Fr(1, 2), Fr(0))
ETA = (Fr(0), Fr(1, 6), Fr(1, 6), Fr(0))
BETA = (Fr(1, 2), Fr(0), Fr(0), Fr(1, 2))


def norm1(z):
    a, b, c, d = z                     # |z|^2 = a^2 + 33 b^2 + 3 c^2 + 11 d^2 + 2 sqrt33 (ab + cd)
    return a * a + 33 * b * b + 3 * c * c + 11 * d * d == 1 and a * b + c * d == 0


def to_pt(z):
    """point tuple at denominator DEN, or None if not integral there"""
    v = [t * DEN for t in z]
    if any(t.denominator != 1 for t in v):
        return None
    a, b, c, d = (int(t) for t in v)
    return (a, 0, 0, b, 0, c, d, 0)


def main():
    t0 = time.time()
    S = RR.load_h4(); res = {s: RR.residues(s) for s in S}; LC = lattices(S, res); keys = list(LC)
    BM = RR.hnf([RR.V4(s) for s in S])
    inM = lambda p: p is not None and RR.reduce(RR.V4(p), BM) == (0, 0, 0, 0)
    T = lambda p: (RR.residues(p) if p != ZERO else (0, 0)) + tuple(RR.reduce(RR.V4(p), LC[k]) for k in keys)

    # (R1) O_K in M
    okR1 = all(inM(to_pt(z)) for z in (ONE, OMEGA, BETA, mul(OMEGA, BETA)))
    print(f"(R1) 1, omega, beta, omega*beta lie in M: {okR1}")

    def cls(z):
        """class in M/8M of z in R_2: z = c 3^k z (mod 8R_2) with c = 3^k mod 8 and 3^k z in M"""
        for k in range(0, 40):
            p = to_pt(tuple(t * 3 ** k for t in z))
            if inM(p):
                c = pow(3, k, 8)
                return T(tuple(c * t for t in p))
        raise ValueError("no power of 3 brings z into M")

    rep = {T(ZERO): ZERO}; fr = [ZERO]
    while fr:
        nxt = []
        for p in fr:
            for s in S:
                q = add(p, s); t = T(q)
                if t not in rep:
                    rep[t] = q; nxt.append(q)
        fr = nxt
    tl = list(rep); tid = {t: i for i, t in enumerate(tl)}; NG = len(tl)
    unit_cls = {tid[T(s)] for s in S}
    # (R2) classes of omega^a eta^b
    pw = {0: ONE}
    for b in range(1, 25):
        pw[b] = mul(pw[b - 1], ETA); pw[-b] = conjz(pw[b])
    om = [ONE]
    for a in range(5):
        om.append(mul(om[-1], OMEGA))
    allc = set(); bad = 0
    for b, e in pw.items():
        for o in om:
            u = mul(o, e)
            bad += not norm1(u)
            allc.add(tid[cls(u)])
    order = next(t for t in range(1, 25) if cls(pw[t]) == cls(ONE))
    okR2 = allc == unit_cls and bad == 0
    print(f"(R2) unit vectors omega^a eta^b, |b| <= 24: {len(pw) * 6} (norm 1: {bad == 0}); classes mod 8R_2: {len(allc)}; "
          f"classes of the 54 unit vectors of H_4: {len(unit_cls)}; equal: {allc == unit_cls}; order of eta mod 8: {order}")

    # the 9120 colourings
    cols = {}
    for (w, c) in keys:
        rho = np.array([t[w] for t in tl], dtype=np.int64)
        lab = [RR.reduce(RR.V4(rep[t]), LC[(w, c)]) for t in tl]
        ks = sorted(set(lab)); kid = {k: i for i, k in enumerate(ks)}; cos = np.array([kid[l] for l in lab])
        for bits in itertools.product((0, 1), repeat=8):
            base = rho ^ (c * np.array(bits, dtype=np.int64)[cos])
            for sg in itertools.permutations(range(4)):
                v = np.array(sg, dtype=np.int8)[base]; cols[v.tobytes()] = v
    C = list(cols.values())
    asK = lambda p: tuple(Fr(p[i], DEN) for i in (0, 3, 5, 6))
    BMb = [tuple(row) for _, row in BM]
    basis = [(r[0], 0, 0, r[1], 0, r[2], r[3], 0) for r in BMb]
    gens = {
        "translations": [np.array([tid[T(add(rep[t], b))] for t in tl]) for b in basis],
        "rotation by omega": [np.array([tid[cls(mul(OMEGA, asK(rep[t])))] for t in tl])],
        "rotation by eta": [np.array([tid[cls(mul(ETA, asK(rep[t])))] for t in tl])],
        "reflection": [np.array([tid[cls(conjz(asK(rep[t])))] for t in tl])],
    }
    for name, gl in gens.items():
        for g in gl:
            assert sorted(g.tolist()) == list(range(NG)), name
    def canon(v):
        vals, first = np.unique(v, return_index=True)
        lut = np.zeros(4, dtype=np.int8); lut[vals[np.argsort(first)]] = np.arange(len(vals), dtype=np.int8)
        return lut[v].tobytes()
    # each symmetry must map colourings to colourings (proper colourings of the same Cayley graph)
    Ckeys = {canon(v) for v in C}
    for name, gl in gens.items():
        ok = all(canon(v[g]) in Ckeys for v in C[:200] for g in gl)
        print(f"     symmetry '{name}' preserves the set of colourings (first 200 checked): {ok}")
    def orbits(names):
        perms = [g for n in names for g in gens[n]]
        seen = set(); n = 0
        for v0 in C:
            k0 = canon(v0)
            if k0 in seen:
                continue
            n += 1; seen.add(k0); st = [v0]
            while st:
                v = st.pop()
                for g in perms:
                    w = v[g]; k = canon(w)
                    if k not in seen:
                        seen.add(k); st.append(w)
        return n
    print(f"(R3) colourings: {len(C)}; up to colour permutations: {len(Ckeys)}")
    for names in (["translations"], ["translations", "rotation by omega", "reflection"],
                  ["translations", "rotation by omega", "rotation by eta"],
                  ["translations", "rotation by omega", "rotation by eta", "reflection"]):
        print(f"     up to colour permutations and {', '.join(names)}: {orbits(names)}")
    print("RESULT:", "(R1), (R2) hold" if okR1 and okR2 else "FAILED", f"({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
