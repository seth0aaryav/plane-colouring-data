"""
Consequences of the classification of the 4-colourings of Parts' lattice M (1 Dec 2026).

Notation as in structure/check_ring_rigidity.py and structure/check_lattice_colourings.py. Every flip colouring is a
function of the class T(z) = (rho_P(z), rho_P'(z), z mod L_c for the six L_c), and the classes form a group G of
order 4096. This script checks, exactly:

 (P) 8M is the kernel of T: T(8b) = 0 for a basis b of M, and [M : 8M] = 8^4 = 4096 = |G|. So every flip colouring,
     hence (by the classification) every proper 4-colouring of M, is invariant under translation by 8M, and the
     4-colourings of M are exactly the lifts of the proper 4-colourings of the Cayley graph of M/8M = (Z/8)^4 with the
     54 unit vectors as generators.
 (K) Independent count: the proper 4-colourings of that Cayley graph (4096 vertices), enumerated with a SAT solver.
     By the classification it must have exactly 9120.
 (F) The pairs of points of M that have the same colour in every 4-colouring of M: z, z' with z - z' in a lattice F
     (the classes on which all 9120 colourings agree with the origin). Reports [M : F], whether (8/9, 0) is in F, and
     the shortest non-zero vectors of F.
 (U) All unit vectors of M (points of M at distance exactly 1 from the origin), by exact enumeration.
 (O) The number of colourings up to colour permutations, translations by M, rotations by 60 degrees and reflection.

Usage: python -I structure/lattice_extras.py
"""
import itertools, math, os, sys, time
import numpy as np
from pysat.solvers import Solver

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import check_ring_rigidity as RR
from check_lattice_colourings import lattices, ZERO, add

DEN = RR.DEN
P8 = lambda v: (v[0], 0, 0, v[1], 0, v[2], v[3], 0)          # (x1, x33, y3, y11) -> point tuple


def rot60(p):
    x1, x33, y3, y11 = RR.V4(p)
    a, b, c, d = x1 - 3 * y3, x33 - y11, x1 + y3, 3 * x33 + y11
    assert a % 2 == b % 2 == c % 2 == d % 2 == 0
    return P8((a // 2, b // 2, c // 2, d // 2))


def conj(p):
    x1, x33, y3, y11 = RR.V4(p)
    return P8((x1, x33, -y3, -y11))


def euclid(p):
    x1, x33, y3, y11 = RR.V4(p)
    return ((x1 + x33 * math.sqrt(33)) / DEN, (y3 * math.sqrt(3) + y11 * math.sqrt(11)) / DEN)


def main():
    t0 = time.time()
    S = RR.load_h4(); res = {s: RR.residues(s) for s in S}; LC = lattices(S, res); keys = list(LC)
    T = lambda p: (RR.residues(p) if p != ZERO else (0, 0)) + tuple(RR.reduce(RR.V4(p), LC[k]) for k in keys)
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
    cid = lambda p: tid[T(p)]
    # the 9120 colourings as arrays over the classes
    cols = {}
    for (w, c) in keys:
        rho = np.array([t[w] for t in tl], dtype=np.int64)
        lab = [RR.reduce(RR.V4(rep[t]), LC[(w, c)]) for t in tl]
        ks = sorted(set(lab)); kid = {k: i for i, k in enumerate(ks)}; cos = np.array([kid[l] for l in lab])
        for bits in itertools.product((0, 1), repeat=8):
            base = rho ^ (c * np.array(bits, dtype=np.int64)[cos])
            for sg in itertools.permutations(range(4)):
                v = np.array(sg, dtype=np.int8)[base]; cols[v.tobytes()] = v
    C = np.array(list(cols.values()))
    print(f"group of classes: order {NG}; distinct flip colourings: {len(C)}")

    # (P) 8M is the kernel
    BM = RR.hnf([RR.V4(s) for s in S])
    basis = [P8(tuple(row)) for _, row in BM]
    assert len(basis) == 4
    eight = [T(P8(tuple(8 * t for t in RR.V4(b)))) == T(ZERO) for b in basis]
    print(f"(P) basis of M: {[RR.V4(b) for b in basis]}; T(8b) = 0 for each basis vector b: {all(eight)}; "
          f"[M : 8M] = {8 ** 4} = |G|: {8 ** 4 == NG}")
    okP = all(eight) and 8 ** 4 == NG

    # (K) count the proper 4-colourings of the Cayley graph of M/8M with the 54 unit vectors
    gen = [[cid(add(rep[t], s)) for t in tl] for s in S]            # g -> g + u, as class indices
    x = lambda g, col: 4 * g + col + 1
    cls = [[x(g, col) for col in range(4)] for g in range(NG)]
    cls += [[-x(g, a), -x(g, b)] for g in range(NG) for a, b in itertools.combinations(range(4), 2)]
    E = {(min(g, h), max(g, h)) for tr in gen for g, h in enumerate(tr) if g != h}
    loops = sum(1 for tr in gen for g, h in enumerate(tr) if g == h)
    for g, h in E:
        cls += [[-x(g, col), -x(h, col)] for col in range(4)]
    u0 = cid(S[0]); g0 = cid(ZERO)
    cls += [[x(g0, 0)], [x(u0, 1)]]                                  # origin colour 0, its neighbour S[0] colour 1
    n = 0; t1 = time.time()
    with Solver(name="cadical195", bootstrap_with=cls) as sv:
        while sv.solve():
            m = sv.get_model()
            sv.add_clause([-l for l in m if l > 0 and (l - 1) // 4 < NG])
            n += 1
    print(f"(K) Cayley graph of M/8M: {NG} vertices, {len(E)} edges, {loops} loops; proper 4-colourings with "
          f"colour(0) = 0, colour(u) = 1: {n}, so {12 * n} in all ({time.time() - t1:.0f}s); expected {len(C)}")
    okK = 12 * n == len(C) and loops == 0

    # (F) forced pairs
    agree = np.all(C == C[:, [g0]], axis=0)
    Fcls = [i for i in range(NG) if agree[i]]
    z1 = (2304, 0, 0, 0, 0, 0, 0, 0)
    print(f"(F) classes forced to the colour of the origin: {len(Fcls)}, so [M : F] = {NG // len(Fcls)}; "
          f"(8/9, 0) in F: {bool(agree[cid(z1)])}")
    Fset = set(Fcls)
    ball = {ZERO}
    for _ in range(4):
        ball = {add(p, s) for p in ball for s in [ZERO] + S}
    short = sorted((math.hypot(*euclid(p)), p) for p in ball if p != ZERO and cid(p) in Fset)
    print(f"    shortest non-zero vectors of F within 4H4: length {short[0][0]:.6f} ({sum(1 for d, _ in short if d < short[0][0] + 1e-9)} of them), "
          f"next lengths {sorted(set(round(d, 6) for d, _ in short))[:6]}")

    # (U) all unit vectors of M
    BMr = BM
    inM = lambda v: RR.reduce(v, BMr) == (0, 0, 0, 0)
    found = set(); D2 = DEN * DEN
    for x33 in range(-(DEN // 5) - 1, DEN // 5 + 2):
        for y11 in range(-(DEN // 3) - 1, DEN // 3 + 2):
            R = D2 - 33 * x33 * x33 - 11 * y11 * y11
            if R < 0:
                continue
            if x33 != 0:
                num, den = R * x33 * x33, y11 * y11 + 3 * x33 * x33
                if num % den:
                    continue
                q = num // den; r = math.isqrt(q)
                if r * r != q:
                    continue
                for y3 in {r, -r}:
                    if (y3 * y11) % x33 == 0:
                        x1 = -(y3 * y11) // x33
                        if x1 * x1 + 33 * x33 * x33 + 3 * y3 * y3 + 11 * y11 * y11 == D2 and x1 * x33 + y3 * y11 == 0:
                            found.add((x1, x33, y3, y11))
            elif y11 != 0:
                r = math.isqrt(R)
                if r * r == R:
                    found |= {(r, 0, 0, y11), (-r, 0, 0, y11)}
            else:
                for y3 in range(-(DEN // 1) - 1, DEN + 2):
                    q = R - 3 * y3 * y3
                    if q < 0:
                        continue
                    r = math.isqrt(q)
                    if r * r == q:
                        found |= {(r, 0, y3, 0), (-r, 0, y3, 0)}
    unitsK = sorted(found); unitsM = [v for v in unitsK if inM(v)]
    S4 = {RR.V4(s) for s in S}
    print(f"(U) points of norm 1 with integer coordinates over {DEN}: {len(unitsK)}; in M: {len(unitsM)}; "
          f"the 54 unit vectors of H4 among them: {len(S4 & set(unitsM))}; others in M: {sorted(set(unitsM) - S4)[:6]}")
    okU = set(unitsM) == S4

    # (O) orbits under colour permutations, translations, rotation by 60 degrees and reflection
    perms = [np.array([cid(add(rep[t], b)) for t in tl]) for b in basis]       # translations by a basis of M
    perms.append(np.array([cid(rot60(rep[t])) for t in tl]))
    perms.append(np.array([cid(conj(rep[t])) for t in tl]))
    def canon_fast(v):                           # relabel the colours in order of first occurrence
        vals, first = np.unique(v, return_index=True)
        lut = np.zeros(4, dtype=np.int8); lut[vals[np.argsort(first)]] = np.arange(len(vals), dtype=np.int8)
        return lut[v].tobytes()
    keyset = {}
    for v in C:
        keyset.setdefault(canon_fast(v), v)
    reps = list(keyset.values())
    seen = set(); orbits = 0; sizes = []
    for k0, v0 in keyset.items():
        if k0 in seen:
            continue
        orbits += 1; stack = [v0]; seen.add(k0); sz = 0
        while stack:
            v = stack.pop(); sz += 1
            for pm in perms:
                w = v[pm]                        # (v o sigma)(g) = v[sigma(g)]
                kw = canon_fast(w)
                if kw not in seen:
                    seen.add(kw); stack.append(w)
        sizes.append(sz)
    print(f"(O) up to colour permutations: {len(keyset)} colourings; up to colour permutations, translations by M, "
          f"rotation by 60 degrees and reflection: {orbits} orbits of sizes {sorted(sizes)}")
    print("RESULT:", "(P), (K), (U) hold" if okP and okK and okU else f"(P) {okP}, (K) {okK}, (U) {okU}",
          f"({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
