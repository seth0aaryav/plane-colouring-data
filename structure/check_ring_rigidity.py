"""
Local rigidity of 4-colourings of Parts' lattice: a self-contained check (needs data/polymath_4h4/H4.txt and PySAT).

Setting. H4 is the origin and the 54 unit vectors of data/polymath_4h4/H4.txt (Parts: the wheel H rotated by
j*arcsin(1/sqrt(12)), |j| <= 4). They lie in K = Q(sqrt(-3), sqrt(33)); M is their Z-span (a lattice of rank 4).
The prime 2 splits in K into two primes P, P' with residue field F_4. Reduction rho_w (w = P or P') is additive and
non-zero on every unit vector, so z -> rho_w(z) is a proper 4-colouring of the unit-distance graph on M (edges along
the 54 unit vectors).

Flip colourings. For c in F_4 \\ {0} let L_c be the Z-span of the unit vectors u with rho_w(u) = c. A flip colouring
is z -> s(rho_w(z) + c f(z mod L_c)) for a permutation s of the colours and any f: M/L_c -> {0, 1}. It is proper: an
edge u inside a coset keeps its colour difference rho_w(u) != 0, and an edge between cosets has rho_w(u) != c, so its
difference rho_w(u) + c is non-zero.

THEOREM (this script). Let B3 = 3H4 be the set of all sums of three elements of H4 (23,083 points), with edges along
the 54 unit vectors. In every proper 4-colouring of B3, the colouring of H4 (the origin and its 54 neighbours) is a
flip colouring.

The script checks its inputs exactly:
- every unit vector has norm exactly 1;
- every unit vector has a non-zero residue modulo both primes;
- each L_c has index 8 in M.
It then builds the formula "B3 is properly 4-coloured, colour(0) = 0, and the colouring of H4 is none of the flip
colourings", and asks CaDiCaL and Kissat; both must answer UNSAT. --cnf writes the formula for a proof checker
(drat-trim verified it: structure/B3_rigidity_drat.txt). If B3 had unit-distance pairs beyond the 54 directions, they
would only remove colourings, so the statement holds for the complete unit-distance graph as well.

Usage: python -I structure/check_ring_rigidity.py [--cnf out.cnf] [--radius 3]
"""
import itertools
import os
import sys
import time
from fractions import Fraction as Fr

from pysat.solvers import Solver

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEN = 2592                                    # points: x = (x1 + x3 sqrt3 + x11 sqrt11 + x33 sqrt33)/DEN, same for y


def load_h4():
    P = [tuple(int(t) for t in l.split()) for l in open(os.path.join(ROOT, "data", "polymath_4h4", "H4.txt"))
         if l.strip() and not l.startswith("#")]
    zero = (0,) * 8
    assert zero in P and len(P) == 55
    S = sorted(p for p in P if p != zero)
    for p in S:                               # points of K: x in Q(sqrt33), y in sqrt3 Q(sqrt11)
        assert p[1] == p[2] == p[4] == p[7] == 0
        x1, x33, y3, y11 = p[0], p[3], p[5], p[6]
        assert x1 * x1 + 33 * x33 * x33 + 3 * y3 * y3 + 11 * y11 * y11 == DEN * DEN and x1 * x33 + y3 * y11 == 0
    return S


def residues(p):
    """(z mod P, z mod P') as codes 0..3 of F_4 = {0, 1, w, w^2} (bit 0 = 1, bit 1 = w); see the module docstring"""
    x0, x1, x2, x3 = Fr(p[0], DEN), Fr(p[3], DEN), Fr(p[5], DEN), Fr(p[6], 3 * DEN)   # z = x0 + x1 a + x2 b + x3 ab
    y = (x0 - x1 - x2 + x3, 2 * (x2 - x3), 2 * (x1 - x3), 4 * x3)                    # basis 1, w, eta, w eta
    assert all(t.denominator % 2 == 1 for t in y), "not 2-integral"
    b = [t.numerator % 2 for t in y]
    return b[0] + 2 * b[1], ((b[0] + b[2]) % 2) + 2 * ((b[1] + b[3]) % 2)


V4 = lambda p: (p[0], p[3], p[5], p[6])


def hnf(rows):
    A = [list(r) for r in rows if any(r)]
    B = []
    for col in range(4):
        A = [r for r in A if any(r)]
        if not any(r[col] for r in A):
            continue
        while len([r for r in A if r[col]]) > 1:
            A.sort(key=lambda r: (r[col] == 0, abs(r[col])))
            p = A[0]
            for r in A[1:]:
                if r[col]:
                    q = r[col] // p[col]
                    for t in range(4):
                        r[t] -= q * p[t]
        A.sort(key=lambda r: (r[col] == 0, abs(r[col])))
        p = A.pop(0)
        if p[col] < 0:
            p = [-t for t in p]
        B.append((col, p))
    return B


def reduce(v, B):
    v = list(v)
    for col, p in B:
        q = v[col] // p[col]
        for t in range(4):
            v[t] -= q * p[t]
    return tuple(v)


def main():
    d = int(sys.argv[sys.argv.index("--radius") + 1]) if "--radius" in sys.argv else 3
    cnf_out = sys.argv[sys.argv.index("--cnf") + 1] if "--cnf" in sys.argv else None
    S = load_h4()
    res = {s: residues(s) for s in S}
    assert all(r[0] and r[1] for r in res.values()), "a unit vector reduces to 0"
    print(f"54 unit vectors: norm exactly 1, non-zero residue modulo both primes above 2")
    BM = hnf([V4(s) for s in S]); detM = 1
    for c, p in BM:
        detM *= p[c]
    LC = {}
    for w in (0, 1):
        for c in (1, 2, 3):
            B = hnf([V4(s) for s in S if res[s][w] == c]); det = 1
            for col, p in B:
                det *= p[col]
            assert len(B) == 4 and det % detM == 0 and det // detM == 8
            LC[(w, c)] = B
    print("M has rank 4; every L_c (both primes, all c) has index 8 in M")
    zero = (0,) * 8
    ball = {zero}; fr = {zero}
    for _ in range(d):
        fr = {tuple(a + b for a, b in zip(p, s)) for p in fr for s in S} - ball
        ball |= fr
    P = sorted(ball); idx = {p: i for i, p in enumerate(P)}; n = len(P)
    x = lambda i, col: 4 * i + col + 1
    cls = [[x(i, col) for col in range(4)] for i in range(n)]
    ne = 0
    for p in P:
        i = idx[p]
        for s in S:
            j = idx.get(tuple(a + b for a, b in zip(p, s)))
            if j is not None and j > i:
                ne += 1
                cls += [[-x(i, col), -x(j, col)] for col in range(4)]
    cls.append([x(idx[zero], 0)])
    core = [zero] + S
    seen = set()
    for (w, c), B in LC.items():
        lab = [reduce(V4(p), B) for p in core]
        keys = sorted(set(lab)); kid = {k: t for t, k in enumerate(keys)}
        for bits in itertools.product((0, 1), repeat=len(keys)):
            base = [(residues(p)[w] if p != zero else 0) ^ (c if bits[kid[l]] else 0) for p, l in zip(core, lab)]
            for sg in itertools.permutations(range(4)):
                if sg[base[0]] != 0:
                    continue
                colouring = tuple(sg[b] for b in base)
                if colouring not in seen:
                    seen.add(colouring)
                    cls.append([-x(idx[p], k) for p, k in zip(core, colouring)])
    print(f"B{d}: {n} points, {ne} edges; {len(seen)} flip colourings of H4 (with colour(0) = 0) excluded")
    if cnf_out:
        with open(cnf_out, "w") as f:
            f.write(f"p cnf {4 * n} {len(cls)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cls))
        print(f"wrote {cnf_out}")
    ok = True
    for name in ("cadical195", "kissat404"):
        t = time.time()
        with Solver(name=name, bootstrap_with=cls) as sv:
            r = sv.solve()
        print(f"{name}: {'UNSAT - every 4-colouring of B' + str(d) + ' is a flip colouring on H4' if r is False else 'SAT - a non-flip colouring exists'} ({time.time() - t:.0f}s)", flush=True)
        ok = ok and (r is False)
    print("RESULT: THEOREM VERIFIED by both solvers" if ok else "RESULT: not verified")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
