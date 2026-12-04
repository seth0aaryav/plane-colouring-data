"""
Candidate pairs for the corollary on forced pairs, checked from data/polymath_4h4/H4.txt alone (1 Dec 2026).

1. Builds 4H4 (all sums of four elements of H4) and the open gadget O = the points of 4H4 strictly inside the unit circle,
   deciding |z| < 1 exactly in Q(sqrt33).
2. Lists the points y of O with |y| >= 1/2 (exactly) whose class T(y) is zero, i.e. y in 8M (Theorem classify (ii):
   the kernel of T is 8M). By Corollary forced only these can be forced to share the centre's colour.
3. Checks that (8/9, 0) and y_A lie in the same component of each of the six residue-c subgraphs of O (edges of O whose
   unit vector has residue c modulo w), so that no flip colouring of O separates them.
Usage: python -I structure/candidates_8m.py
"""
import math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import check_ring_rigidity as RR
from check_lattice_colourings import lattices, ZERO, add

D = RR.DEN


def norm_parts(p):
    """|z|^2 * D^2 = A + B sqrt33 with integers A, B"""
    x1, x33, y3, y11 = RR.V4(p)
    return x1 * x1 + 33 * x33 * x33 + 3 * y3 * y3 + 11 * y11 * y11, 2 * (x1 * x33 + y3 * y11)


def less(A, B, C):
    """A + B sqrt33 < C exactly"""
    L = C - A                                  # need B sqrt33 < L
    if B <= 0:
        return L > 0 or (L == 0 and B < 0) or (L < 0 and 33 * B * B > L * L)
    return L > 0 and 33 * B * B < L * L


def main():
    t0 = time.time()
    K = int(sys.argv[sys.argv.index("--k") + 1]) if "--k" in sys.argv else 4
    S = RR.load_h4(); res = {s: RR.residues(s) for s in S}; LC = lattices(S, res); keys = list(LC)
    T = lambda p: (RR.residues(p) if p != ZERO else (0, 0)) + tuple(RR.reduce(RR.V4(p), LC[k]) for k in keys)
    fl = lambda p: math.sqrt(max(0.0, (norm_parts(p)[0] + norm_parts(p)[1] * math.sqrt(33)) / (D * D)))
    ball = {ZERO}
    for step in range(K):
        # a point farther than 1 + (steps left) from the origin can never come back inside the unit circle
        ball = {q for q in {add(p, s) for p in ball for s in [ZERO] + S} if fl(q) < 1 + (K - step - 1) + 1e-9}
    O = sorted(p for p in ball if less(*norm_parts(p), D * D))
    idx = {p: i for i, p in enumerate(O)}
    print(f"{K}H4 (pruned to points that can still end inside the circle): {len(ball)} points; open gadget: {len(O)} points "
          f"({time.time() - t0:.0f}s)", flush=True)
    t0z = T(ZERO)
    cand = []
    for p in O:
        A, B = norm_parts(p)
        if p != ZERO and not less(A, B, D * D // 4) and T(p) == t0z:          # |y|^2 >= 1/4 and y in 8M
            x1, x33, y3, y11 = RR.V4(p)
            r = math.sqrt((A + B * math.sqrt(33)) / (D * D))
            ang = math.degrees(math.atan2((y3 * math.sqrt(3) + y11 * math.sqrt(11)), (x1 + x33 * math.sqrt(33)))) % 360
            cand.append((round(r, 6), round(ang, 2), p))
    cand.sort()
    print(f"points y of 8M in O with |y| >= 1/2: {len(cand)}")
    for r, ang, p in cand:
        x1, x33, y3, y11 = RR.V4(p)
        print(f"   |y| = {r}, angle {ang}: x = ({x1} + {x33} sqrt33)/{D}, y = ({y3} sqrt3 + {y11} sqrt11)/{D}")
    if K != 4:
        print("RESULT:", f"{len(cand)} candidates in the open part of {K}H4", f"({time.time() - t0:.0f}s)")
        return
    yA = (-1728, 0, 0, 576, 0, -576, 576, 0); z1 = (2304, 0, 0, 0, 0, 0, 0, 0)
    assert yA in idx and z1 in idx and T(yA) == t0z and T(z1) == t0z
    A, B = norm_parts(yA)
    print(f"y_A = (-2/3 + 2/9 sqrt33) + i 2/9 (sqrt11 - sqrt3): |y_A|^2 = ({A} + {B} sqrt33)/{D * D}")
    A2, B2 = norm_parts(tuple(a - b for a, b in zip(z1, yA)))
    print(f"|(8/9,0) - y_A|^2 = ({A2} + {B2} sqrt33)/{D * D}")
    n = len(O)
    adjE = [(i, idx[q]) for i, p in enumerate(O) for u in S for q in [add(p, u)] if q in idx and idx[q] > i]
    unit_of = {}
    for i, j in adjE:
        unit_of[(i, j)] = tuple(b - a for a, b in zip(O[i], O[j]))
    same = []
    for w in (0, 1):
        for c in (1, 2, 3):
            parent = list(range(n))
            def f(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]; x = parent[x]
                return x
            for (i, j), u in unit_of.items():
                if RR.residues(u)[w] == c:
                    a, b = f(i), f(j)
                    if a != b:
                        parent[a] = b
            same.append(f(idx[z1]) == f(idx[yA]))
    print(f"O has {len(adjE)} edges; (8/9,0) and y_A in the same residue-c component for the six (w, c): {same}")
    ok = len(cand) == 12 and all(same)
    print("RESULT:", "12 candidates; (8/9,0) and y_A share all six components" if ok else "CHECK FAILED",
          f"({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
