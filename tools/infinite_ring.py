"""
The infinite Parts ring (30 Nov 2026): is every 4-colouring of it a flip colouring?

M = the Z-span of the 54 unit vectors of H_4 (spokes) is a lattice of rank 4 (it lies in K = Q(sqrt-3, sqrt33), a
4-dimensional Q-space); the infinite graph Gamma = Cay(M, spokes) has every point of degree 54 and no disk edge.
For a prime w above 2 and c in F_4*, L_c = the span of the residue-c spokes; flip colourings of Gamma are
z -> s(rho_w(z) + c f(z mod L_c)) with f: M/L_c -> {0, 1} arbitrary and s a permutation of the colours.
Test: in the ball B_d (all sums of at most d spokes; d-fold Minkowski sum dH_4, no disk), is there a 4-colouring
whose restriction to the core B_1 (a point and its 54 neighbours) is NOT a flip colouring? UNSAT = local rigidity
of Gamma (every colouring is locally flip); SAT = a non-flip local colouring exists.
Usage: python -I tools/infinite_ring.py [--d 2,3] [--seconds 600] [--solver cadical195|kissat404] [--cnf out.cnf]
"""
import itertools, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import f4_colouring as F4, pair_cegar as PC
from pysat.solvers import Solver

V4 = lambda p: (p[0], p[3], p[5], p[6])          # points of K: the other 4 integers are 0


def hnf(rows):
    """row-style Hermite normal form of an integer lattice (list of 4-vectors) -> basis rows with pivots"""
    A = [list(r) for r in rows if any(r)]; B = []; col = 0
    while A and col < 4:
        A = [r for r in A if any(r)]
        piv = [r for r in A if r[col] != 0]
        if not piv:
            col += 1; continue
        while len([r for r in A if r[col] != 0]) > 1:
            A.sort(key=lambda r: (r[col] == 0, abs(r[col])))
            p = A[0]
            for r in A[1:]:
                if r[col]:
                    q = r[col] // p[col]
                    for t in range(4): r[t] -= q * p[t]
        A.sort(key=lambda r: (r[col] == 0, abs(r[col])))
        p = A.pop(0)
        if p[col] < 0: p = [-t for t in p]
        B.append((col, p)); col += 1
    return B


def reduce(v, B):
    v = list(v)
    for col, p in B:
        q = v[col] // p[col]
        for t in range(4): v[t] -= q * p[t]
    return tuple(v)


def main():
    ds = [int(t) for t in sys.argv[sys.argv.index("--d") + 1].split(",")] if "--d" in sys.argv else [2, 3]
    sec = float(sys.argv[sys.argv.index("--seconds") + 1]) if "--seconds" in sys.argv else 600
    solver = sys.argv[sys.argv.index("--solver") + 1] if "--solver" in sys.argv else "cadical195"
    cnf_out = sys.argv[sys.argv.index("--cnf") + 1] if "--cnf" in sys.argv else None
    S = sorted(PC.SPOKES)
    res = {s: F4.residues(s) for s in S}
    BM = hnf([V4(s) for s in S])
    detM = np.prod([p[c] for c, p in BM])
    print(f"M = span of {len(S)} spokes: rank {len(BM)}, covolume {detM} (units of 1/DEN^4)", flush=True)
    LC = {}
    for w in (0, 1):
        for c in (1, 2, 3):
            gens = [V4(s) for s in S if res[s][w] == c]
            B = hnf(gens); det = np.prod([p[col] for col, p in B]); LC[(w, c)] = B
            print(f"  prime {'P ' if w == 0 else 'P2'} residue {c}: {len(gens)} spokes span L_c of rank {len(B)}, index [M : L_c] = {det // detM}", flush=True)
    zero = tuple(0 for _ in range(8))
    for d in ds:
        ball = {zero}; frontier = {zero}
        for _ in range(d):
            frontier = {tuple(a + b for a, b in zip(p, s)) for p in frontier for s in S} - ball
            ball |= frontier
        P = sorted(ball); idx = {p: i for i, p in enumerate(P)}; n = len(P)
        core = [zero] + [s for s in S]
        x = lambda i, col: 4 * i + col + 1
        cls = [[x(i, col) for col in range(4)] for i in range(n)]
        ne = 0
        for p in P:
            i = idx[p]
            for s in S:
                q = tuple(a + b for a, b in zip(p, s)); j = idx.get(q)
                if j is not None and j > i:
                    ne += 1; cls += [[-x(i, col), -x(j, col)] for col in range(4)]
        cls.append([x(idx[zero], 0)])
        nfl = 0; seen = set()
        for (w, c), B in LC.items():
            lab = [reduce(V4(p), B) for p in core]
            keys = sorted(set(lab)); kid = {k: t for t, k in enumerate(keys)}
            for bits in itertools.product((0, 1), repeat=len(keys)):
                base = [F4.residues(p)[w] ^ (c if bits[kid[l]] else 0) for p, l in zip(core, lab)]
                for sg in itertools.permutations(range(4)):
                    if sg[base[0]] != 0: continue                        # colour of the origin is fixed to 0
                    col = tuple(sg[b] for b in base)
                    if col in seen: continue
                    seen.add(col); nfl += 1
                    cls.append([-x(idx[p], k) for p, k in zip(core, col)])   # the core is not this flip colouring
        if cnf_out:
            with open(cnf_out, "w") as f:
                f.write(f"p cnf {max(abs(l) for c in cls for l in c)} {len(cls)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cls))
            print(f"wrote {cnf_out}", flush=True)
        t = time.time(); r = None
        with Solver(name=solver, bootstrap_with=cls) as Sv:
            if solver.startswith("kissat"):                          # one call: Kissat is not incremental
                Sv.conf_budget(50_000_000); r = Sv.solve_limited()
            else:
                while r is None and time.time() - t < sec:
                    Sv.conf_budget(100000); r = Sv.solve_limited()
        v = ("UNSAT - every 4-colouring of the ball is a FLIP colouring on the core (local rigidity)" if r is False else
             "SAT - a 4-colouring with a NON-flip core exists" if r else "unknown (time limit)")
        print(f"[{solver}] ball B_{d}: {n} points, {ne} edges; {nfl} distinct flip colourings of the core forbidden -> {v} ({time.time() - t:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
