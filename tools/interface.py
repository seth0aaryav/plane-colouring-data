"""
Pairwise-invisible colouring obstructions across a cut.

Split a 5-chromatic unit-distance graph G by a line through a centre into halves A and B. The boundary of A
is the set of points of A with an edge into B (and likewise for B). Each half is 4-colourable; G is not, so
no 4-colouring of A fits together with a 4-colouring of B across the cut.

For each half S and every pair (x, y) of boundary points of S that are not joined by an edge inside S, we
ask whether S FORCES a relation: x and y always the same colour, or always different. Random 4-colourings of
S (CaDiCaL with random phases) give certificates that a pair is NOT forced (one colouring with x, y equal and
one with x, y different); every remaining pair is decided by the solver.

If no pair is forced on either side, the incompatibility across the cut is invisible to every pairwise
constraint: it only appears in patterns of three or more boundary points.

Usage: python -I tools/interface.py POINTS.txt OUT.md --centre CX CY --angles 0 60 120 [--samples 40]
"""
import argparse, math, os, random, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import udg
from pysat.solvers import Solver
K = 4


def side_analysis(S, adj, boundary, samples, rng, log, name):
    """Decide, for every non-adjacent pair of boundary points of half S, whether S forces it equal/different.
    Every colouring used as evidence is checked edge by edge; the final claim is re-derived from the stored,
    checked colourings alone, so "not forced" never rests on trusting the solver."""
    n = len(S); loc = {v: i for i, v in enumerate(S)}; Sset = set(S)
    Es = [(loc[v], loc[w]) for v in S for w in adj[v] & Sset if v < w]
    var = lambda i, c: K * i + c + 1
    s = Solver(name="cadical195")
    for i in range(n):
        s.add_clause([var(i, c) for c in range(K)])
        for c1 in range(K):                  # at most one colour per point, so every model decodes exactly
            for c2 in range(c1 + 1, K):
                s.add_clause([-var(i, c1), -var(i, c2)])
    for i, j in Es:
        for c in range(K):
            s.add_clause([-var(i, c), -var(j, c)])
    cols = []

    def take(assum):
        if not s.solve(assumptions=assum):
            return False
        m = s.get_model(); col = [0] * n
        for lit in m:
            if 0 < lit <= K * n:
                vv, c = divmod(lit - 1, K); col[vv] = c
        assert all(col[i] != col[j] for i, j in Es), "colouring check failed"
        cols.append(col)
        return True

    if not take([]):
        log(f"{name}: the half itself is NOT 4-colourable"); return None
    for _ in range(samples):              # varied colourings: pin a few random points to random colours
        take([var(v, rng.randrange(K)) for v in rng.sample(range(n), min(6, n))])
    B = sorted(boundary); bi = [loc[v] for v in B]
    pairs = [(bi[a], bi[b]) for a in range(len(B)) for b in range(a + 1, len(B)) if B[b] not in adj[B[a]]]
    forced = {"same": 0, "diff": 0}

    def status(i, j):
        eq = [cl[i] == cl[j] for cl in cols]
        return any(eq), not all(eq)        # (seen equal, seen different)

    for i, j in pairs:
        seq, sdf = status(i, j)
        if not seq:                        # look for a colouring with i, j equal
            if not any(take([var(i, c), var(j, c)]) for c in range(K)):
                forced["diff"] += 1
        if not sdf:                        # look for a colouring with i, j different
            if not any(take([var(i, c1), var(j, c2)]) for c1 in range(K) for c2 in range(K) if c1 != c2):
                forced["same"] += 1
    # independent re-derivation from the stored, checked colourings
    free = sum(1 for i, j in pairs if all(status(i, j)))
    s.delete()
    log(f"{name}: {n} points, {len(B)} boundary points, {len(pairs)} boundary pairs; forced same {forced['same']}, "
        f"forced different {forced['diff']}; pairs certified free by stored colourings: {free} "
        f"(using {len(cols)} checked colourings)")
    return {"n": n, "boundary": len(B), "pairs": len(pairs), "survivors": len(pairs) - free, "free": free,
            "colourings": len(cols), **forced}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("points"); ap.add_argument("out")
    ap.add_argument("--centre", type=float, nargs=2, required=True)
    ap.add_argument("--angles", type=float, nargs="+", default=[0, 60, 120])
    ap.add_argument("--samples", type=int, default=40); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--label", default="")
    a = ap.parse_args(); rng = random.Random(a.seed); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)
    A = udg.load_points(a.points); F = udg.to_float(A); E = udg.unit_edges(A); adj = udg.adjacency(len(A), E)
    log(f"{a.label or a.points}: {len(A)} points, {len(E)} edges")
    rows = []
    for deg in a.angles:
        th = math.radians(deg)
        side = (F[:, 0] - a.centre[0]) * math.cos(th) + (F[:, 1] - a.centre[1]) * math.sin(th) >= 0
        SA = [int(v) for v in np.nonzero(side)[0]]; SB = [int(v) for v in np.nonzero(~side)[0]]
        setA, setB = set(SA), set(SB)
        bA = {v for v in SA if adj[v] & setB}; bB = {v for v in SB if adj[v] & setA}
        cut = sum(1 for i, j in E if (i in setA) != (j in setA))
        log(f"cut at {deg} degrees: {len(SA)} + {len(SB)} points, {cut} edges across the cut")
        rA = side_analysis(SA, adj, bA, a.samples, rng, log, f"  half A ({deg} deg)")
        rB = side_analysis(SB, adj, bB, a.samples, rng, log, f"  half B ({deg} deg)")
        rows.append((deg, cut, rA, rB))
    L = [f"## Cuts through {a.label or a.points}", "",
         "| Cut angle | Edges across | Half | Points | Boundary points | Boundary pairs | Pairs certified free | Forced same | Forced different | Checked colourings used |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for deg, cut, rA, rB in rows:
        for nm, r in (("A", rA), ("B", rB)):
            if r:
                L.append(f"| {deg} | {cut} | {nm} | {r['n']:,} | {r['boundary']:,} | {r['pairs']:,} | {r['free']:,} | {r['same']} | {r['diff']} | {r['colourings']} |")
    with open(a.out, "a") as f:
        f.write("\n".join(L) + "\n\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
