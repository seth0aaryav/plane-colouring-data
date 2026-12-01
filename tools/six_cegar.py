"""
Search for a pair forced EQUAL in every 5-colouring, in the lattice of a 5-chromatic unit-distance graph
(1 Dec 2026, brainstorm idea 1: route to an explicit 6-chromatic unit-distance graph).

L = Z-span of the edge vectors D of a 5-chromatic graph (tools/udg.py format; for the 1,811-vertex record graph: 36
directions up to sign, rank 8, 96 linear 5-colourings, and three sums d1 + d2 of length 5/3 killed by all of them).
The Cayley graph of L with generators D contains the 5-chromatic graph, so it is NOT 4-colourable and the spare-fifth-
colour argument (which kills every 4-colourable lattice) does not apply. Pair: (-d1, d2), both neighbours of the
origin, at distance |d1 + d2| = 5/3 (checked exactly); every linear 5-colouring gives them the same colour.

Counterexample-guided growth: G starts as the 5-chromatic graph translated so that its vertex V0 is the origin, plus
the origin's neighbourhood. Each round: find a 5-colouring of G (edges along D) with colour(-d1) = 0, colour(d2) = 1
(CaDiCaL, incremental). UNSAT -> the pair is FORCED in every 5-colouring of G (one-solver claim: then G and its rotation
about -d1 by 2 arcsin(3/10) give a unit-distance graph that is not 5-colourable - certify with the complete graph,
both solvers and drat-trim before any claim). SAT -> add the lattice points next to G whose G-neighbours show all five
colours (they block this colouring), most-connected first; if none, the most-connected boundary points.
Usage: python -I tools/six_cegar.py OUTDIR POINTS [--v0 INDEX] [--batch 300] [--max-points 40000] [--hours 6]
                                   [--round-seconds 1200]
"""
import argparse, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import udg
from pysat.solvers import Solver

K = 5


def say(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("points")
    ap.add_argument("--v0", type=int, default=None); ap.add_argument("--batch", type=int, default=300)
    ap.add_argument("--max-points", type=int, default=40000); ap.add_argument("--hours", type=float, default=6)
    ap.add_argument("--round-seconds", type=float, default=1200); ap.add_argument("--pair", type=int, default=0)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    A = udg.load_points(a.points); E = udg.unit_edges(A)
    D = sorted({tuple(int(t) for t in (A[j] - A[i])) for i, j in E} | {tuple(int(t) for t in (A[i] - A[j])) for i, j in E})
    add = lambda p, d: tuple(x + y for x, y in zip(p, d))
    neg = lambda p: tuple(-x for x in p)
    # the pairs d1 + d2 of length exactly 5/3 (squared distance 25/9, decided exactly)
    pairs = []
    for i, d1 in enumerate(D):
        for d2 in D[i:]:
            s = add(d1, d2)
            if any(s):
                f = udg.to_float(np.array([s]))[0]
                if abs(float(np.hypot(*f)) - 5 / 3) < 1e-9:
                    pairs.append((d1, d2))
    assert pairs, "no pair of length 5/3"
    d1, d2 = pairs[a.pair % len(pairs)]
    p0, p1 = neg(d1), d2
    deg = np.bincount(np.array(E).ravel(), minlength=len(A))
    v0 = a.v0 if a.v0 is not None else int(np.argmax(deg))
    base = tuple(int(t) for t in A[v0])
    G = {tuple(int(t) for t in A[i]) for i in range(len(A))}
    G = {tuple(x - y for x, y in zip(p, base)) for p in G}                 # translate: V0 -> origin
    zero = (0,) * 16
    G |= {zero, p0, p1} | {d for d in D}
    pts, idx = [], {}
    sv = Solver(name="cadical195")
    x = lambda i, c: K * i + c + 1
    nedges = 0
    def insert(z):
        nonlocal nedges
        i = len(pts); idx[z] = i; pts.append(z)
        sv.add_clause([x(i, c) for c in range(K)])
        for d in D:
            j = idx.get(add(z, d))
            if j is not None and j != i:
                nedges += 1
                for c in range(K): sv.add_clause([-x(i, c), -x(j, c)])
    for z in sorted(G): insert(z)
    nedges //= 1
    sv.add_clause([x(idx[p0], 0)]); sv.add_clause([x(idx[p1], 1)])
    f01 = udg.to_float(np.array([add(p1, neg(p0))]))[0]
    say(f"{a.points.split('/')[-1]}: {len(D)} edge vectors; {len(pairs)} pairs of length 5/3, using pair {a.pair % len(pairs)} "
        f"(distance {float(np.hypot(*f01)):.9f}); graph translated with vertex {v0} (degree {deg[v0]}) at the origin; "
        f"start {len(pts)} points, {nedges} edges")
    t_start = time.time(); rnd = 0; unknown = 0
    while time.time() - t_start < a.hours * 3600:
        rnd += 1; t = time.time(); r = None
        while r is None and time.time() - t < a.round_seconds:
            sv.conf_budget(200000); r = sv.solve_limited()
        dt = time.time() - t
        if r is False:
            say(f"round {rnd}: UNSAT after {dt:.0f}s - the pair is FORCED in every 5-colouring of G ({len(pts)} points)")
            with open(os.path.join(a.out, "FORCED_points.txt"), "w") as f:
                f.write("".join(" ".join(map(str, p)) + "\n" for p in pts))
            with open(os.path.join(a.out, "FORCED_pair.txt"), "w") as f:
                f.write(f"p0 index {idx[p0]}\np1 index {idx[p1]}\n")
            with open(os.path.join(ROOT, "runs", "BIG_EVENTS.log"), "a") as f:
                f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} BIG six_cegar: pair at distance 5/3 FORCED equal in every 5-colouring of "
                        f"{len(pts)} lattice points according to CaDiCaL ({a.out}) - 6-chromatic candidate; CERTIFY before any claim\n")
            say("RESULT: FORCED (one solver) - certify with the complete graph, Kissat, drat-trim and exact geometry"); return
        if r is None:
            unknown += 1; say(f"round {rnd}: unknown after {dt:.0f}s at {len(pts)} points ({unknown} in a row)")
            if unknown >= 3: say("RESULT: STALLED (three time-outs in a row)"); return
            col = None
        else:
            unknown = 0
            m = set(l for l in sv.get_model() if l > 0)
            col = [next(c for c in range(K) if x(i, c) in m) for i in range(len(pts))]
        cand = {}
        for i, z in enumerate(pts):
            bit = (1 << col[i]) if col else 0
            for d in D:
                y = add(z, d)
                if y in idx: continue
                e = cand.get(y)
                if e is None: cand[y] = [1, bit]
                else: e[0] += 1; e[1] |= bit
        blocking = sorted((y for y, e in cand.items() if col and e[1] == 31), key=lambda y: -cand[y][0])
        pick = blocking[: a.batch] if blocking else sorted(cand, key=lambda y: -cand[y][0])[: a.batch]
        if len(pts) + len(pick) > a.max_points:
            say(f"RESULT: BUDGET reached ({len(pts)} points, {len(blocking)} blocking candidates left)"); return
        for y in pick: insert(y)
        say(f"round {rnd}: {'SAT' if col else 'unknown'} in {dt:.0f}s; {len(blocking)} blocking points; added {len(pick)} "
            f"-> {len(pts)} points, {nedges} edges")
        if rnd % 5 == 0:
            with open(os.path.join(a.out, "checkpoint_points.txt"), "w") as f:
                f.write("".join(" ".join(map(str, p)) + "\n" for p in pts))
    say(f"RESULT: TIME budget reached at {len(pts)} points")


if __name__ == "__main__":
    main()
