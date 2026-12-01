"""
Forced pairs under 5 colours (30 Nov 2026, direction 116): the route to an explicit 6-chromatic unit-distance graph.

If some finite unit-distance graph G has two points a, b at distance d >= 1/2, d != 1, with colour(a) = colour(b) in
EVERY 5-colouring, then G together with its rotation about a by 2 arcsin(1/(2d)) is not 5-colourable.
Graph: the ball B_d of the lattice spanned by the unit vectors of H_m (all sums of at most d of them, no disk cut).
Step 1: sample 5-colourings (random partial assumptions); keep pairs of core points (H_m) that always share a colour.
Step 2: for each candidate, SAT "the two points differ": UNSAT = FORCED PAIR (to be confirmed with a second solver).
Usage: python -I tools/five_colour_probe.py [--m 4] [--d 3] [--samples 30] [--colours 5] [--seconds 300]
"""
import itertools, math, os, random, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import pair_cegar as PC, orbit_law as OL
from pysat.solvers import Solver


def spokes(m):
    S = sorted(PC.SPOKES)
    if m == 4:
        return S
    raise SystemExit("only m = 4 is wired here (the 54 exact spokes); larger m needs the exact rotation by phi")


def main():
    arg = lambda k, d: type(d)(sys.argv[sys.argv.index(k) + 1]) if k in sys.argv else d
    m, d, ns, k, sec = arg("--m", 4), arg("--d", 3), arg("--samples", 30), arg("--colours", 5), arg("--seconds", 300.0)
    S = spokes(m); zero = tuple(0 for _ in range(8))
    ball = {zero}; fr = {zero}
    for _ in range(d):
        fr = {tuple(a + b for a, b in zip(p, s)) for p in fr for s in S} - ball; ball |= fr
    P = sorted(ball); idx = {p: i for i, p in enumerate(P)}; n = len(P)
    x = lambda i, c: k * i + c + 1
    cls = [[x(i, c) for c in range(k)] for i in range(n)]
    for p in P:
        i = idx[p]
        for s in S:
            j = idx.get(tuple(a + b for a, b in zip(p, s)))
            if j is not None and j > i:
                cls += [[-x(i, c), -x(j, c)] for c in range(k)]
    u0 = S[0]
    cls += [[x(idx[zero], 0)], [x(idx[u0], 1)]]
    core = [zero] + S; ci = [idx[p] for p in core]
    flt = lambda p: PC.flt(p)
    print(f"B_{d} of H_{m}: {n} points; {k} colours; core {len(core)} points", flush=True)
    rng = random.Random(7); samples = []
    with Solver(name="cadical195", bootstrap_with=cls) as Sv:
        t = time.time()
        while len(samples) < ns and time.time() - t < sec:
            assum = []
            for i in rng.sample(range(n), 6):
                assum.append(x(i, rng.randrange(k)))
            if Sv.solve(assumptions=assum):
                mdl = Sv.get_model(); pos = set(l for l in mdl if l > 0)
                samples.append([next(c for c in range(k) if x(i, c) in pos) for i in ci])
    print(f"  {len(samples)} sampled {k}-colourings", flush=True)
    A = np.array(samples)
    cand = []
    for a, b in itertools.combinations(range(len(core)), 2):
        da = math.dist(flt(core[a]), flt(core[b]))
        if abs(da - 1) < 1e-9 or da < 0.5:
            continue
        if np.all(A[:, a] == A[:, b]):
            cand.append((da, a, b))
    print(f"  core pairs at distance >= 1/2, != 1, equal in every sample: {len(cand)}", flush=True)
    found = 0
    for da, a, b in sorted(cand)[:40]:
        ia, ib = ci[a], ci[b]
        extra = [[-x(ia, c), -x(ib, c)] for c in range(k)]
        with Solver(name="cadical195", bootstrap_with=cls + extra) as Sv:
            t = time.time(); r = None
            while r is None and time.time() - t < 120:
                Sv.conf_budget(50000); r = Sv.solve_limited()
        v = "FORCED (UNSAT) !!!" if r is False else ("not forced" if r else "unknown")
        if r is not True or found < 3:
            print(f"    pair at distance {da:.4f}: {v}", flush=True)
        found += (r is False)
    print(f"RESULT: {found} forced pair(s) among the tested candidates", flush=True)


if __name__ == "__main__":
    main()
