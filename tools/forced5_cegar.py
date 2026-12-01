"""
Overnight counterexample-guided search for a 5-colour FORCED PAIR in Parts' lattice (30 Nov 2026, idea 117).

Graph: a finite set G of lattice points (sums of the 54 unit vectors of H4), edges along the 54 unit vectors.
Pair: (-u, v) for unit vectors u, v with u + v in 5M, so |u + v| = 5/3; every flip 5-colouring gives the pair the same
colour (checked 30 Nov 21:47). Loop:
  1. find a 5-colouring of G with colour(-u) != colour(v) (CaDiCaL, incremental);
     UNSAT -> the pair is FORCED in every 5-colouring of G: then G and its rotation about -u by 2 arcsin(3/10)
     form a unit-distance graph that is NOT 5-colourable (to be certified independently before any claim);
  2. otherwise add lattice points that this colouring cannot extend to (their neighbours in G show all 5 colours),
     most-connected first; if there are none, add the most-connected boundary points.
Stops at FORCED, at the size budget, or after 3 consecutive solver time-outs. Writes log lines to stdout, a
checkpoint of the point set every 5 rounds, and on FORCED the point set and the formula (DIMACS) for certification.
Usage: python -I tools/forced5_cegar.py OUTDIR [--seed-radius 2] [--max-points 90000] [--round-seconds 1800]
                                              [--hours 10] [--batch-frac 0.05]
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import infinite_ring as IR, pair_cegar as PC
from pysat.solvers import Solver

K = 5


def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    arg = lambda k, d: type(d)(sys.argv[sys.argv.index(k) + 1]) if k in sys.argv else d
    r0, nmax, tround, hours, frac = arg("--seed-radius", 2), arg("--max-points", 90000), arg("--round-seconds", 1800.0), \
        arg("--hours", 10.0), arg("--batch-frac", 0.05)
    say = lambda m: print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)
    S = sorted(PC.SPOKES); V = {s: IR.V4(s) for s in S}; BM = IR.hnf(list(V.values()))
    def in5M(v):
        v = list(v)
        for col, p in BM:
            if v[col] % p[col]: return False
            q = v[col] // p[col]
            if q % 5: return False
            for t in range(4): v[t] -= q * p[t]
        return not any(v)
    a, b = next((a, b) for a in S for b in S if any(x + y for x, y in zip(V[a], V[b])) and in5M(tuple(x + y for x, y in zip(V[a], V[b]))))
    p0, p1 = tuple(-t for t in a), b
    add = lambda p, s: tuple(x + y for x, y in zip(p, s))
    zero = (0,) * 8
    G = {zero}; fr = {zero}
    for _ in range(r0):
        fr = {add(p, s) for p in fr for s in S} - G; G |= fr
    order = sorted(G); idx = {}; pts = []
    sv = Solver(name="cadical195")
    x = lambda i, c: K * i + c + 1
    nedges = 0
    def insert(z):
        nonlocal nedges
        i = len(pts); idx[z] = i; pts.append(z)
        sv.add_clause([x(i, c) for c in range(K)])
        for s in S:
            j = idx.get(add(z, s))
            if j is not None:
                nedges += 1
                for c in range(K): sv.add_clause([-x(i, c), -x(j, c)])
    for z in order: insert(z)
    sv.add_clause([x(idx[p0], 0)]); sv.add_clause([x(idx[p1], 1)])
    fx, fy = PC.flt(add(a, b))
    say(f"seed B_{r0}: {len(pts)} points, {nedges} edges; pair (-u, v) at distance {(fx * fx + fy * fy) ** 0.5:.6f}; "
        f"budget {nmax} points, {hours} h")
    t_start = time.time(); rnd = 0; unknown = 0
    while time.time() - t_start < hours * 3600:
        rnd += 1; t = time.time(); r = None
        while r is None and time.time() - t < tround:
            sv.conf_budget(200000); r = sv.solve_limited()
        dt = time.time() - t
        if r is False:
            say(f"round {rnd}: UNSAT after {dt:.0f}s - the pair is FORCED in every 5-colouring of G ({len(pts)} points)")
            with open(os.path.join(out, "FORCED_points.txt"), "w") as f:
                f.write(f"# pair: lines {idx[p0] + 1} and {idx[p1] + 1} (1-based, after this header); 8 integers per point as in "
                        f"runs/mono/4H4_open1.txt (denominator 2592)\n" + "".join(" ".join(map(str, p)) + "\n" for p in pts))
            with open(os.path.join(out, "FORCED.cnf"), "w") as f:
                cl = []
                for i, z in enumerate(pts):
                    cl.append([x(i, c) for c in range(K)])
                    for s in S:
                        j = idx.get(add(z, s))
                        if j is not None and j > i: cl += [[-x(i, c), -x(j, c)] for c in range(K)]
                cl += [[x(idx[p0], 0)], [x(idx[p1], 1)]]
                f.write(f"p cnf {K * len(pts)} {len(cl)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cl))
            say("RESULT: FORCED (one solver) - certify with Kissat, drat-trim and exact geometry before any claim"); return
        if r is None:
            unknown += 1
            say(f"round {rnd}: unknown after {dt:.0f}s at {len(pts)} points ({unknown} in a row)")
            if unknown >= 3:
                say("RESULT: STALLED (three solver time-outs in a row)"); return
            col = None
        else:
            unknown = 0
            pos = set(l for l in sv.get_model() if l > 0)
            col = [next(c for c in range(K) if x(i, c) in pos) for i in range(len(pts))]
        cand = {}
        for i, z in enumerate(pts):
            bit = (1 << col[i]) if col else 0
            for s in S:
                y = add(z, s)
                if y in idx: continue
                e = cand.get(y)
                if e is None: cand[y] = [1, bit]
                else: e[0] += 1; e[1] |= bit
        blocking = sorted((y for y, e in cand.items() if col and e[1] == 31), key=lambda y: -cand[y][0])
        kbatch = max(400, int(frac * len(pts)))
        pick = blocking[:kbatch] if blocking else sorted(cand, key=lambda y: -cand[y][0])[:kbatch]
        if len(pts) + len(pick) > nmax:
            say(f"RESULT: BUDGET reached ({len(pts)} points, {len(blocking)} blocking candidates left)"); return
        for y in pick: insert(y)
        say(f"round {rnd}: {'SAT' if col else 'unknown'} in {dt:.0f}s; {len(blocking)} blocking points; added {len(pick)} "
            f"-> {len(pts)} points, {nedges} edges")
        if rnd % 5 == 0:
            with open(os.path.join(out, "checkpoint_points.txt"), "w") as f:
                f.write("".join(" ".join(map(str, p)) + "\n" for p in pts))
    say(f"RESULT: TIME budget reached at {len(pts)} points")


if __name__ == "__main__":
    main()
