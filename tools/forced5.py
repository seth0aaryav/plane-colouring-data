"""
Is a pair forced EQUAL in every 5-colouring of a ball of Parts' lattice? (30 Nov 2026, direction 116)
Pair: the origin and u + v for spokes u, v with u + v in 5M (every mod-5 homomorphism colouring gives them the same
colour; |u + v| = 5/3). UNSAT of "ball + colour(0) != colour(u + v)" = FORCED in every 5-colouring of the ball;
then the ball and its rotation about 0 by 2 arcsin(3/10) form a unit-distance graph that is NOT 5-colourable.
With --mid the pair is (-u, v): the same difference u+v, both points neighbours of the centre (deeper in the ball).
Usage: python -I tools/forced5.py D [--mid] [--seconds 900] [--solver cadical195|kissat404] [--cnf out.cnf]
"""
import fractions, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import infinite_ring as IR, pair_cegar as PC
from pysat.solvers import Solver


def main():
    d = int(sys.argv[1])
    sec = float(sys.argv[sys.argv.index("--seconds") + 1]) if "--seconds" in sys.argv else 900
    solver = sys.argv[sys.argv.index("--solver") + 1] if "--solver" in sys.argv else "cadical195"
    cnf_out = sys.argv[sys.argv.index("--cnf") + 1] if "--cnf" in sys.argv else None
    S = sorted(PC.SPOKES); V = {s: IR.V4(s) for s in S}; BM = IR.hnf(list(V.values()))
    def coords(v):
        v = list(v); out = []
        for col, p in BM:
            q = fractions.Fraction(v[col], p[col]); assert q.denominator == 1; q = int(q); out.append(q)
            for t in range(4): v[t] -= q * p[t]
        assert not any(v); return out
    pair = None
    for a in S:
        for b in S:
            w = tuple(x + y for x, y in zip(V[a], V[b]))
            if any(w) and all(c % 5 == 0 for c in coords(w)):
                pair = (a, b); break
        if pair: break
    a, b = pair; zero = tuple(0 for _ in range(8)); tgt = tuple(x + y for x, y in zip(a, b))
    fx, fy = PC.flt(tgt)
    src = zero
    if "--mid" in sys.argv:                               # same difference u+v, both points neighbours of the centre
        src, tgt = tuple(-t for t in a), b
    ball = {zero}; fr = {zero}
    for _ in range(d):
        fr = {tuple(x + y for x, y in zip(p, s)) for p in fr for s in S} - ball; ball |= fr
    P = sorted(ball); idx = {p: i for i, p in enumerate(P)}; n = len(P); k = 5
    x = lambda i, c: k * i + c + 1
    cls = [[x(i, c) for c in range(k)] for i in range(n)]
    for p in P:
        i = idx[p]
        for s in S:
            j = idx.get(tuple(u + v for u, v in zip(p, s)))
            if j is not None and j > i: cls += [[-x(i, c), -x(j, c)] for c in range(k)]
    i0, i1 = idx[src], idx[tgt]
    cls += [[x(i0, 0)], [x(i1, 1)]]                       # colour(0) = 0 != 1 = colour(u + v)  (WLOG by symmetry)
    if cnf_out:
        with open(cnf_out, "w") as f:
            f.write(f"p cnf {k * n} {len(cls)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cls))
    print(f"[{time.strftime('%H:%M:%S')}] B_{d}{' (pair -u, v around the centre)' if src != zero else ''}: {n} points; pair at distance {math.hypot(fx, fy):.6f}; {solver}", flush=True)
    t = time.time(); r = None
    with Solver(name=solver, bootstrap_with=cls) as Sv:
        if solver.startswith("kissat"):
            Sv.conf_budget(100_000_000); r = Sv.solve_limited()
        else:
            while r is None and time.time() - t < sec:
                Sv.conf_budget(100000); r = Sv.solve_limited()
    v = ("UNSAT - the pair is FORCED EQUAL in every 5-colouring of the ball !!!" if r is False else
         "SAT - not forced in this ball" if r else "unknown (time limit)")
    print(f"[{time.strftime('%H:%M:%S')}] RESULT B_{d}: {v} ({time.time() - t:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
