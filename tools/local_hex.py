"""
Locality probe (idea 59): does a SMALL piece of open 4H4 already stop a set S of circle points from being added while
(0,0) and (8/9,0) keep different colours?
The piece G_k = the points of open 4H4 within k steps (unit-distance edges) of the interior neighbours of S or of (8/9,0).
The sub-instance has exactly the clauses of the full formula that mention only G_k, (0,0) and S ((0,0) = colour 0,
(8/9,0) = colour 1, colour 3 banned at one neighbour of (8/9,0) if it lies in G_k - sound by the 2<->3 swap), so
"sub-instance UNSAT" implies "full instance UNSAT" (S forces the pair); a SAT sub-instance says nothing.
Usage: python -I tools/local_hex.py "a,b,c,..." [--kmax 5] [--minutes 3] [--write DIR]
"""
import argparse, os, sys, time
from collections import deque
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
from pysat.solvers import Solver


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("spec"); ap.add_argument("--kmax", type=int, default=5)
    ap.add_argument("--minutes", type=float, default=3); ap.add_argument("--write", default=None)
    a = ap.parse_args(); n = len(PC.O); log = lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
    angs = [float(x) for x in a.spec.split(",")]
    S = sorted((c for c in PC.SPOKES if any(abs(((PC.ANG[c] - t + 180) % 360) - 180) < 0.05 for t in angs)), key=lambda c: PC.ANG[c])
    assert len(S) == len(angs)
    adj = [[] for _ in range(n)]
    for u, v in PC.EDGES:
        adj[u].append(v); adj[v].append(u)
    seed = ({j for p in S for j in PC.NB[p]} | {PC.Z1}) - {PC.Z0}
    dist = {v: 0 for v in seed}; q = deque(seed)
    while q:
        x = q.popleft()
        for y in adj[x]:
            if y not in dist and y != PC.Z0:
                dist[y] = dist[x] + 1; q.append(y)
    w = adj[PC.Z1][0]
    for k in range(0, a.kmax + 1):
        V = sorted(v for v, d in dist.items() if d <= k) + [PC.Z0]
        loc = {v: i for i, v in enumerate(V)}; m = len(V); sid = {p: m + t for t, p in enumerate(S)}
        lit = lambda i, c: 4 * i + c + 1
        F = [[lit(i, c) for c in range(4)] for i in range(m + len(S))]
        F += [[-lit(loc[u], c), -lit(loc[v], c)] for u, v in PC.EDGES if u in loc and v in loc for c in range(4)]
        for p in S:
            F += [[-lit(sid[p], c), -lit(loc[j], c)] for j in PC.NB[p] if j in loc for c in range(4)]
            F += [[-lit(sid[p], c), -lit(sid[d], c)] for d in PC.CC[p] if d in sid and sid[d] > sid[p] for c in range(4)]
        F += [[lit(loc[PC.Z0], 0)], [lit(loc[PC.Z1], 1)]]
        if w in loc:
            F.append([-lit(loc[w], 3)])
        t = time.time(); r = None
        with Solver(name="cadical195", bootstrap_with=F) as s:
            while r is None and time.time() - t < 60 * a.minutes:
                s.conf_budget(50000); r = s.solve_limited()
        verdict = "UNSAT - this piece already forces the pair (CaDiCaL)" if r is False else ("SAT (the piece does not force)" if r else "unknown")
        log(f"k={k}: {m - 1} interior points (of {n}), {len(F)} clauses: {verdict} ({time.time() - t:.0f}s)")
        if r is False and a.write:
            os.makedirs(a.write, exist_ok=True); fn = os.path.join(a.write, f"local_k{k}.cnf")
            with open(fn, "w") as f:
                f.write(f"p cnf {4 * (m + len(S))} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
            log(f"  wrote {fn} for an independent Kissat run and a DRAT proof"); return


if __name__ == "__main__":
    main()
