"""
Locality of 4-colouring obstructions.

Question: inside a 5-chromatic unit-distance graph G, how large must a piece be before it forces anything?
For radius rho and a cluster centre c, H = the points of G within rho of c. We test exactly:
  (1) is H 4-colourable?
  (2) does H force a relation between two of its points: "always different colours" for two points that are
      NOT joined by an edge (a virtual edge), or "always the same colour"?
Many random 4-colourings of H (CaDiCaL with random phases) rule out most pairs; each surviving pair is
then proved or refuted by the solver with assumptions, so every "forced" entry is a theorem about H.

Usage: python -I tools/locality.py POINTS.txt OUT.md --label NAME --radii 0.5 0.6 0.7 0.8 0.9 1.0
                                  [--centres 6] [--samples 25] [--max-pairs 3000] [--seed 1]
"""
import argparse, math, os, random, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import udg
from pysat.solvers import Solver
K = 4


def colourings(s, n, k, rng):
    cols = []
    for t in range(k):
        if t:
            s.set_phases([(x if rng.random() < 0.5 else -x) for x in range(1, K * n + 1)])
        if not s.solve():
            return None
        m = s.get_model(); col = [0] * n
        for lit in m:
            if 0 < lit <= K * n:
                v, c = divmod(lit - 1, K); col[v] = c
        cols.append(col)
    return cols


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("points"); ap.add_argument("out"); ap.add_argument("--label", required=True)
    ap.add_argument("--radii", type=float, nargs="+", required=True)
    ap.add_argument("--centres", type=int, default=6); ap.add_argument("--samples", type=int, default=25)
    ap.add_argument("--max-pairs", type=int, default=3000); ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(); rng = random.Random(a.seed); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)
    A = udg.load_points(a.points); F = udg.to_float(A); E = udg.unit_edges(A); adj = udg.adjacency(len(A), E)
    gc = F.mean(axis=0)
    log(f"{a.label}: {len(A)} points, {len(E)} edges")
    rows = []
    for rho in a.radii:
        # centres: the graph's centre plus random points of the graph
        cidx = [int(np.argmin(np.hypot(F[:, 0] - gc[0], F[:, 1] - gc[1])))] + rng.sample(range(len(A)), a.centres - 1)
        stats = {"clusters": 0, "sizes": [], "not4col": 0, "diff": 0, "same": 0, "tested": 0}
        for c in cidx:
            H = np.nonzero(np.hypot(F[:, 0] - F[c, 0], F[:, 1] - F[c, 1]) < rho)[0].tolist()
            n = len(H); loc = {v: i for i, v in enumerate(H)}; Hs = set(H)
            if n < 4:
                continue
            s = Solver(name="cadical195")
            var = lambda i, col: K * i + col + 1
            for i in range(n):
                s.add_clause([var(i, col) for col in range(K)])
            for v in H:
                for w in adj[v] & Hs:
                    if v < w:
                        for col in range(K):
                            s.add_clause([-var(loc[v], col), -var(loc[w], col)])
            stats["clusters"] += 1; stats["sizes"].append(n)
            cols = colourings(s, n, a.samples, rng)
            if cols is None:
                stats["not4col"] += 1
                log(f"rho {rho}: cluster at point {c} ({n} points) is NOT 4-colourable")
                s.delete(); continue
            cand = []
            for i in range(n):
                vi = H[i]
                for j in range(i + 1, n):
                    if H[j] in adj[vi]:
                        continue
                    same = sum(cl[i] == cl[j] for cl in cols)
                    if same == 0:
                        cand.append((i, j, "diff"))
                    elif same == len(cols):
                        cand.append((i, j, "same"))
            rng.shuffle(cand)
            for i, j, kind in cand[: a.max_pairs]:
                stats["tested"] += 1
                if kind == "diff":
                    forced = all(not s.solve(assumptions=[var(i, col), var(j, col)]) for col in range(K))
                else:
                    forced = all(not s.solve(assumptions=[var(i, c1), var(j, c2)])
                                 for c1 in range(K) for c2 in range(K) if c1 != c2)
                if forced:
                    stats[kind] += 1
                    d = math.dist(F[H[i]], F[H[j]])
                    log(f"rho {rho}: FORCED {kind} pair at distance {d:.4f} in cluster at point {c} ({n} points)")
            s.delete()
            log(f"rho {rho}: cluster at point {c}: {n} points, {len(cand)} candidate pairs survived {a.samples} colourings")
        rows.append((rho, stats))
        log(f"rho {rho}: {stats['clusters']} clusters, mean size {np.mean(stats['sizes']) if stats['sizes'] else 0:.0f}, "
            f"not 4-colourable {stats['not4col']}, forced different {stats['diff']}, forced same {stats['same']}")
    L = [f"## {a.label}", "",
         "| Cluster radius | Clusters | Mean points | Not 4-colourable | Pairs proved/refuted | Forced different (virtual edges) | Forced same colour |",
         "|---|---|---|---|---|---|---|"]
    for rho, st in rows:
        L.append(f"| {rho} | {st['clusters']} | {np.mean(st['sizes']) if st['sizes'] else 0:.0f} | {st['not4col']} | "
                 f"{st['tested']} | {st['diff']} | {st['same']} |")
    with open(a.out, "a") as f:
        f.write("\n".join(L) + "\n\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
