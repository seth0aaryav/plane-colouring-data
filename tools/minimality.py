"""
Vertex-criticality certificate: for every point v of a 5-chromatic graph G, an explicit 4-colouring of G - v,
checked edge by edge and saved. If every G - v is 4-colourable, G is vertex-critical: no point can be removed while
keeping it 5-chromatic. (That G itself is not 4-colourable is proved separately, by two solvers.)

Few solver calls are needed, thanks to a recolouring walk. Let c be a proper 4-colouring of G - x (x uncoloured).
If a neighbour w of x is the only neighbour of x with its colour a, then giving x colour a and uncolouring w is a
proper 4-colouring of G - w. Each such step is checked on every edge at w and x, and the walk continues from w.
So one Kissat solve can certify many points. A fresh Kissat solve is used only for points the walks have not reached.

Usage: python -I tools/minimality.py POINTS.txt OUTDIR
"""
import argparse, json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import udg
from pysat.solvers import Solver

K = 4


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("points"); ap.add_argument("outdir")
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    A = udg.load_points(a.points); n = len(A); E = udg.unit_edges(A)
    adj = [sorted(s) for s in udg.adjacency(n, E)]
    var = lambda v, c: K * v + c + 1
    out = open(os.path.join(a.outdir, "colourings.jsonl"), "a")
    done = {}

    def proper_without(col, x):
        return all(col[i] != col[j] for i, j in E if x not in (i, j)) and all(col[u] in range(K) for u in range(n) if u != x)

    def record(col, x, how):
        done[x] = how
        out.write(json.dumps({"removed": x, "how": how, "colouring": col}) + "\n")

    def walk(col, x):
        """col: proper 4-colouring of G - x (col[x] = -1). Follow unique-colour neighbours."""
        stack = [(col, x)]
        while stack:
            c, x = stack.pop()
            cnt = {}
            for w in adj[x]:
                cnt[c[w]] = cnt.get(c[w], 0) + 1
            for w in adj[x]:
                if cnt[c[w]] == 1 and w not in done:
                    c2 = list(c); c2[x] = c[w]; c2[w] = -1
                    # check only the edges at x and w changed; everything else is unchanged and was proper
                    assert all(c2[x] != c2[y] for y in adj[x] if y != w), "walk step check failed"
                    record(c2, w, "walk")
                    stack.append((c2, w))

    log(f"{n} points, {len(E)} edges")
    solves = 0
    for v in range(n):
        if v in done:
            continue
        cnf = [[var(u, c) for c in range(K)] for u in range(n) if u != v] + \
              [[-var(i, c), -var(j, c)] for i, j in E if v not in (i, j) for c in range(K)]
        s = Solver(name="kissat404", bootstrap_with=cnf); sat = s.solve(); m = set(l for l in (s.get_model() or []) if l > 0); s.delete()
        solves += 1
        if not sat:
            done[v] = "NOT 4-colourable"
            log(f"v = {v}: G - v is NOT 4-colourable -> v can be removed; G is not vertex-critical")
            continue
        col = [next((c for c in range(K) if var(u, c) in m), -1) for u in range(n)]; col[v] = -1
        assert proper_without(col, v), f"solver colouring check failed for v = {v}"
        record(col, v, "solver")
        walk(col, v)
        out.flush()
        log(f"solve {solves} (v = {v}): {len(done)} of {n} points certified so far")
    bad = [v for v, h in done.items() if h == "NOT 4-colourable"]
    msg = (f"RESULT: VERTEX-CRITICAL - all {n} graphs G - v have checked 4-colourings ({solves} solver calls, the rest by recolouring walks)"
           if not bad else f"RESULT: NOT vertex-critical - {len(bad)} removable points, e.g. {bad[:20]}")
    log(msg); open(os.path.join(a.outdir, "RESULT.txt"), "w").write(msg + "\n")


if __name__ == "__main__":
    main()
