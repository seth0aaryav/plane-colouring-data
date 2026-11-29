"""
Cube-and-conquer proof-core trimming of a heptagon-field graph with a centre vertex o (G449: o = origin, 7 neighbours).

Cubes: o gets colour 0; its neighbours n_1..n_d get colours in {1,2,3} given by a restricted-growth string (first
neighbour colour 1, a new colour is always the smallest unused) - every proper 4-colouring can be renamed to match
exactly one cube. For d = 7 there are S(7,1)+S(7,2)+S(7,3) = 365 cubes.

For each cube: formula F (vertex clauses, edge clauses, clique hints for every triangle) plus the cube's unit clauses;
CaDiCaL 1.9.5 writes a DRAT proof, drat-trim verifies it and writes the core. Vertices used = vertices whose vertex
clause is in the core, plus the vertices of hint clauses in the core.

Combination lemma: let S = (union of the vertices used over all cubes) + {o, n_1..n_d}. If G[S] had a proper
4-colouring, renaming colours makes it match some cube k; setting x_{v,c} true iff v in S and v has colour c satisfies
every clause of core_k (vertex clauses of S-vertices; edge clauses always; hint clauses since their triangles lie in
S; the cube's units). That contradicts core_k being unsatisfiable. So G[S] is not 4-colourable - a CANDIDATE, to be
re-proved from its point file by tools/hept_certify.py. Results per cube are saved (resumable).

Usage: python -I tools/cube449.py POINTS.txt OUTDIR [--workers 6]
"""
import argparse, json, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from itertools import combinations
from multiprocessing import Pool
import numpy as np
from scipy.spatial import cKDTree
import cyclo as C

DRAT_TRIM = os.path.join(os.path.dirname(HERE), "third_party", "bin", "drat-trim")
K = 4
G = {}


def rgs(d, k):
    out = []
    def rec(prefix, mx):
        if len(prefix) == d:
            out.append(tuple(prefix)); return
        for c in range(1, min(mx + 1, k) + 1):
            rec(prefix + [c], max(mx, c))
    rec([], 0)
    return out


def var(v, c): return K * v + c + 1


def init_worker(data):
    G.update(data)


def solve_cube(args):
    k, cube = args
    out = G["out"]; res_file = os.path.join(out, f"cube_{k:03d}.json")
    if os.path.exists(res_file):
        return json.load(open(res_file))
    from pysat.solvers import Cadical195
    cls, owner = G["cls"], G["owner"]
    units = [[var(G["o"], 0)]] + [[var(v, c)] for v, c in zip(G["nb"], cube)]
    t0 = time.time()
    s = Cadical195(bootstrap_with=cls + units, with_proof=True); sat = s.solve()
    if sat:
        r = {"cube": k, "pattern": cube, "sat": True}
        json.dump(r, open(res_file, "w")); s.delete(); return r
    prf = s.get_proof(); s.delete()
    base = os.path.join(out, f"tmp_{k:03d}")
    with open(base + ".cnf", "w") as f:
        allc = cls + units
        f.write(f"p cnf {K * G['n']} {len(allc)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in allc))
    open(base + ".drat", "w").write("\n".join(prf) + "\n")
    r = subprocess.run([DRAT_TRIM, base + ".cnf", base + ".drat", "-c", base + ".core", "-t", "20000"], capture_output=True, text=True)
    ok = "s VERIFIED" in r.stdout
    used = set()
    if ok:
        idx = G["idx"]
        for line in open(base + ".core"):
            if not line.strip() or line.startswith(("p", "c")): continue
            lits = tuple(sorted(int(x) for x in line.split()[:-1]))
            j = idx.get(lits)
            if j is not None: used.update(G["owner"][j])
    for ext in (".cnf", ".drat", ".core"):
        if os.path.exists(base + ext):
            os.replace(base + ext, base + ext + ".done")   # keep, renamed (never deleted)
    res = {"cube": k, "pattern": cube, "sat": False, "verified": ok, "used": sorted(used),
           "seconds": round(time.time() - t0, 1), "proof_lines": len(prf)}
    json.dump(res, open(res_file, "w"))
    return res


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("points"); ap.add_argument("outdir"); ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--only", type=int, default=None, help="solve only this many cubes (testing)")
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    A = [tuple(int(c) for c in r) for r in np.loadtxt(a.points, dtype=np.int64, ndmin=2)]; n = len(A)
    F = C.to_float(np.array(A)); E = []
    for i, j in sorted(cKDTree(F).query_pairs(1 + 1e-6)):
        if abs(np.hypot(*(F[i] - F[j])) - 1) < 1e-6 and C.is_unit(C.sub(A[i], A[j])):
            E.append((i, j))
    adj = [set() for _ in range(n)]
    for i, j in E: adj[i].add(j); adj[j].add(i)
    o = A.index((0,) * 12); nb = sorted(adj[o])
    assert all(v not in adj[u] for u in nb for v in nb), "centre neighbours must be pairwise non-adjacent"
    tris = sorted({tuple(sorted((i, j, k))) for i, j in E for k in adj[i] & adj[j]})
    cls, owner = [], []
    for v in range(n): cls.append([var(v, c) for c in range(K)]); owner.append((v,))
    for i, j in E:
        for c in range(K): cls.append([-var(i, c), -var(j, c)]); owner.append(())
    for t in tris:
        for x, y in combinations(range(K), 2):
            cls.append([var(v, c) for v in t for c in (x, y)]); owner.append(t)
    idx = {}
    for j, c in enumerate(cls):
        idx.setdefault(tuple(sorted(c)), j)
    G.update(cls=cls, owner=owner, idx=idx, o=o, nb=nb, n=n, out=a.outdir)
    cubes = rgs(len(nb), K - 1)
    if a.only: cubes = cubes[: a.only]
    log(f"{n} points, {len(E)} edges, {len(tris)} triangles; centre {o} with {len(nb)} neighbours; {len(cubes)} cubes, {a.workers} workers")
    used, done, nsat, nbad = set(), 0, 0, 0
    with Pool(a.workers, initializer=init_worker, initargs=(dict(G),)) as pool:
        for r in pool.imap_unordered(solve_cube, list(enumerate(cubes))):
            done += 1
            if r["sat"]:
                nsat += 1; log(f"cube {r['cube']} pattern {r['pattern']}: SATISFIABLE - the graph is 4-colourable!")
                continue
            if not r["verified"]: nbad += 1
            used.update(r["used"])
            if done % 10 == 0 or done == len(cubes):
                log(f"{done}/{len(cubes)} cubes; union of cores so far {len(used | {o} | set(nb))} vertices; unverified {nbad}")
    S = sorted(used | {o} | set(nb))
    if nsat or nbad or a.only:
        log(f"RESULT: incomplete ({nsat} satisfiable cubes, {nbad} unverified, only={a.only}) - union {len(S)}"); return
    np.savetxt(os.path.join(a.outdir, f"core_{len(S)}_points.txt"), np.array([A[v] for v in S], dtype=np.int64), fmt="%d")
    log(f"RESULT: all {len(cubes)} cubes UNSAT and drat-trim VERIFIED; union of cores = {len(S)} of {n} vertices"
        + (" -> SMALLER candidate graph, certify with tools/hept_certify.py" if len(S) < n else " (no reduction)"))


if __name__ == "__main__":
    main()
