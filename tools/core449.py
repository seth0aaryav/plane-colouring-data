"""
Proof-core trimming of a heptagon-field graph WITHOUT keeping rotation orbits (e.g. Heule-Przybocki's G449, which was
trimmed orbit by orbit only). Steps:
  1. edges exactly (cyclo.is_unit on float-shortlisted pairs);
  2. CNF: 4-colouring formula + one triangle fixed to colours 0,1,2 + 'clique hints' (for each triangle and each pair
     of colours, one of the two colours appears on the triangle - valid for every proper 4-colouring);
  3. CaDiCaL 1.9.5 writes a DRAT proof; drat-trim checks it and writes the core (-c);
  4. the vertex set S = vertices whose vertex clause, fixed-colour clause or hint clause is in the core. Then G[S] is
     not 4-colourable (if G[S] had a 4-colouring, every core clause would be satisfied: vertex and edge clauses
     trivially, fixed clauses after permuting colours since the triangle is in S, hint clauses since each hint's
     triangle lies in S). S is saved as a candidate; tools/hept_certify.py must re-prove it from scratch.

Usage: python -I tools/core449.py POINTS.txt OUTDIR
"""
import os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from itertools import combinations
from scipy.spatial import cKDTree
from pysat.solvers import Cadical195
import cyclo as C

DRAT_TRIM = os.path.join(os.path.dirname(HERE), "third_party", "bin", "drat-trim")


def main():
    pts_file, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    A = [tuple(int(c) for c in r) for r in np.loadtxt(pts_file, dtype=np.int64, ndmin=2)]; n = len(A)
    F = C.to_float(np.array(A)); E = []
    for i, j in sorted(cKDTree(F).query_pairs(1 + 1e-6)):
        if abs(np.hypot(*(F[i] - F[j])) - 1) < 1e-6 and C.is_unit(C.sub(A[i], A[j])):
            E.append((i, j))
    adj = [set() for _ in range(n)]
    for i, j in E: adj[i].add(j); adj[j].add(i)
    tris = sorted({tuple(sorted((i, j, k))) for i, j in E for k in adj[i] & adj[j]})
    tri = max(tris, key=lambda t: sum(len(adj[v]) for v in t))
    K = 4; var = lambda v, c: K * v + c + 1
    cls, owner = [], []                                  # owner[i] = vertices that clause i "belongs to"
    for v in range(n): cls.append([var(v, c) for c in range(K)]); owner.append((v,))
    for i, j in E:
        for c in range(K): cls.append([-var(i, c), -var(j, c)]); owner.append(())
    for c, v in enumerate(tri): cls.append([var(v, c)]); owner.append(tuple(tri))
    for t in tris:
        for x, y in combinations(range(K), 2):
            cls.append([var(v, c) for v in t for c in (x, y)]); owner.append(t)
    log(f"{n} points, {len(E)} edges, {len(tris)} triangles; CNF {len(cls)} clauses (triangle {tri} fixed, clique hints)")
    cnf = os.path.join(out, "g.cnf")
    with open(cnf, "w") as f:
        f.write(f"p cnf {K * n} {len(cls)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cls))
    s = Cadical195(bootstrap_with=cls, with_proof=True); sat = s.solve()
    log(f"CaDiCaL: {'SATISFIABLE (graph is 4-colourable!)' if sat else 'UNSAT'}")
    if sat: return
    prf = s.get_proof(); s.delete()
    drat = os.path.join(out, "g.drat"); open(drat, "w").write("\n".join(prf) + "\n")
    log(f"proof: {len(prf)} lines, {os.path.getsize(drat) / 1e6:.0f} MB; running drat-trim")
    core = os.path.join(out, "core.cnf")
    r = subprocess.run([DRAT_TRIM, cnf, drat, "-c", core, "-t", "50000"], capture_output=True, text=True)
    verified = "s VERIFIED" in r.stdout
    log(f"drat-trim: {'VERIFIED' if verified else 'NOT VERIFIED'}")
    if not verified:
        print(r.stdout[-2000:]); return
    idx = {tuple(sorted(c)): k for k, c in enumerate(cls)}
    S = set()
    for line in open(core):
        if line.startswith(("p", "c")) or not line.strip(): continue
        lits = tuple(sorted(int(x) for x in line.split()[:-1]))
        k = idx.get(lits)
        if k is not None: S.update(owner[k])
    S = sorted(S)
    np.savetxt(os.path.join(out, f"core_{len(S)}_points.txt"), np.array([A[v] for v in S], dtype=np.int64), fmt="%d")
    log(f"RESULT: proof core uses {len(S)} of {n} vertices -> candidate {len(S)}-vertex 5-chromatic graph "
        f"({'SMALLER than the input' if len(S) < n else 'no reduction'}); certify with tools/hept_certify.py")


if __name__ == "__main__":
    main()
