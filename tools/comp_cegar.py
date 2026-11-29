"""
Counterexample-guided growth of a unit-distance graph in the compositum K = Q(zeta84, sqrt5, sqrt11)
(tools/compfield.py), so that Shukla's 118 unit directions and Heule-Przybocki's 126 heptagon directions can be
used together (238 directions; --units selects any subset, e.g. one family only for a head-to-head test).

Loop: Kissat looks for a proper k-colouring of the current graph. If there is one, the candidate points p + u
(p in the graph, u a unit direction, strictly inside the disk) are scored against that colouring: points that see
all k colours among their neighbours cannot be coloured, and are ranked by Kempe locks (k = 4), then triangles,
then degree. If no candidate blocks the colouring, the best-connected candidates are added instead; if no candidate
exists at all, the point set is closed inside the disk and the result is "k-colourable" (a certificate: the
colouring). When no k-colouring exists, low-degree points are peeled and points.txt is written.

Edges are found by exact lookup along exact unit vectors; a missed unit distance can only make the formula easier,
so "not k-colourable" stays valid. Every claim must be re-checked by tools/comp_certify.py (all pairs, exact
arithmetic, rigorous disk check, two solvers).

Usage: python -I tools/comp_cegar.py OUTDIR --radius 99/100 [--centre 0 0] [--units runs/comp/units_union.txt]
                                     [--seed-file S1 --seed-file S2 ...] [--k 4] [--batch 60] [--hours 100]
"""
import argparse, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
from pysat.solvers import Solver
import compfield as KF
from cegar_disk import kempe_locks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir"); ap.add_argument("--radius", required=True)
    ap.add_argument("--centre", nargs=2, default=["0", "0"])
    ap.add_argument("--units", default=os.path.join(os.path.dirname(HERE), "runs", "comp", "units_union.txt"))
    ap.add_argument("--seed-file", action="append", default=[], help="96-integer point file (repeatable)")
    ap.add_argument("--k", type=int, default=4); ap.add_argument("--batch", type=int, default=60)
    ap.add_argument("--hours", type=float, default=100); ap.add_argument("--max-points", type=int, default=40000)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    K = a.k; FULL = (1 << K) - 1
    R = Fraction(a.radius); Rf = float(R); cx, cy = Fraction(a.centre[0]), Fraction(a.centre[1]); cf = np.array([float(cx), float(cy)])
    U = np.loadtxt(a.units, dtype=np.int64, ndmin=2); Uf = KF.to_float(U)

    def inside(q, f):
        r = float(np.hypot(*(f - cf)))
        return r < Rf - 1e-9 or (r < Rf + 1e-9 and KF.inside_disk(q, cx, cy, R))

    seeds = []
    for sfile in a.seed_file:
        seeds += [tuple(int(c) for c in row) for row in np.loadtxt(sfile, dtype=np.int64, ndmin=2)]
    if not seeds:
        seeds = [(0,) * 96]
    sf = KF.to_float(np.array(seeds, dtype=np.int64))
    seeds = [q for q, f in zip(seeds, sf) if inside(q, f)]
    pts, index, adj, EL, CL = [], {}, [], [], []
    key = lambda v: np.asarray(v, dtype=np.int64).tobytes()

    def add(q):
        i = len(pts); pts.append(q); index[key(q)] = i; adj.append(set())
        CL.append([K * i + c + 1 for c in range(K)])
        Q = np.array(q, dtype=np.int64) + U
        for row in Q:
            j = index.get(row.tobytes())
            if j is not None and j != i and j not in adj[i]:
                adj[i].add(j); adj[j].add(i); EL.append((j, i))
                for c in range(K):
                    CL.append([-(K * i + c + 1), -(K * j + c + 1)])

    for q in seeds:
        if key(q) not in index:
            add(q)
    log(f"compositum K = Q(zeta84, sqrt5, sqrt11); {len(U)} unit directions from {a.units}; k = {K}; disk centre ({a.centre[0]}, {a.centre[1]}), "
        f"radius {R} = {Rf:.6f}; start {len(pts)} points, {len(EL)} edges")
    it = 0
    while True:
        it += 1; n = len(pts); ts = time.time()
        best, tri = -1, None
        for i, j in EL[: 200000]:
            for kk in adj[i] & adj[j]:
                s = len(adj[i]) + len(adj[j]) + len(adj[kk])
                if s > best:
                    best, tri = s, (i, j, kk)
        fixed = [[K * v + c + 1] for c, v in enumerate(tri)] if tri else []
        ks = Solver(name="kissat404", bootstrap_with=CL + fixed); sat = ks.solve(); model = ks.get_model() if sat else None; ks.delete()
        st = time.time() - ts
        if not sat:
            break
        if n >= a.max_points or time.time() - t0 > a.hours * 3600:
            log(f"RESULT: radius {R}: {n} points -> unknown (size/time limit)"); return
        col = np.zeros(n, dtype=np.int64)
        for lit in model:
            if 0 < lit <= K * n:
                v, c = divmod(lit - 1, K); col[v] = c
        P = np.array(pts, dtype=np.int64); Pf = KF.to_float(P)
        mask, nbrs, qv = {}, {}, {}
        for u, uf in zip(U, Uf):
            Q = P + u; ok = np.hypot(*(Pf + uf - cf).T) < Rf + 1e-9
            for src in np.nonzero(ok)[0].tolist():
                kq = Q[src].tobytes()
                if kq in index:
                    continue
                mask[kq] = mask.get(kq, 0) | (1 << int(col[src])); nbrs.setdefault(kq, []).append(src); qv[kq] = Q[src]
        allc = list(mask)
        if allc:
            af = KF.to_float(np.array([qv[k] for k in allc]))
            allc = [k for k, f in zip(allc, af) if inside(tuple(int(x) for x in qv[k]), f)]
        if not allc:
            np.savetxt(os.path.join(a.outdir, "closed_points.txt"), P, fmt="%d")
            log(f"RESULT: radius {R}: {n} points -> {K}-COLOURABLE (the point set is closed inside the disk; colouring = certificate)")
            return
        cand = [k for k in allc if mask[k] == FULL]
        nblock = len(cand)
        if not cand:
            cand = sorted(allc, key=lambda k: -len(nbrs[k]))
        head = cand[: max(30 * a.batch, 3000)]
        lk = kempe_locks(col, head, n, EL, nbrs) if K == 4 else {}
        def ntri(k):
            ns = set(nbrs[k]); return sum(len(adj[v] & ns) for v in ns) // 2
        head.sort(key=lambda k: (-lk.get(k, 0), -ntri(k), -len(nbrs[k])))
        new = head[: a.batch]
        for k in new:
            add(tuple(int(x) for x in qv[k]))
        np.savetxt(os.path.join(a.outdir, "checkpoint_points.txt"), np.array(pts, dtype=np.int64), fmt="%d")
        log(f"iteration {it}: {n} points, {len(EL)} edges, solve {st:.1f}s; {nblock} blocking candidates of {len(allc)}; added {len(new)}")
    n = len(pts)
    np.savetxt(os.path.join(a.outdir, "unpeeled_points.txt"), np.array(pts, dtype=np.int64), fmt="%d")
    alive = set(range(n)); d = [len(s) for s in adj]
    stack = [v for v in alive if d[v] <= K - 1]
    while stack:
        v = stack.pop()
        if v not in alive:
            continue
        alive.discard(v)
        for w in adj[v]:
            if w in alive:
                d[w] -= 1
                if d[w] == K - 1:
                    stack.append(w)
    keep = sorted(alive)
    np.savetxt(os.path.join(a.outdir, "points.txt"), np.array([pts[v] for v in keep], dtype=np.int64), fmt="%d")
    log(f"solver: NOT {K}-colourable with {n} points after {it} iterations (last solve {st:.0f}s)")
    log(f"RESULT: radius {R}: {len(keep)} points -> NOT {K}-colourable ({K + 1}-chromatic candidate) - certify with tools/comp_certify.py")


if __name__ == "__main__":
    main()
