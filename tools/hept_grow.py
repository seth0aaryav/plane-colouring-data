"""
Reproduce (and optionally disk-restrict) the greedy growth of Heule and Przybocki (arXiv:2611.28518):
P_0 = C14 (two heptagrams); P_{t+1} = P_t + every candidate x in (P_t + D) \\ P_t with the maximum number
d_t(x) of points p in P_t with x - p in D. With --radius R only candidates strictly inside |x| < R are
considered (exact test), which keeps the 7-fold symmetry.

Edges are the pairs whose difference lies in D (exact lookup); the paper's table counts all unit-distance pairs.

Usage: python -I tools/hept_grow.py OUTDIR [--steps 27] [--radius R] [--colour-from 17]
"""
import argparse, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
import cyclo as C


def edges_of(pts, index, D):
    E = []
    for i, p in enumerate(pts):
        for d in D:
            j = index.get(tuple(a + b for a, b in zip(p, d)))
            if j is not None and j > i:
                E.append((i, j))
    return E


def triangles(n, E):
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    return sum(len(adj[i] & adj[j]) for i, j in E) // 3, adj


def four_colourable(n, E, adj):
    from pysat.solvers import Solver
    tri = None
    best = -1
    for i, j in E:
        for k in adj[i] & adj[j]:
            s = len(adj[i]) + len(adj[j]) + len(adj[k])
            if s > best:
                best, tri = s, (i, j, k)
    cl = [[4 * v + c + 1 for c in range(4)] for v in range(n)] + [[-(4 * i + c + 1), -(4 * j + c + 1)] for i, j in E for c in range(4)]
    if tri:
        cl += [[4 * v + c + 1] for c, v in enumerate(tri)]
    s = Solver(name="kissat404", bootstrap_with=cl); ok = s.solve(); s.delete()
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir"); ap.add_argument("--steps", type=int, default=27)
    ap.add_argument("--radius", default=None); ap.add_argument("--colour-from", type=int, default=17)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)
    U, D = C.directions()
    Dn = np.array(D, dtype=np.int64)
    R = Fraction(a.radius) if a.radius else None
    Rf = float(R) if R else None
    pts = list(C.C14); index = {p: i for i, p in enumerate(pts)}
    log(f"seed C14: {len(pts)} points; {len(D)} directions" + (f"; disk |x| < {R}" if R else ""))
    for t in range(1, a.steps + 1):
        P = np.array(pts, dtype=np.int64)
        cnt = {}
        for d in Dn:
            for q in map(tuple, (P + d).tolist()):
                if q not in index:
                    cnt[q] = cnt.get(q, 0) + 1
        if R is not None:
            Q = np.array(list(cnt), dtype=np.int64)
            F = C.to_float(Q); rr = np.hypot(F[:, 0], F[:, 1])
            keep = {}
            for q, r_ in zip(map(tuple, Q.tolist()), rr):
                if r_ < Rf - 1e-9 or (r_ < Rf + 1e-9 and C.inside_disk(q, R)):
                    keep[q] = cnt[q]
            cnt = keep
        if not cnt:
            log(f"step {t}: no candidate left"); break
        m = max(cnt.values())
        new = [q for q, c in cnt.items() if c == m]
        for q in new:
            index[q] = len(pts); pts.append(q)
        E = edges_of(pts, index, D)
        ntri, adj = triangles(len(pts), E)
        F = C.to_float(np.array(pts)); rad = float(np.hypot(F[:, 0], F[:, 1]).max())
        msg = f"step {t}: {len(pts)} points, {len(E)} edges, {ntri} triangles, max degree added {m}, radius {rad:.5f}"
        if t >= a.colour_from:
            ts = time.time(); ok = four_colourable(len(pts), E, adj)
            msg += f"; 4-colourable: {ok} ({time.time() - ts:.0f}s Kissat)"
            if not ok:
                np.savetxt(os.path.join(a.outdir, f"P{t}_points.txt"), np.array(pts, dtype=np.int64), fmt="%d")
                log(msg); log(f"RESULT: step {t}: {len(pts)} points -> NOT 4-colourable (5-chromatic!), radius {rad:.5f}")
                return
        log(msg)
        np.savetxt(os.path.join(a.outdir, f"P{t}_points.txt"), np.array(pts, dtype=np.int64), fmt="%d")
    log("RESULT: no 5-chromatic stage found")


if __name__ == "__main__":
    main()
