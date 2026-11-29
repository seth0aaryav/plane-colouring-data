"""
Counterexample-guided search for a non-k-colourable unit-distance graph on the sphere of radius 1, inside the pool
of points with coordinates in Q(sqrt2): x = R(q) e3 for quaternions q in (Z + Z sqrt2)^4 with coefficients
|.| <= H (Euler-Rodrigues: x = (2(bd+ac), 2(cd-ab), a^2-b^2-c^2+d^2) / (a^2+b^2+c^2+d^2)).

Start: the k-core of the 60-degree graph on the pool with coefficients <= H0. Loop: Kissat k-colours the current
graph; pool points whose neighbours in the graph see all k colours are added (most neighbours first); repeat until
no k-colouring exists. Float search (|x.y - 1/2| < 1e-9); points are stored by their quaternions, and
tools/sphere_pool_certify.py re-checks everything exactly.

Usage: python -I tools/sphere_pool_cegar.py OUTDIR [--k 4] [--H 3] [--H0 2] [--batch 100] [--hours 100]
"""
import argparse, itertools, json, os, sys, time
import numpy as np
from pysat.solvers import Solver

R2 = 2 ** 0.5


def pool(H):
    vals = [(a, b) for a in range(-H, H + 1) for b in range(-H, H + 1)]
    fv = np.array([a + b * R2 for a, b in vals])
    Q = np.array(list(itertools.product(range(len(vals)), repeat=4)), dtype=np.int32)
    A, B, C, D = (fv[Q[:, k]] for k in range(4))
    n2 = A*A + B*B + C*C + D*D; ok = n2 > 1e-9
    X = np.stack([2*(B*D + A*C), 2*(C*D - A*B), A*A - B*B - C*C + D*D], axis=1)[ok] / n2[ok][:, None]
    Q = Q[ok]
    _, first = np.unique(np.round(X, 9), axis=0, return_index=True)
    quats = [[list(vals[i]) for i in Q[f]] for f in first.tolist()]
    return X[first], quats


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("outdir"); ap.add_argument("--k", type=int, default=4)
    ap.add_argument("--H", type=int, default=3); ap.add_argument("--H0", type=int, default=2)
    ap.add_argument("--batch", type=int, default=100); ap.add_argument("--hours", type=float, default=100)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time(); K = a.k; FULL = (1 << K) - 1
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    P0, q0 = pool(a.H0); n0 = len(P0)
    E0 = []
    for s in range(0, n0, 2000):
        ii, jj = np.nonzero(np.abs(P0[s:s+2000] @ P0.T - 0.5) < 1e-9); m = s + ii < jj
        E0.extend(zip((s + ii[m]).tolist(), jj[m].tolist()))
    deg = np.bincount(np.array(E0).ravel(), minlength=n0); adj0 = [[] for _ in range(n0)]
    for i, j in E0: adj0[i].append(j); adj0[j].append(i)
    alive = np.ones(n0, bool); d = deg.copy(); st = [v for v in range(n0) if d[v] <= K - 1]
    while st:
        v = st.pop()
        if not alive[v]: continue
        alive[v] = False
        for w in adj0[v]:
            if alive[w]:
                d[w] -= 1
                if d[w] == K - 1: st.append(w)
    core = np.nonzero(alive)[0].tolist()
    log(f"pool H0={a.H0}: {n0} points, {len(E0)} edges; {K}-core {len(core)} points")
    PP, qq = pool(a.H); log(f"pool H={a.H}: {len(PP)} candidate points")
    pts, quats, keys = [], [], set()
    adj, EL, CL = [], [], []

    def add(x, q):
        k = tuple(np.round(x, 9).tolist())
        if k in keys: return
        keys.add(k); i = len(pts)
        if pts:
            dd = np.array(pts) @ x
            nb = np.nonzero(np.abs(dd - 0.5) < 1e-9)[0].tolist()
        else:
            nb = []
        pts.append(x); quats.append(q); adj.append(set()); CL.append([K * i + c + 1 for c in range(K)])
        for j in nb:
            adj[i].add(j); adj[j].add(i); EL.append((j, i))
            for c in range(K): CL.append([-(K * i + c + 1), -(K * j + c + 1)])

    for v in core:
        add(P0[v], q0[v])
    inpool = np.array([tuple(np.round(x, 9).tolist()) not in keys for x in PP])
    log(f"start graph: {len(pts)} points, {len(EL)} edges")
    it = 0
    while True:
        it += 1; n = len(pts); ts = time.time()
        best, tri = -1, None
        for i, j in EL[-30000:]:
            for kk in adj[i] & adj[j]:
                sc = len(adj[i]) + len(adj[j]) + len(adj[kk])
                if sc > best: best, tri = sc, (i, j, kk)
        fixed = [[K * v + c + 1] for c, v in enumerate(tri)] if tri else []
        S = Solver(name="kissat404", bootstrap_with=CL + fixed); sat = S.solve(); model = S.get_model() if sat else None; S.delete()
        st_ = time.time() - ts
        if not sat: break
        if time.time() - t0 > a.hours * 3600:
            log(f"RESULT: {n} points -> unknown (time limit)"); break
        col = np.zeros(n, dtype=np.int64)
        for lit in model:
            if 0 < lit <= K * n:
                v, c = divmod(lit - 1, K); col[v] = c
        G = np.array(pts); onehot = np.zeros((n, K)); onehot[np.arange(n), col] = 1
        cand = np.nonzero(inpool)[0]
        masks = np.zeros(len(cand), dtype=np.int64); degs = np.zeros(len(cand), dtype=np.int64)
        for s in range(0, len(cand), 20000):
            hit = (np.abs(PP[cand[s:s+20000]] @ G.T - 0.5) < 1e-9).astype(np.float64)
            degs[s:s+20000] = hit.sum(1)
            cnt = hit @ onehot
            masks[s:s+20000] = ((cnt > 0) * (1 << np.arange(K))).sum(1)
        block = np.nonzero(masks == FULL)[0]
        pick = block[np.argsort(-degs[block])][: a.batch] if len(block) else np.argsort(-degs)[: a.batch]
        for r in pick.tolist():
            p = cand[r]; add(PP[p], qq[p]); inpool[p] = False
        json.dump(quats, open(os.path.join(a.outdir, "checkpoint_quats.json"), "w"))
        log(f"iteration {it}: {n} points, {len(EL)} edges, solve {st_:.1f}s; {len(block)} blocking candidates; added {len(pick)}")
    n = len(pts)
    json.dump(quats, open(os.path.join(a.outdir, "quats.json"), "w"))
    if sat: return
    alive = set(range(n)); d = [len(s) for s in adj]; st = [v for v in alive if d[v] <= K - 1]
    while st:
        v = st.pop()
        if v not in alive: continue
        alive.discard(v)
        for w in adj[v]:
            if w in alive:
                d[w] -= 1
                if d[w] == K - 1: st.append(w)
    keep = sorted(alive); json.dump(keep, open(os.path.join(a.outdir, "keep.json"), "w"))
    log(f"solver: NOT {K}-colourable with {n} points after {it} iterations")
    log(f"RESULT: {len(keep)} points on the radius-1 sphere -> NOT {K}-colourable (float search) - certify exactly")


if __name__ == "__main__":
    main()
