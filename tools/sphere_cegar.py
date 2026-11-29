"""
Counterexample-guided growth of a unit-distance graph on the sphere of radius 1 (tools/sphere.py):
look for a finite set on S that is not k-colourable (k = 4: chi(S) >= 5; k = 5: chi(S) >= 6, hence chi(R^3) >= 7
by the cone argument).

Loop: Kissat finds a k-colouring of the current graph (one triangle fixed). Candidate new points are rotations
z = R_a(theta) b of an existing point b about an existing neighbour a, for the angles in sphere.ANGLES (so z is
again a neighbour of a). Candidates whose neighbours already use all k colours cannot be coloured; the best
connected of them are added. Everything here is floating point (adjacency: |x.y - 1/2| < 1e-9); a "not
k-colourable" claim is only a candidate until tools/sphere_certify.py replays the construction exactly.

Usage: python -I tools/sphere_cegar.py OUTDIR --k 4 [--batch 40] [--edge-sample 4000] [--hours 100]
"""
import argparse, json, os, random, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from pysat.solvers import Solver
import sphere as S

TOL = 1e-9


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("outdir"); ap.add_argument("--k", type=int, default=4)
    ap.add_argument("--batch", type=int, default=40); ap.add_argument("--edge-sample", type=int, default=4000)
    ap.add_argument("--hours", type=float, default=100); ap.add_argument("--max-points", type=int, default=40000)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time(); random.seed(a.seed)
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    K = a.k; FULL = (1 << K) - 1
    angles = [(nm, s, *S.angle_float(nm, s)) for nm, s in S.ANGLE_LIST]
    words, F, index, adj, EL, CL = [], np.zeros((0, 3)), {}, [], [], []
    key = lambda f: tuple(np.round(np.asarray(f) * 1e8).astype(np.int64).tolist())

    def add_point(w, f):
        nonlocal F
        k = key(f)
        if k in index:
            return index[k]
        i = len(words); words.append(w); index[k] = i; adj.append(set())
        if len(F):
            d = F @ f
            nb = np.nonzero(np.abs(d - 0.5) < TOL)[0].tolist()
        else:
            nb = []
        F = np.vstack([F, f[None, :]])
        CL.append([K * i + c + 1 for c in range(K)])
        for j in nb:
            adj[i].add(j); adj[j].add(i); EL.append((j, i))
            for c in range(K):
                CL.append([-(K * i + c + 1), -(K * j + c + 1)])
        return i

    for s_i, p in enumerate(S.SEEDS):
        add_point(("seed", s_i), np.array([S.fval(t) for t in p]))
    log(f"sphere of radius 1, k = {K}, {len(angles)} rotation angles; start {len(words)} points, {len(EL)} edges")
    it = 0
    while True:
        it += 1; n = len(words); ts = time.time()
        best, tri = -1, None
        for i, j in EL[-20000:]:
            for kk in adj[i] & adj[j]:
                sc = len(adj[i]) + len(adj[j]) + len(adj[kk])
                if sc > best:
                    best, tri = sc, (i, j, kk)
        fixed = [[K * v + c + 1] for c, v in enumerate(tri)] if tri else []
        ks = Solver(name="kissat404", bootstrap_with=CL + fixed); sat = ks.solve(); model = ks.get_model() if sat else None; ks.delete()
        st = time.time() - ts
        if not sat:
            break
        if n >= a.max_points or time.time() - t0 > a.hours * 3600:
            log(f"RESULT: {n} points -> unknown (size/time limit)"); break
        col = np.zeros(n, dtype=np.int64)
        for lit in model:
            if 0 < lit <= K * n:
                v, c = divmod(lit - 1, K); col[v] = c
        # candidates: rotate b about neighbour a
        dirE = EL + [(j, i) for i, j in EL]
        if len(dirE) > a.edge_sample:
            dirE = random.sample(dirE, a.edge_sample)
        if not dirE:
            dirE = [(0, 1)] if n > 1 else []
        ai = np.array([e[0] for e in dirE]); bi = np.array([e[1] for e in dirE])
        cand = {}
        for nm, s, c, sn in angles:
            Z = S.rot_float(F[ai], F[bi], c, sn)
            for r in range(len(Z)):
                kz = key(Z[r])
                if kz in index or kz in cand:
                    continue
                cand[kz] = (("rot", int(ai[r]), int(bi[r]), nm, s), Z[r])
        ck = list(cand)
        if not ck:
            log(f"RESULT: {n} points -> no new candidate points"); break
        Z = np.array([cand[k][1] for k in ck])
        masks = np.zeros(len(ck), dtype=np.int64); degs = np.zeros(len(ck), dtype=np.int64)
        for s0 in range(0, len(ck), 4000):
            D = Z[s0:s0 + 4000] @ F.T
            hit = np.abs(D - 0.5) < TOL
            degs[s0:s0 + 4000] = hit.sum(axis=1)
            for r, row in enumerate(hit):
                m = 0
                for v in np.nonzero(row)[0]:
                    m |= 1 << int(col[v])
                masks[s0 + r] = m
        block = np.nonzero(masks == FULL)[0]
        pool = block if len(block) else np.argsort(-degs)[: a.batch]
        order = sorted(pool.tolist(), key=lambda r: (-degs[r], random.random()))[: a.batch]
        for r in order:
            add_point(cand[ck[r]][0], Z[r])
        json.dump(words, open(os.path.join(a.outdir, "checkpoint_words.json"), "w"))
        log(f"iteration {it}: {n} points, {len(EL)} edges, solve {st:.1f}s; {len(block)} blocking of {len(ck)} candidates; added {len(order)}")
    n = len(words)
    json.dump(words, open(os.path.join(a.outdir, "words.json"), "w"))
    if sat:
        return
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
    json.dump(keep, open(os.path.join(a.outdir, "keep.json"), "w"))
    log(f"solver: NOT {K}-colourable with {n} points after {it} iterations (last solve {st:.0f}s)")
    log(f"RESULT: {len(keep)} points on the radius-1 sphere -> NOT {K}-colourable (float search) - certify with tools/sphere_certify.py")


if __name__ == "__main__":
    main()
