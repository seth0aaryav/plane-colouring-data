"""Full Q(sqrt2) quaternion pool on the unit sphere: all points R(q) e3, q in (Z + Z sqrt2)^4 with coefficients
|.| <= H. Builds the 60-degree graph, its k-cores, and tests 4-colourability of the 4-core. Float search only:
any finding is re-checked exactly afterwards."""
import itertools, numpy as np, time, sys, json
from pysat.solvers import Solver
H = int(sys.argv[1]); out = sys.argv[2]; t0 = time.time()
r2 = 2 ** 0.5
vals = sorted(set((a, b) for a in range(-H, H + 1) for b in range(-H, H + 1)))
fv = np.array([a + b * r2 for a, b in vals])
Q = np.array(list(itertools.product(range(len(vals)), repeat=4)))
A, B, C, D = (fv[Q[:, k]] for k in range(4))
n2 = A*A + B*B + C*C + D*D; ok = n2 > 1e-9
X = np.stack([2*(B*D + A*C), 2*(C*D - A*B), A*A - B*B - C*C + D*D], axis=1)[ok] / n2[ok][:, None]
Qok = Q[ok]
key = np.round(X, 9)
_, first = np.unique(key, axis=0, return_index=True)
P = X[first]; QP = Qok[first]; n = len(P)
print(f"H={H}: {len(Q)} quaternions -> {n} distinct points ({time.time()-t0:.0f}s)", flush=True)
E = []
for s in range(0, n, 2000):
    hit = np.abs(P[s:s+2000] @ P.T - 0.5) < 1e-9
    ii, jj = np.nonzero(hit)
    m = s + ii < jj
    E.extend(zip((s + ii[m]).tolist(), jj[m].tolist()))
deg = np.bincount(np.array(E).ravel(), minlength=n) if E else np.zeros(n, int)
print(f"{len(E)} edges, mean degree {deg.mean():.2f}, max {deg.max()} ({time.time()-t0:.0f}s)", flush=True)
adj = [[] for _ in range(n)]
for i, j in E: adj[i].append(j); adj[j].append(i)
def core(K):
    alive = np.ones(n, bool); d = deg.copy(); st = [v for v in range(n) if d[v] <= K - 1]
    while st:
        v = st.pop()
        if not alive[v]: continue
        alive[v] = False
        for w in adj[v]:
            if alive[w]:
                d[w] -= 1
                if d[w] == K - 1: st.append(w)
    return np.nonzero(alive)[0]
for K in (3, 4, 5):
    c = core(K)
    print(f"{K}-core: {len(c)} points", flush=True)
    if len(c) == 0: break
    idx = {int(v): k for k, v in enumerate(c)}; Ec = [(idx[i], idx[j]) for i, j in E if i in idx and j in idx]
    var = lambda v, cc: K*v + cc + 1
    cl = [[var(v, cc) for cc in range(K)] for v in range(len(idx))] + [[-var(i, cc), -var(j, cc)] for i, j in Ec for cc in range(K)]
    S = Solver(name='kissat404', bootstrap_with=cl); t2 = time.time(); r = S.solve(); S.delete()
    print(f"  {K}-core ({len(idx)} points, {len(Ec)} edges) {K}-colourable: {r} ({time.time()-t2:.0f}s)", flush=True)
    json.dump({"H": H, "K": K, "quats": [[list(vals[q]) for q in QP[v]] for v in c.tolist()], "edges": Ec, "colourable": bool(r)},
              open(f"{out}_core{K}.json", "w"))
    if r: break
