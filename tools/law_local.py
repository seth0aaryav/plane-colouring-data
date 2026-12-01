"""
Local lemmas for the rotation law of Parts' gadget 4H4 (30 Nov 18:20).

Observed in ALL 117 separating colourings found so far (60 of them from an independent whole-space search, 9 of whose
31 blocked sets had never been seen): each of the 9 hexagons of circle points has exactly 2 blocked points (a circle
point is blocked when its 17 open neighbours use all 4 colours), and the blocked pair of hexagon k+2 is the blocked
pair of hexagon k rotated by arccos(5/6) + 120 s. If this is a theorem, then W_A - and every arc of 10 consecutive
circle points - forces the pair, which gives r5 < 1.

Whether the circle points of hexagons k and k+2 are blocked depends only on the colours of their 17-point neighbour
arcs. So the law can be tested LOCALLY: take the induced subgraph of open 4H4 on all points within d unit steps of
those arcs, and ask a SAT solver for a proper 4-colouring of it that BREAKS the law for (k, k+2).
  UNSAT -> the law holds for hexagons k, k+2 in every 4-colouring of the patch, hence in every 4-colouring of open 4H4
           (a colouring of the gadget restricts to one of the patch): a proved lemma (to be re-proved by a 2nd solver).
  SAT   -> the patch is too small, or the law is not local; grow d.
Soundness notes: edges are the exact spoke differences (all edge types of 4H4); a missing edge could only make the
patch EASIER to colour, so UNSAT stays valid. The centre's colour is fixed to 0 (blocked-ness does not depend on colour
names). With --sep the patch also contains (8/9,0) and colour(8/9,0) != colour(centre) (the law is only needed for
separating colourings).
Usage: python -I tools/law_local.py K [--dmax 6] [--seconds 600] [--sep] [--s 1,2]
"""
import itertools, math, sys, time
import os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.spatial import cKDTree
import pair_cegar as PC, monopair as M, orbit_law as OL
from pysat.solvers import Solver


def setup():
    O = PC.O; n = len(O); SP = list(PC.SPOKES); D2 = [M.DEN * M.DEN, 0, 0, 0]
    F = np.array([PC.flt(p) for p in O]); tree = cKDTree(F)
    nb = {}
    for c in SP:
        cx, cy = PC.flt(c)
        nb[c] = [i for i in tree.query_ball_point([cx, cy], 1 + 1e-6) if abs(math.hypot(F[i][0] - cx, F[i][1] - cy) - 1) < 1e-6
                 and M.sq_norm_num(tuple(a - b for a, b in zip(O[i], c))) == D2]
    adj = [[] for _ in range(n)]
    for i, p in enumerate(O):
        for u in SP:
            j = PC.OIDX.get(tuple(a + b for a, b in zip(p, u)))
            if j is not None and j > i:
                adj[i].append(j); adj[j].append(i)
    return O, n, SP, nb, adj


def rho(SP, c, s):
    t = (OL.EA[c] + OL.ALPHA + 120 * s) % 360
    best = min(SP, key=lambda q: min(abs(OL.EA[q] - t), 360 - abs(OL.EA[q] - t)))
    assert min(abs(OL.EA[best] - t), 360 - abs(OL.EA[best] - t)) < 1e-6
    return best


def lemma(k, d, O, n, SP, nb, adj, svals=(1, 2), sep=False, seconds=600, log=print):
    Hk = sorted((c for c in SP if OL.kof[c] == k), key=lambda c: OL.EA[c])
    Hk2 = sorted((c for c in SP if OL.kof[c] == k + 2), key=lambda c: OL.EA[c])
    circ = Hk + Hk2
    seed = {i for c in circ for i in nb[c]}
    if sep:
        seed.add(PC.Z1)
    dist = {i: 0 for i in seed}; frontier = list(seed)
    for step in range(d):
        nxt = []
        for i in frontier:
            for j in adj[i]:
                if j not in dist:
                    dist[j] = step + 1; nxt.append(j)
        frontier = nxt
    P = sorted(dist); idx = {i: t for t, i in enumerate(P)}
    x = lambda i, col: 4 * idx[i] + col + 1
    top = 4 * len(P)
    cls = [[x(i, col) for col in range(4)] for i in P]
    ne = 0
    for i in P:
        for j in adj[i]:
            if j in idx and j > i:
                ne += 1; cls += [[-x(i, col), -x(j, col)] for col in range(4)]
    cls.append([x(PC.Z0, 0)])                                           # centre colour 0 (colour names do not matter)
    if sep:
        cls.append([-x(PC.Z1, 0)])
    b = {}
    for c in circ:                                                      # b_c <-> the 17 neighbours use all 4 colours
        ys = []
        for col in range(4):
            top += 1; y = top; ys.append(y)
            cls.append([-y] + [x(i, col) for i in nb[c]]); cls += [[y, -x(i, col)] for i in nb[c]]
        top += 1; b[c] = top
        cls += [[-b[c], y] for y in ys]; cls.append([b[c]] + [-y for y in ys])
    allowed = set()
    for A in itertools.combinations(Hk, 2):
        for s in svals:
            img = {rho(SP, c, s) for c in A}
            allowed.add(frozenset(A) | frozenset(img))
    for v in allowed:                                                   # the law is violated: the b-vector is no allowed one
        cls.append([(-b[c] if c in v else b[c]) for c in circ])
    t0 = time.time(); r = None
    with Solver(name="cadical195", bootstrap_with=cls) as S:
        while r is None and time.time() - t0 < seconds:
            S.conf_budget(100000); r = S.solve_limited()
        model = S.get_model() if r else None
    res = "UNSAT (lemma holds)" if r is False else ("SAT (law broken in the patch)" if r else "unknown (time)")
    extra = ""
    if r:
        tr = set(l for l in model if l > 0)
        bk = [c for c in Hk if b[c] in tr]; bk2 = [c for c in Hk2 if b[c] in tr]
        extra = f"; blocked: hexagon {k}: {[round(OL.EA[c], 1) for c in bk]}, hexagon {k + 2}: {[round(OL.EA[c], 1) for c in bk2]}"
    log(f"k={k} d={d}{' sep' if sep else ''}: patch {len(P)} points, {ne} edges -> {res} in {time.time() - t0:.1f}s{extra}")
    return r


def main():
    k = int(sys.argv[1]); dmax = int(sys.argv[sys.argv.index("--dmax") + 1]) if "--dmax" in sys.argv else 6
    sec = float(sys.argv[sys.argv.index("--seconds") + 1]) if "--seconds" in sys.argv else 600
    svals = tuple(int(t) for t in sys.argv[sys.argv.index("--s") + 1].split(",")) if "--s" in sys.argv else (1, 2)
    sep = "--sep" in sys.argv
    t = time.time(); O, n, SP, nb, adj = setup()
    print(f"[{time.strftime('%H:%M:%S')}] open 4H4: {n} points, {sum(map(len, adj)) // 2} edges, neighbour arcs {min(map(len, nb.values()))}-"
          f"{max(map(len, nb.values()))} ({time.time() - t:.0f}s); law s in {svals}", flush=True)
    for d in range(0, dmax + 1):
        r = lemma(k, d, O, n, SP, nb, adj, svals, sep, sec, log=lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True))
        if r is False:
            break


if __name__ == "__main__":
    main()
