"""
Counterexample-guided growth of a 5-chromatic unit-distance graph inside a disk.

A duel between a SAT solver and the graph:
  1. the solver 4-colours the current graph (incrementally - it keeps what it learned);
  2. among the points one unit step away (p + u for a point p and one of the 118 unit vectors u of
     Shukla's graphs) that lie inside the disk, find those whose neighbours already use all four
     colours: such a point cannot be coloured, so adding it breaks the solver's colouring;
  3. add the most constrained of them (most neighbours) and go back to 1.
It stops when the solver proves no 4-colouring exists. Vertices with <= 3 neighbours are then
peeled, and the result is written in the same format as tools/densify.py, so tools/certify.py can re-prove it exactly (all unit distances, exact disk, two solvers, a checked 5-colouring).

Edges are found by lookup along the 118 unit vectors: genuine unit distances, possibly not all of
them, which can only make the graph easier to colour - so "not 4-colourable" stays valid.

Usage:
  python -I tools/cegar_disk.py OUTDIR --radius 0.99 [--centre CX CY] [--seed-graph g8168|g5713|both]
                                [--batch 300] [--max-points 150000] [--hours 12]
"""

import argparse
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import udg
from pysat.solvers import Solver

ANC = os.path.join(ROOT, "data", "shukla_2611.06269", "anc")
K = 4


def _fmul(p, q):
    r = [0] * udg.NB
    for m in range(udg.NB):
        if p[m]:
            for n in range(udg.NB):
                if q[n]:
                    r[m ^ n] += p[m] * q[n] * udg.COEF[m][n]
    return r


_Z12 = tuple([0, 48, 0, 0, 0, 0, 0, 0, 48, 0, 0, 0, 0, 0, 0, 0])   # cos 30 + i sin 30, times 96


def _rot(z, a):
    re = [x - y for x, y in zip(_fmul(z[:8], a[:8]), _fmul(z[8:], a[8:]))]
    im = [x + y for x, y in zip(_fmul(z[:8], a[8:]), _fmul(a[:8], z[8:]))]
    v = re + im
    if any(c % udg.DEN for c in v):
        return None
    return tuple(c // udg.DEN for c in v)


def orbit(q):
    """Images of q under the 12 rotations by multiples of 30 degrees about 0 and the reflection in the x-axis,
    keeping only images that are representable with denominator 96."""
    out, v = {q}, q
    for _ in range(11):
        v = _rot(_Z12, v) if v is not None else None
        if v is None:
            break
        out.add(v)
    out |= {tuple(list(w[:8]) + [-c for c in w[8:]]) for w in list(out)}
    return out


def kempe_locks(col, cand, n, EL, nbrs):
    """Kempe-chain robustness of each candidate point q (not yet in the graph) against the colouring col.

    For colours a, b, an a/b Kempe chain is a connected component of the subgraph on the points coloured a or b;
    swapping a and b on any set of chains keeps the colouring proper. Colour a can be freed at q by such swaps
    exactly when no chain contains both an a-neighbour and a b-neighbour of q (swap every chain holding an
    a-neighbour). So q is LOCKED for the pair (a, b) when some chain holds both. Returns, for each q, the number of
    the six pairs for which q is locked: 6 means no chain swaps for one pair of colours repair the colouring at q."""
    from itertools import combinations
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    E = np.asarray(EL, dtype=np.int64).reshape(-1, 2)
    labs = []
    for ca, cb in combinations(range(K), 2):
        inn = (col == ca) | (col == cb)
        sel = inn[E[:, 0]] & inn[E[:, 1]]
        g = coo_matrix((np.ones(int(sel.sum()), dtype=np.int8), (E[sel, 0], E[sel, 1])), shape=(n, n))
        labs.append((ca, cb, connected_components(g, directed=False)[1]))
    out = {}
    for q in cand:
        ns = np.fromiter(nbrs.get(q, ()), dtype=np.int64)
        cn = col[ns]
        s = 0
        for ca, cb, lab in labs:
            A = lab[ns[cn == ca]]
            B = lab[ns[cn == cb]]
            if A.size and B.size and np.intersect1d(A, B).size:
                s += 1
        out[q] = s
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--radius", type=float, required=True)
    ap.add_argument("--centre", type=float, nargs=2, default=[0.4376726, -0.3379010])
    ap.add_argument("--seed-graph", default="g8168", choices=["g8168", "g5713", "both", "none"])
    ap.add_argument("--batch", type=int, default=300)
    ap.add_argument("--score", default="degree", choices=["degree", "triangles"], help="how to rank blocking points: by number of neighbours, or by triangles among their neighbours (rigid structure), nearer the centre first")
    ap.add_argument("--kissat", action="store_true", help="solve every round with a fresh Kissat instead of incremental CaDiCaL (much faster on graphs inside radius 1; disables --prune)")
    ap.add_argument("--multi", type=int, default=1, help="colourings sampled per round; points blocking most of them are added first. CaDiCaL: random solver phases. "
                    "Kissat: extra fresh solves with --pins random points pinned to random colours (an unsatisfiable pinned solve is just skipped)")
    ap.add_argument("--pins", type=int, default=3, help="points pinned to random colours in each extra Kissat colouring (--multi with --kissat)")
    ap.add_argument("--kempe", action="store_true", help="rank blocking points by Kempe locks: the number of colour pairs (a, b) for which no a/b Kempe-chain swap "
                    "frees a colour at the point. 6 means no single chain swap repairs the colouring there. Costs no solver calls")
    ap.add_argument("--warm", action="store_true", help="hand a greedy colouring to the solver as a hint (tested: not faster, so off by default)")
    ap.add_argument("--prune", action="store_true", help="after success keep only the vertices in the solver's unsatisfiable core")
    ap.add_argument("--orbits", action="store_true", help="12-fold rotation + reflection symmetry about the centre (use --centre 0 0 and a symmetric --units file): every point is added with all its images; --batch then counts orbits")
    ap.add_argument("--seed-file", default=None, help="extra seed points (16 integers per line), e.g. a proved graph at a larger radius")
    ap.add_argument("--max-points", type=int, default=150000)
    ap.add_argument("--hours", type=float, default=12)
    ap.add_argument("--solver", default="cadical195")
    ap.add_argument("--units", default=None, help="file of unit vectors (16 integers per line) to use instead of those of Shukla's graphs")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)
    cx, cy, R = a.centre[0], a.centre[1], a.radius

    U = set()
    for f in ("g8168.txt", "g5713.txt"):
        A = udg.load_points(os.path.join(ANC, f))
        for i, j in udg.unit_edges(A):
            U.add(tuple((A[j] - A[i]).tolist())); U.add(tuple((A[i] - A[j]).tolist()))
    U = np.array(sorted(U), dtype=np.int64)
    if a.units:
        U = np.loadtxt(a.units, dtype=np.int64, ndmin=2)
    Uf = udg.to_float(U)
    r2 = (R - 1e-7) ** 2

    names = {"both": ["g8168", "g5713"], "none": []}.get(a.seed_graph, [a.seed_graph])
    files = [os.path.join(ANC, nm + ".txt") for nm in names] + ([a.seed_file] if a.seed_file else [])
    if a.seed_file:
        names = names + [os.path.basename(a.seed_file)]
    seeds = set()
    for path in files:
        S = udg.load_points(path)
        Sf = udg.to_float(S)
        ok = (Sf[:, 0] - cx) ** 2 + (Sf[:, 1] - cy) ** 2 < r2
        seeds |= {tuple(r) for r in S[ok].tolist()}
    if a.orbits:
        seeds = set().union(*(orbit(q) for q in seeds))
    log(f"radius {R}, centre ({cx}, {cy}): {len(seeds)} seed points from {'+'.join(names)}, {len(U)} unit vectors")

    pts, index, adj = [], {}, []
    if a.kissat:
        a.prune = False
    solver = Solver(name=a.solver)
    CL = []                                  # every clause, so a fresh Kissat can be given the whole formula
    EL = []                                  # every edge (i, j), for the Kempe-chain analysis

    def addc(cl):
        CL.append(cl)
        if not a.kissat:
            solver.add_clause(cl)
    SEL = K * a.max_points + 1          # selector variable SEL + i switches vertex i's "has a colour" clause on;
                                        # the graph never exceeds max_points (enforced below), so these never clash with colour variables
    import random as _random
    rng = _random.Random(12345)

    def add(q):
        i = len(pts)
        pts.append(q); index[q] = i; adj.append(set())
        addc(([-(SEL + i)] if a.prune else []) + [K * i + c + 1 for c in range(K)])
        for nb in map(tuple, (np.array(q, dtype=np.int64) + U).tolist()):
            j = index.get(nb)
            if j is not None and j != i:
                adj[i].add(j); adj[j].add(i); EL.append((j, i))
                for c in range(K):
                    addc([-(K * i + c + 1), -(K * j + c + 1)])

    for q in sorted(seeds)[: a.max_points]:
        add(q)
    tri = udg.best_triangle(adj)
    if tri:
        for c, v in enumerate(tri):
            addc([K * v + c + 1])
    log(f"start: {len(pts)} points, {sum(map(len, adj)) // 2} edges; triangle {tri} fixed")
    if a.warm:
        # warm start: a quick greedy 4-colouring (largest degree first, fixed triangle first) is handed to the
        # solver as preferred phases; it only changes where the search starts, never the answer
        order = list(tri or ()) + sorted((v for v in range(len(pts)) if v not in set(tri or ())), key=lambda v: -len(adj[v]))
        gcol = {}
        for c, v in enumerate(tri or ()):
            gcol[v] = c
        for v in order:
            if v in gcol:
                continue
            used = {gcol[w] for w in adj[v] if w in gcol}
            free = [c for c in range(K) if c not in used]
            gcol[v] = free[0] if free else min(range(K), key=lambda c: sum(1 for w in adj[v] if gcol.get(w) == c))
        fixed = set(tri or ())
        for _ in range(60):                       # repair passes: move each clashing point to its least-clashing colour
            changed = 0
            for v in order:
                if v in fixed:
                    continue
                cnt = [0] * K
                for w in adj[v]:
                    cnt[gcol[w]] += 1
                best = min(range(K), key=lambda c: (cnt[c], c != gcol[v]))
                if cnt[best] < cnt[gcol[v]]:
                    gcol[v] = best; changed += 1
            if not changed:
                break
        solver.set_phases([K * v + c + 1 if gcol[v] == c else -(K * v + c + 1) for v in range(len(pts)) for c in range(K)])
        bad = sum(1 for v in range(len(pts)) for w in adj[v] if w > v and gcol[v] == gcol[w])
        log(f"warm start: greedy colouring with {bad} conflicting edges given to the solver as a hint")

    it = 0
    while True:
        it += 1
        ts = time.time()
        n = len(pts)
        assum = [SEL + i for i in range(n)] if a.prune else []
        if a.kissat:
            ks = Solver(name="kissat404", bootstrap_with=CL)
            sat = ks.solve()                 # this solve alone decides whether the graph is 4-colourable
            models = [ks.get_model()] if sat else []
            ks.delete()
            tset = set(tri or ())
            free_v = [v for v in range(n) if v not in tset]
            for _ in range(a.multi - 1 if sat else 0):
                # a different colouring: a few random points pinned to random colours. If the pins cannot be
                # met, this colouring is just skipped - it says nothing about the graph itself
                pins = [[K * v + rng.randrange(K) + 1] for v in rng.sample(free_v, min(a.pins, len(free_v)))]
                ks = Solver(name="kissat404", bootstrap_with=CL + pins)
                if ks.solve():
                    models.append(ks.get_model())
                ks.delete()
        else:
            sat = solver.solve(assumptions=assum)
            models = [solver.get_model()] if sat else []
        for _ in range(a.multi - 1 if sat and not a.kissat else 0):
            solver.set_phases([(v if rng.random() < 0.5 else -v) for v in range(1, K * n + 1)])
            if not solver.solve(assumptions=assum):
                sat = False
                break
            models.append(solver.get_model())
        st = time.time() - ts
        if not sat:
            break
        if n >= a.max_points or time.time() - t0 > a.hours * 3600:
            log(f"RESULT: radius {R}: {n} points -> unknown (stopped at the size/time limit) ({time.time() - t0:.0f}s)")
            return
        cols = []
        for model in models:
            col = np.zeros(n, dtype=np.int64)
            for lit in model:
                if 0 < lit <= K * n:
                    v, c = divmod(lit - 1, K)
                    col[v] = c
            cols.append(col)
        P = np.array(pts, dtype=np.int64)
        Pf = udg.to_float(P)
        masks, deg = {}, {}
        nbrs = {}
        for u, uf in zip(U, Uf):
            Q = P + u
            ok = (Pf[:, 0] + uf[0] - cx) ** 2 + (Pf[:, 1] + uf[1] - cy) ** 2 < r2
            rows = [cl[ok].tolist() for cl in cols]
            for k, q in enumerate(map(tuple, Q[ok].tolist())):
                if q in index:
                    continue
                m = masks.get(q)
                if m is None:
                    m = masks[q] = [0] * len(cols)
                for t in range(len(cols)):
                    m[t] |= 1 << rows[t][k]
                deg[q] = deg.get(q, 0) + 1
            if nbrs is not None:
                idx = np.nonzero(ok)[0]
                for k2, q in enumerate(map(tuple, Q[ok].tolist())):
                    if q not in index:
                        nbrs.setdefault(q, []).append(int(idx[k2]))
        nblk = {q: sum(1 for x in m if x == 15) for q, m in masks.items()}
        mask = {q: m[0] for q, m in masks.items()}
        if not mask:
            log(f"RESULT: radius {R}: {n} points -> 4-COLOURABLE (no point left to add) ({time.time() - t0:.0f}s)")
            return
        blocked = [q for q in mask if nblk[q] > 0]
        pool = blocked if blocked else list(mask)
        pool.sort(key=lambda q: (-nblk[q], -sum(bin(x).count("1") for x in masks[q]), -deg[q]))
        # drop dominated candidates: if an existing point v, not joined to q, is joined to every neighbour of q,
        # then q can always copy v's colour, so adding q can never make the graph harder to colour
        def dominated(q):
            ns = nbrs.get(q, ())
            if not ns:
                return True
            common = None
            for v in sorted(ns, key=lambda w: len(adj[w])):
                common = set(adj[v]) if common is None else common & adj[v]
                if not common:
                    return False
            return bool(common - set(ns))
        head_n = max(40 * a.batch, 4000)
        kept = [q for q in pool[:head_n] if not dominated(q)]
        dropped = head_n - len(kept) if len(pool) >= head_n else len(pool[:head_n]) - len(kept)
        pool = kept + pool[head_n:]
        lockinfo = ""
        if (a.score == "triangles" or a.kempe) and pool:
            # re-rank the strongest few thousand: by Kempe locks (--kempe), then by rigid structure - edges among
            # the candidate's neighbours (each one is a triangle through the candidate) - and closeness to the centre
            head = pool[: max(20 * a.batch, 2000)]
            def ntri(q):
                ns = set(nbrs.get(q, ()))
                return sum(len(adj[v] & ns) for v in ns) // 2
            def cdist(q):
                f = udg.to_float(np.array([q], dtype=np.int64))[0]
                return (f[0] - cx) ** 2 + (f[1] - cy) ** 2
            lk = kempe_locks(cols[0], head, n, EL, nbrs) if a.kempe else {}
            if a.kempe:
                hist = [0] * 7
                for q in head:
                    if nblk[q]:
                        hist[lk[q]] += 1
                lockinfo = "; Kempe locks of blocking candidates (0..6): " + " ".join(map(str, hist))
            if a.score == "triangles":
                head.sort(key=lambda q: (-nblk[q], -lk.get(q, 0), -ntri(q), cdist(q)))
            else:
                head.sort(key=lambda q: (-nblk[q], -lk.get(q, 0), -sum(bin(x).count("1") for x in masks[q]), -deg[q]))
            pool = head + pool[len(head):]
        if a.orbits:
            new, taken = [], set()
            for q in pool:
                if q in taken:
                    continue
                orb = [w for w in orbit(q) if w not in index]
                taken.update(orb); new += orb
                if len(taken) >= a.batch * 24 or sum(1 for _ in [0]) and len(new) >= a.batch * 24:
                    break
                if len(new) and len([1 for _ in new]) >= a.batch * 24:
                    break
            new = list(dict.fromkeys(new))
        else:
            new = pool[: a.batch]
        new = new[: max(0, a.max_points - n)]
        for q in new:
            add(q)
        # checkpoint: the current point set after every round, so a promising run can be resumed or branched
        udg.save_points(os.path.join(a.outdir, "checkpoint_points.txt"), np.array(pts, dtype=np.int64))
        if True:
            log(f"iteration {it}: {n} points, solve {st:.1f}s; {len(blocked)} uncolourable candidates; added {len(new)}; skipped {dropped} useless (dominated) candidates"
                + (f"; {len(models)} colourings" if a.multi > 1 else "") + lockinfo)

    n = len(pts)
    log(f"solver: NOT 4-colourable with {n} points after {it} iterations (last solve {st:.0f}s)")
    tri_set = set(tri or ())
    alive = set(range(n))
    if a.prune:
        core = {lit - SEL for lit in (solver.get_core() or []) if lit >= SEL}
        if core:
            alive = core | tri_set
            log(f"pruned to the solver's core: {len(alive)} of {n} points")
    d = [len(adj[v] & alive) for v in range(n)]
    stack = [v for v in alive if d[v] <= 3 and v not in tri_set]
    while stack:
        v = stack.pop()
        if v not in alive:
            continue
        alive.discard(v)
        for w in adj[v]:
            if w in alive:
                d[w] -= 1
                if d[w] == 3 and w not in tri_set:
                    stack.append(w)
    keep = sorted(alive)
    udg.save_points(os.path.join(a.outdir, "points.txt"), np.array([pts[v] for v in keep], dtype=np.int64))
    log(f"RESULT: radius {R}: {len(keep)} points -> NOT 4-colourable (5-chromatic!) ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
