"""
FAST VARIANT (hept_cegar_fast.py): each round first tries to REPAIR the previous round's colouring with the
compiled TabuCol local search (tools/tabucol; old points start with their old colours, new points uncoloured,
the fixed triangle stays fixed). Only if repair fails within --tabu-iters moves is Kissat called. A colouring from
repair is re-checked edge by edge here; "not 4-colourable" can still only come from Kissat, so no false claim is
possible. Otherwise identical to hept_cegar.py.

Counterexample-guided growth in the heptagon field Q(e^{i pi/21}) inside the disk |x| < R (7-fold symmetric).

Same duel as tools/cegar_disk.py, in the exact arithmetic of tools/cyclo.py and with the 126 unit directions D
of Heule and Przybocki's construction: Kissat 4-colours the current graph; the candidates p + d inside the disk
whose neighbours use all four colours are ranked (blocked first, then Kempe locks, then triangles among their
neighbours, then nearness to the centre) and added as whole 7-point rotation orbits; repeat until Kissat proves
no 4-colouring exists. Points with <= 3 neighbours are then peeled and the result is written to points.txt.

Edges are found by lookup along D: genuine unit distances (each direction is checked exactly), possibly not all
of them, which can only make the graph easier to colour, so "not 4-colourable" stays valid. Every claim is
re-proved from the point file alone by tools/hept_certify.py.

Usage: python -I tools/hept_cegar.py OUTDIR --radius 99/100 [--seed-file F] [--batch 20] [--hours 100] [--no-kempe]
"""
import argparse, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
from pysat.solvers import Solver
import cyclo as C
from cegar_disk import kempe_locks

K = 4


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir"); ap.add_argument("--radius", required=True)
    ap.add_argument("--seed-file", default=None); ap.add_argument("--batch", type=int, default=20, help="orbits added per round")
    ap.add_argument("--hours", type=float, default=100); ap.add_argument("--no-kempe", action="store_true")
    ap.add_argument("--max-points", type=int, default=60000)
    ap.add_argument("--tabu-iters", type=int, default=2000000)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)
    R = Fraction(a.radius); Rf = float(R)
    U, D = C.directions(); Dn = np.array(D, dtype=np.int64); Df = C.to_float(Dn)
    M = C.rot_matrix(6)                                   # rotation by 2 pi / 7

    def orbit(q):
        out, v = [], np.array(q, dtype=np.int64)
        for _ in range(7):
            out.append(tuple(int(c) for c in v)); v = M @ v
        return list(dict.fromkeys(out))

    def inside(q, f):
        r = float(np.hypot(*f))
        return r < Rf - 1e-9 or (r < Rf + 1e-9 and C.inside_disk(q, R))

    seeds = [tuple(int(c) for c in row) for row in np.loadtxt(a.seed_file, dtype=np.int64, ndmin=2)] if a.seed_file else list(C.C14)
    sf = C.to_float(np.array(seeds))
    seeds = [q for q, f in zip(seeds, sf) if inside(q, f)]
    pts, index, adj, EL, CL = [], {}, [], [], []

    def add(q):
        i = len(pts); pts.append(q); index[q] = i; adj.append(set())
        CL.append([K * i + c + 1 for c in range(K)])
        for nb in map(tuple, (np.array(q, dtype=np.int64) + Dn).tolist()):
            j = index.get(nb)
            if j is not None and j != i:
                adj[i].add(j); adj[j].add(i); EL.append((j, i))
                for c in range(K):
                    CL.append([-(K * i + c + 1), -(K * j + c + 1)])

    for q in seeds:
        if q not in index:
            add(q)
    best, tri = -1, None
    for i, j in EL:
        for k in adj[i] & adj[j]:
            s = len(adj[i]) + len(adj[j]) + len(adj[k])
            if s > best:
                best, tri = s, (i, j, k)
    fixed = [[K * v + c + 1] for c, v in enumerate(tri)] if tri else []
    log(f"radius {R} = {Rf:.5f}, centre (0, 0), heptagon field, {len(D)} directions: start {len(pts)} points, {len(EL)} edges; triangle {tri} fixed")
    it = 0; prev_col = None; ntabu = 0
    import subprocess
    TABU = os.path.join(HERE, "tabucol")

    def tabu_repair(n):
        inp, out = os.path.join(a.outdir, "tabu_in.txt"), os.path.join(a.outdir, "tabu_out.txt")
        with open(inp, "w") as f:
            f.write(f"{n} {len(EL)} {K} {len(tri) if tri else 0}\n")
            for c, v in enumerate(tri or ()):
                f.write(f"{v} {c}\n")
            f.write("".join(f"{i} {j}\n" for i, j in EL))
            start = list(prev_col) + [-1] * (n - len(prev_col))
            f.write(" ".join(map(str, start)) + "\n")
        subprocess.run([TABU, inp, out, str(a.tabu_iters), str(it)], check=False)
        lines = open(out).read().split()
        if not lines or lines[0] != "OK":
            return None
        col = np.array([int(x) for x in lines[2:2 + n]], dtype=np.int64)
        if len(col) != n or any(col[i] == col[j] for i, j in EL) or (tri and any(col[v] != c for c, v in enumerate(tri))):
            return None
        return col

    while True:
        it += 1; n = len(pts); ts = time.time(); col_fast = None; how = "kissat"
        if prev_col is not None:
            col_fast = tabu_repair(n)
        if col_fast is not None:
            sat, model, how = True, None, "tabu repair"; ntabu += 1
        else:
            ks = Solver(name="kissat404", bootstrap_with=CL + fixed); sat = ks.solve(); model = ks.get_model() if sat else None; ks.delete()
        st = time.time() - ts
        if not sat:
            break
        if n >= a.max_points or time.time() - t0 > a.hours * 3600:
            log(f"RESULT: radius {R}: {n} points -> unknown (stopped at the size/time limit)"); return
        if col_fast is not None:
            col = col_fast
        else:
            col = np.zeros(n, dtype=np.int64)
            for lit in model:
                if 0 < lit <= K * n:
                    v, c = divmod(lit - 1, K); col[v] = c
        prev_col = col.tolist()
        P = np.array(pts, dtype=np.int64); Pf = C.to_float(P)
        mask, nbrs = {}, {}
        for d, df in zip(Dn, Df):
            Q = P + d; Qf = Pf + df
            ok = np.hypot(Qf[:, 0], Qf[:, 1]) < Rf + 1e-9
            idx = np.nonzero(ok)[0]
            for src, q in zip(idx.tolist(), map(tuple, Q[ok].tolist())):
                if q in index:
                    continue
                mask[q] = mask.get(q, 0) | (1 << int(col[src]))
                nbrs.setdefault(q, []).append(src)
        allc = list(mask)
        af = C.to_float(np.array(allc)) if allc else np.zeros((0, 2))
        allc = [q for q, f in zip(allc, af) if inside(q, f)]
        if not allc:
            log(f"RESULT: radius {R}: {n} points -> 4-COLOURABLE (the point set is closed inside the disk)"); return
        cand = [q for q in allc if mask[q] == 15]
        if not cand:                          # nothing breaks this colouring: add the best-connected points anyway
            cand = sorted(allc, key=lambda q: -len(nbrs[q]))
        def ntri(q):
            ns = set(nbrs.get(q, ())); return sum(len(adj[v] & ns) for v in ns) // 2
        head = cand[: max(60 * a.batch, 3000)] if cand else []
        lk = kempe_locks(col, head, n, EL, nbrs) if (head and not a.no_kempe) else {}
        hf = {q: float(np.hypot(*f)) for q, f in zip(head, C.to_float(np.array(head)))} if head else {}
        head.sort(key=lambda q: (-lk.get(q, 0), -ntri(q), -len(nbrs[q]), hf[q]))
        new, taken = [], set()
        for q in head:
            if len(new) >= 7 * a.batch:
                break
            if q in taken:
                continue
            orb = [w for w in orbit(q) if w not in index]
            of = C.to_float(np.array(orb))
            orb = [w for w, f in zip(orb, of) if inside(w, f)]
            taken.update(orb); new += orb
        if not new:
            log(f"RESULT: radius {R}: {n} points -> unknown (no point could be added)"); return
        for q in new:
            if q not in index:
                add(q)
        np.savetxt(os.path.join(a.outdir, "checkpoint_points.txt"), np.array(pts, dtype=np.int64), fmt="%d")
        hist = [0] * 7
        for q in head:
            hist[lk.get(q, 0)] += 1
        log(f"iteration {it}: {n} points, {how} {st:.1f}s; {sum(1 for q in allc if mask[q] == 15)} uncolourable candidates; added {len(new)}"
            + (f"; Kempe locks (0..6): {' '.join(map(str, hist))}" if lk else ""))
    n = len(pts)
    log(f"solver: NOT 4-colourable with {n} points after {it} iterations (last solve {st:.0f}s)")
    np.savetxt(os.path.join(a.outdir, "unpeeled_points.txt"), np.array(pts, dtype=np.int64), fmt="%d")
    alive = set(range(n)); d = [len(s) for s in adj]
    stack = [v for v in alive if d[v] <= 3]
    while stack:
        v = stack.pop()
        if v not in alive:
            continue
        alive.discard(v)
        for w in adj[v]:
            if w in alive:
                d[w] -= 1
                if d[w] == 3:
                    stack.append(w)
    keep = sorted(alive)
    np.savetxt(os.path.join(a.outdir, "points.txt"), np.array([pts[v] for v in keep], dtype=np.int64), fmt="%d")
    log(f"RESULT: radius {R}: {len(keep)} points -> NOT 4-colourable (5-chromatic!) - certify with tools/hept_certify.py")


if __name__ == "__main__":
    main()
