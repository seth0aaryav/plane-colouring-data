"""
Forcing duel: grow a compact colour-forcing gadget inside a lens, by counterexample-guided search.

Goal: a 4-colourable unit-distance graph H with terminals a = (0,0) and b that is FORCED - same colour in every
4-colouring (mode same) or different colours in every 4-colouring (mode diff, a "virtual edge") - and that lies in
the lens L = D(c, R) n D(c', R), c = T e^{i theta/2}, c' = T e^{-i theta/2}, where theta is the spindle angle
(|b - e^{i theta} b| = 1). Two copies of a SAME-forcing gadget (the second rotated by theta about a) then lie in D(c,R)
and are not 4-colourable together; with R < 1 that would give r5 < 1.

Loop: the solver looks for a 4-colouring that SEPARATES the terminals (mode same: colour(a)=1, colour(b)=2; mode diff:
both colour 1). If there is one, add the candidate points p + u inside L that this colouring cannot colour (all four
colours among their neighbours), ranked by Kempe locks then triangles then degree; repeat. When no separating colouring
exists the pair is forced; the plain gadget is then checked for 4-colourability (if even that fails, the gadget itself
is 5-chromatic inside L). Points, every round's checkpoint and the final gadget are saved; edges are found by exact
lookup along exactly-checked unit vectors (a missed edge only makes the formula easier, so UNSAT stays valid).

Fields:
  4h4   coordinates (x1 x3 x11 x33 y1 y3 y11 y33)/2592 as in data/polymath_4h4; unit vectors = the 54 types of 4H4;
        terminals b = (8/9, 0) [d = 8/9] or (2/3, 0) [d = 2/3]
  hept  Q(e^{i pi/21}) (tools/cyclo.py, 12 integers /49); unit vectors = the 126 directions D of Heule-Przybocki;
        b = a heptagram vertex Q_0 (d = 0.6395, theta = 4 pi/7) or R_0 (d = 0.5129, theta = 6 pi/7)

Usage: python -I tools/force_duel.py OUTDIR --field 4h4|hept --terminal NAME --mode same|diff --T 1/16 --R 9999/10000
                                     [--seed FILE] [--batch 20] [--hours 100]
"""
import argparse, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
from pysat.solvers import Solver
from cegar_disk import kempe_locks

K = 4


def field_4h4(terminal):
    from monopair import sq_norm_num, DEN
    from nh4 import fl
    H = np.array([list(map(int, l.split())) for l in open(os.path.join(ROOT, "data", "polymath_4h4", "H4.txt")) if l.strip() and not l.startswith("#")], dtype=np.int64)
    U = set()
    # unit directions of 4H4: exact unit differences among the points of H4 (spokes and rotated hexagon edges)
    for h1 in H.tolist():
        for h2 in H.tolist():
            dd = [a - b for a, b in zip(h1, h2)]
            if sq_norm_num(dd) == [DEN * DEN, 0, 0, 0]:
                U.add(tuple(dd))
    U = sorted(U)
    b = {"8/9": (2304, 0, 0, 0, 0, 0, 0, 0), "2/3": (1728, 0, 0, 0, 0, 0, 0, 0)}[terminal]
    d = {"8/9": 8 / 9, "2/3": 2 / 3}[terminal]
    unit = lambda v: sq_norm_num(list(v)) == [DEN * DEN, 0, 0, 0]
    return dict(U=np.array(U, dtype=np.int64), fl=fl, a=(0,) * 8, b=b, d=d, theta=2 * math.asin(1 / (2 * d)), unit=unit,
                seed=[tuple(r) for r in H.tolist()] + [b])


def field_hept(terminal):
    import cyclo as C
    U, D = C.directions()
    b = {"Q0": C.Q_H[0], "R0": C.R_H[0]}[terminal]
    theta = {"Q0": 4 * math.pi / 7, "R0": 6 * math.pi / 7}[terminal]
    F = C.to_float(np.array([b])); d = float(np.hypot(*F[0]))
    return dict(U=np.array(D, dtype=np.int64), fl=C.to_float, a=(0,) * 12, b=tuple(b), d=d, theta=theta, unit=C.is_unit,
                seed=[(0,) * 12] + [tuple(q) for q in C.C14])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir"); ap.add_argument("--field", required=True, choices=["4h4", "hept"])
    ap.add_argument("--terminal", required=True); ap.add_argument("--mode", default="same", choices=["same", "diff"])
    ap.add_argument("--T", default="1/16"); ap.add_argument("--R", default="9999/10000")
    ap.add_argument("--seed", default=None); ap.add_argument("--batch", type=int, default=20)
    ap.add_argument("--hours", type=float, default=100); ap.add_argument("--max-points", type=int, default=200000)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)
    Fd = field_4h4(a.terminal) if a.field == "4h4" else field_hept(a.terminal)
    U, fl = Fd["U"], Fd["fl"]; Uf = fl(U)
    assert all(Fd["unit"](tuple(u)) for u in U.tolist()), "a direction is not an exact unit vector"
    T, R = float(Fraction(a.T)), float(Fraction(a.R)); th = Fd["theta"]
    c1 = np.array([T * math.cos(th / 2), T * math.sin(th / 2)]); c2 = np.array([T * math.cos(th / 2), -T * math.sin(th / 2)])
    bf = fl(np.array([Fd["b"]]))[0]
    # orient the lens towards b: rotate the frame so that b lies on the positive x-axis
    ang = math.atan2(bf[1], bf[0]); rotm = np.array([[math.cos(-ang), -math.sin(-ang)], [math.sin(-ang), math.cos(-ang)]])
    def in_lens(F):
        G = F @ rotm.T
        return (np.hypot(*(G - c1).T) < R - 1e-9) & (np.hypot(*(G - c2).T) < R - 1e-9)
    seed = [tuple(int(x) for x in r) for r in np.loadtxt(a.seed, dtype=np.int64, ndmin=2)] if a.seed else Fd["seed"]
    sf = fl(np.array(seed)); seed = [q for q, ok in zip(seed, in_lens(sf)) if ok]
    for need in (Fd["a"], Fd["b"]):
        if need not in seed:
            seed.append(need)
    pts, index, adj, EL, CL = [], {}, [], [], []

    def add(q):
        i = len(pts); pts.append(q); index[q] = i; adj.append(set())
        CL.append([K * i + c + 1 for c in range(K)])
        for nb in map(tuple, (np.array(q, dtype=np.int64) + U).tolist()):
            j = index.get(nb)
            if j is not None and j != i:
                adj[i].add(j); adj[j].add(i); EL.append((j, i))
                for c in range(K):
                    CL.append([-(K * i + c + 1), -(K * j + c + 1)])

    for q in seed:
        if q not in index:
            add(q)
    ia, ib = index[Fd["a"]], index[Fd["b"]]
    term = [[K * ia + 1], [K * ib + 2]] if a.mode == "same" else [[K * ia + 1], [K * ib + 1]]
    log(f"field {a.field}, terminals a = 0, b = {a.terminal} (d = {Fd['d']:.6f}, spindle angle {math.degrees(th):.4f} deg), mode {a.mode}; "
        f"lens T = {a.T}, R = {a.R}; {len(U)} unit directions; start {len(pts)} points, {len(EL)} edges")
    it = 0
    while True:
        it += 1; n = len(pts); ts = time.time()
        s = Solver(name="kissat404", bootstrap_with=CL + term); sat = s.solve(); model = s.get_model() if sat else None; s.delete()
        st = time.time() - ts
        if not sat:
            break
        if n >= a.max_points or time.time() - t0 > a.hours * 3600:
            log(f"RESULT: {n} points -> unknown (size/time limit)"); return
        col = np.zeros(n, dtype=np.int64)
        for lit in model:
            if 0 < lit <= K * n:
                v, c = divmod(lit - 1, K); col[v] = c
        P = np.array(pts, dtype=np.int64); Pf = fl(P)
        mask, nbrs = {}, {}
        for u, uf in zip(U, Uf):
            Q = P + u; ok = in_lens(Pf + uf); idx = np.nonzero(ok)[0]
            for src, q in zip(idx.tolist(), map(tuple, Q[ok].tolist())):
                if q in index:
                    continue
                mask[q] = mask.get(q, 0) | (1 << int(col[src])); nbrs.setdefault(q, []).append(src)
        if not mask:
            log(f"RESULT: {n} points -> NOT forced (no point left to add inside the lens)"); return
        cand = [q for q in mask if mask[q] == 15] or sorted(mask, key=lambda q: -len(nbrs[q]))
        head = cand[: max(60 * a.batch, 3000)]
        lk = kempe_locks(col, head, n, EL, nbrs)
        def ntri(q):
            ns = set(nbrs[q]); return sum(len(adj[v] & ns) for v in ns) // 2
        head.sort(key=lambda q: (-lk.get(q, 0), -ntri(q), -len(nbrs[q])))
        new = head[: a.batch]
        for q in new:
            add(q)
        np.savetxt(os.path.join(a.outdir, "checkpoint_points.txt"), np.array(pts, dtype=np.int64), fmt="%d")
        log(f"iteration {it}: {n} points, separating colouring found in {st:.1f}s; {sum(1 for q in mask if mask[q] == 15)} blocking candidates; added {len(new)}")
    n = len(pts)
    np.savetxt(os.path.join(a.outdir, "gadget_points.txt"), np.array(pts, dtype=np.int64), fmt="%d")
    log(f"FORCED ({a.mode}): no separating 4-colouring with {n} points after {it} rounds (last solve {st:.0f}s)")
    s = Solver(name="kissat404", bootstrap_with=CL); plain = s.solve(); s.delete()
    G = fl(np.array(pts)) @ rotm.T
    rad = float(max(np.hypot(*(G - c1).T).max(), np.hypot(*(G - c2).T).max()))
    log(f"plain gadget 4-colourable: {plain}; max distance to the lens centres {rad:.6f}")
    log(f"RESULT: {n} points -> {'FORCED-' + a.mode.upper() + ' GADGET' if plain else 'GADGET ITSELF NOT 4-COLOURABLE'} in lens T={a.T} R={a.R} "
        f"- verify independently (both solvers, drat_check, union check) before any claim")


if __name__ == "__main__":
    main()
