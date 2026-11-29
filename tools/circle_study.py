"""
Which of the 54 unit-circle points of 4H4 carry Parts' forcing?  Find a LARGE set S of circle points such that
4H4 with every point strictly inside the unit circle plus S still does NOT force (0,0) and (8/9,0).

1. Start from separating 4-colourings of the open-disk gadget (already verified on its complete graph).
   The circle points are the 54 spokes of H4; two of them are 1 apart iff they are 60 degrees apart, so they form
   9 disjoint hexagons. For a fixed interior colouring each circle point has a list of free colours, and the largest
   set of circle points that can be added is found EXACTLY, hexagon by hexagon (all 5^6 choices).
2. Then each remaining circle point is tried with CaDiCaL, warm-started from the current colouring (phases) and a
   conflict budget; a colouring is accepted only after an exact check on every clause.
3. The final colouring of (interior + S) is written out; tools/check_mono_colouring.py re-checks it on the complete
   unit-distance graph from scratch.
Usage: python -I tools/circle_study.py OPEN_POINTS.txt COLOURING [COLOURING ...] --closed runs/mono/m_1 --out PREFIX
"""
import argparse, itertools, math, os, re, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from pysat.solvers import Solver
import monopair as M

S3, S11 = math.sqrt(3), math.sqrt(11)


def pts(f):
    return [tuple(map(int, l.split())) for l in open(f) if l.strip() and not l.startswith("#")]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("open_points"); ap.add_argument("colourings", nargs="+")
    ap.add_argument("--closed", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--budget", type=int, default=300000)
    a = ap.parse_args(); t0 = time.time()
    O = pts(a.open_points); C = pts(a.closed + "_points.txt")
    oidx = {p: i for i, p in enumerate(O)}; cidx = {p: i for i, p in enumerate(C)}
    D2 = [M.DEN * M.DEN, 0, 0, 0]
    circ = [p for p in C if M.sq_norm_num(p) == D2]
    fl = lambda c: (c[0] + c[1] * S3 + c[2] * S11 + c[3] * S3 * S11) / M.DEN
    ang = {p: math.degrees(math.atan2(fl(p[4:]), fl(p[:4]))) % 360 for p in circ}
    unit = lambda d: M.sq_norm_num(d) == D2
    # neighbours of each circle point among the open points and among the circle points (exact)
    U = set()
    for l in open(a.closed + ".cnf"):
        t = l.split()
        if len(t) == 3 and t[0][0] == "-" and t[1][0] == "-":
            x, y = -int(t[0]) - 1, -int(t[1]) - 1
            if x % 4 == 0 and y % 4 == 0:
                d = tuple(p - q for p, q in zip(C[y // 4], C[x // 4])); U.add(d); U.add(tuple(-c for c in d))
    nb_open = {p: [oidx[q] for u in U for q in [tuple(x + y for x, y in zip(p, u))] if q in oidx] for p in circ}
    nb_circ = {p: [q for q in circ if q != p and unit(tuple(x - y for x, y in zip(p, q)))] for p in circ}
    hexes, seen = [], set()
    for p in circ:
        if p in seen: continue
        comp, stack = [], [p]
        while stack:
            v = stack.pop()
            if v in seen: continue
            seen.add(v); comp.append(v); stack += nb_circ[v]
        hexes.append(comp)
    print(f"{len(circ)} circle points in {len(hexes)} components (sizes {sorted(len(h) for h in hexes)}); "
          f"{len(O)} open points; {len(U)} unit types", flush=True)
    best = None
    for cf in a.colourings:
        col = [int(x) for x in open(cf).read().split()]
        z0, z1 = oidx[(0,) * 8], oidx[(2304, 0, 0, 0, 0, 0, 0, 0)]
        if col[z0] == col[z1]:
            print(f"{os.path.basename(cf)}: does not separate the pair, skipped"); continue
        free = {p: [c for c in range(4) if all(col[j] != c for j in nb_open[p])] for p in circ}
        chosen = {}
        for h in hexes:
            opts = [[None] + free[p] for p in h]
            bestc, bestn = None, -1
            for combo in itertools.product(*opts):
                n = sum(c is not None for c in combo)
                if n <= bestn: continue
                ok = all(not (combo[i] is not None and combo[j] is not None and combo[i] == combo[j])
                         for i in range(len(h)) for j in range(i + 1, len(h)) if h[j] in nb_circ[h[i]])
                if ok: bestc, bestn = combo, n
            for p, c in zip(h, bestc):
                if c is not None: chosen[p] = c
        print(f"{os.path.basename(cf)}: {sum(1 for p in circ if not free[p])} circle points blocked; exact best addition: "
              f"{len(chosen)} of {len(circ)} circle points", flush=True)
        if best is None or len(chosen) > len(best[1]):
            best = (cf, chosen, col)
    cf, chosen, col = best
    # SAT extension, warm-started, one circle point at a time
    body = [list(map(int, l.split()))[:-1] for l in open(a.closed + ".cnf") if l.strip() and l[0] not in "pc"]
    S = set(chosen)
    cur = {}                                        # current colouring on the closed formula's vertices
    for p, i in cidx.items():
        if p in oidx: cur[i] = col[oidx[p]]
        elif p in chosen: cur[i] = chosen[p]
    order = sorted((p for p in circ if p not in S), key=lambda p: ang[p])
    for p in order:
        drop = {cidx[q] for q in circ if q not in S and q != p}
        F = [c for c in body if not (all(l > 0 for l in c) and all((l - 1) // 4 in drop for l in c))]
        with Solver(name="cadical195", bootstrap_with=F) as sv:
            sv.set_phases([(4 * i + c + 1) if cur.get(i) == c else -(4 * i + c + 1) for i in range(len(C)) for c in range(4)])
            sv.conf_budget(a.budget); r = sv.solve_limited()
            if r:
                true = set(l for l in sv.get_model() if l > 0)
                if all(any((l > 0 and l in true) or (l < 0 and -l not in true) for l in c) for c in F):
                    S.add(p)
                    cur = {i: next(c for c in range(4) if 4 * i + c + 1 in true) for i in range(len(C)) if i not in drop}
        print(f"  circle point at {ang[p]:6.1f} deg: {'added' if p in S else ('budget' if r is None else 'UNSAT?')}; |S| = {len(S)} "
              f"({time.time() - t0:.0f}s)", flush=True)
    # final: one warm-started solve on the WHOLE point set (open points + S) with every exact edge
    outP = O + sorted(S); pidx = {p: i for i, p in enumerate(outP)}
    E = set()
    for i, p in enumerate(outP):
        for u in U:
            j = pidx.get(tuple(x + y for x, y in zip(p, u)))
            if j is not None and j > i: E.add((i, j))
    n = len(outP)
    F = [[4 * v + c + 1 for c in range(4)] for v in range(n)] + [[-(4 * i + c + 1), -(4 * j + c + 1)] for i, j in E for c in range(4)]
    F += [[4 * pidx[(0,) * 8] + 1], [4 * pidx[(2304, 0, 0, 0, 0, 0, 0, 0)] + 2]]
    ph = []
    for v, p in enumerate(outP):
        c0 = cur.get(cidx[p]) if p in cidx else None
        if c0 is None: c0 = col[oidx[p]] if p in oidx else 0
        ph += [(4 * v + c + 1) if c == c0 else -(4 * v + c + 1) for c in range(4)]
    with Solver(name="cadical195", bootstrap_with=F) as sv:
        sv.set_phases(ph); sv.conf_budget(20 * a.budget); r = sv.solve_limited()
        assert r, f"final solve did not find a colouring (answer {r})"
        true = set(l for l in sv.get_model() if l > 0)
    assert all(any((l > 0 and l in true) or (l < 0 and -l not in true) for l in c) for c in F)
    colO = [next(c for c in range(4) if 4 * v + c + 1 in true) for v in range(n)]
    print(f"final colouring of all {n} points found and checked on {len(F)} clauses ({len(E)} edges)", flush=True)
    with open(a.out + "_points.txt", "w") as f:
        f.write(f"# 4H4: every point strictly inside the unit circle plus {len(S)} of its 54 circle points. {len(outP)} points.\n")
        f.write("# each line: x1 x3 x11 x33 y1 y3 y11 y33 ; x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592, same for y\n")
        f.write("".join(" ".join(map(str, p)) + "\n" for p in outP))
    open(a.out + "_colouring.txt", "w").write("".join(f"{c}\n" for c in colO))
    missing = sorted(round(ang[p], 1) for p in circ if p not in S)
    print(f"RESULT (candidate, to be checked on the complete graph): {len(S)} of 54 circle points added without forcing; "
          f"not added: {len(missing)} at angles {missing}")


if __name__ == "__main__":
    main()
