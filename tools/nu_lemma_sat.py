"""
Prove (or refute) ONE natural-colour lemma about the punctured gadget G' = open 4H4 minus its isolated centre.
Each lemma says that G' plus a tiny gadget is NOT 4-colourable (exact spoke edges, all 31585 open points):
  R  q        ring(q) uses at least 3 colours            [ring restricted to colours {0,1}; WLOG by colour symmetry]
  N  q        ring(q) does not use all 4 colours         [each colour occurs on ring(q)]
  P  q        nu(q) != colour(p), p = (8/9,0)            [colour(p) absent from ring(q)]
  D  a b      nu(a) != nu(b)                             [new vertex z ~ ring(a) u ring(b)]
  S  a b      nu(a) == nu(b)                             [z ~ ring(a), z' ~ ring(b), z ~ z']
  H  a b c    nu(a), nu(b), nu(c) not all equal          [z ~ ring(a) u ring(b) u ring(c)]
  F           baseline: the closed gadget with centre != colour(p) (Parts' theorem; no angles)
UNSAT = the lemma holds (one solver; re-prove with the second solver and a checked proof before citing it).
SAT = the lemma is FALSE: the colouring is saved and checked edge by edge.
Symmetry breaking (sound because every lemma is invariant under renaming colours): a fixed triangle of G' gets colours
0,1,2 (for P the triangle contains p, coloured 3, and its two partners 0,1; for R one ring point gets colour 0).
With --sub k only the open points of kH4 (sums of k vectors of H4) are kept: a lemma proved there holds in G' too,
because a graph containing a non-4-colourable subgraph is not 4-colourable.
Kissat (pysat kissat404) is not incremental and ignores interrupts: it gets ONE call with --conflicts (default 30M).
Usage: python -I tools/nu_lemma_sat.py TYPE ANGLE [ANGLE ...] [--seconds 1800] [--solver cadical195|kissat404]
       [--conflicts N] [--sub k]
"""
import os, sys, time, math
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC, orbit_law as OL, law_local as LL
from pysat.solvers import Solver


def nearest(SP, a):
    return min(SP, key=lambda c: min(abs(OL.EA[c] - a), 360 - abs(OL.EA[c] - a)))


def triangle(adj, start):
    for a in ([start] if adj[start] else []) + list(range(len(adj))):
        sa = set(adj[a])
        for b in adj[a]:
            for c in adj[b]:
                if c in sa and c != a:
                    return a, b, c
    raise RuntimeError("no triangle")


def sub_points(O, SP, k):
    """indices of open points lying in kH4 = all sums of k vectors from H4 (origin + the 54 spokes)"""
    H = [tuple(0 for _ in SP[0])] + list(SP)
    cur = {H[0]}
    for _ in range(k):
        cur = {tuple(a + b for a, b in zip(x, u)) for x in cur for u in H}
    return {i for i, p in enumerate(O) if p in cur}


def build(typ, qs, n, nb, adj, keep=None):
    x = lambda i, col: 4 * i + col + 1
    top = 4 * n
    ok = (lambda i: True) if keep is None else (lambda i: i in keep)
    cls = [[x(i, c) for c in range(4)] for i in range(n) if i != PC.Z0 and ok(i)]
    for i in range(n):
        for j in adj[i]:
            if j > i and ok(i) and ok(j):
                cls += [[-x(i, c), -x(j, c)] for c in range(4)]
    adj = [[j for j in adj[i] if ok(j)] if ok(i) else [] for i in range(n)]
    ring = {q: [i for i in nb[q] if i != PC.Z0 and ok(i)] for q in qs}
    if typ == "R":
        R = ring[qs[0]]; cls += [[-x(r, c)] for r in R for c in (2, 3)] + [[x(R[0], 0)]]
    elif typ == "N":
        R = ring[qs[0]]; cls += [[x(r, c) for r in R] for c in range(4)]
    elif typ in ("F", "W"):                                   # F: all 54 circle points; W: only the circle points qs
        SPl = sorted(nb if typ == "F" else qs, key=lambda q: OL.EA[q]); cid = {q: top + 1 + 4 * t for t, q in enumerate(SPl)}
        top += 4 * len(SPl)
        cz = lambda i, c: 4 * i + c + 1
        cls += [[cz(PC.Z0, c) for c in range(4)], [cz(PC.Z0, 0)], [cz(PC.Z1, 1)]]
        for q in SPl:
            cls.append([cid[q] + c for c in range(4)])
            for r in nb[q]:                                  # the centre and the ring
                cls += [[-(cid[q] + c), -cz(r, c)] for c in range(4)]
            for q2 in SPl:
                if q2 > q and abs(((OL.EA[q] - OL.EA[q2]) % 360) - 60) < 1e-6 or q2 > q and abs(((OL.EA[q2] - OL.EA[q]) % 360) - 60) < 1e-6:
                    cls += [[-(cid[q] + c), -(cid[q2] + c)] for c in range(4)]
        w = next(j for j in adj[PC.Z1]); cls.append([-cz(w, 3)])   # 2<->3 symmetry
    elif typ == "P":
        assert ok(PC.Z1), "p is not in this sub-gadget"
        a, b, c = triangle(adj, PC.Z1); assert a == PC.Z1
        cls += [[x(a, 3)], [x(b, 0)], [x(c, 1)]] + [[-x(r, 3)] for r in ring[qs[0]]]
    else:
        t = triangle(adj, PC.Z1); cls += [[x(t[0], 0)], [x(t[1], 1)], [x(t[2], 2)]]
        if typ in ("D", "H"):
            z = top + 1; top += 4
            Z = lambda c: z + c
            cls.append([Z(c) for c in range(4)])
            for q in qs:
                cls += [[-Z(c), -x(r, c)] for r in ring[q] for c in range(4)]
        elif typ == "S":
            z, z2 = top + 1, top + 5; top += 8
            cls += [[z + c for c in range(4)], [z2 + c for c in range(4)]]
            cls += [[-(z + c), -x(r, c)] for r in ring[qs[0]] for c in range(4)]
            cls += [[-(z2 + c), -x(r, c)] for r in ring[qs[1]] for c in range(4)]
            cls += [[-(z + c), -(z2 + c)] for c in range(4)]
    return cls


def main():
    typ = sys.argv[1]
    skip = {i + 1 for i, a in enumerate(sys.argv) if a in ("--seconds", "--solver", "--sub", "--conflicts")}
    angs = [float(a) for i, a in enumerate(sys.argv) if i >= 2 and i not in skip and not a.startswith("--")]
    sec = float(sys.argv[sys.argv.index("--seconds") + 1]) if "--seconds" in sys.argv else 1800
    solver = sys.argv[sys.argv.index("--solver") + 1] if "--solver" in sys.argv else "cadical195"
    conflicts = int(sys.argv[sys.argv.index("--conflicts") + 1]) if "--conflicts" in sys.argv else 30_000_000  # Kissat only
    need = {"R": 1, "N": 1, "P": 1, "D": 2, "S": 2, "H": 3, "F": 0}
    if typ not in need or len(angs) != need[typ]:
        sys.exit(f"bad lemma spec {sys.argv[1:]}: TYPE must be one of {sorted(need)} with that many angles")
    O, n, SP, nb, adj = LL.setup()
    qs = [nearest(SP, a) for a in angs] if typ != "F" else list(SP)
    assert len(set(qs)) == len(qs), "two angles map to the same circle point"
    name = typ + "(" + ", ".join(f"{OL.EA[q]:.1f}" for q in qs) + ")" if typ != "F" else "F(closed 4H4, centre != p: Parts' theorem)"
    keep = None
    if "--sub" in sys.argv:
        kk = int(sys.argv[sys.argv.index("--sub") + 1]); keep = sub_points(O, list(SP), kk)
        name += f" in {kk}H4 ({len(keep)} open points)"
        miss = sum(1 for q in qs for i in nb[q] if i != PC.Z0 and i not in keep)
        print(f"  sub-gadget {kk}H4: {len(keep)} of {n} open points; ring points outside it: {miss}", flush=True)
    cls = build(typ, qs, n, nb, adj, keep)
    lim = f"{conflicts} conflicts" if solver.startswith("kissat") else f"{sec:.0f}s"
    print(f"[{time.strftime('%H:%M:%S')}] lemma {name}: {len(cls)} clauses, solver {solver}, limit {lim}", flush=True)
    t0 = time.time(); r = None
    with Solver(name=solver, bootstrap_with=cls) as S:
        if solver.startswith("kissat"):                 # Kissat: not incremental and ignores interrupts -> ONE call
            S.conf_budget(conflicts); r = S.solve_limited()
        else:
            while r is None and time.time() - t0 < sec:
                S.conf_budget(100000); r = S.solve_limited()
        model = S.get_model() if r else None
    if r:
        tr = {l for l in model if l > 0}
        col = [next((c for c in range(4) if 4 * i + c + 1 in tr), -1) for i in range(n)]
        bad = sum(1 for i in range(n) for j in adj[i] if j > i and col[i] == col[j] and col[i] >= 0)
        tag = "" if keep is None else f"_in_{kk}H4"
        out = os.path.join(ROOT, f"runs/mono/nu_lemmas/{typ}_{'_'.join(f'{OL.EA[q]:.1f}' for q in qs)}{tag}_SAT.txt")
        open(out, "w").write(" ".join(map(str, col)) + "\n")
        print(f"  model saved; monochromatic edges in G': {bad}", flush=True)
    where = "" if keep is None else f" IN THE SUB-GADGET {kk}H4 ONLY"
    verdict = ("UNSAT - lemma HOLDS" + where + " (" + solver + "; needs a second solver and a checked proof)" if r is False else
               "SAT - lemma FALSE" + where + " (counterexample colouring saved)" if r else "unknown (time limit)")
    print(f"[{time.strftime('%H:%M:%S')}] RESULT {name}: {verdict} after {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
