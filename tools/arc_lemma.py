"""
The ARC LEMMA for Parts' gadget 4H4 (30 Nov 18:40).

Observed in all separating colourings found (74/74 today): with the centre coloured 0 and the pair point p = (8/9,0)
coloured 1, colour 1 occurs on the 17-point arc of EVERY circle point (on 3 to 7 of its points), so no circle point
can ever be added with p's colour. Equivalently: in open 4H4 + {c}, the circle point c and p are FORCED DIFFERENT.

For one circle point c this tool builds the formula
    open 4H4 (exact spoke edges), centre = 0, p = 1, colour 3 banned at w (sound by the 2<->3 swap),
    and NO point of c's arc has colour 1
and asks CaDiCaL (50k-conflict slices, wall-clock limit). UNSAT = the arc lemma holds for c (re-prove with Kissat before
believing it). SAT = a separating colouring with p's colour missing from c's arc - the lemma is FALSE for c (the model
is saved; check it on the complete graph before claiming).
Usage: python -I tools/arc_lemma.py ANGLE_DEG [ANGLE_DEG ...] [--seconds 600] [--solver cadical195] [--core]
  --core  on UNSAT also report the vertex core (the points the refutation actually used)
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC, orbit_law as OL, law_local as LL, far_cores_fed2 as F2
from pysat.solvers import Solver


def formula(q, nb, adj, n, selectors=False):
    """with selectors=True every vertex clause carries its own selector literal 4n+1+i (for a vertex core)"""
    x = lambda i, col: 4 * i + col + 1
    cls = [[x(i, col) for col in range(4)] + ([-(4 * n + 1 + i)] if selectors else []) for i in range(n)]
    for i in range(n):
        for j in adj[i]:
            if j > i:
                cls += [[-x(i, col), -x(j, col)] for col in range(4)]
    w = F2.sym()["w"]
    cls += [[x(PC.Z0, 0)], [x(PC.Z1, 1)], [-x(w, 3)]]
    cls += [[-x(i, 1)] for i in nb[q]]                       # p's colour avoids the whole arc of q
    return cls


def main():
    skip = {i + 1 for i, a in enumerate(sys.argv) if a in ("--seconds", "--solver")}       # values of options are not angles
    angs = [float(a) for i, a in enumerate(sys.argv) if i >= 1 and i not in skip and not a.startswith("--")
            and a.replace(".", "").replace("-", "").isdigit()]
    sec = float(sys.argv[sys.argv.index("--seconds") + 1]) if "--seconds" in sys.argv else 600
    core = "--core" in sys.argv
    solver = sys.argv[sys.argv.index("--solver") + 1] if "--solver" in sys.argv else "cadical195"
    O, n, SP, nb, adj = LL.setup()
    for a in angs:
        q = min(SP, key=lambda c: min(abs(OL.EA[c] - a), 360 - abs(OL.EA[c] - a)))
        cls = formula(q, nb, adj, n, selectors=core); t0 = time.time(); r = None
        assum = [4 * n + 1 + i for i in range(n)] if core else []
        with Solver(name=solver, bootstrap_with=cls) as S:
            if solver.startswith("kissat"):             # Kissat: not incremental and ignores interrupts -> ONE call
                S.conf_budget(int(sec * 2000)); r = S.solve_limited(assumptions=assum)
            else:
                while r is None and time.time() - t0 < sec:
                    S.conf_budget(50000); r = S.solve_limited(assumptions=assum)
            if r is False and core:                       # the vertices whose colour clause the refutation used
                V = sorted(v - 4 * n - 1 for v in (S.get_core() or []))
                import math
                F = [PC.flt(O[i]) for i in V]; R = sorted(math.hypot(*f) for f in F)
                px, py = PC.flt(O[PC.Z1]); cx, cy = PC.flt(q)
                open(os.path.join(ROOT, f"runs/mono/arc_lemma/core_{OL.EA[q]:.1f}.txt"), "w").write(" ".join(map(str, V)) + "\n")
                print(f"  vertex core: {len(V)} of {n} vertices; radius quartiles {[round(R[k * (len(R) - 1) // 4], 2) for k in range(5)]}; "
                      f"within 0.5 of p: {sum(1 for f in F if math.hypot(f[0] - px, f[1] - py) < 0.5)}, "
                      f"within 0.5 of the circle point: {sum(1 for f in F if math.hypot(f[0] - cx, f[1] - cy) < 0.5)}", flush=True)
            if r:
                m = S.get_model(); tr = {v for v in m if v > 0}
                col = [next(k for k in range(4) if 4 * i + k + 1 in tr) for i in range(n)]
                out = os.path.join(ROOT, f"runs/mono/arc_lemma_SAT_{OL.EA[q]:.1f}.txt")
                open(out, "w").write(" ".join(map(str, col)) + "\n")
        verdict = ("UNSAT - arc lemma HOLDS for this circle point (CaDiCaL; re-prove with Kissat)" if r is False else
                   f"SAT - lemma FALSE here: model saved (check on the complete graph)" if r else "unknown (time limit)")
        print(f"[{time.strftime('%H:%M:%S')}] circle point {OL.EA[q]:.1f} deg (hexagon {OL.kof[q]:+d}): {verdict} after {time.time() - t0:.0f}s",
              flush=True)


if __name__ == "__main__":
    main()
