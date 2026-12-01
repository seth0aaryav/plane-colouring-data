"""
W_A with a flip-coloured core (30 Nov 2026, night idea 118).

Formula A(rho) = the W_A formula (open 4H4 + the 27 circle points from 307.1 to 120.0 degrees, colour(centre) = 0,
colour(8/9, 0) = 1, written exactly as tools/cold_sets.py writes it) AND "the colouring restricted to the core
K(rho) = {points of open 4H4 at distance <= rho from the centre, centre excluded} is a flip colouring": some prime
(P or P'), some c in F_4*, some choice of flips of the components of the residue-c subgraph of open 4H4, and some
permutation of the four colours. The prime, c, the flips and the permutation are left to the solver.

  SAT for any rho  = an explicit separating colouring of open 4H4 + W_A (checked here on every edge of the formula and
                     then on the complete graph): W_A would NOT force the pair.
  UNSAT for rho    = every separating colouring (if any exists) deviates from every flip colouring somewhere inside
                     radius rho. rho = 1 is the pure flip family (tools/flip_model.py: no separating colouring).
Sweeping rho downwards shows where the difficulty of W_A lives (core rigidity versus the fringe near the circle).
(30 Nov 23:25: colours on the core are now EXACTLY one-hot; before, a core point could carry its forced colour and a flip
colour at once, so earlier SAT answers of this tool were not meaningful - UNSAT answers stay valid, the old formula was weaker.)
Usage: python -I tools/wa_flip_core.py OUTDIR RHO [RHO ...] [--minutes 20] [--solver cadical195]
"""
import argparse, itertools, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import pair_cegar as PC, f4_colouring as F4
from flip_model import components
from pysat.solvers import Solver

WA = [0.0, 7.1, 9.7, 16.8, 26.4, 33.6, 43.2, 50.3, 52.9, 60.0, 67.1, 69.7, 76.8, 86.4, 93.6, 103.2, 110.3, 112.9, 120.0,
      307.1, 309.7, 316.8, 326.4, 333.6, 343.2, 350.3, 352.9]


def say(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def wa_formula(angs):
    """exactly tools/cold_sets.py's formula for an angle list (default W_A)"""
    S = sorted(c for c in PC.SPOKES if any(abs(((PC.ANG[c] - a + 180) % 360) - 180) < 0.05 for a in angs))
    assert len(S) == len(angs)
    O, n = PC.O, len(PC.O); idx = {c: n + k for k, c in enumerate(S)}; m = n + len(S)
    E = list(PC.EDGES)
    for c in S:
        E += [(j, idx[c]) for j in PC.NB[c]] + [(idx[c], idx[d]) for d in PC.CC[c] if d in idx and idx[d] > idx[c]]
    F = [[4 * v + x + 1 for x in range(4)] for v in range(m)] + [[-(4 * a + x + 1), -(4 * b + x + 1)] for a, b in E for x in range(4)]
    F += [[4 * PC.Z0 + 1], [4 * PC.Z1 + 2]]
    return O, S, n, m, E, F


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("rhos", nargs="+", type=float)
    ap.add_argument("--minutes", type=float, default=20); ap.add_argument("--solver", default="cadical195")
    ap.add_argument("--core", choices=["radius", "rings", "srings"], default="radius",
                    help="rings: neighbours of all 54 circle points + (8/9,0); srings: of the formula's own circle points + (8/9,0)")
    ap.add_argument("--small", action="store_true", help="keep only the core, the circle points and the centre (a WEAKER formula: UNSAT here implies UNSAT of the full one)")
    ap.add_argument("--cnf", default=None, help="write the formula of the first RHO to this file and stop")
    ap.add_argument("--angles", default=None, help="comma-separated circle-point angles (safety tests); default W_A")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    angs = [float(t) for t in a.angles.split(",")] if a.angles else WA
    is_wa = angs == WA
    O, S, n, m, E, F = wa_formula(angs)
    adj = [[] for _ in range(n)]
    for i, j in PC.EDGES: adj[i].append(j); adj[j].append(i)
    R = np.array([F4.residues(p) for p in O], dtype=np.int64)
    # every edge of open 4H4 must have non-zero residue difference for both primes (the arithmetic colourings are proper)
    assert all((R[i, w] ^ R[j, w]) != 0 for i, j in PC.EDGES for w in (0, 1))
    XY = np.array([PC.flt(p) for p in O]); dist = np.hypot(XY[:, 0], XY[:, 1])
    comps = {(w, c): components(n, R, adj, w, c) for w in (0, 1) for c in (1, 2, 3)}
    say(f"{'W_A' if is_wa else 'TEST window ' + a.angles} formula: {m} points, {len(F)} clauses; open 4H4 radius max {dist.max():.6f}; "
        f"components per (prime, c): " + ", ".join(f"{'P' if w == 0 else 'P2'}/{c}: {len(set(v))}" for (w, c), v in comps.items()))
    for rho in a.rhos:
        K = (sorted({i for q in (S if a.core == "srings" else PC.SPOKES) for i in PC.NB[q] if i != PC.Z0} | {PC.Z1})
             if a.core in ("rings", "srings") else
             [v for v in range(n) if v != PC.Z0 and dist[v] <= rho + 1e-12])
        top = 4 * m
        sel = [top + 1 + t for t in range(6)]; top += 6
        Sp = [[top + 1 + 4 * b + y for y in range(4)] for b in range(4)]; top += 16
        cls = [sel[:]] + [[-sel[s], -sel[t]] for s, t in itertools.combinations(range(6), 2)]
        cls += [[-(4 * v + y + 1), -(4 * v + z + 1)] for v in K for y, z in itertools.combinations(range(4), 2)]   # exact colours on K
        for b in range(4):
            cls += [Sp[b][:]] + [[-Sp[b][y], -Sp[b][z]] for y, z in itertools.combinations(range(4), 2)]
        for y in range(4):
            cls += [[Sp[b][y] for b in range(4)]] + [[-Sp[b][y], -Sp[d][y]] for b, d in itertools.combinations(range(4), 2)]
        fvar = {}
        for t, (w, c) in enumerate((w, c) for w in (0, 1) for c in (1, 2, 3)):
            comp = comps[(w, c)]
            for v in K:
                k = (t, comp[v])
                if k not in fvar:
                    top += 1; fvar[k] = top
                fv, r = fvar[k], int(R[v, w])
                for y in range(4):
                    cls.append([-sel[t], fv, -Sp[r][y], 4 * v + y + 1])            # not flipped: colour = perm(r)
                    cls.append([-sel[t], -fv, -Sp[r ^ c][y], 4 * v + y + 1])       # flipped: colour = perm(r + c)
        FF = F
        if a.small:                                        # weaker formula: only the core, the circle points and the centre
            keep = set(K) | set(range(n, m)) | {PC.Z0}
            FF = [[4 * v + y + 1 for y in range(4)] for v in sorted(keep)] + \
                 [[-(4 * i + y + 1), -(4 * j + y + 1)] for i, j in E if i in keep and j in keep for y in range(4)] + \
                 [[4 * PC.Z0 + 1], [4 * PC.Z1 + 2]]
        if a.cnf:
            with open(a.cnf, "w") as f:
                f.write(f"p cnf {top} {len(FF) + len(cls)}\n" + "".join(" ".join(map(str, q)) + " 0\n" for q in FF + cls))
            say(f"wrote {a.cnf} ({len(FF) + len(cls)} clauses)"); return
        say(f"rho {rho}: {'SMALL formula, ' if a.small else ''}core {len(K)} points, {len(fvar)} flip variables, {len(cls)} extra clauses; solving with {a.solver} "
            f"({a.minutes} min budget)")
        t0 = time.time(); res = None
        with Solver(name=a.solver, bootstrap_with=FF + cls) as sv:
            if a.solver.startswith("cadical"):
                while res is None and time.time() - t0 < a.minutes * 60:
                    sv.conf_budget(100000); res = sv.solve_limited()
            else:
                res = sv.solve()
            mdl = set(l for l in sv.get_model() if l > 0) if res else None
        dt = time.time() - t0
        if res is None:
            say(f"RESULT rho {rho}: unknown after {dt:.0f}s"); continue
        if res is False:
            say(f"RESULT rho {rho}: UNSAT ({dt:.0f}s) - every separating colouring of W_A (if any) deviates from every flip "
                f"colouring within radius {rho}"); continue
        col = [next(x for x in range(4) if 4 * v + x + 1 in mdl) for v in range(m)]
        bad = sum(1 for i, j in E if col[i] == col[j])
        sep = col[PC.Z0] != col[PC.Z1]
        say(f"RESULT rho {rho}: SAT ({dt:.0f}s) - explicit colouring: {bad} monochromatic formula edges, pair separated: {sep}")
        if bad == 0 and sep:
            pts = os.path.join(a.out, f"WA_sep_rho{rho}_points.txt"); cf = os.path.join(a.out, f"WA_sep_rho{rho}_colouring.txt")
            with open(pts, "w") as f:
                f.write("# open 4H4 plus the 27 W_A circle points\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
                f.write("".join(" ".join(map(str, p)) + "\n" for p in list(O) + S))
            open(cf, "w").write("".join(f"{x}\n" for x in col))
            v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pts, cf, "--pair"],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
            ok = "ALL CHECKS PASSED" in v
            say(f"complete-graph check: {('ALL CHECKS PASSED - ' + ('W_A' if is_wa else 'this window') + ' does NOT force the pair') if ok else 'FAILED'}")
            if not is_wa:
                continue
            with open(os.path.join(ROOT, "runs", "BIG_EVENTS.log"), "a") as f:
                f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} BIG wa_flip_core: separating colouring of open 4H4 + W_A "
                        f"(core rho {rho} flip-coloured); complete-graph check {'PASSED' if ok else 'FAILED'}: {cf}\n")
    say("DONE")


if __name__ == "__main__":
    main()
