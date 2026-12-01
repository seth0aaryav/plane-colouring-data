"""
Smallest flip hypothesis for a window of circle points (1 Dec 2026).

The flip half (paper, Theorem flipwin): no proper 4-colouring of O u W that is flip on Q = (rings of W's circle points)
u {(8/9,0)} gives (0,0) and (8/9,0) different colours. Its proof refutes the formula restricted to Q u W u {centre}
(built exactly as tools/wa_flip_core.py --small --core srings builds it).

Here every point v of Q gets a switch a_v that turns on v's flip clauses ("the colour of v is perm(rho_w(v)) or
perm(rho_w(v) + c), according to the flip of v's component"). A deletion search finds Q' in Q such that
  * the formula with flip clauses only on Q' is unsatisfiable (so "flip on Q'" already forces the pair), and
  * switching off any single point of Q' makes it satisfiable (Q' is minimal under deletion).
Then Theorem cond holds with Q' in place of Q: a WEAKER hypothesis. The final formula (flip clauses on Q' only, no
switches) is written out for an independent check by CaDiCaL, Kissat and drat-trim.

Usage: python -I tools/flip_hyp_min.py OUTDIR --angles 326.4,333.6,... [--order dist|index|random] [--seed 0]
"""
import argparse, itertools, os, random, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import pair_cegar as PC, f4_colouring as F4
from flip_model import components
from wa_flip_core import wa_formula
from pysat.solvers import Solver


def say(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def build(angs):
    O, S, n, m, E, F = wa_formula(angs)
    adj = [[] for _ in range(n)]
    for i, j in PC.EDGES: adj[i].append(j); adj[j].append(i)
    R = np.array([F4.residues(p) for p in O], dtype=np.int64)
    comps = {(w, c): components(n, R, adj, w, c) for w in (0, 1) for c in (1, 2, 3)}
    K = sorted({i for q in S for i in PC.NB[q] if i != PC.Z0} | {PC.Z1})
    keep = set(K) | set(range(n, m)) | {PC.Z0}
    FF = [[4 * v + y + 1 for y in range(4)] for v in sorted(keep)] + \
         [[-(4 * i + y + 1), -(4 * j + y + 1)] for i, j in E if i in keep and j in keep for y in range(4)] + \
         [[4 * PC.Z0 + 1], [4 * PC.Z1 + 2]]
    top = 4 * m
    sel = [top + 1 + t for t in range(6)]; top += 6
    Sp = [[top + 1 + 4 * b + y for y in range(4)] for b in range(4)]; top += 16
    base = [sel[:]] + [[-sel[s], -sel[t]] for s, t in itertools.combinations(range(6), 2)]
    base += [[-(4 * v + y + 1), -(4 * v + z + 1)] for v in K for y, z in itertools.combinations(range(4), 2)]
    for b in range(4):
        base += [Sp[b][:]] + [[-Sp[b][y], -Sp[b][z]] for y, z in itertools.combinations(range(4), 2)]
    for y in range(4):
        base += [[Sp[b][y] for b in range(4)]] + [[-Sp[b][y], -Sp[d][y]] for b, d in itertools.combinations(range(4), 2)]
    fvar, per_v = {}, {v: [] for v in K}
    for t, (w, c) in enumerate((w, c) for w in (0, 1) for c in (1, 2, 3)):
        comp = comps[(w, c)]
        for v in K:
            k = (t, comp[v])
            if k not in fvar:
                top += 1; fvar[k] = top
            fv, r = fvar[k], int(R[v, w])
            for y in range(4):
                per_v[v].append([-sel[t], fv, -Sp[r][y], 4 * v + y + 1])
                per_v[v].append([-sel[t], -fv, -Sp[r ^ c][y], 4 * v + y + 1])
    switch = {}
    for v in K:
        top += 1; switch[v] = top
    guarded = [cl + [-switch[v]] for v in K for cl in per_v[v]]
    XY = np.array([PC.flt(p) for p in O])
    return dict(O=O, S=S, n=n, m=m, K=K, FF=FF, base=base, per_v=per_v, switch=switch, guarded=guarded, top=top, XY=XY)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--angles", required=True)
    ap.add_argument("--order", default="dist", choices=["dist", "index", "random"]); ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--solver", default="cadical195")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    angs = [float(t) for t in a.angles.split(",")]
    B = build(angs); K, sw = B["K"], B["switch"]
    say(f"window {a.angles} ({len(angs)} circle points): Q has {len(K)} points; small formula {len(B['FF'])} clauses + "
        f"{len(B['base'])} structure + {len(B['guarded'])} switched flip clauses")
    s = Solver(name=a.solver, bootstrap_with=B["FF"] + B["base"] + B["guarded"])
    t0 = time.time(); ok = s.solve(assumptions=[sw[v] for v in K])
    if ok:
        say("RESULT: SAT with every flip clause on - the flip half fails for this window (no reduction possible)"); return
    core = sorted(v for v in K if sw[v] in set(s.get_core() or []))
    say(f"all of Q: UNSAT ({time.time() - t0:.1f}s); first core {len(core)} points")
    cur = list(core)
    if a.order == "dist":       # try to drop the points far from the window first
        cx, cy = np.mean([np.cos(np.radians(t)) for t in angs]), np.mean([np.sin(np.radians(t)) for t in angs])
        cur.sort(key=lambda v: -np.hypot(B["XY"][v, 0] - cx, B["XY"][v, 1] - cy))
    elif a.order == "random":
        random.Random(a.seed).shuffle(cur)
    i = 0
    while i < len(cur):
        trial = cur[:i] + cur[i + 1:]
        if s.solve(assumptions=[sw[v] for v in trial]) is False:
            cset = set(s.get_core() or [])
            cur = [v for v in trial if sw[v] in cset]          # keep only the new core (order preserved)
        else:
            i += 1
    Qp = sorted(cur)
    say(f"minimal Q': {len(Qp)} of {len(K)} points ({time.time() - t0:.1f}s): {Qp}")
    # independent re-check: formula with flip clauses on Q' only, no switches; and minimality one point at a time
    F = B["FF"] + B["base"] + [cl for v in Qp for cl in B["per_v"][v]]
    with Solver(name="kissat404" if a.solver != "kissat404" else "cadical195", bootstrap_with=F) as s2:
        r2 = s2.solve()
    say(f"re-check without switches by a second solver: {'UNSAT' if r2 is False else 'SAT (!)'}")
    mins = []
    for v in Qp:
        mins.append(s.solve(assumptions=[sw[u] for u in Qp if u != v]) is True)
    say(f"minimality: dropping any single point of Q' gives SAT for {sum(mins)} of {len(Qp)} points")
    tag = "W" + "_".join(f"{t:g}" for t in (angs[0], angs[-1]))
    with open(os.path.join(a.out, f"Qmin_{tag}.txt"), "w") as f:
        f.write(f"# minimal flip hypothesis for the window {a.angles}: indices into PC.O (open 4H4), then exact points\n")
        for v in Qp:
            f.write(f"{v} " + " ".join(map(str, B['O'][v])) + "\n")
    cnf = os.path.join(a.out, f"flip_on_Qmin_{tag}.cnf")
    with open(cnf, "w") as f:
        f.write(f"p cnf {B['top']} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
    say(f"wrote {cnf} ({len(F)} clauses) for CaDiCaL/Kissat/drat-trim")
    say("DONE")


if __name__ == "__main__":
    main()
