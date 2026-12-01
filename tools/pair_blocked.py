"""
Lemma test (idea 62): can two given circle points p, q BOTH be blocked in a separating colouring of open 4H4?
(A circle point is blocked when its interior neighbours use all three colours other than the centre's colour 0.)
Formula: open 4H4, (0,0) = colour 0, (8/9,0) = colour 1, colour 3 banned at one neighbour of (8/9,0) (sound: the 2<->3
swap keeps blocked points blocked), plus, for x in {p, q} and c in {1,2,3}, "some interior neighbour of x has colour c".
SAT: the colouring is re-checked on the complete unit-distance graph of the open gadget (tools/check_mono_colouring.py,
pair separated) and p, q are re-tested for being blocked from the colouring itself. UNSAT: according to CaDiCaL p and q are
never both blocked (to be re-proved by Kissat).
Usage: python -I tools/pair_blocked.py OUTDIR P_ANGLE Q_ANGLE [--minutes 15]
"""
import argparse, glob, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
from pysat.solvers import Solver


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("p", type=float); ap.add_argument("q", type=float)
    ap.add_argument("--minutes", type=float, default=15)
    ap.add_argument("--write-cnf", default=None, help="write the formula to this file and stop (for an independent Kissat run)")
    ap.add_argument("--seed-max", type=int, default=2, help="only warm-start from colourings blocking at most this many of p, q (for fair controls)")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); t0 = time.time(); n = len(PC.O)
    log = lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
    pick = lambda t: next(c for c in PC.SPOKES if abs(((PC.ANG[c] - t + 180) % 360) - 180) < 0.05)
    P, Q = pick(a.p), pick(a.q)
    lit = lambda v, c: 4 * v + c + 1
    adj = [[] for _ in range(n)]
    for u, v in PC.EDGES:
        adj[u].append(v); adj[v].append(u)
    F = [[lit(v, c) for c in range(4)] for v in range(n)] + [[-lit(u, c), -lit(v, c)] for u, v in PC.EDGES for c in range(4)]
    F += [[lit(PC.Z0, 0)], [lit(PC.Z1, 1)]]; w = adj[PC.Z1][0]; F.append([-lit(w, 3)])
    for x in (P, Q):
        for c in (1, 2, 3):
            F.append([lit(j, c) for j in PC.NB[x] if j != PC.Z0])
    sep = abs(((PC.ANG[P] - PC.ANG[Q] + 180) % 360) - 180)
    log(f"can {PC.ANG[P]:.1f} and {PC.ANG[Q]:.1f} deg ({sep:.1f} deg apart) both be blocked? {len(F)} clauses")
    if a.write_cnf:
        with open(a.write_cnf, "w") as f:
            f.write(f"p cnf {4 * n} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
        log(f"wrote {a.write_cnf}"); return
    # warm start (phases only; never changes the answer): the verified colouring that blocks most of {p, q}
    best = None
    for cf0 in sorted(glob.glob(os.path.join(os.path.dirname(HERE), "runs/mono/hitting_all/ext_*_colouring.txt"))):
        if "/ext_fc" in cf0 and not os.path.exists(cf0 + ".ok"):
            continue
        c0 = [int(x) for x in open(cf0).read().split()][:n]; a0 = c0[PC.Z0]
        nb = sum(1 for x in (P, Q) if not ({c for c in range(4) if c != a0} - {c0[j] for j in PC.NB[x] if j != PC.Z0}))
        if nb <= a.seed_max and (best is None or nb > best[0]):
            best = (nb, cf0, c0)
    nb, cf0, c0 = best; a0, b0 = c0[PC.Z0], c0[PC.Z1]; rest = [x for x in range(4) if x not in (a0, b0)]
    if c0[w] == rest[1]:
        rest = rest[::-1]
    perm = {a0: 0, b0: 1, rest[0]: 2, rest[1]: 3}
    log(f"warm start from {os.path.basename(cf0)} (blocks {nb} of the two)")
    r = None
    with Solver(name="cadical195", bootstrap_with=F) as s:
        s.set_phases([lit(v, perm[c0[v]]) for v in range(n)])
        while r is None and time.time() - t0 < 60 * a.minutes:
            s.conf_budget(50000); r = s.solve_limited()
        model = s.get_model() if r else None
    if r is None:
        log(f"RESULT: no answer in {a.minutes} min"); return
    if r is False:
        log(f"RESULT: UNSAT - {PC.ANG[P]:.1f} and {PC.ANG[Q]:.1f} are never both blocked according to CaDiCaL (re-prove with Kissat) "
            f"({time.time() - t0:.0f}s)"); return
    tr = {x for x in model if x > 0}; col = [next(c for c in range(4) if lit(v, c) in tr) for v in range(n)]
    blocked = lambda x: not ({1, 2, 3} - {col[j] for j in PC.NB[x] if j != PC.Z0})
    tag = f"pb_{PC.ANG[P]:.1f}_{PC.ANG[Q]:.1f}"
    pf, cf = os.path.join(a.out, tag + "_points.txt"), os.path.join(a.out, tag + "_colouring.txt")
    with open(pf, "w") as f:
        f.write("# open 4H4\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n" + "".join(" ".join(map(str, p)) + "\n" for p in PC.O))
    open(cf, "w").write("".join(f"{x}\n" for x in col))
    v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cf, "--pair"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    ok = "ALL CHECKS PASSED" in v and blocked(P) and blocked(Q)
    h = round(PC.ANG[P] % 60, 1); hb = [round(PC.ANG[c], 1) for c in PC.SPOKES if round(PC.ANG[c] % 60, 1) == h and blocked(c)]
    log(f"RESULT: SAT - " + (f"a separating colouring (verified on the complete graph) blocks both; blocked points of that hexagon: {sorted(hb)}"
                             if ok else "colouring found but the check FAILED") + f" ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
