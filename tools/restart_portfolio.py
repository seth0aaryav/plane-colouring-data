"""
Random-restart portfolio (idea 57): many short cold CaDiCaL attempts on "open 4H4 + S, pair separated", each from random
phases (a random colour per point) with a conflict budget, in case the solving time is heavy-tailed (some starts finish
fast). Finds colourings only; each one is extended to every circle point it can take and re-checked on the COMPLETE
unit-distance graph by tools/check_mono_colouring.py before it gets its ".ok" marker and joins the family.
Usage: python -I tools/restart_portfolio.py NAME "a,b,c,..." [--minutes 15] [--budget 300000] [--seed 1]
"""
import argparse, os, random, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import far_cores as FC
from pysat.solvers import Solver


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("name"); ap.add_argument("spec")
    ap.add_argument("--minutes", type=float, default=15); ap.add_argument("--budget", type=int, default=300000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(); t0 = time.time(); rnd = random.Random(a.seed)
    log = lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
    PC, S, idx, m, base, guarded, adj, w = FC.formula(a.spec); F = base + guarded; n = len(PC.O)
    lit = lambda v, c: 4 * v + c + 1
    log(f"{a.name}: {len(S)} circle points, {len(F)} clauses; attempts of {a.budget} conflicts from random phases")
    k = 0
    while time.time() - t0 < 60 * a.minutes:
        k += 1; t1 = time.time()
        with Solver(name="cadical195", bootstrap_with=F) as s:
            s.set_phases([lit(v, c) if c == col else -lit(v, c) for v in range(m) for col in [rnd.randrange(4)] for c in range(4)])
            r = None
            while r is None and time.time() - t1 < 60 * a.minutes and time.time() - t0 < 60 * a.minutes:
                s.conf_budget(min(a.budget, 50000)); r = s.solve_limited()
                if time.time() - t1 > a.budget / 3000.0:       # roughly the attempt's share of time
                    break
            model = s.get_model() if r else None
        if r is False:
            log(f"  attempt {k}: UNSAT - open 4H4 + S forces the pair according to CaDiCaL (confirm with Kissat!)"); return
        if not r:
            log(f"  attempt {k}: no answer ({time.time() - t1:.0f}s)"); continue
        tr = {x for x in model if x > 0}; col = [next(c for c in range(4) if lit(v, c) in tr) for v in range(n)]
        ch = PC.maxadd(col)[0]; A = sorted(ch, key=lambda c: PC.ANG[c]); tag = f"fcrp{a.name}{k}"
        pf = os.path.join(ROOT, f"runs/mono/hitting_all/ext_{tag}_points.txt"); cf = pf.replace("_points", "_colouring")
        with open(pf, "w") as f:
            f.write(f"# open 4H4 plus the {len(A)} circle points addable to a restart_portfolio colouring for {a.name}\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
            f.write("".join(" ".join(map(str, p)) + "\n" for p in PC.O + A))
        open(cf, "w").write("".join(f"{x}\n" for x in col + [ch[c] for c in A]))
        v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cf, "--pair"],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        ok = "ALL CHECKS PASSED" in v and set(S) <= set(ch)
        if ok:
            open(cf + ".ok", "w").write(v[-400:])
        log(f"RESULT: {a.name}: " + ("NOT forced (attempt " + str(k) + "; extension verified on the complete graph)" if ok else "colouring found but its check FAILED"))
        return
    log(f"RESULT: {a.name}: no colouring in {k} attempts ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
