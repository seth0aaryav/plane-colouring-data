"""
Lemma-augmented solve (idea 84, 30 Nov 14:50): solve the FULL formula F = open 4H4 + S (pair separated, colour 3 banned
at w, exactly tools/far_cores.formula) together with all known refutation clauses for S as extra lemmas. Every lemma is
an UNSAT core of F, i.e. implied by F, so F + lemmas has exactly the models of F: UNSAT means S forces the pair (to be
confirmed by the other solver and by re-proving the lemmas, tools/far_certify.py part 1), SAT gives a separating
colouring of open 4H4 + S, which is written out and re-checked on the complete unit-distance graph.
CaDiCaL runs in 50,000-conflict slices with a progress line every 50 slices; Kissat runs in one call.
Usage: python -I tools/lemma_solve.py NAME "a,b,c,..." OUTDIR LEMMAS.cnf [MORE.cnf ...] [--solver cadical195|kissat404]
"""
import argparse, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import far_cores as FC
from pysat.solvers import Solver


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("name"); ap.add_argument("spec"); ap.add_argument("out"); ap.add_argument("lemmas", nargs="+")
    ap.add_argument("--solver", default="cadical195")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); t0 = time.time()
    log = lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
    PC, S, idx, m, base, guarded, adj, w = FC.formula(a.spec)
    lem, seen = [], set()
    for f in a.lemmas:
        for l in open(f):
            t = l.split()
            if t and t[-1] == "0":
                key = tuple(sorted(int(x) for x in t[:-1]))
                if key not in seen:
                    seen.add(key); lem.append(list(key))
    assert all(x < 0 and -x <= 4 * len(PC.O) for c in lem for x in c), "lemmas must mention interior points only"
    log(f"{a.name}: F = {len(base)} base + {len(guarded)} clauses for the {len(S)} circle points; + {len(lem)} implied lemmas; solver {a.solver}")
    with Solver(name=a.solver, bootstrap_with=base + guarded + lem) as s:
        if a.solver.startswith("cadical"):
            r, k = None, 0
            while r is None:
                s.conf_budget(50000); r = s.solve_limited(); k += 1
                if r is None and k % 50 == 0:
                    log(f"  {k * 50000:,} conflicts, {time.time() - t0:.0f}s, no answer yet")
        else:
            r = s.solve()
        model = s.get_model() if r else None
    if r is False:
        log(f"RESULT: {a.name}: UNSAT with {len(lem)} implied lemmas according to {a.solver} ({time.time() - t0:.0f}s) - "
            f"S FORCES the pair IF the lemmas are re-proved (far_certify part 1) and the other solver agrees")
        return
    tr = {x for x in model if x > 0}; col = [next(c for c in range(4) if 4 * v + c + 1 in tr) for v in range(m)]
    pf, cf = os.path.join(a.out, a.name + "_points.txt"), os.path.join(a.out, a.name + "_colouring.txt")
    with open(pf, "w") as f:
        f.write(f"# open 4H4 plus circle points at {a.spec} deg\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
        f.write("".join(" ".join(map(str, p)) + "\n" for p in PC.O + S))
    open(cf, "w").write("".join(f"{x}\n" for x in col))
    v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cf, "--pair"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    log(f"RESULT: {a.name}: " + ("NOT forced - separating colouring VERIFIED on the complete graph" if "ALL CHECKS PASSED" in v
                                 else "colouring found but it FAILED the complete-graph check") + f" ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
