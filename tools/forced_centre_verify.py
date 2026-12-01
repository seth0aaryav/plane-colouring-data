"""
Checked version of tools/forced_centre_screen.py: is any point y with 1/2 <= |y| < 1 forced to share the centre's
colour?

Input: a mono-pair formula (tools/monopair.py output; variable 4v + c + 1 = "vertex v has colour c"; the centre has a
unit clause for colour 0, the far point one for colour 1). The far point's unit clause is dropped. Then, while some
candidate y is not yet separated, CaDiCaL is asked for a 4-colouring with y NOT of colour 0 (an assumption). Every
colouring it returns is checked here against EVERY clause of the formula (and the centre's colour 0), and separates
all candidates whose colour differs from the centre's. A candidate for which the solver says "impossible" would be
FORCED (reported, not trusted: it must be re-proved by both solvers). A budget overrun is reported as undecided.

Why it matters: rotating the gadget about its centre keeps it in the same disk, so a forced (0, y) with
1/2 <= |y| < 1 in a gadget strictly inside the unit disk would give a 5-chromatic union in a disk of radius < 1.
Usage: python -I tools/forced_centre_verify.py PREFIX [--budget 2000000]   (PREFIX.cnf, PREFIX_points.txt)
"""
import argparse, math, os, re, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from pysat.solvers import Solver

K = 4


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("prefix"); ap.add_argument("--budget", type=int, default=2000000)
    a = ap.parse_args(); t0 = time.time()
    cls = []
    for line in open(a.prefix + ".cnf"):
        if line[0] in "pc" or not line.strip():
            continue
        c = list(map(int, line.split()))[:-1]
        if c:
            cls.append(c)
    units = [c[0] for c in cls if len(c) == 1]
    cen = [u for u in units if u > 0 and (u - 1) % K == 0]
    far = [u for u in units if u > 0 and (u - 1) % K == 1]
    assert len(cen) == 1 and len(far) == 1, f"expected one colour-0 unit (centre) and one colour-1 unit (far point): {units}"
    A, B = (cen[0] - 1) // K, (far[0] - 1) // K
    keep = [c for c in cls if c != [far[0]]]
    head = open(a.prefix + "_points.txt").readline()
    den = int(re.search(r"/(\d+)\s*$", head).group(1))
    P = [tuple(map(int, l.split())) for l in open(a.prefix + "_points.txt") if l.strip() and not l.startswith("#")]
    s = [1, math.sqrt(3), math.sqrt(11), math.sqrt(33)]
    xy = [(sum(u * v for u, v in zip(p[:4], s)) / den, sum(u * v for u, v in zip(p[4:], s)) / den) for p in P]
    assert max(abs(c) for c in xy[A]) < 1e-12, "centre is not at the origin"
    r = [math.hypot(*(q[0] - xy[A][0], q[1] - xy[A][1])) for q in xy]
    cand = {v for v in range(len(P)) if 0.5 - 1e-9 <= r[v] < 1 and v != A}
    print(f"{a.prefix}: {len(P)} points, {len(keep)} clauses (far point {B}'s unit dropped); "
          f"{len(cand)} candidates with 1/2 <= |y| < 1; max |p| = {max(r):.8f}", flush=True)
    forced, undecided, models = [], [], 0
    with Solver(name="cadical195", bootstrap_with=keep) as sv:
        while cand:
            y = max(cand, key=lambda v: r[v])
            sv.conf_budget(a.budget)
            res = sv.solve_limited(assumptions=[-(K * y + 1)])
            if res is None:
                undecided.append(y); cand.discard(y)
                print(f"  candidate {y} (|y| = {r[y]:.6f}): UNDECIDED within the budget", flush=True)
                continue
            if res is False:
                forced.append(y); cand.discard(y)
                print(f"  candidate {y} (|y| = {r[y]:.6f}): solver says FORCED (to be re-proved)", flush=True)
                continue
            true = set(l for l in sv.get_model() if l > 0)
            ok = all(any((l > 0 and l in true) or (l < 0 and -l not in true) for l in c) for c in keep) and (K * A + 1) in true
            assert ok, "solver colouring failed the check - stopping"
            col = {}
            for v in range(len(P)):
                cs = [c for c in range(K) if K * v + c + 1 in true]
                col[v] = cs[0]
            sep = {v for v in cand if col[v] != 0}
            assert y in sep
            cand -= sep; models += 1
            print(f"  colouring {models} (checked on all {len(keep)} clauses) separates {len(sep)}; {len(cand)} left "
                  f"({time.time() - t0:.0f}s)", flush=True)
    print(f"RESULT: {models} checked colourings; {len(forced)} forced {forced}, {len(undecided)} undecided {undecided}")


if __name__ == "__main__":
    main()
