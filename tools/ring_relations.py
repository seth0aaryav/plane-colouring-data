"""
Forced colour relations between core points in open 4H4 (1 Dec 2026, night idea 121; feeds tools/ring_cegar.py).

For candidate pairs (a, b) of core points (from runs/mono/ring_rigidity/candidate_eq.npy / candidate_ne.npy: equal,
resp. different, in all 218 known separating colourings), test on the WHOLE open-4H4 graph (CaDiCaL, incremental):
  forced EQUAL      <=> "a and b share no colour" is UNSAT          (activation literal per pair)
  forced DIFFERENT  <=> "a and b both get colour 0" is UNSAT        (general by colour symmetry; a, b not adjacent)
Every colouring found on the way is used to rule out the remaining candidates it contradicts. A proven relation is
written as clauses (equal: x(a,y) <-> x(b,y); different: not x(a,y) or not x(b,y), all y) to
runs/mono/ring_cegar_W10_rel/clauses.txt in the format that ring_cegar.py --share imports. Each one is a one-solver
claim (CaDiCaL); the list goes to the certification of any final result.
Usage: python -I tools/ring_relations.py [--seconds 15]
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import pair_cegar as PC
from pysat.solvers import Solver


def say(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def main():
    sec = float(sys.argv[sys.argv.index("--seconds") + 1]) if "--seconds" in sys.argv else 15.0
    O = PC.O; n = len(O)
    x = lambda v, y: 4 * v + y + 1
    F = [[x(v, y) for y in range(4)] for v in range(n) if v != PC.Z0] + [[-x(i, y), -x(j, y)] for i, j in PC.EDGES for y in range(4)]
    sv = Solver(name="cadical195", bootstrap_with=F)
    D = os.path.join(ROOT, "runs", "mono", "ring_rigidity")
    eq = [tuple(map(int, p)) for p in np.load(os.path.join(D, "candidate_eq.npy"))]
    ne = [tuple(map(int, p)) for p in np.load(os.path.join(D, "candidate_ne.npy"))]
    out_dir = os.path.join(ROOT, "runs", "mono", "ring_cegar_W10_rel"); os.makedirs(out_dir, exist_ok=True)
    out = open(os.path.join(out_dir, "clauses.txt"), "a")
    top = 4 * n
    say(f"{len(eq)} equal and {len(ne)} different candidates; open 4H4 {n - 1} points; {sec:g} s per test")

    def run(assume):
        t0 = time.time(); r = None
        while r is None and time.time() - t0 < sec:
            sv.conf_budget(30000); r = sv.solve_limited(assumptions=assume)
        return r

    def colouring():
        m = set(l for l in sv.get_model() if l > 0)
        return [next((y for y in range(4) if x(v, y) in m), -1) for v in range(n)]

    def prune(col):
        nonlocal eq_left, ne_left
        eq_left = [(a, b) for a, b in eq_left if col[a] == col[b]]
        ne_left = [(a, b) for a, b in ne_left if col[a] != col[b]]

    eq_left, ne_left = list(eq), list(ne)
    proven_eq = proven_ne = unknown = 0
    while eq_left:
        a, b = eq_left.pop(0)
        top += 1; act = top
        for y in range(4):
            sv.add_clause([-act, -x(a, y), -x(b, y)])
        r = run([act])
        if r is True:
            prune(colouring())
        elif r is False:
            proven_eq += 1
            for y in range(4):
                out.write(f"rel_eq: {-x(a, y)} {x(b, y)}\n"); out.write(f"rel_eq: {x(a, y)} {-x(b, y)}\n")
            out.flush(); say(f"FORCED EQUAL: {a} {b} ({proven_eq} so far)")
        else:
            unknown += 1
        sv.add_clause([-act])
    while ne_left:
        a, b = ne_left.pop(0)
        r = run([x(a, 0), x(b, 0)])
        if r is True:
            prune(colouring())
        elif r is False:
            proven_ne += 1
            for y in range(4):
                out.write(f"rel_ne: {-x(a, y)} {-x(b, y)}\n")
            out.flush()
            if proven_ne % 25 == 0: say(f"forced different: {proven_ne} so far ({len(ne_left)} candidates left)")
        else:
            unknown += 1
    say(f"RESULT: {proven_eq} forced-equal and {proven_ne} forced-different pairs among the core points (CaDiCaL); "
        f"{unknown} undecided in {sec:g} s")


if __name__ == "__main__":
    main()
