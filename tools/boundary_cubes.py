"""
Boundary cubes (30 Nov 19:35, idea 109): split a 4H4 forcing proof on the COLOURS OF CIRCLE POINTS (the rigid
boundary: 107 W_A counterexamples show only 28 natural-colour patterns), instead of interior vertices (whose cubes
took 20+ min each earlier today).
Test bed: the closed gadget with centre (colour 0) != p (colour 1) - Parts' theorem, UNSAT. A cube fixes the colours of
the 6 circle points of hexagon 0 (proper on the 6-cycle, colours 1-3 since they all touch the centre). One incremental
CaDiCaL instance solves the cubes one after another under assumptions (learned clauses carry over); each cube gets a
time cap. If cubes fall in seconds, the method transfers to W_A (cube on the colours of W_A's circle points).
With --target WA the formula is open 4H4 + W_A (27 circle points 307.1..120.0) and the cubes are all proper colourings
of W_A's hexagon-0 points (0, 60, 120 deg): if EVERY cube is UNSAT, W_A forces the pair (then certify independently).
Usage: python -I tools/boundary_cubes.py [--target F|WA] [--cap 240] [--cubes "123123,232323,231321"]
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC, orbit_law as OL, law_local as LL, nu_lemma_sat as NLS
from pysat.solvers import Solver


def main():
    cap = float(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 240
    target = sys.argv[sys.argv.index("--target") + 1] if "--target" in sys.argv else "F"
    O, n, SP, nb, adj = LL.setup()
    if target == "WA":                                        # open 4H4 + the 27 circle points 307.1..120.0 deg
        qs = [q for q in SP if OL.EA[q] >= 307.05 or OL.EA[q] <= 120.05]; assert len(qs) == 27
        cls = NLS.build("W", qs, n, nb, adj); SPl = sorted(qs, key=lambda q: OL.EA[q])
    else:
        cls = NLS.build("F", list(SP), n, nb, adj); SPl = sorted(nb, key=lambda q: OL.EA[q])
    var = lambda t, c: 4 * n + 1 + 4 * t + c
    hex0 = [t for t, q in enumerate(SPl) if OL.kof[q] == 0]
    if "--cubes" in sys.argv:
        cubes = sys.argv[sys.argv.index("--cubes") + 1].split(",")
    else:                                                     # every proper colouring (colours 1-3) of the hexagon-0 points
        import itertools
        ang = [OL.EA[SPl[t]] for t in hex0]
        adjp = [(a, b) for a in range(len(hex0)) for b in range(a + 1, len(hex0)) if abs(((ang[b] - ang[a]) % 360) - 60) < 1e-6
                or abs(((ang[a] - ang[b]) % 360) - 60) < 1e-6]
        cubes = ["".join(map(str, c)) for c in itertools.product((1, 2, 3), repeat=len(hex0)) if all(c[a] != c[b] for a, b in adjp)]
    print(f"[{time.strftime('%H:%M:%S')}] target {target}, centre != p: {len(cls)} clauses; {len(cubes)} cubes on hexagon-0 points at "
          f"{[round(OL.EA[SPl[t]], 1) for t in hex0]}", flush=True)
    with Solver(name="cadical195", bootstrap_with=cls) as S:
        for cube in cubes:
            assum = [var(t, int(ch)) for t, ch in zip(hex0, cube)]
            t0 = time.time(); r = None
            while r is None and time.time() - t0 < cap:
                S.conf_budget(20000); r = S.solve_limited(assumptions=assum)
            v = "UNSAT (cube closed)" if r is False else ("SAT ?! (would contradict Parts' theorem - check)" if r else "unknown (cap)")
            print(f"[{time.strftime('%H:%M:%S')}] cube hexagon0 = {cube}: {v} after {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
