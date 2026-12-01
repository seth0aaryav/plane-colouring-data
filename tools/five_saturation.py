"""
Pairs forced EQUAL in every 5-colouring of a 5-chromatic unit-distance graph (30 Nov 2026, the correctly posed route
to an explicit 6-chromatic unit-distance graph).

If a and b, at distance d >= 1/2 (d != 1), get the same colour in EVERY 5-colouring of a unit-distance graph G, then G
and its copy rotated about a by 2 arcsin(1/(2d)) form a unit-distance graph that is not 5-colourable (b and its image
are at distance 1 but both must share a's colour). A 4-colourable G never has such a pair (one point can take the
spare fifth colour), so G must be 5-chromatic, and both points must be SATURATED: in every 5-colouring their closed
neighbourhood shows all five colours. (If some 5-colouring leaves colour x off N[a], recolouring a with x separates a
from every b.)

Step 1, one incremental SAT call per vertex: is G 5-colourable with colour 4 absent from N[a]? (Colour 4 is general by
symmetry.) UNSAT = a is saturated.
Step 2, for each pair of saturated vertices at distance >= 1/2 that are not adjacent: is G 5-colourable with colour(a) = 0,
colour(b) = 1? UNSAT = the pair is FORCED according to CaDiCaL - a one-solver claim, written out as a DIMACS file to be
re-proved by Kissat and drat-trim; the distance is then checked exactly.
Edges are exact (tools/udg.py). Writes OUTDIR/<name>_saturated.txt and log lines; a FORCED pair also goes to
runs/BIG_EVENTS.log.
Usage: python -I tools/five_saturation.py OUTDIR POINTS [POINTS ...]
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import udg
from pysat.solvers import Solver

ROOT = os.path.dirname(HERE)
K = 5


def say(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def big(m):
    with open(os.path.join(ROOT, "runs", "BIG_EVENTS.log"), "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} BIG five_saturation: {m}\n")


def screen(out, path):
    name = os.path.splitext(os.path.basename(path))[0]
    A = udg.load_points(path); n = len(A); E = udg.unit_edges(A)
    adj = [set() for _ in range(n)]
    for a, b in E: adj[a].add(b); adj[b].add(a)
    x = lambda v, c: K * v + c + 1
    cls = [[x(v, c) for c in range(K)] for v in range(n)] + [[-x(a, c), -x(b, c)] for a, b in E for c in range(K)]
    t0 = time.time()
    sv = Solver(name="cadical195", bootstrap_with=cls)
    assert sv.solve(), f"{name}: not 5-colourable?"
    say(f"{name}: {n} points, {len(E)} edges, max degree {max(len(s) for s in adj)}; 5-colourable (checked)")
    sat_v = []
    for a in range(n):
        if not sv.solve(assumptions=[-x(w, 4) for w in adj[a] | {a}]):
            sat_v.append(a)
    say(f"{name}: step 1 done in {time.time() - t0:.0f}s - {len(sat_v)} saturated vertices of {n}")
    F = udg.to_float(A)
    with open(os.path.join(out, f"{name}_saturated.txt"), "w") as f:
        f.write(f"# {path}: vertices (0-based) whose closed neighbourhood shows all 5 colours in every 5-colouring\n")
        f.write("".join(f"{a} degree {len(adj[a])}\n" for a in sat_v))
    pairs = forced = 0
    for i, a in enumerate(sat_v):
        for b in sat_v[i + 1:]:
            if b in adj[a]: continue
            d = float(np.hypot(*(F[a] - F[b])))
            if d < 0.5: continue
            pairs += 1
            if not sv.solve(assumptions=[x(a, 0), x(b, 1)]):
                forced += 1
                say(f"{name}: PAIR ({a}, {b}) at distance {d:.9f} FORCED equal according to CaDiCaL - certify before any claim")
                cnf = os.path.join(out, f"{name}_pair_{a}_{b}.cnf")
                with open(cnf, "w") as f:
                    f.write(f"p cnf {K * n} {len(cls) + 2}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cls))
                    f.write(f"{x(a, 0)} 0\n{x(b, 1)} 0\n")
                big(f"{name}: pair ({a}, {b}) at distance {d:.9f} FORCED equal in every 5-colouring according to CaDiCaL "
                    f"(one solver; formula {os.path.relpath(cnf, ROOT)}) - certify with Kissat + drat-trim + exact distance")
    say(f"RESULT {name}: {len(sat_v)} saturated vertices; {pairs} saturated pairs tested (distance >= 1/2, not adjacent); "
        f"{forced} forced according to CaDiCaL ({time.time() - t0:.0f}s)")


def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    for p in sys.argv[2:]:
        screen(out, p)
    say("DONE")


if __name__ == "__main__":
    main()
