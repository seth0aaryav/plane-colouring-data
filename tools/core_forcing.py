"""
Which circle points does Parts' forcing actually use?  Closed 4H4 with a selector per circle point.

Formula: every point of 4H4 strictly inside the unit circle, plus the 54 circle points, all exact unit edges (the 54
spokes of H4 are the only unit vectors among these points, checked elsewhere), colour(0,0) = 0, colour(8/9,0) = 1.
Each circle point c gets a selector s_c: its "has a colour" clause becomes (-s_c or x_c0 or ... or x_c3). CaDiCaL
solves under the assumptions s_c = true for all c. If the answer is UNSAT, get_core() names a set S of circle points
for which open 4H4 + S already forces the pair - an explicit forcing set, to be re-proved by both solvers on its own.
Symmetry breaking (sound for every subset of circle points): colours 2 and 3 play the same role (only colours 0 and 1
are fixed), so one vertex w (a neighbour of (8/9,0)) is forbidden colour 3.
Usage: python -I tools/core_forcing.py OUT.txt [--hours 3]
"""
import math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
from pysat.solvers import Solver

out = sys.argv[1]; hours = float(sys.argv[sys.argv.index("--hours") + 1]) if "--hours" in sys.argv else 3.0
t0 = time.time()
O, S, n = PC.O, PC.SPOKES, len(PC.O)
idx = {c: n + k for k, c in enumerate(S)}; m = n + len(S)
E = list(PC.EDGES)
for c in S:
    E += [(j, idx[c]) for j in PC.NB[c]] + [(idx[c], idx[d]) for d in PC.CC[c] if idx[d] > idx[c]]
sel = {c: 4 * m + 1 + k for k, c in enumerate(S)}
F = [[4 * v + x + 1 for x in range(4)] for v in range(n)]
F += [[-sel[c]] + [4 * idx[c] + x + 1 for x in range(4)] for c in S]
F += [[-(4 * a + x + 1), -(4 * b + x + 1)] for a, b in E for x in range(4)]
F += [[4 * PC.Z0 + 1], [4 * PC.Z1 + 2]]
w = next((j if i == PC.Z1 else i) for i, j in PC.EDGES if PC.Z1 in (i, j))   # any vertex works; take a neighbour of (8/9,0)
F += [[-(4 * w + 3 + 1)]]
print(f"closed 4H4: {n} open points + {len(S)} circle points, {len(E)} edges, {len(F)} clauses; vertex {w} (next to (8/9,0)) "
      f"not colour 3; solving under {len(S)} selector assumptions", flush=True)
with Solver(name="cadical195", bootstrap_with=F) as sv:
    r = sv.solve(assumptions=[sel[c] for c in S])
    dt = time.time() - t0
    if r:
        print(f"SATISFIABLE ({dt:.0f}s): the closed gadget would NOT force the pair - contradicts Polymath16, check the encoding!", flush=True)
    else:
        core = sv.get_core() or []
        inv = {v: c for c, v in sel.items()}
        Sc = sorted(inv[v] for v in core if v in inv)
        angs = sorted(PC.ANG[c] for c in Sc)
        span = None
        if angs:
            gaps = [((angs[(i + 1) % len(angs)] - angs[i]) % 360) for i in range(len(angs))]
            span = 360 - max(gaps) if len(angs) > 1 else 0
        print(f"UNSAT ({dt:.0f}s): the pair is forced; the proof used {len(Sc)} circle points at {angs} "
              f"(smallest arc containing them: {span} deg; < 111.5 would give r5 < 1 after re-proof)", flush=True)
        open(out, "w").write("".join(" ".join(map(str, c)) + "\n" for c in Sc))
print("RESULT written", out)
