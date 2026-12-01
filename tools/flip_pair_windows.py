"""
Flip-family separation for any target pair (centre, y), over all windows of a given arc length (1 Dec 2026).
Same model as tools/flip_model.py (one boolean per component of the residue-c subgraph of open 4H4, both primes, all c;
centre colour free; every window point avoids its ring's colours, the centre's colour and its circle neighbours), with
the target y in place of (8/9, 0). For each window: SEPARABLE (some flip colouring separates the pair, so the window
cannot force it) or NO-FLIP (no flip colouring separates: a candidate for forcing, as W10 is for (8/9, 0)).
Usage: python -I tools/flip_pair_windows.py TARGET_INDEX ARC_DEGREES
"""
import itertools, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import f4_colouring as F4, law_local as LL, pair_cegar as PC, orbit_law as OL
from flip_model import components
from pysat.solvers import Solver

ti = int(sys.argv[1]); arc = float(sys.argv[2])
O, n, SP, nb, adj = LL.setup()
R = np.array([F4.residues(p) for p in O], dtype=np.int64)
comps = {(w, c): components(n, R, adj, w, c) for w in (0, 1) for c in (1, 2, 3)}
spokes = sorted(SP, key=lambda q: OL.EA[q])
seen = set(); results = []
for q0 in spokes:
    lo = OL.EA[q0]
    W = sorted([q for q in SP if (OL.EA[q] - lo) % 360 < arc - 1e-9], key=lambda q: (OL.EA[q] - lo) % 360)
    key = tuple(sorted(W))
    if key in seen:
        continue
    seen.add(key)
    ring = {q: [i for i in nb[q] if i != PC.Z0] for q in W}
    cc = [(a, b) for a, b in itertools.combinations(W, 2) if abs(((OL.EA[a] - OL.EA[b]) % 360) - 60) < 1e-6
          or abs(((OL.EA[b] - OL.EA[a]) % 360) - 60) < 1e-6]
    sep = False
    for (w, c), comp in comps.items():
        used = sorted({comp[i] for q in W for i in ring[q]} | {comp[ti]})
        fv = {k: t + 1 for t, k in enumerate(used)}; top = len(used)
        X = [top + 1 + k for k in range(4)]; top += 4
        Y = {q: [top + 1 + 4 * t + k for k in range(4)] for t, q in enumerate(W)}; top += 4 * len(W)
        cls = [X[:]] + [[-X[a], -X[b]] for a, b in itertools.combinations(range(4), 2)]
        for q in W:
            cls += [Y[q][:]] + [[-Y[q][a], -Y[q][b]] for a, b in itertools.combinations(range(4), 2)]
            cls += [[-Y[q][k], -X[k]] for k in range(4)]
            for i in ring[q]:
                f, r0 = fv[comp[i]], int(R[i, w])
                cls += [[f, -Y[q][r0]], [-f, -Y[q][r0 ^ c]]]
        for a, b in cc:
            cls += [[-Y[a][k], -Y[b][k]] for k in range(4)]
        fp, rp = fv[comp[ti]], int(R[ti, w])
        cls += [[fp, -X[rp]], [-fp, -X[rp ^ c]]]
        with Solver(name="cadical195", bootstrap_with=cls) as S:
            if S.solve():
                sep = True; break
    results.append((OL.EA[W[0]], OL.EA[W[-1]], len(W), sep))
    print(f"window {OL.EA[W[0]]:.1f}..{OL.EA[W[-1]]:.1f} ({len(W)} circle points): {'SEPARABLE' if sep else 'NO-FLIP'}", flush=True)
print(f"RESULT: {sum(1 for r in results if not r[3])} of {len(results)} windows of arc < {arc} deg have no separating flip colouring")
