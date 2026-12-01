"""
B*(S) = WF(S) AND NOTFLIP(K) as one CNF (1 Dec 2026), for a direct attack by a single solver.

WF(S): open 4H4 + the circle points S, colour(0,0) = 0, colour(8/9,0) = 1 (exactly tools/wa_flip_core.wa_formula).
NOTFLIP(K): exact colours on K and, for all 144 (prime, c, permutation) triples, K is not flip (tools/wa_core_rigidity).
With the certified flip half for (S, K) (tools/flip_hyp_min.py), B*(S) UNSAT means S FORCES the pair, so r5 < 1.

Usage: python -I tools/bstar_cnf.py OUT.cnf --angles a,b,... --core-file runs/mono/flip_hyp/seed11/Qmin_*.txt
"""
import argparse, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import pair_cegar as PC, f4_colouring as F4
from flip_model import components
from wa_core_rigidity import notflip_clauses
from wa_flip_core import wa_formula


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--angles", required=True)
    ap.add_argument("--core-file", required=True)
    a = ap.parse_args()
    O, S, n, m, E, F = wa_formula([float(t) for t in a.angles.split(",")])
    adj = [[] for _ in range(n)]
    for i, j in PC.EDGES: adj[i].append(j); adj[j].append(i)
    R = np.array([F4.residues(p) for p in O], dtype=np.int64)
    comps = {(w, c): components(n, R, adj, w, c) for w in (0, 1) for c in (1, 2, 3)}
    K = sorted({int(l.split()[0]) for l in open(a.core_file) if l.strip() and not l.startswith("#")})
    cls, top, ndv = notflip_clauses(K, R, comps, 4 * m)
    allc = F + cls
    with open(a.out, "w") as f:
        f.write(f"p cnf {max(top, 4 * m)} {len(allc)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in allc))
    print(f"wrote {a.out}: {m} points, |K| = {len(K)}, {len(F)} window clauses + {len(cls)} NOTFLIP clauses "
          f"({ndv} component variables)")


if __name__ == "__main__":
    main()
