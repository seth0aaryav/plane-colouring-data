"""
Flip model for W_A (30 Nov 2026, from idea 113).

THEOREM (elementary): let rho = reduction modulo a prime P above 2 (into F_4) and c in F_4 minus {0}. Flipping the colours
x -> x + c on any union of connected components of the "residue-c subgraph" (edges whose unit vector u has rho(u) = c)
of the arithmetic colouring of G' (open 4H4 minus its centre) gives again a PROPER colouring of G': an edge inside a
component keeps its colour difference, an edge between a flipped and an unflipped point has rho(u) != c, so its colour
difference rho(u) + c is non-zero. All 207 colourings found by the W_A search are this, up to ~1.2% defects.
This tool searches the WHOLE flip family (one boolean per component, both primes, all three c) for a separating
colouring of open 4H4 + W_A: centre colour x != colour(p), every W_A circle point gets a colour outside its ring's
colours and x, neighbouring circle points differ. A hit is turned into an explicit colouring and checked on every edge.
Usage: python -I tools/flip_model.py [--window a,b]   (degrees; default W_A = 307.1..120.0)
"""
import itertools, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import f4_colouring as F4, law_local as LL, pair_cegar as PC, orbit_law as OL
from pysat.solvers import Solver


def components(n, R, adj, w, c):
    parent = list(range(n))
    def f(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for i in range(n):
        for j in adj[i]:
            if j > i and (R[i, w] ^ R[j, w]) == c:
                a, b = f(i), f(j)
                if a != b: parent[a] = b
    return [f(x) for x in range(n)]


def main():
    win = [float(t) for t in sys.argv[sys.argv.index("--window") + 1].split(",")] if "--window" in sys.argv else [307.05, 120.05]
    O, n, SP, nb, adj = LL.setup()
    R = np.array([F4.residues(p) for p in O], dtype=np.int64)
    RS = {q: F4.residues(q) for q in SP}
    lo, hi = win
    W = sorted([q for q in SP if (OL.EA[q] >= lo or OL.EA[q] <= hi) if lo > hi] if lo > hi else
               [q for q in SP if lo <= OL.EA[q] <= hi], key=lambda q: OL.EA[q])
    ring = {q: [i for i in nb[q] if i != PC.Z0] for q in W}
    cc = [(a, b) for a, b in itertools.combinations(W, 2) if abs(((OL.EA[a] - OL.EA[b]) % 360) - 60) < 1e-6
          or abs(((OL.EA[b] - OL.EA[a]) % 360) - 60) < 1e-6]
    print(f"window {OL.EA[W[0]]:.1f}..{OL.EA[W[-1]]:.1f}: {len(W)} circle points, {len(cc)} circle-circle edges", flush=True)
    found = False
    for w in (0, 1):
        for c in (1, 2, 3):
            comp = components(n, R, adj, w, c)
            used = sorted({comp[i] for q in W for i in ring[q]} | {comp[PC.Z1]})
            fv = {k: t + 1 for t, k in enumerate(used)}; top = len(used)
            X = [top + 1 + k for k in range(4)]; top += 4                       # centre colour (one-hot)
            Y = {q: [top + 1 + 4 * t + k for k in range(4)] for t, q in enumerate(W)}; top += 4 * len(W)
            cls = [X[:]] + [[-X[a], -X[b]] for a, b in itertools.combinations(range(4), 2)]
            for q in W:
                cls += [Y[q][:]] + [[-Y[q][a], -Y[q][b]] for a, b in itertools.combinations(range(4), 2)]
                cls += [[-Y[q][k], -X[k]] for k in range(4)]                     # q is adjacent to the centre
                for i in ring[q]:                                               # q differs from each ring point
                    f, r0 = fv[comp[i]], int(R[i, w])
                    cls += [[f, -Y[q][r0]], [-f, -Y[q][r0 ^ c]]]
            for a, b in cc:
                cls += [[-Y[a][k], -Y[b][k]] for k in range(4)]
            fp, rp = fv[comp[PC.Z1]], int(R[PC.Z1, w])                           # centre colour != colour(p)
            cls += [[fp, -X[rp]], [-fp, -X[rp ^ c]]]
            with Solver(name="cadical195", bootstrap_with=cls) as S:
                r = S.solve(); mdl = set(l for l in S.get_model() if l > 0) if r else None
            print(f"  prime {'P' if w == 0 else 'P2'}, c = {c}: {len(used)} components touch the rings or p -> "
                  f"{'SEPARATING COLOURING FOUND' if r else 'no separating colouring in this flip family'}", flush=True)
            if r:
                flip = {k: (fv[k] in mdl) for k in used}
                col = [int(R[i, w]) ^ (c if flip.get(comp[i], False) else 0) for i in range(n)]
                col[PC.Z0] = next(k for k in range(4) if X[k] in mdl)
                yq = {q: next(k for k in range(4) if Y[q][k] in mdl) for q in W}
                bad = sum(1 for i in range(n) for j in adj[i] if j > i and col[i] == col[j])
                bad += sum(1 for q in W for i in nb[q] if yq[q] == col[i]) + sum(1 for a, b in cc if yq[a] == yq[b])
                sep = col[PC.Z0] != col[PC.Z1]
                print(f"    explicit colouring: monochromatic edges {bad}; centre colour {col[PC.Z0]}, p colour {col[PC.Z1]}, separated: {sep}", flush=True)
                out = os.path.join(ROOT, f"runs/mono/flip_model_{'P' if w == 0 else 'P2'}_c{c}_sep.txt")
                open(out, "w").write(" ".join(map(str, col)) + "\n" + " ".join(f"{OL.EA[q]:.1f}:{yq[q]}" for q in W) + "\n")
                found = found or (bad == 0 and sep)
    print("RESULT: " + ("flip family contains a VERIFIED separating colouring - check on the complete graph next" if found
                        else "no separating colouring of open 4H4 + this window in the flip family"), flush=True)


if __name__ == "__main__":
    main()
