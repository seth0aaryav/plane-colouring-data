"""
Reduce 'a window W of circle points forces the pair' to a minimal list of LEMMAS about the punctured gadget G'
(open 4H4 without its isolated centre), using the natural colours nu(q) (30 Nov 2026).

Lemma types (each one says: G' plus one or two new vertices with the given neighbourhoods is NOT 4-colourable):
  P(q)        nu(q) != colour(p)                 [new vertex z ~ ring(q), z forced to p's colour: edges p-ring(q)]
  D(a,b)      nu(a) != nu(b)                     [z ~ ring(a) u ring(b)]
  S(a,b)      nu(a) == nu(b)                     [z ~ ring(a), z' ~ ring(b), z ~ z']
  H(a,b,c)    nu(a), nu(b), nu(c) not all equal  [z ~ ring(a) u ring(b) u ring(c)]  (alternate points of a hexagon)
plus the ring fact R(q): ring(q) uses at least 3 colours (so q is forced to nu(q)).
Only relations that hold in EVERY known colouring are offered. The model is a CSP on the 54 natural colours with the
p-colour distinguished; W is forced iff no CSP solution misses a non-p colour on W. A deletion-minimal core of the
lemmas is reported for the windows with the smallest cores.
Usage: python -I tools/nu_lemmas.py [--len 10,11]
"""
import itertools, collections, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import pair_cegar as PC, orbit_law as OL
from pysat.solvers import Solver

SP = sorted(PC.SPOKES, key=lambda q: OL.EA[q]); A = [OL.EA[q] for q in SP]; K = [OL.kof[q] for q in SP]
nu = np.load(os.path.join(ROOT, "runs/mono/nu_table.npy")); N, M = nu.shape
v = lambda q, c: 4 * q + c + 1                                     # colour 3 is p's colour, 0..2 the others
def span(idx):
    ang = sorted(A[i] for i in idx); gaps = [(ang[(t + 1) % len(ang)] - ang[t]) % 360 for t in range(len(ang))]
    return 360 - max(gaps)
def lemmas():
    L = {}
    for q in range(N):
        if np.all(nu[q] != 1):                                     # data colours: 1 is p's colour after normalisation
            L[("P", q)] = [[-v(q, 3)]]
    for a, b in itertools.combinations(range(N), 2):
        if np.all(nu[a] != nu[b]):
            L[("D", a, b)] = [[-v(a, c), -v(b, c)] for c in range(4)]
        if np.all(nu[a] == nu[b]):
            L[("S", a, b)] = [[-v(a, c), v(b, c)] for c in range(4)]
    hexes = collections.defaultdict(list)
    for i in range(N): hexes[K[i]].append(i)
    for k, H in hexes.items():
        H = sorted(H, key=lambda i: A[i])
        for T in (H[0::2], H[1::2]):
            if all(len({int(nu[t][r]) for t in T}) > 1 for r in range(M)):
                L[("H",) + tuple(T)] = [[-v(t, c) for t in T] for c in range(4)]
    return L
def core_for(W, L):
    keys = list(L); sel = {k: 4 * N + 1 + i for i, k in enumerate(keys)}
    cls = [[v(q, c) for c in range(4)] for q in range(N)]
    cls += [[-v(q, a), -v(q, b)] for q in range(N) for a, b in itertools.combinations(range(4), 2)]
    for k in keys:
        cls += [c + [-sel[k]] for c in L[k]]
    cls += [[-v(q, 2)] for q in W]                                 # W misses the non-p colour 2 (colour symmetry)
    with Solver(name="cadical195", bootstrap_with=cls) as S:
        if S.solve(assumptions=[sel[k] for k in keys]):
            return None
        core = [k for k in keys if sel[k] in set(S.get_core())]
        i = 0
        while i < len(core):                                       # deletion-based minimisation
            trial = core[:i] + core[i + 1:]
            if not S.solve(assumptions=[sel[k] for k in trial]):
                core = [k for k in trial if sel[k] in set(S.get_core())] if S.get_core() else trial
            else:
                i += 1
        return core
def show(k):
    t = k[0]; pts = ", ".join(f"{A[i]:.1f}" for i in k[1:])
    return f"{t}({pts})"
def main():
    lens = [int(x) for x in sys.argv[sys.argv.index("--len") + 1].split(",")] if "--len" in sys.argv else [10, 11]
    L = lemmas()
    print(f"{M} colourings; candidate lemmas: " + ", ".join(f"{t}: {sum(1 for k in L if k[0] == t)}" for t in "PDSH"))
    best = []
    for Ln in lens:
        for s in range(N):
            W = tuple((s + t) % N for t in range(Ln))
            c = core_for(W, L)
            if c is not None:
                best.append((len(c), span(W), W, c))
    best.sort(key=lambda x: (x[0], x[1]))
    for n_, sp, W, c in best[:6]:
        types = collections.Counter(k[0] for k in c)
        print(f"window {A[W[0]]:.1f}..{A[W[-1]]:.1f} ({len(W)} points, span {sp:.1f} deg): {n_} lemmas {dict(types)}")
    n_, sp, W, c = best[0]
    print("\nminimal lemma list for the best window:")
    for k in sorted(c):
        print("  ", show(k))
    with open(os.path.join(ROOT, "runs/mono/nu_lemma_list.txt"), "w") as f:
        f.write(f"window {[round(A[i], 1) for i in W]} span {sp:.1f}\n" + "\n".join(show(k) for k in sorted(c)) + "\n")
if __name__ == "__main__":
    main()
