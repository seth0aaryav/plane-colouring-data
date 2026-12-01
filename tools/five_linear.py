"""
Linear 5-colourings of the lattice of a 5-chromatic unit-distance graph (1 Dec 2026, brainstorm idea 1: the 5-colour
analogue of the mod-P theory of Parts' lattice, aimed at an explicit 6-chromatic graph).

The graph's points (tools/udg.py format: 16 integers over 96 in the basis 1, s3, s5, s15, s11, s33, s55, s165 for x
and for y) are joined at distance exactly 1. D = the set of edge vectors (differences of adjacent points, both signs).
The lattice L = Z-span of D contains all differences of points of the (connected) graph, so the Cayley graph of L with
generators D contains the 5-chromatic graph and is NOT 4-colourable. A LINEAR 5-colouring is a Z-linear map
l: Z^16 -> Z/5 (on the 16 coordinates) with l(d) != 0 for every d in D; x -> l(x) is then a proper 5-colouring of the
whole Cayley graph. This script searches for such maps with a SAT solver (one-hot coefficients, chained sums mod 5),
reports how many directions there are, the rank of L, and all linear colourings up to scaling (at most --max).
Usage: python -I tools/five_linear.py POINTS [--max 50]
"""
import itertools, sys, time
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import numpy as np
import udg
from pysat.solvers import Solver


def rank_mod(vectors, p):
    M = [list(v) for v in vectors]; r = 0; cols = len(M[0]) if M else 0
    for c in range(cols):
        piv = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        r += 1
    return r


def main():
    path = sys.argv[1]; mx = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 50
    A = udg.load_points(path); E = udg.unit_edges(A)
    Dset = set()
    for i, j in E:
        d = tuple(int(t) for t in (A[j] - A[i])); Dset.add(d); Dset.add(tuple(-t for t in d))
    D = sorted(Dset)
    rq = np.linalg.matrix_rank(np.array(D, dtype=float))
    print(f"{path}: {len(A)} points, {len(E)} edges, {len(D)} edge vectors (both signs); rank over Q {rq}, "
          f"rank mod 5 {rank_mod(D, 5)}", flush=True)
    n = 16
    L = [[1 + 5 * i + v for v in range(5)] for i in range(n)]                # l_i = v
    top = 5 * n
    cls = []
    for i in range(n):
        cls.append(L[i][:]); cls += [[-L[i][a], -L[i][b]] for a, b in itertools.combinations(range(5), 2)]
    for d in [d for d in D if d > tuple(-t for t in d)]:              # one of each +- pair: l(-d) = -l(d)
        prev = None
        for i in range(n):
            cur = [top + 1 + v for v in range(5)]; top += 5
            cls.append(cur[:]); cls += [[-cur[a], -cur[b]] for a, b in itertools.combinations(range(5), 2)]
            for b in range(5):
                term = (b * d[i]) % 5
                if prev is None:
                    cls.append([-L[i][b], cur[term]])
                else:
                    for a in range(5):
                        cls.append([-prev[a], -L[i][b], cur[(a + term) % 5]])
            prev = cur
        cls.append([-prev[0]])                                             # l(d) != 0
    sv = Solver(name="cadical195", bootstrap_with=cls)
    found = []; t0 = time.time()
    while len(found) < mx and sv.solve():
        m = set(l for l in sv.get_model() if l > 0)
        l = [next(v for v in range(5) if L[i][v] in m) for i in range(n)]
        found.append(l)
        for k in range(1, 5):                                              # block l and its scalar multiples
            sv.add_clause([-L[i][(k * l[i]) % 5] for i in range(n)])
    print(f"linear 5-colourings found (up to scaling): {len(found)}{' (search stopped at --max)' if len(found) >= mx else ' (complete)'} "
          f"in {time.time() - t0:.1f}s", flush=True)
    for l in found[:5]:
        print("  l =", l)
    print("RESULT:", "a linear 5-colouring EXISTS" if found else "NO linear 5-colouring of this lattice", flush=True)


if __name__ == "__main__":
    main()
