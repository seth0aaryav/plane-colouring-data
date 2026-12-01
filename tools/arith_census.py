"""
Arithmetic colourings of the Parts ring (30 Nov 2026, idea 113).

Every point of every Minkowski sum nH_m (any n, any m) lies in the ring R = Z[w, e^{i phi}, 1/6] inside
K = Q(sqrt(-3), sqrt(33)), where w = (1 + sqrt(-3))/2 and e^{i phi} = (sqrt(33) + sqrt(-3))/6, and every unit
vector of H_m is one of g(k, j) = e^{i k phi} w^j. For N coprime to 6 the reduction R -> R/N R = Z_N[a, b]/(a^2 = 33,
b^2 = -3) is a ring homomorphism, and unit vectors are units of the ring, so they never reduce to 0. Hence a proper
colouring of the finite Cayley graph Cay(R/N, {g(k, j) mod N}) pulls back to a proper PERIODIC colouring of the
unit-distance graph on all of R (with respect to these unit vectors) - of every nH_m at once.
This tool builds the quotient graph and asks (a) for a linear colouring x -> lambda(x) mod N, (b) a SAT solver for a
c-colouring. A c-colouring found here is checked edge by edge and saved.
Usage: python -I tools/arith_census.py N COLOURS [--m M]     (M = largest |k|; default: all k, i.e. every H_m)
"""
import itertools, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
from pysat.solvers import Solver


def ring(N):
    def mul(x, y):
        return ((x[0]*y[0] + 33*x[1]*y[1] - 3*x[2]*y[2] - 99*x[3]*y[3]) % N,
                (x[0]*y[1] + x[1]*y[0] - 3*(x[2]*y[3] + x[3]*y[2])) % N,
                (x[0]*y[2] + x[2]*y[0] + 33*(x[1]*y[3] + x[3]*y[1])) % N,
                (x[0]*y[3] + x[3]*y[0] + x[1]*y[2] + x[2]*y[1]) % N)
    inv = lambda t: pow(t, -1, N)
    w = tuple(v * inv(2) % N for v in (1, 0, 1, 0))                 # (1 + b)/2
    e = tuple(v * inv(6) % N for v in (0, 1, 1, 0))                 # (a + b)/6
    ebar = tuple(v * inv(6) % N for v in (0, 1, -1, 0))             # (a - b)/6 = e^{-i phi}
    one = (1, 0, 0, 0)
    assert mul(e, ebar) == one
    w6 = one
    for _ in range(6): w6 = mul(w6, w)
    assert w6 == one
    return mul, w, e, ebar, one


def generators(N, m=None):
    mul, w, e, ebar, one = ring(N)
    G = set(); cur_p, cur_n = one, one; k = 0
    while True:
        new = False
        for base in (cur_p, cur_n):
            x = base
            for j in range(6):
                if x not in G: G.add(x); new = True
                x = mul(x, w)
        k += 1
        if (m is not None and k > m) or (m is None and not new and k > 1): break
        cur_p, cur_n = mul(cur_p, e), mul(cur_n, ebar)
    assert (0, 0, 0, 0) not in G
    return sorted(G)


def main():
    N, c = int(sys.argv[1]), int(sys.argv[2])
    m = int(sys.argv[sys.argv.index("--m") + 1]) if "--m" in sys.argv else None
    G = generators(N, m)
    V = list(itertools.product(range(N), repeat=4)); idx = {v: i for i, v in enumerate(V)}
    add = lambda x, g: tuple((a + b) % N for a, b in zip(x, g))
    print(f"N = {N}: quotient ring has {len(V)} elements; unit vectors of H_{'all' if m is None else m} reduce to {len(G)} "
          f"distinct generators (degree {len(G)})", flush=True)
    lin = [l for l in itertools.product(range(N), repeat=4) if any(l)
           and all(sum(a * b for a, b in zip(l, g)) % N for g in G)]
    print(f"  linear maps x -> <l, x> mod {N} that are proper {N}-colourings: {len(lin)}" + (f", e.g. l = {lin[0]}" if lin else ""), flush=True)
    t = time.time(); x = lambda i, col: c * i + col + 1
    cls = [[x(i, col) for col in range(c)] for i in range(len(V))]
    for v in V:
        i = idx[v]
        for g in G:
            j = idx[add(v, g)]
            if j > i: cls += [[-x(i, col), -x(j, col)] for col in range(c)]
    cls.append([x(0, 0)])
    with Solver(name="cadical195", bootstrap_with=cls) as S:
        r = S.solve(); model = S.get_model() if r else None
    print(f"  {c}-colourable according to CaDiCaL: {r}   ({time.time() - t:.0f}s)", flush=True)
    if r:
        pos = {l for l in model if l > 0}
        col = [next(k for k in range(c) if x(i, k) in pos) for i in range(len(V))]
        bad = sum(1 for v in V for g in G if col[idx[v]] == col[idx[add(v, g)]])
        tag = "all" if m is None else str(m)
        out = os.path.join(ROOT, f"runs/mono/arith_N{N}_m{tag}_{c}colouring.txt")
        open(out, "w").write(" ".join(map(str, col)) + "\n")
        print(f"  checked edge by edge: monochromatic (vertex, generator) pairs = {bad}; colour class sizes "
              f"{sorted(col.count(k) for k in range(c))}; saved {os.path.relpath(out, ROOT)}", flush=True)


if __name__ == "__main__":
    main()
