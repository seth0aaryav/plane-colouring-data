"""
Spindle two copies of a mono-pair gadget and check the union from scratch (the Polymath16 construction).

Input: a gadget point file in the 4H4 format (x = (x1 + x3 sqrt3 + x11 sqrt11 + x33 sqrt33)/2592, same for y) that
contains (0,0) and (8/9,0) and is claimed to force them to share a colour. Copy 2 is copy 1 rotated about the origin
by theta = 2 arcsin(9/16): cos theta = 47/128, sin theta = 45 sqrt7/128, so (8/9,0) and its image are exactly 1 apart.

Every claim about the union is decided here in exact arithmetic in Q(sqrt3, sqrt7, sqrt11) (8 basis elements,
common denominator 2592 * 128):
  * the points (copy 1, copy 2, merged where equal) and that the two terminals are at distance exactly 1;
  * strict containment |p| < R for the given rational R (rigorous rational bounds on the square roots);
  * ALL unit-distance pairs: every pair of points is screened in floating point (chunked, all n^2/2 pairs - not a
    lookup), each candidate within 1e-9 of distance 1 is decided exactly - so unintended cross-copy edges are found;
  * a proper 5-colouring of the whole union (SAT, then checked edge by edge), saved;
  * the 4-colouring formula (one triangle fixed) is written for CaDiCaL, Kissat and a DRAT proof check.

Usage: python -I tools/union4h4.py GADGET.txt R OUTDIR [T]     (disk centre c = T e^{i theta/2}; default T = 0)
"""
import json, os, sys, time
from fractions import Fraction
from math import isqrt
import numpy as np

PR = (3, 7, 11)
NB = 8
DEN0, ROT = 2592, 128
DEN = DEN0 * ROT
RAD = [int(np.prod([p for i, p in enumerate(PR) if m >> i & 1])) for m in range(NB)]
COEF = [[int(np.prod([p for i, p in enumerate(PR) if (a & b) >> i & 1])) for b in range(NB)] for a in range(NB)]
MAP4 = {0: 0b000, 1: 0b001, 2: 0b100, 3: 0b101}          # basis 1, s3, s11, s33 of the gadget file -> bitmask over (3,7,11)


def mul(x, y):
    v = [0] * NB
    for a in range(NB):
        if x[a]:
            for b in range(NB):
                if y[b]:
                    v[a ^ b] += x[a] * y[b] * COEF[a][b]
    return v


def sqn(p):
    """DEN^2 |p|^2 as an exact element."""
    x, y = p[:NB], p[NB:]
    return [u + w for u, w in zip(mul(x, x), mul(y, y))]


_RB = None


def bounds(e, scale):
    global _RB
    if _RB is None:
        K = 10 ** 40
        _RB = [(Fraction(isqrt(r * K * K), K), Fraction(isqrt(r * K * K) + 1, K)) for r in RAD]
    lo = hi = Fraction(0)
    for c, (l, h) in zip(e, _RB):
        lo += c * (l if c >= 0 else h); hi += c * (h if c >= 0 else l)
    return lo / scale, hi / scale


def is_one(e):
    return e == [DEN * DEN] + [0] * (NB - 1)


def floats(P):
    s = np.sqrt(np.array(RAD, dtype=np.float64))
    P = np.asarray(P, dtype=np.float64)
    return np.stack([P[:, :NB] @ s, P[:, NB:] @ s], 1) / DEN


def main():
    gf, R, out = sys.argv[1], Fraction(sys.argv[2]), sys.argv[3]
    T = Fraction(sys.argv[4]) if len(sys.argv) > 4 else Fraction(0)    # disk centre c = T e^{i theta/2} (lens gadgets)
    os.makedirs(out, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)
    G = [list(map(int, l.split())) for l in open(gf) if l.strip() and not l.startswith("#")]
    def embed(r):
        x = [0] * NB; y = [0] * NB
        for k in range(4):
            x[MAP4[k]] = r[k] * ROT; y[MAP4[k]] = r[4 + k] * ROT
        return x + y
    C1 = [embed(r) for r in G]
    c = [47] + [0] * (NB - 1); s = [0] * NB; s[0b010] = 45          # over 128
    def rot(p):
        x, y = [v // ROT for v in p[:NB]], [v // ROT for v in p[NB:]]  # back to over 2592, then times (c + i s)/128
        xs, ys = mul(x, c), mul(y, s); xs2, yc = mul(x, s), mul(y, c)
        return [a - b for a, b in zip(xs, ys)] + [a + b for a, b in zip(xs2, yc)]
    C2 = [rot(p) for p in C1]
    t1 = embed([2304, 0, 0, 0, 0, 0, 0, 0]); t2 = rot(t1); o = [0] * (2 * NB)
    assert t1 in C1 and o in C1, "gadget must contain (0,0) and (8/9,0)"
    d = [a - b for a, b in zip(t1, t2)]
    assert is_one(sqn(d)), "terminals are not exactly 1 apart"
    pts, idx = [], {}
    for p in C1 + C2:
        k = tuple(p)
        if k not in idx:
            idx[k] = len(pts); pts.append(p)
    n = len(pts); shared = len(C1) + len(C2) - n
    log(f"gadget {len(C1)} points; union {n} points (the copies share {shared} point(s)); terminals exactly 1 apart: True")
    R2 = R * R
    cx = T * Fraction(5 * DEN, 16); cy = T * Fraction(9 * DEN, 16)      # c = T (5 sqrt7/16, 9/16)
    assert cx.denominator == 1 and cy.denominator == 1, "T must be a multiple of 1/32"
    cvec = [0] * NB + [0] * NB; cvec[0b010] = int(cx); cvec[NB] = int(cy)
    inside = all(bounds(sqn([a - b for a, b in zip(p, cvec)]), DEN * DEN)[1] < R2 for p in pts)
    F = floats(pts); cf = np.array([float(T) * 5 * 7 ** 0.5 / 16, float(T) * 9 / 16])
    rmax = float(np.hypot(*(F - cf).T).max())
    log(f"strictly inside the open disk centre c = {T} e^(i theta/2) = ({cf[0]:.6f}, {cf[1]:.6f}), radius {R} (exact): {inside}; max |p - c| = {rmax:.9f}")
    E = []
    B = 200
    for i0 in range(0, n, B):
        Fi = F[i0:i0 + B]
        d2 = ((Fi[:, None, :] - F[None, :, :]) ** 2).sum(-1)
        ii, jj = np.nonzero(np.abs(d2 - 1) < 1e-9)
        for a_, b_ in zip(ii.tolist(), jj.tolist()):
            i, j = i0 + a_, b_
            if j > i and is_one(sqn([u - v for u, v in zip(pts[i], pts[j])])):
                E.append((i, j))
    n1 = len(C1)
    i1 = {idx[tuple(p)] for p in C1}; i2 = {idx[tuple(p)] for p in C2}
    cross = sum(1 for i, j in E if (i in i1) != (j in i1) and not (i in i1 and i in i2) and not (j in i1 and j in i2))
    t1i, t2i = idx[tuple(t1)], idx[tuple(t2)]
    log(f"exact unit edges: {len(E)} (all n^2/2 pairs screened); cross-copy edges: {cross}; terminal edge present: {(min(t1i, t2i), max(t1i, t2i)) in set(E)}")
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    best, tri = -1, None
    for i, j in E:
        for k in adj[i] & adj[j]:
            sc = len(adj[i]) + len(adj[j]) + len(adj[k])
            if sc > best:
                best, tri = sc, (i, j, k)
    cnf = [[4 * v + q + 1 for q in range(4)] for v in range(n)] + [[-(4 * i + q + 1), -(4 * j + q + 1)] for i, j in E for q in range(4)]
    cnf += [[4 * v + q + 1] for q, v in enumerate(tri)]
    with open(os.path.join(out, "union4col.cnf"), "w") as f:
        f.write(f"p cnf {4 * n} {len(cnf)}\n" + "".join(" ".join(map(str, cl)) + " 0\n" for cl in cnf))
    from pysat.solvers import Solver
    cnf5 = [[5 * v + q + 1 for q in range(5)] for v in range(n)] + [[-(5 * i + q + 1), -(5 * j + q + 1)] for i, j in E for q in range(5)]
    with Solver(name="cadical195", bootstrap_with=cnf5) as sv:
        five = sv.solve(); col = None
        if five:
            m = {l for l in sv.get_model() if l > 0}
            col = [next(q for q in range(5) if 5 * v + q + 1 in m) for v in range(n)]
            five = all(col[i] != col[j] for i, j in E)
    with open(os.path.join(out, "union_points.txt"), "w") as f:
        f.write(f"# basis 1,s3,s7,s21,s11,s33,s77,s231 (bitmask over 3,7,11); x = sum x_m b_m / {DEN}, then the same 8 for y\n")
        f.write("".join(" ".join(map(str, p)) + "\n" for p in pts))
    with open(os.path.join(out, "union_edges.txt"), "w") as f:
        f.write("".join(f"{i} {j}\n" for i, j in E))
    if col:
        with open(os.path.join(out, "union_colouring5.txt"), "w") as f:
            f.write("\n".join(map(str, col)) + "\n")
    json.dump({"gadget": gf, "R": str(R), "centre_T": str(T), "points": n, "edges": len(E), "cross_copy_edges": cross, "inside_open_disk": inside,
               "max_radius": rmax, "five_colouring_proper": bool(five), "triangle": list(tri), "theta": "2 arcsin(9/16)"},
              open(os.path.join(out, "union_manifest.json"), "w"), indent=1)
    log(f"5-colouring found and checked proper: {bool(five)}; wrote union4col.cnf ({4 * n} variables, {len(cnf)} clauses) - "
        "next: CaDiCaL + Kissat on it, and tools/drat_check.py for a checked proof")


if __name__ == "__main__":
    main()
