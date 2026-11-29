"""
Exact re-check of a "pair NOT forced" answer of a mono-pair formula (tools/monopair.py / monopair_den.py).

monopair builds edges from unit-vector types seen at sampled points. A missed type would drop edges, so a colouring
of the formula might not be a colouring of the real unit-distance graph. This tool removes that gap:
  1. FULL = the whole point set (before peeling), e.g. runs/mono/4H4_open1.txt (8 integers per line over den).
  2. Exact edges from every unit-vector type of the formula (differences of its edges, each checked |u|^2 = 1 exactly)
     applied to every point of FULL; then COMPLETENESS: for every point, the number of points at floating-point
     distance within 1e-6 of 1 (k-d tree annulus count) must equal its number of exact unit neighbours. Points where it
     does not are examined pair by pair (exact |p - q|^2 = 1 test); any new exact edge is added.
  3. The model's colouring (first true colour of each vertex of the formula's point file, mapped by coordinates) is
     extended greedily to the points that were peeled, and the whole colouring is checked on EVERY exact edge;
     (0,0) must have colour 0 and, unless --no-far, (8/9, 0) colour 1.
Prints RESULT: VERIFIED only if all of this holds. With --centre-screen it also lists which points y with
1/2 <= |y| < 1 the final colouring separates from the centre (saved to OUT.sep, one index of FULL per line).
Usage: python -I tools/edge_complete_check.py FULL.txt FORMULA_POINTS.txt FORMULA.cnf MODEL [--no-far] [--sep OUT]
"""
import argparse, math, os, re, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.spatial import cKDTree
import monopair as M


def read_pts(f):
    den = None
    P = []
    for l in open(f):
        if l.startswith("#"):
            m = re.search(r"\)\s*/\s*(\d+)", l)
            if m and den is None:
                den = int(m.group(1))
            continue
        if l.strip():
            P.append(tuple(map(int, l.split())))
    return P, den


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("full"); ap.add_argument("fpoints"); ap.add_argument("cnf"); ap.add_argument("model")
    ap.add_argument("--no-far", action="store_true"); ap.add_argument("--sep", default=None)
    ap.add_argument("--workers", type=int, default=2); ap.add_argument("--den", type=int, default=None); ap.add_argument("--save", default=None)
    a = ap.parse_args(); t0 = time.time()
    FULL, den = read_pts(a.full); Q, den2 = read_pts(a.fpoints)
    if den is None and a.den: den = a.den
    if den2 is None and a.den: den2 = a.den
    assert den and den == den2, f"denominators {den} / {den2}"
    D2 = [den * den, 0, 0, 0]
    unit = lambda d: M.sq_norm_num(d) == D2
    s = np.array([1, math.sqrt(3), math.sqrt(11), math.sqrt(33)])
    A = np.array(FULL, dtype=np.float64)
    F = np.stack([A[:, :4] @ s, A[:, 4:] @ s], axis=1) / den
    n = len(FULL); idx = {p: i for i, p in enumerate(FULL)}
    # unit types from the formula's own edges
    U = set()
    for l in open(a.cnf):
        t = l.split()
        if len(t) == 3 and t[0][0] == "-" and t[1][0] == "-":
            x, y = -int(t[0]) - 1, -int(t[1]) - 1
            if x % 4 == 0 and y % 4 == 0:
                d = tuple(p - q for p, q in zip(Q[y // 4], Q[x // 4]))
                if d not in U:
                    assert unit(d), "formula edge that is not a unit vector"
                    U.add(d); U.add(tuple(-c for c in d))
    adj = [set() for _ in range(n)]
    for i, p in enumerate(FULL):
        for u in U:
            j = idx.get(tuple(x + y for x, y in zip(p, u)))
            if j is not None:
                adj[i].add(j); adj[j].add(i)
    m0 = sum(len(x) for x in adj) // 2
    print(f"{a.full}: {n} points; {len(U)} unit-vector types from the formula; {m0} exact edges ({time.time() - t0:.0f}s)", flush=True)
    tree = cKDTree(F)
    out = tree.query_ball_point(F, 1 + 1e-6, return_length=True, workers=a.workers)
    inn = tree.query_ball_point(F, 1 - 1e-6, return_length=True, workers=a.workers)
    ann = out - inn
    deg = np.array([len(x) for x in adj])
    bad = np.nonzero(ann != deg)[0]
    print(f"annulus counts: {int((ann > deg).sum())} points with more near-unit pairs than exact edges, "
          f"{int((ann < deg).sum())} with fewer ({time.time() - t0:.0f}s)", flush=True)
    new, newtypes = 0, set()
    for i in bad:
        nb = np.array(tree.query_ball_point(F[i], 1 + 1e-6))
        d = np.hypot(F[nb, 0] - F[i, 0], F[nb, 1] - F[i, 1])
        for j in nb[np.abs(d - 1) < 1e-6]:
            j = int(j)
            if j != i and j not in adj[i]:
                u = tuple(x - y for x, y in zip(FULL[j], FULL[i]))
                if unit(u):
                    adj[i].add(j); adj[j].add(i); new += 1
                    newtypes.add(u); newtypes.add(tuple(-c for c in u))
    if newtypes:
        for i, p in enumerate(FULL):
            for u in newtypes:
                j = idx.get(tuple(x + y for x, y in zip(p, u)))
                if j is not None and j not in adj[i]:
                    adj[i].add(j); adj[j].add(i); new += 1
    deg = np.array([len(x) for x in adj])
    print(f"missing unit-vector types found: {len(newtypes)}; remaining points with annulus count != exact degree: "
          f"{int((ann != deg).sum())}", flush=True)
    assert not (np.array([len(x) for x in adj]) > ann).any(), "an exact edge outside the floating-point annulus?"
    m1 = sum(len(x) for x in adj) // 2
    print(f"COMPLETENESS: {len(bad)} points examined pair by pair; {new} missing exact edges found and added; "
          f"edge set now {m1} (complete: every pair within 1e-6 of distance 1 decided exactly)", flush=True)
    # colouring: model on the formula's points, mapped into FULL
    true = set(int(x) for x in open(a.model).read().split() if int(x) > 0)
    col = [-1] * n
    for k, q in enumerate(Q):
        i = idx.get(q)
        assert i is not None, "formula point not in FULL"
        cs = [c for c in range(4) if 4 * k + c + 1 in true]
        assert cs, "uncoloured vertex in the model"
        col[i] = cs[0]
    core_bad = sum(1 for i in range(n) if col[i] >= 0 for j in adj[i] if j > i and col[j] == col[i])
    print(f"model colours {sum(c >= 0 for c in col)} points; monochromatic exact edges among them: {core_bad}", flush=True)
    # extension to the peeled points: peel FULL with the complete edge set (special points kept), then colour the
    # peeled points in reverse peeling order - each then has at most 3 coloured neighbours, so a colour is free
    z0 = idx[(0,) * 8]; z1 = idx.get((8 * den // 9, 0, 0, 0, 0, 0, 0, 0))
    keepers = {z0} | ({z1} if z1 is not None else set())
    degr = [len(x) for x in adj]; alive = [True] * n; order = []
    stack = [v for v in range(n) if degr[v] <= 3 and v not in keepers]
    while stack:
        v = stack.pop()
        if not alive[v]:
            continue
        alive[v] = False; order.append(v)
        for w in adj[v]:
            if alive[w]:
                degr[w] -= 1
                if degr[w] == 3 and w not in keepers:
                    stack.append(w)
    core_mismatch = sum(1 for v in range(n) if alive[v] != (col[v] >= 0))
    print(f"peeling FULL with the complete edges: {len(order)} peeled, core {n - len(order)}; "
          f"core differs from the formula's coloured set at {core_mismatch} points", flush=True)
    stuck = 0
    for v in reversed(order):
        if col[v] >= 0:
            continue
        f = [c for c in range(4) if all(col[j] != c for j in adj[v])]
        if not f:
            stuck += 1; continue
        col[v] = f[-1] if (a.sep and f[0] == 0 and len(f) > 1) else f[0]
    stuck += sum(1 for v in range(n) if col[v] < 0)
    viol = sum(1 for i in range(n) for j in adj[i] if j > i and (col[i] < 0 or col[j] < 0 or col[i] == col[j]))
    ok = viol == 0 and stuck == 0 and core_bad == 0 and col[z0] == 0 and (a.no_far or (z1 is not None and col[z1] == 1))
    print(f"extension: {stuck} points could not be coloured; violations on the complete edge set: {viol}; "
          f"centre colour {col[z0]}, far point colour {col[z1] if z1 is not None else None}", flush=True)
    if a.sep:
        r = np.hypot(F[:, 0], F[:, 1])
        sep = [i for i in range(n) if 0.5 - 1e-9 <= r[i] < 1 and i != z0 and col[i] != 0 and col[i] >= 0]
        open(a.sep, "w").write("".join(f"{i}\n" for i in sep))
        print(f"separated from the centre by this colouring: {len(sep)} of "
              f"{int(((r >= 0.5 - 1e-9) & (r < 1)).sum()) - (1 if 0.5 <= r[z0] < 1 else 0)} points with 1/2 <= |y| < 1", flush=True)
    if a.save and ok:
        open(a.save, "w").write("".join(f"{c}\n" for c in col))
        print(f"saved the verified colouring of all {n} points (one colour per line, in the order of {os.path.basename(a.full)}) to {a.save}")
    print("RESULT:", "VERIFIED - a proper 4-colouring of the COMPLETE unit-distance graph on all points, pair separated"
          if ok else "NOT VERIFIED", f"({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
