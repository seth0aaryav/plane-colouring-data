"""
Independent check of a unit-distance graph given in the .k21 point format (E. deNeve's G440 / G442 files).

A .k21 file starts with the header "K21 42 12 49 n": xi = e^{2 pi i/42} = e^{i pi/21}, 12 coefficients, common
denominator 49, n points. Each point line holds 12 integers c_0..c_11, x = (1/49) sum c_j xi^j, then a colour.
This is exactly the representation of tools/cyclo.py, so every fact below is decided exactly by cyclo.py, not by
the author's code:
  1. the points are distinct;
  2. --json: the author's second copy of the coordinates, (sum a_k zeta_21^k)/7 with zeta_21 = xi^2, is the same
     point set exactly, and its colouring and edge list are checked too;
  3. the edges are ALL pairs at distance exactly 1 (float prefilter at 1e-6, then |p - q|^2 = 1 in the field);
     --edge: compared with the author's edge list;
  4. the colours in the file form a proper colouring;
  5. the 12-integer point file is written for tools/hept_certify.py, which starts again from the points alone and
     proves non-4-colourability with two SAT solvers;
  6. --cnf: the author's 4-colouring formula is compared clause for clause with the formula of the recomputed graph
     (variable 4v + c + 1 = "vertex v has colour c"), and his unit clauses must fix a triangle to 3 distinct colours.
Downloaded files are only parsed as integers and JSON; nothing in them is executed.
Usage: python -I tools/verify_k21.py G.k21 OUT_POINTS.txt [--json G.json] [--edge G.edge] [--cnf G_k4.cnf]
"""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.spatial import cKDTree
import cyclo as C


def read_k21(path):
    with open(path) as f:
        head = f.readline().split()
        assert head[:4] == ["K21", "42", "12", "49"] and len(head) == 5, f"unexpected header {head}"
        n = int(head[4])
        rows = [list(map(int, l.split())) for l in f if l.strip()]
    assert len(rows) == n and all(len(r) == 13 for r in rows), "expected n lines of 13 integers"
    return [tuple(r[:12]) for r in rows], [r[12] for r in rows]


def unit_edges(P):
    F = C.to_float(np.array(P, dtype=np.float64))
    E = []
    for i, j in sorted(cKDTree(F).query_pairs(1 + 1e-6)):
        if abs(np.hypot(*(F[i] - F[j])) - 1) < 1e-6 and C.is_unit(C.sub(P[i], P[j])):
            E.append((i, j))
    near = sum(1 for i, j in cKDTree(F).query_pairs(1 + 1e-6) if abs(np.hypot(*(F[i] - F[j])) - 1) < 1e-6)
    return E, near, F


def proper(col, E):
    return all(col[i] != col[j] for i, j in E)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("k21"); ap.add_argument("out")
    ap.add_argument("--json", default=None); ap.add_argument("--edge", default=None); ap.add_argument("--cnf", default=None)
    a = ap.parse_args()
    P, col = read_k21(a.k21)
    n = len(P)
    ok = True
    distinct = len(set(P)) == n
    print(f"{a.k21}: {n} points, {'distinct' if distinct else 'REPEATED'}")
    ok &= distinct
    E, near, F = unit_edges(P)
    Es = set(E)
    print(f"edges recomputed exactly: {len(E)} pairs at distance exactly 1 ({near} candidate pairs within 1e-6 in floating point)")
    deg = [0] * n
    for i, j in E:
        deg[i] += 1; deg[j] += 1
    print(f"degrees: min {min(deg)}, max {max(deg)}; max |x| = {np.hypot(F[:, 0], F[:, 1]).max():.6f}")
    pc = proper(col, E)
    print(f"colouring in the file: {len(set(col))} colours {sorted(set(col))}, proper on all recomputed edges: {pc}")
    ok &= pc and len(set(col)) <= 5
    if a.edge:
        m_head, Ed = None, set()
        for l in open(a.edge):
            t = l.split()
            if t and t[0] == "p":
                m_head = (int(t[2]), int(t[3]))
            elif t and t[0] == "e":
                i, j = int(t[1]) - 1, int(t[2]) - 1
                Ed.add((min(i, j), max(i, j)))
        same = Ed == Es
        print(f"author's edge list {a.edge}: header {m_head}, {len(Ed)} edges; identical to the recomputed edges: {same}")
        ok &= same and m_head == (n, len(E))
    if a.json:
        d = json.load(open(a.json))
        PJ = []
        for c in d["exact_coordinates"]:
            assert len(c) == 12
            acc = np.zeros(12, dtype=object)
            for k, ak in enumerate(c):
                if ak:
                    acc = acc + 7 * int(ak) * C.XPOW[2 * k]
            PJ.append(tuple(int(v) for v in acc))
        pos = {p: i for i, p in enumerate(P)}
        same = len(PJ) == n and set(PJ) == set(P)
        print(f"author's JSON coordinates (Q(zeta_21), /7): {len(PJ)} points; the same point set exactly: {same}")
        ok &= same
        if same:
            mp = [pos[p] for p in PJ]
            EJ = {(min(mp[i], mp[j]), max(mp[i], mp[j])) for i, j in d["edges_zero_based"]}
            colJ = [None] * n
            for i, c in enumerate(d["five_colouring"]):
                colJ[mp[i]] = c
            print(f"JSON edges ({d.get('edges_count')}, list of {len(d['edges_zero_based'])}): identical to the recomputed edges: {EJ == Es}; "
                  f"JSON 5-colouring proper: {proper(colJ, E)} ({len(set(colJ))} colours)")
            ok &= EJ == Es and proper(colJ, E)
    if a.cnf:
        his = []
        for l in open(a.cnf):
            t = l.split()
            if t and t[0] not in ("c", "p"):
                his.append(tuple(sorted(int(x) for x in t[:-1])))
        ours = {tuple(sorted([4 * v + c + 1 for c in range(4)])) for v in range(n)}
        ours |= {tuple(sorted([-(4 * i + c + 1), -(4 * j + c + 1)])) for i, j in E for c in range(4)}
        units = [c for c in his if len(c) == 1]
        rest = set(c for c in his if len(c) > 1)
        fixed = [((u[0] - 1) // 4, (u[0] - 1) % 4) for u in units if u[0] > 0]
        vs = [v for v, _ in fixed]
        tri = len(fixed) == 3 == len(units) and all((min(x, y), max(x, y)) in Es for x in vs for y in vs if x < y) \
            and len({c for _, c in fixed}) == 3
        same = rest == ours and len(his) == len(set(his))
        print(f"author's formula {a.cnf}: {len(his)} clauses; the non-unit clauses are exactly the 4-colouring formula of the "
              f"recomputed graph: {same}; its {len(units)} unit clauses fix a triangle {fixed} to distinct colours: {tri}")
        ok &= same and tri
    with open(a.out, "w") as f:
        f.write("".join(" ".join(map(str, p)) + "\n" for p in P))
    print(f"wrote {a.out} (12 integers per line, x = (1/49) sum c_j xi^j) for tools/hept_certify.py")
    print("RESULT:", "file checks PASSED (non-4-colourability is checked separately)" if ok else "file checks FAILED")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
