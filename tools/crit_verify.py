"""
Independent check of a vertex-criticality certificate (as written by tools/fastcrit.py: one JSON line per vertex v,
{"removed": v, "colouring": [...]} with colouring[v] = -1).

The edges are recomputed here from the point file alone - heptagon field: float shortlist, then the exact test
cyclo.is_unit on the difference (as in tools/core449.py); Shukla field: udg.unit_edges - and every colouring must be a
proper 4-colouring of G - v on every edge. If all n colourings pass, no vertex of G can be removed while keeping it
5-chromatic (that G itself is 5-chromatic is proved separately by two solvers).

Usage: python -I tools/crit_verify.py POINTS.txt CERTIFICATE.jsonl [--field hept|shukla]
"""
import argparse, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("points"); ap.add_argument("cert")
    ap.add_argument("--field", default="hept", choices=["hept", "shukla"]); a = ap.parse_args()
    if a.field == "hept":
        from scipy.spatial import cKDTree
        import cyclo as C
        A = [tuple(int(c) for c in r) for r in np.loadtxt(a.points, dtype=np.int64, ndmin=2)]
        F = C.to_float(np.array(A)); E = []
        for i, j in sorted(cKDTree(F).query_pairs(1 + 1e-6)):
            if abs(np.hypot(*(F[i] - F[j])) - 1) < 1e-6 and C.is_unit(C.sub(A[i], A[j])):
                E.append((i, j))
    else:
        import udg
        A = udg.load_points(a.points); E = [tuple(map(int, e)) for e in udg.unit_edges(A)]
    n = len(A); Ei = np.array([e[0] for e in E]); Ej = np.array([e[1] for e in E])
    print(f"{n} points, {len(E)} exact unit edges (recomputed from the point file)")
    seen, bad = set(), []
    for line in open(a.cert):
        r = json.loads(line); v = int(r["removed"]); c = np.asarray(r["colouring"], dtype=np.int64)
        ok = c.shape == (n,) and c[v] == -1 and np.all((np.delete(c, v) >= 0) & (np.delete(c, v) < 4))
        m = (Ei != v) & (Ej != v)
        ok = bool(ok and np.all(c[Ei[m]] != c[Ej[m]]))
        (seen.add(v) if ok else bad.append(v))
    missing = sorted(set(range(n)) - seen)
    if not bad and not missing:
        print(f"RESULT: VERIFIED - for every one of the {n} vertices v, a proper 4-colouring of G - v checked on every "
              f"edge -> G is vertex-critical")
    else:
        print(f"RESULT: NOT VERIFIED - {len(bad)} bad colourings {bad[:20]}, {len(missing)} vertices missing {missing[:20]}")


if __name__ == "__main__":
    main()
