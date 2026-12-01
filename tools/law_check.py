"""
Check the whole verified family against the empirical laws (run after every new colouring).
For every family file (runs/mono/hitting_all/ext_*_colouring.txt; ext_fc* only with a ".ok" marker) it takes the blocked
circle points (those NOT in its verified extension) and reports: exactly 2 per hexagon? strict orbit law (one s for both
classes; patterns built with orbit_law.rotate, shown identical to the exact field construction in the run-20 audit)?
and the rotation-invariance defects of the
colouring under its own R_s (exact maps from tools/cold_renumber.rotation_maps). Any violation is listed by name.
It also prints the certified frontier: how many arcs of t consecutive circle points are inside a verified extension
(certified NOT forced) versus avoidable by some strict-law pattern (the law's prediction).
Heuristic bookkeeping only: the laws are observations, not theorems.
Usage: python -I tools/law_check.py
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
import orbit_law as OL
import cold_renumber as CR


def strict_patterns():
    out = set()
    for s in (1, 2):
        per = {}
        for cl, ks in OL.CLASSES.items():
            h = OL.HEX[ks[0]]; opts = set()
            for b in [frozenset((h[i], h[(i + d) % 6])) for i in range(6) for d in (2, 3) if d == 2 or i < 3]:
                cur, allb = b, set(b)
                for _ in ks[1:]:
                    cur = OL.rotate(cur, OL.ALPHA + 120 * s); allb |= cur
                opts.add(frozenset(allb))
            per[cl] = opts
        out |= {e | o for e in per["even"] for o in per["odd"]}
    return out


def main():
    n = len(PC.O); strict = strict_patterns(); M = CR.rotation_maps(); fam = OL.family(); bad = []; dmin, dmax = 10 ** 9, -1
    for name, B in fam:
        two = all(sum(1 for c in B if OL.kof[c] == k) == 2 for k in range(-4, 5))
        if not two or B not in strict:
            bad.append(name); continue
        L = OL.law_of(B); s = L["even"][1][0]
        col = [int(x) for x in open(os.path.join(OL.ROOT, f"runs/mono/hitting_all/ext_{name}_colouring.txt")).read().split()][:n]
        d = sum(1 for i, j in M[s].items() if col[j] != col[i]); dmin, dmax = min(dmin, d), max(dmax, d)
    seen = {B for _, B in fam}
    print(f"{len(fam)} family files, {len(seen)} distinct blocked sets; strict law + 2-per-hexagon hold in {len(fam) - len(bad)}"
          + (f"; VIOLATIONS: {bad}" if bad else " (no violation)") + f"; rotation defects {dmin}-{dmax} of {len(M[1])}")
    U = sorted(PC.SPOKES, key=lambda c: OL.EA[c]); N = len(U)
    for t in range(7, 12):
        av = cert = contra = 0
        for i in range(N):
            S = frozenset(U[(i + j) % N] for j in range(t))
            a = any(not (p & S) for p in strict); c = any(not (B & S) for B in seen)
            av += a; cert += c; contra += c and not a
        print(f"  {t}-point arcs: certified NOT forced {cert:2d}/54, law-avoidable {av:2d}/54" + (f", CONTRADICTIONS {contra}" if contra else ""))


if __name__ == "__main__":
    main()
