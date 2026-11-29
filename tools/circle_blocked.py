"""
For a gadget nHm: which of its unit-circle points does a given separating colouring of the OPEN gadget block?

Circle points = sums of n points of Hm with |p| = 1 exactly. For each one, all open points at distance exactly 1 are
found by an exhaustive floating-point annulus scan decided exactly (no sampled types). A circle point is BLOCKED if its
open neighbours use all 4 colours (then it cannot be added to that colouring). Circle points 1 apart are grouped into
components; the largest set of circle points addable to the colouring is found exactly per component (brute force).
With OUT_PREFIX it writes OUT_PREFIX_points.txt (open points + the addable circle points) and _colouring.txt.
Usage: python -I tools/circle_blocked.py n m OPEN_POINTS.txt COLOURING.txt [OUT_PREFIX]
"""
import itertools, math, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
os.environ["MQPR"] = "3,5,11"
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "data", "polymath_4h4"))
import numpy as np
from scipy.spatial import cKDTree
import build
import monopair as M

n, m, opf, colf = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
B, den = build.Gm('H', m)
H = sorted({tuple(z[0][k] for k in [0, 1, 4, 5]) + tuple(z[1][k] for k in [0, 1, 4, 5]) for z in B})
M.DEN = den; D2 = [den * den, 0, 0, 0]
s = np.array([1, math.sqrt(3), math.sqrt(11), math.sqrt(33)])
flt = lambda p: (float(np.dot(p[:4], s)) / den, float(np.dot(p[4:], s)) / den)
circ = set()
for combo in itertools.combinations_with_replacement(range(len(H)), n):
    p = tuple(sum(H[i][k] for i in combo) for k in range(8))
    x, y = flt(p)
    if abs(math.hypot(x, y) - 1) < 1e-9 and M.sq_norm_num(p) == D2:
        circ.add(p)
circ = sorted(circ)
O = [tuple(map(int, l.split())) for l in open(opf) if l.strip() and not l.startswith("#")]
col = [int(x) for x in open(colf).read().split()]
assert len(col) == len(O)
F = np.array([flt(p) for p in O]); tree = cKDTree(F)
unit = lambda a, b: M.sq_norm_num(tuple(x - y for x, y in zip(a, b))) == D2
ang = {c: math.degrees(math.atan2(*flt(c)[::-1])) % 360 for c in circ}
free, nb = {}, {}
for c in circ:
    q = np.array(flt(c)); cand = tree.query_ball_point(q, 1 + 1e-6)
    nbs = [j for j in cand if abs(math.hypot(*(F[j] - q)) - 1) < 1e-6 and unit(O[j], c)]
    nb[c] = nbs; free[c] = [k for k in range(4) if all(col[j] != k for j in nbs)]
cc = {c: [d for d in circ if d != c and unit(c, d)] for c in circ}
comps, seen = [], set()
for c in circ:
    if c in seen: continue
    st, comp = [c], []
    while st:
        v = st.pop()
        if v in seen: continue
        seen.add(v); comp.append(v); st += cc[v]
    comps.append(comp)
add = 0; chosen = {}
for comp in comps:
    best = 0; bestc = None
    for combo in itertools.product(*[[None] + free[c] for c in comp]):
        k = sum(x is not None for x in combo)
        if k <= best: continue
        if all(not (combo[i] is not None and combo[i] == combo[j]) for i in range(len(comp)) for j in range(i + 1, len(comp)) if comp[j] in cc[comp[i]]):
            best = k; bestc = combo
    add += best
    for c, k in zip(comp, bestc or []):
        if k is not None: chosen[c] = k
blocked = sorted(round(ang[c], 1) for c in circ if not free[c])
anti = sum(1 for c in circ if not free[c] and tuple(-x for x in c) in circ and not free[tuple(-x for x in c)]) // 2
print(f"{n}H{m}: {len(circ)} circle points in {len(comps)} components (sizes {sorted(len(c) for c in comps)}); "
      f"colouring {os.path.basename(colf)} blocks {len(blocked)} of them ({anti} antipodal pairs both blocked); "
      f"largest addable set: {add} of {len(circ)}")
print("blocked angles:", blocked)
per = [sum(1 for c in comp if not free[c]) for comp in comps]
print("blocked per component:", sorted(per))
if len(sys.argv) > 5:
    out = sys.argv[5]
    P = O + sorted(chosen)
    with open(out + "_points.txt", "w") as f:
        f.write(f"# {n}H{m}: every point strictly inside the unit circle plus {len(chosen)} of its {len(circ)} circle points. {len(P)} points.\n")
        f.write(f"# each line: x1 x3 x11 x33 y1 y3 y11 y33 ; x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/{den}, same for y\n")
        f.write("".join(" ".join(map(str, p)) + "\n" for p in P))
    open(out + "_colouring.txt", "w").write("".join(f"{k}\n" for k in col + [chosen[c] for c in sorted(chosen)]))
    print(f"wrote {out}_points.txt and _colouring.txt ({len(P)} points)")
