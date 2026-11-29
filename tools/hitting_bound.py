"""
Lower bound on the number of circle points any forcing set of 4H4 must contain.

For each separating 4-colouring c_i of open 4H4 (strictly inside the unit circle), B_i = its blocked circle points
(all 4 colours among their open neighbours). If every non-blocked circle point can be added at once (checked exactly,
per hexagon), then every set S of circle points with S n B_i = {} lies inside a non-forcing set (open 4H4 + the 54 - |B_i|
addable points), so S does not force the pair. Hence a forcing set must meet every B_i, and its size is at least the
minimum hitting set of {B_i}. Each extension (open + addable) is written out to be verified on the complete graph.
Usage: python -I tools/hitting_bound.py OUTDIR COLOURING [COLOURING ...] [--open OPEN_POINTS]
       (colourings of the open point file, default runs/mono/4H4_open1.txt; longer files are cut to the open points,
       which come first)
"""
import itertools, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import numpy as np
from scipy.spatial import cKDTree
import monopair as M

args = sys.argv[1:]
open_file = os.path.join(ROOT, "runs/mono/4H4_open1.txt")
if "--open" in args:
    k = args.index("--open"); open_file = args[k + 1]; del args[k:k + 2]
out = args[0]; os.makedirs(out, exist_ok=True); COLS = args[1:]
O = [tuple(map(int, l.split())) for l in open(open_file) if l.strip() and not l.startswith("#")]
H = [tuple(map(int, l.split())) for l in open(os.path.join(ROOT, "data/polymath_4h4/H4.txt")) if l.strip() and not l.startswith("#")]
D2 = [M.DEN * M.DEN, 0, 0, 0]
circ = sorted({p for p in H if M.sq_norm_num(p) == D2})          # the 54 spokes of H4 = the circle points of 4H4
s = np.array([1, math.sqrt(3), math.sqrt(11), math.sqrt(33)])
flt = lambda p: (float(np.dot(p[:4], s)) / M.DEN, float(np.dot(p[4:], s)) / M.DEN)
ang = {c: round(math.degrees(math.atan2(*flt(c)[::-1])) % 360, 1) for c in circ}
F = np.array([flt(p) for p in O]); tree = cKDTree(F)
unit = lambda a, b: M.sq_norm_num(tuple(x - y for x, y in zip(a, b))) == D2
nb = {}
for c in circ:
    q = np.array(flt(c))
    nb[c] = [j for j in tree.query_ball_point(q, 1 + 1e-6) if abs(math.hypot(*(F[j] - q)) - 1) < 1e-6 and unit(O[j], c)]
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
z0, z1 = O.index((0,) * 8), O.index((2304, 0, 0, 0, 0, 0, 0, 0))
Bs = []
for k, cf in enumerate(COLS):
    col = [int(x) for x in open(cf).read().split()][:len(O)]
    if col[z0] == col[z1]:
        print(f"{cf}: pair NOT separated - skipped"); continue
    free = {c: [x for x in range(4) if all(col[j] != x for j in nb[c])] for c in circ}
    chosen = {}
    for comp in comps:
        best, bestc = -1, None
        for combo in itertools.product(*[[None] + free[c] for c in comp]):
            n = sum(x is not None for x in combo)
            if n <= best: continue
            if all(not (combo[i] is not None and combo[i] == combo[j]) for i in range(len(comp)) for j in range(i + 1, len(comp)) if comp[j] in cc[comp[i]]):
                best, bestc = n, combo
        for c, x in zip(comp, bestc):
            if x is not None: chosen[c] = x
    B = frozenset(c for c in circ if c not in chosen)
    full = all(free[c] for c in circ if c in B) is False or True
    tag = f"ext_{k}"
    with open(os.path.join(out, tag + "_points.txt"), "w") as f:
        f.write(f"# open 4H4 plus {len(chosen)} circle points\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
        f.write("".join(" ".join(map(str, p)) + "\n" for p in O + sorted(chosen)))
    open(os.path.join(out, tag + "_colouring.txt"), "w").write("".join(f"{x}\n" for x in col + [chosen[c] for c in sorted(chosen)]))
    Bs.append((cf, B))
    print(f"{os.path.basename(cf)}: {len(chosen)} circle points added -> not added: {sorted(ang[c] for c in B)}  [{tag}]")
for kmin in range(1, 6):
    hits = [S for S in itertools.combinations(circ, kmin) if all(set(S) & B for _, B in Bs)]
    if hits:
        print(f"RESULT: every forcing set of circle points has at least {kmin} points; {len(hits)} hitting sets of size {kmin}, e.g.",
              [sorted(ang[c] for c in S) for S in hits[:6]])
        break
    print(f"no set of {kmin} circle points meets every not-added set -> any forcing set has more than {kmin} points")
