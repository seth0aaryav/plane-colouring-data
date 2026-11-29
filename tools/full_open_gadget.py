"""
The UNTRIMMED gadget nHm strictly inside the unit circle: every sum of n points of Hm (with repetition), no trimming of
partial sums, kept iff |p| < 1 exactly. Hm = the 7-vertex wheel H rotated by j*arcsin(1/sqrt12), |j| <= m (Parts'
notation), built with data/polymath_4h4/build.py (Gm) and written in monopair's 8-integer format over den = 2*6^m.
Usage: python -I tools/full_open_gadget.py n m OUT.txt
"""
import itertools, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
os.environ["MQPR"] = "3,5,11"
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "data", "polymath_4h4"))
import build
import monopair as M

n, m, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
B, den = build.Gm('H', m)
keep = [0, 1, 4, 5]                      # 1, sqrt3, sqrt11, sqrt33 when PR = [3, 5, 11]
H = []
for z in B:
    for part in z:
        assert all(part[k] == 0 for k in range(8) if k not in keep), "unexpected sqrt5 component"
    H.append(tuple(z[0][k] for k in keep) + tuple(z[1][k] for k in keep))
H = sorted(set(H))
M.DEN = den
D2 = den * den
s = [1, math.sqrt(3), math.sqrt(11), math.sqrt(33)]
for h in H:
    assert M.sq_norm_num(h) in ([D2, 0, 0, 0], [0, 0, 0, 0]), "H point not at distance 0 or 1"
S = set()
for combo in itertools.combinations_with_replacement(range(len(H)), n):
    p = tuple(sum(H[i][k] for i in combo) for k in range(8))
    S.add(p)
inside = []
for p in S:
    r = math.hypot(sum(a * b for a, b in zip(p[:4], s)), sum(a * b for a, b in zip(p[4:], s))) / den
    if r < 1 - 1e-9:
        inside.append(p)
    elif r <= 1 + 1e-9:
        e = M.sq_norm_num(p)
        if e != [D2, 0, 0, 0] and M.sign_of([e[0] - D2, e[1], e[2], e[3]]) < 0:
            inside.append(p)
with open(out, "w") as f:
    f.write(f"# {n}H{m} UNTRIMMED (all sums of {n} points of H{m}), kept strictly inside |p| < 1. {len(inside)} points.\n")
    f.write(f"# each line: x1 x3 x11 x33 y1 y3 y11 y33 ; x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/{den}, same for y\n")
    f.write("".join(" ".join(map(str, p)) + "\n" for p in sorted(inside)))
print(f"{n}H{m}: |H{m}| = {len(H)}, {len(S)} distinct sums, {len(inside)} strictly inside the unit circle; den {den} -> {out}")
