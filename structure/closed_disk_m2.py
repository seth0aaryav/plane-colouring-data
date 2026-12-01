"""
Does a gadget built from the span M_2 of 30 unit vectors force a pair in the CLOSED unit disk? (1 Dec 2026)
G_k = the points of kB (B = origin + the 30 unit vectors omega^a eta^j, |j| <= 2) with |p| <= 1 exactly, with all unit
distances among them (all lie in M, whose only unit vectors are the 54 of H4). Candidates y: points of G_k in 8M with
|y| >= 1/2 (only these can be forced to share the centre's colour, by Corollary forced). For each candidate up to the
rotations by 60 degrees, CaDiCaL is asked for a colouring of G_k with colour(0) != colour(y).
UNSAT = FORCED (re-check with Kissat + DRAT); then two copies rotated about the centre give a 5-chromatic unit-distance
graph in the closed unit disk with about 2|G_k| points (compare Polymath16: 31171 points).
Usage: python -I structure/closed_disk_m2.py K [SECONDS]
"""
import math, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import check_ring_rigidity as RR
from check_lattice_colourings import lattices, ZERO, add
from sublattices import units_J, lattice_of
from candidates_8m import norm_parts, less

K = int(sys.argv[1]); secs = int(sys.argv[2]) if len(sys.argv) > 2 else 300
D = RR.DEN
S = RR.load_h4(); res = {s: RR.residues(s) for s in S}; LC = lattices(S, res); keys = list(LC)
T = lambda p: (RR.residues(p) if p != ZERO else (0, 0)) + tuple(RR.reduce(RR.V4(p), LC[k]) for k in keys)
BL = lattice_of(units_J(range(-2, 3))); U = [s for s in S if RR.reduce(RR.V4(s), BL) == (0, 0, 0, 0)]
fl = lambda p: math.sqrt(max(0.0, (norm_parts(p)[0] + norm_parts(p)[1] * math.sqrt(33)) / (D * D)))
ball = {ZERO}
for step in range(K):
    ball = {q for q in {add(p, s) for p in ball for s in [ZERO] + U} if fl(q) < 1 + (K - step - 1) + 1e-9}
inside = lambda p: less(*norm_parts(p), D * D) or norm_parts(p) == (D * D, 0)       # |p| <= 1 exactly
G = sorted(p for p in ball if inside(p)); idx = {p: i for i, p in enumerate(G)}
E = sorted({(min(i, idx[q]), max(i, idx[q])) for i, p in enumerate(G) for u in S for q in [add(p, u)] if q in idx})
circle = sum(1 for p in G if norm_parts(p) == (D * D, 0))
print(f"K = {K}: G has {len(G)} points ({circle} on the circle), {len(E)} edges", flush=True)
t0z = T(ZERO)
cands = []
for p in G:
    A, B = norm_parts(p)
    if p != ZERO and not less(A, B, D * D // 4) and T(p) == t0z:
        ang = round(math.degrees(math.atan2(*reversed((
            (RR.V4(p)[0] + RR.V4(p)[1] * math.sqrt(33)), (RR.V4(p)[2] * math.sqrt(3) + RR.V4(p)[3] * math.sqrt(11)))))) % 360, 2)
        cands.append((round(fl(p), 6), ang, p))
cands.sort()
print(f"candidates (8M, |y| >= 1/2): {[(r, a) for r, a, _ in cands]}", flush=True)
x = lambda i, c: 4 * i + c + 1
base = [[x(i, c) for c in range(4)] for i in range(len(G))]
for i, j in E:
    base += [[-x(i, c), -x(j, c)] for c in range(4)]
done = set()
for r, ang, y in cands:
    if (r, round(ang % 60, 2)) in done:
        continue
    done.add((r, round(ang % 60, 2)))
    cls = base + [[x(idx[ZERO], 0)], [-x(idx[y], 0)]]
    f = f"runs/sublat/closed_m2_K{K}_r{r}_a{ang}.cnf"
    with open(f, "w") as g:
        g.write(f"p cnf {4 * len(G)} {len(cls)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cls))
    t1 = time.time()
    rr = subprocess.run(["/opt/homebrew/bin/cadical", "-q", "-t", str(secs), f], capture_output=True, text=True)
    ans = "SAT (not forced)" if "s SATISFIABLE" in rr.stdout else ("UNSAT (FORCED)" if "s UNSATISFIABLE" in rr.stdout else "UNKNOWN")
    print(f"  y |y| = {r}, angle {ang}: {ans} ({time.time() - t1:.0f}s)", flush=True)
