"""
Unseeded colourings by renumbering (idea 65b). Is the near rotation-invariance of the family colourings (idea 66) an
artefact of seeded searches? This solves the SAME instance - open 4H4, (0,0) = colour 0, (8/9,0) = colour 1, colour 3
banned at one neighbour of (8/9,0) (sound by the 2<->3 swap) - from scratch with CaDiCaL's DEFAULT phases, but on a
randomly RENUMBERED copy of the formula (vertex ids permuted, clause order shuffled), which changes the search without
changing the instance. No family colouring is used anywhere. Each colouring found is mapped back, extended to every
circle point it can take (exactly, PC.maxadd), re-checked on the COMPLETE unit-distance graph (tools/check_mono_colouring.py,
pair separated), and only then marked ".ok" (family file ext_fcR<seed>x<k>, so the .ok rule applies). For each verified
colouring it reports the structure law, the orbit law and the rotation-invariance defect counts for s = 1, 2.
Self-test first (tools/cold_sample.selftest): the exact checker passes a verified file and rejects a corrupted copy.
Usage: python -I tools/cold_renumber.py [--seed 1] [--minutes 12] [--attempt-minutes 6]
"""
import argparse, os, random, sys, time
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC
import orbit_law as OL
import cold_sample as CS
from pysat.solvers import Solver


def rotation_maps():
    """exact maps x -> R_s x (s = 1, 2) on the points of open 4H4 whose image is again a point of open 4H4"""
    def mul(u, v):
        a, b, c, d = u; e, f, g, h = v
        return (a*e + 3*b*f + 11*c*g + 33*d*h, a*f + b*e + 11*c*h + 11*d*g, a*g + c*e + 3*b*h + 3*d*f, a*h + d*e + b*g + c*f)
    add = lambda u, v: tuple(x + y for x, y in zip(u, v)); neg = lambda u: tuple(-x for x in u)
    cmul = lambda z, w: (add(mul(z[0], w[0]), neg(mul(z[1], w[1]))), add(mul(z[0], w[1]), mul(z[1], w[0])))
    ea = ((F(5, 6), 0, 0, 0), (0, 0, F(1, 6), 0)); e120 = ((F(-1, 2), 0, 0, 0), (0, F(1, 2), 0, 0))
    Z = {1: cmul(ea, e120)}; Z[2] = cmul(Z[1], e120); idx = {p: i for i, p in enumerate(PC.O)}; M = {}
    for s in (1, 2):
        M[s] = {}
        for i, p in enumerate(PC.O):
            q = cmul((p[:4], p[4:]), Z[s]); t = tuple(q[0]) + tuple(q[1])
            if all(F(x).denominator == 1 for x in t):
                j = idx.get(tuple(int(x) for x in t))
                if j is not None:
                    M[s][i] = j
    return M


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--minutes", type=float, default=12); ap.add_argument("--attempt-minutes", type=float, default=6)
    a = ap.parse_args(); t0 = time.time(); n = len(PC.O); rnd = random.Random(1000 + a.seed); log = CS.log
    if not CS.selftest():
        log("SELFTEST FAILED - stop"); return
    M = rotation_maps(); log(f"exact rotation maps: R_1 keeps {len(M[1])} points inside, R_2 keeps {len(M[2])}")
    adj = [[] for _ in range(n)]
    for u, v in PC.EDGES:
        adj[u].append(v); adj[v].append(u)
    w = adj[PC.Z1][0]; seen = {B for _, B in OL.family()}; k = 0
    while time.time() - t0 < 60 * a.minutes:
        k += 1; t1 = time.time()
        perm = list(range(n)); rnd.shuffle(perm); assert sorted(perm) == list(range(n))
        lit = lambda v, c: 4 * perm[v] + c + 1
        F_ = [[lit(v, c) for c in range(4)] for v in range(n)] + [[-lit(u, c), -lit(v, c)] for u, v in PC.EDGES for c in range(4)]
        F_ += [[lit(PC.Z0, 0)], [lit(PC.Z1, 1)], [-lit(w, 3)]]; rnd.shuffle(F_)
        r = None
        with Solver(name="cadical195", bootstrap_with=F_) as s:
            while r is None and time.time() - t1 < 60 * a.attempt_minutes and time.time() - t0 < 60 * a.minutes:
                s.conf_budget(50000); r = s.solve_limited()
            model = s.get_model() if r else None
        if r is False:
            log(f"attempt {k}: UNSAT?! the open gadget with the pair separated is satisfiable - formula bug, stop"); return
        if not r:
            log(f"attempt {k}: no colouring in {time.time() - t1:.0f}s"); continue
        tr = {x for x in model if x > 0}; col = [next(c for c in range(4) if lit(v, c) in tr) for v in range(n)]
        assert col[PC.Z0] == 0 and col[PC.Z1] == 1 and all(col[u] != col[v] for u, v in PC.EDGES)
        ch = PC.maxadd(col)[0]; A = sorted(ch, key=lambda c: PC.ANG[c]); tag = f"fcR{a.seed}x{k}"
        pf = os.path.join(ROOT, f"runs/mono/hitting_all/ext_{tag}_points.txt"); cf = pf.replace("_points", "_colouring")
        if os.path.exists(cf):
            log(f"{cf} exists already - stop"); return
        with open(pf, "w") as f:
            f.write(f"# open 4H4 plus the {len(A)} circle points addable to an UNSEEDED colouring (cold_renumber seed {a.seed}, attempt {k})\n"
                    "# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
            f.write("".join(" ".join(map(str, p)) + "\n" for p in PC.O + A))
        open(cf, "w").write("".join(f"{x}\n" for x in col + [ch[c] for c in A]))
        ok, v = CS.check(pf, cf)
        if not ok:
            log(f"attempt {k}: colouring found but its extension FAILED the complete-graph check - not added"); continue
        open(cf + ".ok", "w").write(v[-400:])
        B = frozenset(c for c in PC.SPOKES if c not in ch)
        per = [sorted(c for c in B if OL.kof[c] == h) for h in range(-4, 5)]
        two = all(len(p) == 2 for p in per)
        law = OL.law_of(B) if two else None
        lawtxt = ("orbit law holds, s = " + "/".join(str(law[c][1]) for c in ("even", "odd"))) if law and None not in law.values() else "orbit law FAILS"
        defects = {s: sum(1 for i, j in M[s].items() if col[j] != col[i]) for s in (1, 2)}
        log(f"attempt {k}: VERIFIED unseeded colouring in {time.time() - t1:.0f}s, extension {len(A)} circle points (ext_{tag}); blocked per "
            f"hexagon {[len(p) for p in per]}; {lawtxt}; blocked set {'already seen' if B in seen else 'NEW'}; rotation-invariance defects "
            f"R_1 {defects[1]}/{len(M[1])}, R_2 {defects[2]}/{len(M[2])}")
    log(f"done: {k} attempts in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
