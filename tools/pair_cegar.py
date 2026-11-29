"""
How many of the 54 circle points must a forcing set of 4H4 contain?  CEGAR over small sets of circle points.

Known: every set S of circle points avoiding the blocked set B_i of some separating colouring c_i of open 4H4 lies in
a non-forcing set (open 4H4 + the addable points of c_i, verified on the complete graph). So candidates = sets that
meet every B_i (hitting sets). Loop: take the smallest candidates; for each, look for a separating colouring of
(open 4H4 + S) with CaDiCaL, warm-started from known colourings; a colouring found is checked on every clause here,
then re-checked on the complete unit-distance graph by tools/check_mono_colouring.py, and its own blocked set B_new
(with its addable extension, also verified) joins the family, which usually kills many candidates at once.
UNSAT for some S = S FORCES the pair (re-prove with both solvers before believing it). If S lies in an open
half-plane, a forcing S gives r5 < 1 by the shift argument.
Usage: python -I tools/pair_cegar.py OUTDIR EXT_DIR [--workers 3] [--budget 2000000] [--minutes 100]
       (EXT_DIR holds verified ext_*_points.txt / ext_*_colouring.txt from tools/hitting_bound.py)
"""
import argparse, glob, itertools, math, os, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import numpy as np
from scipy.spatial import cKDTree
import monopair as M

O = [tuple(map(int, l.split())) for l in open(os.path.join(ROOT, "runs/mono/4H4_open1.txt")) if l.strip() and not l.startswith("#")]
H = [tuple(map(int, l.split())) for l in open(os.path.join(ROOT, "data/polymath_4h4/H4.txt")) if l.strip() and not l.startswith("#")]
D2 = [M.DEN * M.DEN, 0, 0, 0]
SPOKES = sorted({p for p in H if M.sq_norm_num(p) == D2})       # 54 unit vectors = circle points = all edge types
s = np.array([1, math.sqrt(3), math.sqrt(11), math.sqrt(33)])
flt = lambda p: (float(np.dot(p[:4], s)) / M.DEN, float(np.dot(p[4:], s)) / M.DEN)
ANG = {c: round(math.degrees(math.atan2(*flt(c)[::-1])) % 360, 1) for c in SPOKES}
OIDX = {p: i for i, p in enumerate(O)}
NB = {c: [OIDX[q] for u in SPOKES for q in [tuple(x + y for x, y in zip(c, u))] if q in OIDX] for c in SPOKES}
CC = {c: [d for d in SPOKES if d != c and M.sq_norm_num(tuple(x - y for x, y in zip(c, d))) == D2] for c in SPOKES}
Z0, Z1 = OIDX[(0,) * 8], OIDX[(2304, 0, 0, 0, 0, 0, 0, 0)]
EDGES = sorted({(min(i, j), max(i, j)) for i, p in enumerate(O) for u in SPOKES for j in [OIDX.get(tuple(x + y for x, y in zip(p, u)))] if j is not None})


COMPS, _seen = [], set()
for _c in SPOKES:
    if _c in _seen: continue
    _st, _comp = [_c], []
    while _st:
        _v = _st.pop()
        if _v in _seen: continue
        _seen.add(_v); _comp.append(_v); _st += CC[_v]
    COMPS.append(_comp)


def maxadd(col):
    """Largest set of circle points addable at once to the open colouring col (exact, per hexagon) and its complement."""
    free = {c: [x for x in range(4) if all(col[j] != x for j in NB[c])] for c in SPOKES}
    chosen = {}
    for comp in COMPS:
        best, bestc = -1, None
        for combo in itertools.product(*[[None] + free[c] for c in comp]):
            k = sum(x is not None for x in combo)
            if k <= best: continue
            if all(not (combo[i] is not None and combo[i] == combo[j]) for i in range(len(comp)) for j in range(i + 1, len(comp)) if comp[j] in CC[comp[i]]):
                best, bestc = k, combo
        for c, x in zip(comp, bestc):
            if x is not None: chosen[c] = x
    return chosen, frozenset(c for c in SPOKES if c not in chosen)


def run_one(args):
    S, warm, budget = args
    return S, solve(S, warm, budget)


def solve(S, warm, budget):
    """CaDiCaL on open 4H4 + S (all exact edges: the 54 spokes are the only unit vectors), warm-started."""
    from pysat.solvers import Solver
    n = len(O); S = sorted(S); idx = {c: n + k for k, c in enumerate(S)}
    E = list(EDGES)
    for c in S:
        E += [(j, idx[c]) for j in NB[c]] + [(idx[c], idx[d]) for d in CC[c] if d in idx and idx[d] > idx[c]]
    m = n + len(S)
    F = [[4 * v + x + 1 for x in range(4)] for v in range(m)] + [[-(4 * a + x + 1), -(4 * b + x + 1)] for a, b in E for x in range(4)]
    F += [[4 * Z0 + 1], [4 * Z1 + 2]]
    ph = [(4 * v + x + 1) if warm[v] == x else -(4 * v + x + 1) for v in range(n) for x in range(4)]
    with Solver(name="cadical195", bootstrap_with=F) as sv:
        sv.set_phases(ph); sv.conf_budget(budget); r = sv.solve_limited()
        if r is not True:
            return r, None
        true = set(l for l in sv.get_model() if l > 0)
    assert all(any((l > 0 and l in true) or (l < 0 and -l not in true) for l in c) for c in F)
    return True, [next(x for x in range(4) if 4 * v + x + 1 in true) for v in range(m)]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("ext")
    ap.add_argument("--workers", type=int, default=3); ap.add_argument("--budget", type=int, default=2000000)
    ap.add_argument("--minutes", type=float, default=100)
    a = ap.parse_args(); t0 = time.time(); os.makedirs(a.out, exist_ok=True)
    fam = []                                   # (name, open colouring, blocked set)
    for cf in sorted(glob.glob(os.path.join(a.ext, "ext_*_colouring.txt"))):
        col = [int(x) for x in open(cf).read().split()][:len(O)]
        fam.append((os.path.basename(cf), col, maxadd(col)[1]))
    print(f"{len(fam)} verified colourings; {len(SPOKES)} circle points; {len(EDGES)} open edges", flush=True)
    tested, forced, unknown = set(), [], []
    k = 2
    while time.time() - t0 < a.minutes * 60:
        cands = [S for S in itertools.combinations(SPOKES, k) if all(set(S) & B for _, _, B in fam) and frozenset(S) not in tested]
        if not cands:
            if any(len(S) == k for S in forced + unknown):
                break
            print(f"BOUND: no set of {k} circle points can force (every one is avoided by a verified colouring) "
                  f"-> any forcing set has at least {k + 1} points ({time.time() - t0:.0f}s)", flush=True)
            k += 1
            if k > 4: break
            continue
        print(f"{len(cands)} candidate sets of size {k} left ({time.time() - t0:.0f}s)", flush=True)
        batch = cands[:a.workers]
        jobs = [(S, max(fam, key=lambda f: -len(set(S) & f[2]))[1], a.budget) for S in batch]
        with ProcessPoolExecutor(a.workers) as ex:
            res = list(ex.map(run_one, jobs))
        for S, (r, col) in res:
            tested.add(frozenset(S)); name = "_".join(f"{ANG[c]:.1f}" for c in sorted(S))
            if r is False:
                forced.append(S); print(f"  {name}: CaDiCaL says FORCED (UNSAT) - re-prove with both solvers!", flush=True); continue
            if r is None:
                unknown.append(S); print(f"  {name}: unknown (budget)", flush=True); continue
            pf = os.path.join(a.out, f"set_{name}_points.txt"); cf = os.path.join(a.out, f"set_{name}_colouring.txt")
            with open(pf, "w") as f:
                f.write(f"# open 4H4 plus circle points at {name} deg\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
                f.write("".join(" ".join(map(str, p)) + "\n" for p in O + sorted(S)))
            open(cf, "w").write("".join(f"{x}\n" for x in col))
            v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cf, "--pair"],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
            if "ALL CHECKS PASSED" not in v:
                print(f"  {name}: colouring FAILED the complete-graph check - ignored", flush=True); continue
            ocol = col[:len(O)]; chosen, B = maxadd(ocol)
            ep = os.path.join(a.out, f"ext_{name}_points.txt"); ec = os.path.join(a.out, f"ext_{name}_colouring.txt")
            with open(ep, "w") as f:
                f.write("# open 4H4 plus addable circle points\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
                f.write("".join(" ".join(map(str, p)) + "\n" for p in O + sorted(chosen)))
            open(ec, "w").write("".join(f"{x}\n" for x in ocol + [chosen[c] for c in sorted(chosen)]))
            v2 = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), ep, ec, "--pair"],
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
            if "ALL CHECKS PASSED" not in v2:
                print(f"  {name}: extension FAILED the complete-graph check - not used", flush=True); continue
            fam.append((name, ocol, B))
            print(f"  {name}: NOT forced (verified); new blocked set of size {len(B)} ({time.time() - t0:.0f}s)", flush=True)
    print(f"RESULT: {len(fam)} verified colourings; forced (by CaDiCaL, unconfirmed): {[[ANG[c] for c in S] for S in forced]}; "
          f"unknown: {[[ANG[c] for c in S] for S in unknown]}; size reached: {k}")


if __name__ == "__main__":
    main()
