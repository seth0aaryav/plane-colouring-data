"""
Core rigidity of Parts' open gadget (30 Nov 2026, night idea 119; companion of tools/wa_flip_core.py).

K(rho) = the points of open 4H4 at distance <= rho from the centre (centre excluded). For a prime w in {P, P'}, c in
F_4*, and a permutation s of the colours, K is (w, c, s)-FLIP if on every component C of the residue-c subgraph of open
4H4 the colouring of K n C is either v -> s(r_w(v)) for all v, or v -> s(r_w(v) + c) for all v (the flip of C).
NOTFLIP(K) = for all 144 triples (w, c, s), K is not (w, c, s)-flip: some component C has a point of K n C off
s(r) AND a point of K n C off s(r + c). Encoded with one auxiliary variable per (triple, component); colours on K are
made exactly one-hot.

  --mode open : open 4H4 alone (no circle points, no pair constraint) AND NOTFLIP(K(rho)).
                UNSAT = THEOREM-CANDIDATE: every 4-colouring of open 4H4 is a flip colouring on K(rho).
                Together with tools/wa_flip_core.py (W_A AND "K(rho) flip" UNSAT) this proves that W_A forces the pair.
  --mode wa   : the W_A formula AND NOTFLIP(K(rho)). Since W_A = (W_A and K flip) or (W_A and K not flip), UNSAT here
                plus UNSAT of wa_flip_core at the same rho = W_A forces the pair; SAT = a separating colouring (W_A false).
A satisfying colouring is re-checked here: proper on every formula edge, and its restriction to K is tested against all
144 triples directly (it must be non-flip). Solver answers are one-solver claims until re-proved and drat-checked.
Usage: python -I tools/wa_core_rigidity.py OUTDIR RHO --mode open|wa [--solver cadical195|kissat404] [--minutes 60]
                                           [--cnf FILE]  (write the formula instead of solving)
"""
import argparse, itertools, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import pair_cegar as PC, f4_colouring as F4
from flip_model import components
from wa_flip_core import wa_formula, WA
from pysat.solvers import Solver

PERMS = list(itertools.permutations(range(4)))
TRIPLES = [(w, c, s) for w in (0, 1) for c in (1, 2, 3) for s in PERMS]


def say(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def is_flip(col, K, R, comps):
    """the (w, c, s) triples for which the colouring col is flip on K (empty list = non-flip)"""
    hits = []
    for w, c, s in TRIPLES:
        comp = comps[(w, c)]; state = {}; ok = True
        for v in K:
            r = int(R[v, w])
            f = 0 if col[v] == s[r] else 1 if col[v] == s[r ^ c] else None
            if f is None or state.setdefault(comp[v], f) != f:
                ok = False; break
        if ok: hits.append((w, c, s))
    return hits



def notflip_clauses(K, R, comps, top):
    """clauses saying: colours on K are exactly one-hot, and for all 144 (w, c, s) K is not (w, c, s)-flip.
    Variables above top are auxiliary; returns (clauses, new top, number of component variables)."""
    x = lambda v, y: 4 * v + y + 1
    cls = [[-x(v, y), -x(v, z)] for v in K for y, z in itertools.combinations(range(4), 2)]     # exact colours on K
    ndv = 0
    for w, c, s in TRIPLES:
        groups = {}
        for v in K: groups.setdefault(comps[(w, c)][v], []).append(v)
        ds = []
        for C, vs in groups.items():
            top += 1; d = top; ds.append(d); ndv += 1
            cls.append([-d] + [-x(v, s[int(R[v, w])]) for v in vs])            # some point of C is off s(r)
            cls.append([-d] + [-x(v, s[int(R[v, w]) ^ c]) for v in vs])        # and some point of C is off s(r + c)
        cls.append(ds)
    return cls, top, ndv

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("rho", type=float)
    ap.add_argument("--mode", choices=["open", "wa"], required=True); ap.add_argument("--solver", default="cadical195")
    ap.add_argument("--minutes", type=float, default=60); ap.add_argument("--cnf", default=None)
    ap.add_argument("--core", choices=["radius", "rings"], default="radius",
                    help="rings: K = the neighbours in open 4H4 of the circle points (all 54, or --ring-angles), plus (8/9, 0); RHO ignored")
    ap.add_argument("--restrict", type=int, default=None, help="mode open only: keep the points within this many steps of K "
                    "(a WEAKER formula: UNSAT here implies UNSAT of the full lemma)")
    ap.add_argument("--angles", default=None, help="mode wa: the circle points of the formula (default W_A)")
    ap.add_argument("--min-degree", type=int, default=None, help="mode open only: keep K and the points of degree >= this in open "
                    "4H4 (a WEAKER formula: UNSAT here implies UNSAT of the full lemma)")
    ap.add_argument("--ring-angles", default=None, help="comma-separated circle-point angles whose rings form K (default: all 54)")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    O, S, n, m, E, F = wa_formula([float(t) for t in a.angles.split(",")] if a.angles else WA)
    if a.mode == "open":                                   # open 4H4 alone: vertex clauses and its own edges only
        m = n; E = list(PC.EDGES)
        F = [[4 * v + x + 1 for x in range(4)] for v in range(n)] + [[-(4 * i + x + 1), -(4 * j + x + 1)] for i, j in E for x in range(4)]
    adj = [[] for _ in range(n)]
    for i, j in PC.EDGES: adj[i].append(j); adj[j].append(i)
    R = np.array([F4.residues(p) for p in O], dtype=np.int64)
    XY = np.array([PC.flt(p) for p in O]); dist = np.hypot(XY[:, 0], XY[:, 1])
    comps = {(w, c): components(n, R, adj, w, c) for w in (0, 1) for c in (1, 2, 3)}
    if a.core == "rings":
        ra = [float(t) for t in a.ring_angles.split(",")] if a.ring_angles else None
        RQ = [q for q in PC.SPOKES if ra is None or any(abs(((PC.ANG[q] - t + 180) % 360) - 180) < 0.05 for t in ra)]
        assert ra is None or len(RQ) == len(ra)
        K = sorted({i for q in RQ for i in PC.NB[q] if i != PC.Z0} | {PC.Z1})
    else:
        K = [v for v in range(n) if v != PC.Z0 and dist[v] <= a.rho + 1e-12]
    tag = (f"rings({len(RQ)})" if a.core == "rings" else f"rho {a.rho}")
    keep = None
    if a.min_degree is not None:
        assert a.mode == "open" and a.restrict is None
        keep = set(K) | {v for v in range(n) if v != PC.Z0 and len(adj[v]) >= a.min_degree}
        E = [(i, j) for i, j in E if i in keep and j in keep]
        F = [[4 * v + y + 1 for y in range(4)] for v in sorted(keep)] + [[-(4 * i + y + 1), -(4 * j + y + 1)] for i, j in E for y in range(4)]
        tag += f" degree >= {a.min_degree} ({len(keep)} points, {len(E)} edges)"
    if a.restrict is not None:
        assert a.mode == "open"
        keep = set(K); fr = set(K)
        for _ in range(a.restrict):
            fr = {u for v in fr for u in adj[v]} - keep; keep |= fr
        keep.discard(PC.Z0)
        E = [(i, j) for i, j in E if i in keep and j in keep]
        F = [[4 * v + y + 1 for y in range(4)] for v in sorted(keep)] + [[-(4 * i + y + 1), -(4 * j + y + 1)] for i, j in E for y in range(4)]
        tag += f" within {a.restrict} steps ({len(keep)} points)"
    x = lambda v, y: 4 * v + y + 1
    cls, top, ndv = notflip_clauses(K, R, comps, 4 * m)
    if a.mode == "open":                                   # colour symmetry: NOTFLIP covers all 24 permutations, so fixing
        ok = (lambda v: True) if keep is None else (lambda v: v in keep)
        tri = next((i, j, k) for i in range(n) if ok(i) for j in adj[i] if j > i and ok(j)     # one triangle of the graph: general
                   for k in adj[j] if k > j and ok(k) and k in adj[i])
        cls += [[x(tri[0], 0)], [x(tri[1], 1)], [x(tri[2], 2)]]
    say(f"mode {a.mode}, {tag}: {m} points, core {len(K)} points, {ndv} component variables, "
        f"{len(F)} + {len(cls)} clauses")
    if a.cnf:
        with open(a.cnf, "w") as f:
            f.write(f"p cnf {top} {len(F) + len(cls)}\n" + "".join(" ".join(map(str, q)) + " 0\n" for q in F + cls))
        say(f"wrote {a.cnf}"); return
    t0 = time.time(); res = None
    with Solver(name=a.solver, bootstrap_with=F + cls) as sv:
        if a.solver.startswith("cadical"):
            while res is None and time.time() - t0 < a.minutes * 60:
                sv.conf_budget(100000); res = sv.solve_limited()
        else:
            res = sv.solve()
        mdl = set(l for l in sv.get_model() if l > 0) if res else None
    dt = time.time() - t0
    if res is None:
        say(f"RESULT mode {a.mode} {tag}: unknown after {dt:.0f}s ({a.solver})"); return
    if res is False:
        msg = ("every 4-colouring of open 4H4 is a flip colouring on K(rho)" if a.mode == "open" else
               "no separating colouring of W_A is non-flip on K(rho)")
        say(f"RESULT mode {a.mode} {tag}: UNSAT ({dt:.0f}s, {a.solver}) - {msg} (one-solver claim)")
        if True:                                           # both modes: a decisive half of the W_A decomposition
            with open(os.path.join(ROOT, "runs", "BIG_EVENTS.log"), "a") as f:
                f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} BIG wa_core_rigidity: mode {a.mode} {tag} UNSAT by "
                        f"{a.solver} ({msg}); with wa_flip_core UNSAT at the same rho this would prove W_A forced - "
                        f"re-prove with the other solver and drat-trim before any claim\n")
        return
    col = [next(y for y in range(4) if x(v, y) in mdl) for v in range(m)]
    bad = sum(1 for i, j in E if col[i] == col[j])
    hits = is_flip(col, K, R, comps)
    say(f"RESULT mode {a.mode} {tag}: SAT ({dt:.0f}s) - colouring with {bad} monochromatic formula edges; flip on K for "
        f"{len(hits)} of 144 triples (must be 0)" + (f"; pair separated: {col[PC.Z0] != col[PC.Z1]}" if a.mode == "wa" else ""))
    np.save(os.path.join(a.out, f"{a.mode}_{tag.replace(' ', '')}_colouring.npy"), np.array(col, dtype=np.int8))
    if a.mode == "wa" and bad == 0 and not hits and col[PC.Z0] != col[PC.Z1]:
        with open(os.path.join(ROOT, "runs", "BIG_EVENTS.log"), "a") as f:
            f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} BIG wa_core_rigidity: SEPARATING colouring of open 4H4 + W_A "
                    f"(non-flip core {tag}) - W_A would NOT force; check on the complete graph next\n")


if __name__ == "__main__":
    main()
