"""
ring_cegar_q3.py: a variant of tools/ring_cegar_wa.py with NOTFLIP on Q* (--notflip-file), plus the symmetry break "colour 3 banned at w" (w = the first neighbour
of (8/9,0) in PC.EDGES order, exactly as tools/far_cores.py) and --share-ban: DIMACS clause files implied by WF(S) AND
(w not 3) (the W_A clause pool), imported WITHOUT colour renaming. Sound: B2(S) is invariant under swapping colours 2
and 3, so B2(S) AND (w not 3) is unsatisfiable iff B2(S) is; clauses implied by WF(S) stay implied after adding the unit.
the NOTFLIP variant.py: tools/ring_cegar_wa.py with NOTFLIP on the small set Q* (--notflip-file) instead of on all
of K, while the generator still proposes colours on all of K = rings + (8/9,0) (161 points), so that every extension check
is fast. B2(S) = WF(S) AND NOTFLIP(Q*) is UNSAT  <=>  (with the certified flip half for Q*, the sixteen-point statement) S FORCES.
Clauses learned by the 161-point runs on the same window stay valid (implied by WF(S)) and can be imported.

Original description (tools/ring_cegar_wa.py):
Decide whether a window of circle points FORCES the pair, by counterexample-guided search on the ring core
(the window version of tools/ring_cegar.py).

Window formula WF(S): open 4H4 + the circle points S (exact edges, as tools/cold_sets.py writes it), colour(0,0) = 0,
colour(8/9,0) = 1. S forces the pair iff WF(S) is UNSAT. With K = rings(S) + (8/9,0):
  WF(S) = [WF(S) and K flip]  or  [WF(S) and K not flip].
The first part is certified UNSAT for S = W10 (structure/windows/A_small_W10.cnf.gz: both solvers + drat-trim). This
tool decides the second part, B(S) = WF(S) AND exact colours on K AND NOTFLIP(K):
  generator  G = B(S) restricted to K, the points of degree >= D, the centre and the circle points, plus every derived
                 clause (Kissat, fresh each round, via tools/solve_cnf.py which checks the model on every clause);
  extender   X = the whole WF(S) (incremental CaDiCaL).
Each round G proposes a colouring P of K; X checks whether P extends to all of WF(S).
  - extends -> an explicit separating colouring of WF(S): S does NOT force the pair (checked here, written out);
  - no      -> the clause "not all of C" for a shrunken core C of P's literals is implied by WF(S); added to G;
  - G UNSAT -> B(S) is UNSAT, so (with the certified first part) S FORCES the pair - one-solver claim, to be certified
               (every derived clause, the imported ones, and the final generator).
Imported clauses: from open-gadget loops (tools/ring_cegar.py; implied by open 4H4 alone, so all 24 colour renamings
are implied) and from other window loops on the same S (implied by WF(S); only the renamings that fix colours 0 and 1,
i.e. identity and swapping 2 and 3, are implied).
Usage: python -I tools/ring_cegar_wa.py OUTDIR --angles a,b,... [--min-degree 18] [--share-open GLOB] [--share-wa GLOB]
       [--gen-seconds 1800] [--ext-seconds 900] [--hours 6] [--shrink-seconds 10] [--shrink-parts 8,32]
"""
import argparse, glob, itertools, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import pair_cegar as PC, f4_colouring as F4
from flip_model import components
from wa_core_rigidity import notflip_clauses, is_flip
from wa_flip_core import wa_formula
from pysat.solvers import Solver


def say(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def big(m):
    with open(os.path.join(ROOT, "runs", "findings.log"), "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} BIG ring_cegar_q3: {m}\n")


def run(sv, seconds, assumptions=()):
    t0 = time.time(); r = None
    while r is None and time.time() - t0 < seconds:
        sv.conf_budget(50000); r = sv.solve_limited(assumptions=list(assumptions))
    return r


def renamings(cl, perms):
    out = set()
    for sg in perms:
        out.add(tuple(sorted((1 if l > 0 else -1) * (4 * ((abs(l) - 1) // 4) + sg[(abs(l) - 1) % 4] + 1) for l in cl)))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--angles", required=True)
    ap.add_argument("--min-degree", type=int, default=18); ap.add_argument("--gen-seconds", type=float, default=1800)
    ap.add_argument("--ext-seconds", type=float, default=900); ap.add_argument("--hours", type=float, default=6)
    ap.add_argument("--shrink-seconds", type=float, default=10); ap.add_argument("--shrink-parts", default="8,32")
    ap.add_argument("--share-open", default=None); ap.add_argument("--share-wa", default=None)
    ap.add_argument("--share-ban", default=None, help="comma-separated globs of DIMACS clause files implied by WF(S) AND (w not 3)")
    ap.add_argument("--notflip-file", required=True, help="first column: indices of Q* (the minimal flip hypothesis)")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    angs = [float(t) for t in a.angles.split(",")]
    O, S, n, m, E, F = wa_formula(angs)
    adjO = [set() for _ in range(n)]
    for i, j in PC.EDGES: adjO[i].add(j); adjO[j].add(i)
    R = np.array([F4.residues(p) for p in O], dtype=np.int64)
    comps = {(w, c): components(n, R, [list(s) for s in adjO], w, c) for w in (0, 1) for c in (1, 2, 3)}
    K = sorted({i for q in S for i in PC.NB[q] if i != PC.Z0} | {PC.Z1})
    x = lambda v, y: 4 * v + y + 1
    X = Solver(name="cadical195", bootstrap_with=F)
    keep = set(K) | {v for v in range(n) if v != PC.Z0 and len(adjO[v]) >= a.min_degree} | {PC.Z0} | set(range(n, m))
    EG = [(i, j) for i, j in E if i in keep and j in keep]
    FG = [[x(v, y) for y in range(4)] for v in sorted(keep)] + [[-x(i, y), -x(j, y)] for i, j in EG for y in range(4)]
    FG += [[x(PC.Z0, 0)], [x(PC.Z1, 1)]]
    Qs = sorted({int(l.split()[0]) for l in open(a.notflip_file) if l.strip() and not l.startswith("#")})
    assert set(Qs) <= set(K), "Q* must lie in K"
    import flip_hyp_min as FHM
    B0 = FHM.build(angs)
    with Solver(name="cadical195", bootstrap_with=B0["FF"] + B0["base"] + [cl for v in Qs for cl in B0["per_v"][v]]) as s0:
        fh = s0.solve()
    say(f"flip half for this window with Q* = {len(Qs)} points ({a.notflip_file}): {'UNSAT (OK)' if fh is False else 'SAT - STOP'}")
    if fh is not False:
        return
    cls, top, ndv = notflip_clauses(Qs, R, comps, 4 * m)
    cls += [[-x(v, y), -x(v, z)] for v in K if v not in set(Qs) for y, z in itertools.combinations(range(4), 2)]
    FG += cls
    adjL = [[] for _ in range(n)]
    for u_, v_ in PC.EDGES: adjL[u_].append(v_); adjL[v_].append(u_)
    wban = adjL[PC.Z1][0]
    FG += [[-x(wban, 3)]]
    say(f"symmetry break: colour 3 banned at point {wban} (first neighbour of (8/9,0), as in tools/far_cores.py)")
    nv = max(top, 4 * m)
    ALL24 = list(itertools.permutations(range(4))); FIX01 = [(0, 1, 2, 3), (0, 1, 3, 2)]
    gcnf = os.path.join(a.out, "generator.cnf")
    own = os.path.abspath(os.path.join(a.out, "clauses.txt")); log = open(own, "a")
    lim = 4 * n                                               # derived clauses only mention core points of open 4H4
    seen_open, seen_wa, gen_extra = set(), set(), set()
    seen_ban = set()

    def import_clauses():
        got = 0
        for pattern, perms, seen in ((a.share_open, ALL24, seen_open), (a.share_wa, FIX01, seen_wa)):
            for f in sorted({f for pat in (pattern or "").split(",") if pat for f in glob.glob(pat)}):
                if os.path.abspath(f) == own: continue
                for line in open(f):
                    if ":" not in line or not line.endswith("\n"): continue
                    c = tuple(sorted(int(t) for t in line.split(":", 1)[1].split()))
                    if c and c not in seen and all(abs(l) <= lim for l in c):
                        seen.add(c); gen_extra.update(renamings(c, perms)); got += 1
        for pat in (a.share_ban or "").split(","):
            for f in sorted(glob.glob(pat)) if pat else []:
                for line in open(f):
                    if not line.strip() or line[0] in "cp" or not line.endswith("\n"): continue
                    c = tuple(sorted(int(t) for t in line.split()[:-1]))
                    if c and c not in seen_ban and all(abs(l) <= lim for l in c):
                        seen_ban.add(c); gen_extra.add(c); got += 1
        return got

    def generate():
        allc = FG + [list(c) for c in gen_extra]
        with open(gcnf, "w") as f:
            f.write(f"p cnf {nv} {len(allc)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in allc))
        try:
            outp = subprocess.run([sys.executable, "-I", os.path.join(HERE, "solve_cnf.py"), gcnf, "kissat404"],
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=a.gen_seconds).stdout
        except subprocess.TimeoutExpired:
            return None
        if "UNSATISFIABLE" in outp: return False
        if "model checked against all" not in outp or ": True" not in outp: raise RuntimeError(outp[-500:])
        return set(int(t) for t in open(gcnf[:-4] + "_kissat404.model").read().split() if int(t) > 0)

    def shrink(core):
        for _ in range(6):
            if run(X, a.shrink_seconds, core) is not False: break
            c2 = list(X.get_core() or core)
            if len(c2) >= len(core): break
            core = c2
        for parts in [int(t) for t in a.shrink_parts.split(",") if t]:
            size = max(1, len(core) // parts); i = 0
            while i < len(core):
                trial = core[:i] + core[i + size:]
                if trial and run(X, a.shrink_seconds, trial) is False:
                    core = list(X.get_core() or trial)
                else:
                    i += size
        return core

    say(f"window {a.angles} ({len(S)} circle points); K = rings + (8/9,0): {len(K)} points; generator {len(keep)} points "
        f"(degree >= {a.min_degree}, K, centre, circle points), {len(EG)} edges, {len(FG)} clauses; extender {m} points, {len(F)} clauses")
    t_start = time.time(); rnd = 0; own_n = 0
    while time.time() - t_start < a.hours * 3600:
        rnd += 1; t0 = time.time()
        imp = import_clauses()
        if imp: say(f"round {rnd}: imported {imp} clauses ({len(gen_extra)} generator clauses with renamings)")
        r = generate()
        if r is None:
            say(f"round {rnd}: generator undecided after {time.time() - t0:.0f}s - stopping (RESULT: unknown)"); break
        if r is False:
            out = os.path.join(a.out, "final_generator.cnf")
            allc = FG + [list(c) for c in gen_extra]
            with open(out, "w") as f:
                f.write(f"p cnf {nv} {len(allc)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in allc))
            say(f"RESULT: B(S) UNSAT according to Kissat - with the certified flip half, the window {a.angles} FORCES the pair "
                f"(r5 < 1 would follow); one-solver claim, certify every clause and {out}")
            big(f"window {a.angles}: B(S) UNSAT (Kissat) after round {rnd} - the window would FORCE the pair, giving r5 < 1; "
                f"confirm with the second solver and drat-trim ({out})")
            return
        P = [x(v, next(y for y in range(4) if x(v, y) in r)) for v in K]
        tg = time.time() - t0; t1 = time.time()
        e = run(X, a.ext_seconds, P)
        te = time.time() - t1
        if e is None:
            say(f"round {rnd}: generator {tg:.0f}s; extender undecided after {te:.0f}s - stopping (RESULT: unknown)"); break
        if e is True:
            m2 = set(l for l in X.get_model() if l > 0)
            col = [next((y for y in range(4) if x(v, y) in m2), 0) for v in range(m)]
            for v, lit in zip(K, P): col[v] = (lit - 1) % 4
            col[PC.Z0], col[PC.Z1] = 0, 1
            bad = sum(1 for i, j in E if col[i] == col[j])
            hits = is_flip(col, K, R, comps)
            np.save(os.path.join(a.out, f"separating_colouring_round{rnd}.npy"), np.array(col, dtype=np.int8))
            say(f"RESULT: the window does NOT force - separating colouring (round {rnd}): monochromatic edges {bad}, "
                f"flip on K for {len(hits)} of 144 triples, centre {col[PC.Z0]} vs (8/9,0) {col[PC.Z1]}")
            if bad == 0:
                big(f"window {a.angles} does NOT force the pair: explicit separating colouring {a.out}/separating_colouring_round{rnd}.npy "
                    f"(proper on all {len(E)} formula edges) - check on the complete graph next")
            return
        core0 = list(X.get_core() or P); core = shrink(core0)
        clause = tuple(sorted(-l for l in core))
        seen_wa.add(clause); gen_extra.update(renamings(clause, FIX01)); own_n += 1
        log.write(f"round {rnd}: {' '.join(map(str, clause))}\n"); log.flush()
        say(f"round {rnd}: generator {tg:.0f}s; extension impossible ({te:.0f}s); derived clause on {len(core)} (first core "
            f"{len(core0)}) of {len(K)} core points ({own_n} own)")
    say(f"RESULT: TIME budget reached after {rnd} rounds, {own_n} own clauses")


if __name__ == "__main__":
    main()
