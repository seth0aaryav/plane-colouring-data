"""
Decide the ring-rigidity lemma by counterexample-guided search (1 Dec 2026, night idea 120).

LEMMA(K): every 4-colouring of open 4H4 is a flip colouring on K (K = the rings of a set of circle points, plus (8/9,0);
see tools/wa_core_rigidity.py for "flip" and NOTFLIP). Generator: Kissat (fresh each round, via tools/solve_cnf.py); extender: incremental CaDiCaL:
  generator  G = the open-4H4 graph restricted to K and the points of degree >= D, AND exact colours on K AND NOTFLIP(K)
                 AND one triangle coloured 0,1,2 (general: NOTFLIP and the graph are invariant under renaming colours);
  extender   X = the whole open-4H4 graph (31,584 points).
Each round: G proposes a colouring P of K (non-flip). X is asked whether P extends to a colouring of open 4H4.
  - extends   -> an explicit colouring of open 4H4 that is non-flip on K: the LEMMA IS FALSE (checked here on every edge
                 and against all 144 triples, then saved).
  - no        -> X returns the subset C of P's literals it used (an UNSAT core); the clause "not all of C" follows from
                 the open-4H4 graph alone, so adding it to G is sound. G then proposes the next colouring.
  - G UNSAT   -> no colouring of the restricted graph that respects every derived clause is non-flip on K. Every
                 colouring of open 4H4 restricts to such a colouring (the derived clauses hold in open 4H4), so the
                 LEMMA HOLDS (one solver; certify: each derived clause by its own small proof, then G's final UNSAT).
Writes OUTDIR/log lines, OUTDIR/clauses.txt (every derived clause with its round) and, at the end, the final generator
formula as DIMACS for certification. A proof or a counterexample also goes to runs/BIG_EVENTS.log.
Usage: python -I tools/ring_cegar.py OUTDIR --ring-angles a,b,... [--min-degree 16] [--gen-seconds 1800]
                                         [--ext-seconds 900] [--hours 6]
"""
import argparse, itertools, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import pair_cegar as PC, f4_colouring as F4
from flip_model import components
from wa_core_rigidity import notflip_clauses, is_flip
from pysat.solvers import Solver


def say(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def big(m):
    with open(os.path.join(ROOT, "runs", "BIG_EVENTS.log"), "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} BIG ring_cegar: {m}\n")


def run(sv, seconds, assumptions=()):
    t0 = time.time(); r = None
    while r is None and time.time() - t0 < seconds:
        sv.conf_budget(50000); r = sv.solve_limited(assumptions=list(assumptions))
    return r


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--ring-angles", required=True)
    ap.add_argument("--min-degree", type=int, default=16); ap.add_argument("--gen-seconds", type=float, default=1800)
    ap.add_argument("--ext-seconds", type=float, default=900); ap.add_argument("--hours", type=float, default=6)
    ap.add_argument("--shrink-seconds", type=float, default=20, help="solver budget of each core-shrinking test")
    ap.add_argument("--shrink-parts", default="8,32", help="chunk passes of the core shrinking (empty = none)")
    ap.add_argument("--share", default=None, help="glob of other loops' clauses.txt files (same ring angles) to import "
                    "every round; their clauses are implied by the full gadget too")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    O = PC.O; n = len(O)
    adj = [set() for _ in range(n)]
    for i, j in PC.EDGES: adj[i].add(j); adj[j].add(i)
    R = np.array([F4.residues(p) for p in O], dtype=np.int64)
    comps = {(w, c): components(n, R, [list(s) for s in adj], w, c) for w in (0, 1) for c in (1, 2, 3)}
    ra = [float(t) for t in a.ring_angles.split(",")]
    RQ = [q for q in PC.SPOKES if any(abs(((PC.ANG[q] - t + 180) % 360) - 180) < 0.05 for t in ra)]
    assert len(RQ) == len(ra)
    K = sorted({i for q in RQ for i in PC.NB[q] if i != PC.Z0} | {PC.Z1})
    x = lambda v, y: 4 * v + y + 1
    # extender: the whole open-4H4 graph
    FX = [[x(v, y) for y in range(4)] for v in range(n) if v != PC.Z0] + \
         [[-x(i, y), -x(j, y)] for i, j in PC.EDGES for y in range(4)]
    X = Solver(name="cadical195", bootstrap_with=FX)
    # generator: restricted graph + exact colours on K + NOTFLIP(K) + a triangle
    keep = set(K) | {v for v in range(n) if v != PC.Z0 and len(adj[v]) >= a.min_degree}
    EG = [(i, j) for i, j in PC.EDGES if i in keep and j in keep]
    FG = [[x(v, y) for y in range(4)] for v in sorted(keep)] + [[-x(i, y), -x(j, y)] for i, j in EG for y in range(4)]
    cls, top, ndv = notflip_clauses(K, R, comps, 4 * n)
    tri = next((i, j, k) for i in sorted(keep) for j in adj[i] if j > i and j in keep for k in adj[j] if k > j and k in keep and k in adj[i])
    FG += cls + [[x(tri[0], 0)], [x(tri[1], 1)], [x(tri[2], 2)]]
    gcnf = os.path.join(a.out, "generator.cnf")
    nv = max(top, 4 * n)
    PERMS = list(itertools.permutations(range(4)))
    def expand(cl):
        """the 24 colour renamings of a derived clause: open 4H4 is invariant under renaming colours, so all are implied"""
        out = set()
        for sg in PERMS:
            out.add(tuple(sorted((1 if l > 0 else -1) * (4 * ((abs(l) - 1) // 4) + sg[(abs(l) - 1) % 4] + 1) for l in cl)))
        return [list(c) for c in out]
    def generate(derived):
        """Kissat (via tools/solve_cnf.py, which checks the model on every clause) on FG + all colour renamings of the
        derived clauses; None = timeout"""
        allx = {tuple(c) for d in derived for c in expand(d)}
        with open(gcnf, "w") as f:
            f.write(f"p cnf {nv} {len(FG) + len(allx)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in FG + [list(c) for c in allx]))
        try:
            outp = subprocess.run([sys.executable, "-I", os.path.join(HERE, "solve_cnf.py"), gcnf, "kissat404"], stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, text=True, timeout=a.gen_seconds).stdout
        except subprocess.TimeoutExpired:
            return None
        if "UNSATISFIABLE" in outp: return False
        if "model checked against all" not in outp or ": True" not in outp: raise RuntimeError(outp[-500:])
        return set(int(t) for t in open(gcnf[:-4] + "_kissat404.model").read().split() if int(t) > 0)
    def shrink(core):
        """smaller set of K-literals that still cannot be extended to open 4H4 (each test: CaDiCaL, 20 s budget)"""
        for _ in range(6):                                   # re-solve on the core until it stops shrinking
            if run(X, a.shrink_seconds, core) is not False: break
            c2 = list(X.get_core() or core)
            if len(c2) >= len(core): break
            core = c2
        for parts in [int(t) for t in a.shrink_parts.split(",") if t]:   # then drop chunks that are not needed
            size = max(1, len(core) // parts); i = 0
            while i < len(core):
                trial = core[:i] + core[i + size:]
                if trial and run(X, a.shrink_seconds, trial) is False:
                    core = list(X.get_core() or trial)
                else:
                    i += size
        return core
    say(f"K = rings of {len(RQ)} circle points ({', '.join(f'{t:g}' for t in ra)}) + (8/9,0): {len(K)} points; generator: "
        f"{len(keep)} points of degree >= {a.min_degree} or in K, {len(EG)} edges, {len(FG)} clauses; extender: {n - 1} points, "
        f"{len(FX)} clauses")
    log = open(os.path.join(a.out, "clauses.txt"), "a")
    t_start = time.time(); rnd = 0; derived = []; seen = set()
    import glob as _glob
    own = os.path.abspath(os.path.join(a.out, "clauses.txt"))
    def import_shared():
        got = 0
        for f in _glob.glob(a.share or ""):
            if os.path.abspath(f) == own: continue
            for line in open(f):
                if ":" not in line or not line.endswith("\n"): continue
                c = tuple(int(t) for t in line.split(":", 1)[1].split())
                if c and c not in seen and all(abs(l) <= 4 * n for l in c):
                    seen.add(c); derived.append(list(c)); got += 1
        return got
    while time.time() - t_start < a.hours * 3600:
        rnd += 1; t0 = time.time()
        imp = import_shared() if a.share else 0
        if imp: say(f"round {rnd}: imported {imp} clauses from other loops ({len(derived)} in all)")
        r = generate(derived)
        if r is None:
            say(f"round {rnd}: generator undecided after {time.time() - t0:.0f}s - stopping (RESULT: unknown)"); break
        if r is False:
            say(f"RESULT: LEMMA HOLDS according to CaDiCaL - the generator is UNSAT after {len(derived)} derived clauses "
                f"(round {rnd}); certify every derived clause and the final generator before any claim")
            out = os.path.join(a.out, "final_generator.cnf")
            allc = FG + [c for d in derived for c in expand(d)]
            with open(out, "w") as f:
                f.write(f"p cnf {max(top, max(abs(l) for c in allc for l in c))} {len(allc)}\n" +
                        "".join(" ".join(map(str, c)) + " 0\n" for c in allc))
            big(f"ring-rigidity lemma for the rings of {', '.join(f'{t:g}' for t in ra)} HOLDS according to CaDiCaL "
                f"({len(derived)} derived clauses; {out}) - one solver, certify before any claim")
            return
        mdl = r
        P = [x(v, next(y for y in range(4) if x(v, y) in mdl)) for v in K]
        tg = time.time() - t0; t1 = time.time()
        e = run(X, a.ext_seconds, P)
        te = time.time() - t1
        if e is None:
            say(f"round {rnd}: generator {tg:.0f}s; extender undecided after {te:.0f}s - stopping (RESULT: unknown)"); break
        if e is True:
            m2 = set(l for l in X.get_model() if l > 0)
            col = [next((y for y in range(4) if x(v, y) in m2), 0) for v in range(n)]
            for v, lit in zip(K, P):
                col[v] = (lit - 1) % 4
            bad = sum(1 for i, j in PC.EDGES if col[i] == col[j])
            hits = is_flip(col, K, R, comps)
            np.save(os.path.join(a.out, f"counterexample_round{rnd}.npy"), np.array(col, dtype=np.int8))
            say(f"RESULT: LEMMA FALSE - a 4-colouring of open 4H4 that is non-flip on K (round {rnd}): monochromatic edges "
                f"{bad}, flip for {len(hits)} of 144 triples (both must be 0)")
            if bad == 0 and not hits:
                big(f"ring-rigidity lemma for the rings of {', '.join(f'{t:g}' for t in ra)} is FALSE: explicit colouring "
                    f"{a.out}/counterexample_round{rnd}.npy (checked: proper, non-flip on K)")
            return
        core0 = list(X.get_core() or P); core = shrink(core0)
        clause = [-l for l in core]
        derived.append(clause); seen.add(tuple(clause))
        log.write(f"round {rnd}: {' '.join(map(str, clause))}\n"); log.flush()
        say(f"round {rnd}: generator {tg:.0f}s; extension impossible ({te:.0f}s); derived clause on {len(core)} (first core {len(core0)}) of {len(K)} "
            f"core points ({len(derived)} so far)")
    say(f"RESULT: TIME budget reached after {rnd} rounds, {len(derived)} derived clauses")


if __name__ == "__main__":
    main()
