"""
MAIN QUESTION with the inner-pair design: does O plus a window W of circle points force the centre and (8/9,0)?
(1 Dec 2026). Core C: the points of O within RC of (8/9,0), the circle points of W and the centre; generator: the points
of O within RG of (8/9,0), the rings of W, W and the centre; extender: all of O u W. A learned clause is implied by
"O u W properly 4-coloured with colour(centre) != colour(8/9,0)" (the extender includes the separation). Generator UNSAT
=> W forces the pair => r5 < 1 by the half-plane shift argument (tools/arc_shift_test.py) (W in an arc of less than 111.5 degrees). 

Core C: the points of O within distance RC of the midpoint of the pair. Generator: the points of O within distance RG
(> RC) of the midpoint, properly 4-coloured, colour(8/9) = 0, colour(y_A) != 0, plus every learned clause. Extender: the
whole of O (incremental CaDiCaL), solved under the assumptions "C is coloured as the generator says".
 - extender SAT: an explicit colouring of O separating the pair (checked on every edge): O does NOT force the pair.
 - extender UNSAT: the failed assumptions form a core; it is shrunk and its negation is learned. Each learned clause
   says "this colouring of a part of C does not extend to O", so it is implied by O's formula (write them out with
   --dump and re-check each with a second solver before relying on them).
 - generator UNSAT: no colouring of the generator region with the learned clauses separates the pair, so O FORCES the
   pair (one-solver claim; certify the clauses and the final formula with both solvers and DRAT).
Usage: python -I tools/main_pair_cegar.py OUTDIR --angles a,b,... [--rc 0.3] [--rg 0.7] [--hours 6] [--shrink-seconds 5]
every learned or imported clause is also added under all 24 renamings of the colours (sound: the colouring
problem of O is invariant under colour permutations, so a pattern extends iff its renamings do).
"""
import argparse, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
from pysat.solvers import Solver

D = 2592
flt = lambda p: ((p[0] + p[3] * math.sqrt(33)) / D, (p[5] * math.sqrt(3) + p[6] * math.sqrt(11)) / D)


def say(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def run(sv, seconds, assumptions):
    t0 = time.time(); r = None
    while r is None and time.time() - t0 < seconds:
        sv.conf_budget(20000); r = sv.solve_limited(assumptions=list(assumptions))
    return r


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out")
    ap.add_argument("--rc", type=float, default=0.3); ap.add_argument("--rg", type=float, default=0.7)
    ap.add_argument("--angles", required=True)
    ap.add_argument("--target", type=int, default=None, help="index in O of the point forced with the centre (default (8/9,0); 7539 = y_A)")
    ap.add_argument("--hours", type=float, default=6); ap.add_argument("--shrink-seconds", type=float, default=5)
    ap.add_argument("--ext-seconds", type=float, default=600)
    ap.add_argument("--share", default="", help="comma-separated globs of other runs' learned.cnf (same O; their clauses are implied by O)")
    ap.add_argument("--seed", type=int, default=None, help="random initial phases for the core points of the generator")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    n0 = len(PC.O); Z0 = PC.OIDX[(0,) * 8]; A_ = Z0; B_ = PC.Z1 if a.target is None else a.target
    angs = [float(t) for t in a.angles.split(",")]
    W = sorted(c for c in PC.SPOKES if any(abs(((PC.ANG[c] - t + 180) % 360) - 180) < 0.05 for t in angs))
    assert len(W) == len(angs)
    wi = {c: n0 + k for k, c in enumerate(W)}; n = n0 + len(W)
    m = flt(PC.O[B_])
    dist = [math.dist(flt(p), m) for p in PC.O]
    rings = sorted({q for c in W for q in PC.NB[c]})
    C = sorted(set(i for i in range(n0) if dist[i] <= a.rc) | set(wi.values()) | {Z0})
    G = sorted(set(i for i in range(n0) if dist[i] <= a.rg) | set(rings) | set(wi.values()) | {Z0})
    gs = set(G)
    x = lambda i, c: 4 * i + c + 1
    edges = list(PC.EDGES) + [(q, wi[c]) for c in W for q in PC.NB[c]] + [(Z0, wi[c]) for c in W]
    edges += [(wi[c], wi[d]) for c in W for d in PC.CC[c] if d in wi and wi[d] > wi[c]]
    alo = lambda V: [[x(i, c) for c in range(4)] for i in V]
    amo = lambda V: [[-x(i, c1), -x(i, c2)] for i in V for c1 in range(4) for c2 in range(c1 + 1, 4)]
    FG = alo(G) + amo(C) + [[-x(i, c), -x(j, c)] for i, j in edges if i in gs and j in gs for c in range(4)]
    FG += [[x(A_, 0)], [-x(B_, 0)]]
    # no separation units here: the core C contains the centre and (8/9,0), so the assumptions already separate them, and
    # every learned clause is implied by "O u W properly 4-coloured" alone; hence all 24 colour renamings are sound
    FX = alo(range(n)) + amo(C) + [[-x(i, c), -x(j, c)] for i, j in edges for c in range(4)]
    assert A_ in C and B_ in C
    say(f"core C: {len(C)} points (radius {a.rc}); generator: {len(G)} points (radius {a.rg}), {len(FG)} clauses; "
        f"extender: whole O, {n} points, {len(FX)} clauses")
    gen = Solver(name="cadical195", bootstrap_with=FG)
    ext = Solver(name="cadical195", bootstrap_with=FX)
    learned = []
    dump = open(os.path.join(a.out, "learned.cnf"), "w")
    import glob, random, itertools
    PERMS = list(itertools.permutations(range(4)))
    def renamed(cl):
        out = set()
        for sg in PERMS:
            out.add(tuple(sorted(-(4 * ((abs(l) - 1) // 4) + sg[(abs(l) - 1) % 4] + 1) for l in cl)))
        return out
    def add_all(cl):
        k = 0
        for c in renamed(cl):
            if c not in seen_r:
                seen_r.add(c); gen.add_clause(list(c)); k += 1
        return k
    seen_r = set()
    seen = set(tuple(c) for c in learned)
    rng = random.Random(a.seed) if a.seed is not None else None
    def import_shared():
        got = 0
        for pat in [p for p in a.share.split(",") if p]:
            for f in glob.glob(pat):
                for line in open(f):
                    if not line.strip() or not line.endswith("\n"): continue
                    c = tuple(sorted(int(t) for t in line.split()[:-1]))
                    if c and c not in seen and all(abs(l) <= 4 * n for l in c):
                        seen.add(c); add_all(c); got += 1
        return got
    t_start = time.time(); rnd = 0
    while time.time() - t_start < a.hours * 3600:
        rnd += 1; t0 = time.time()
        imp = import_shared()
        if imp: say(f"round {rnd}: imported {imp} shared clauses")
        if rng is not None:
            try:
                gen.set_phases([x(i, c) if rng.random() < 0.25 else -x(i, c) for i in C for c in range(4)])
            except Exception:
                rng = None
        r = gen.solve()
        if not r:
            say(f"RESULT: generator UNSAT after {rnd - 1} learned clauses - W FORCES the centre ~ (8/9,0): r5 < 1 would follow (one-solver claim; "
                f"certify the {len(learned)} clauses in {a.out}/learned.cnf and the generator formula)")
            with open(os.path.join(a.out, "final_generator.cnf"), "w") as f:
                allc = FG + learned
                f.write(f"p cnf {4 * n} {len(allc)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in allc))
            return
        mdl = set(l for l in gen.get_model() if l > 0)
        P = [x(i, next(c for c in range(4) if x(i, c) in mdl)) for i in C]
        tg = time.time() - t0; t1 = time.time()
        e = run(ext, a.ext_seconds, P)
        te = time.time() - t1
        if e is None:
            say(f"round {rnd}: extender undecided after {te:.0f}s - stopping (RESULT: unknown)"); return
        if e:
            m2 = set(l for l in ext.get_model() if l > 0)
            col = [next(c for c in range(4) if x(i, c) in m2) for i in range(n)]
            bad = sum(1 for i, j in edges if col[i] == col[j])
            out = os.path.join(a.out, f"separating_colouring_O.txt")
            open(out, "w").write("\n".join(map(str, col)) + "\n")
            say(f"RESULT: W does NOT force the pair - separating colouring of O u W (round {rnd}): monochromatic edges {bad}, "
                f"colour(centre) = {col[A_]}, colour(8/9) = {col[B_]}; saved {out}")
            return
        core = list(ext.get_core() or P)
        for _ in range(5):                                   # core iteration
            if run(ext, a.shrink_seconds, core) is not False: break
            c2 = list(ext.get_core() or core)
            if len(c2) >= len(core): break
            core = c2
        i = 0                                                # deletion, one literal at a time, with a time cap
        while len(core) <= 80 and i < len(core) and len(core) > 1:   # deletion only for small cores
            trial = core[:i] + core[i + 1:]
            if run(ext, a.shrink_seconds, trial) is False:
                core = list(ext.get_core() or trial)
            else:
                i += 1
        cl = sorted(-l for l in core)
        learned.append(cl); seen.add(tuple(cl)); nr = add_all(tuple(cl))
        dump.write(" ".join(map(str, cl)) + " 0\n"); dump.flush()
        say(f"round {rnd}: generator {tg:.1f}s; extension impossible ({te:.1f}s); learned clause on {len(cl)} core points "
            f"(first core {len(P)}); {nr} renamings added")
    say(f"RESULT: time budget reached after {rnd} rounds, {len(learned)} learned clauses")


if __name__ == "__main__":
    main()
