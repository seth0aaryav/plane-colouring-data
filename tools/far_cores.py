"""
Far-region core CEGAR (idea 36): decide whether open 4H4 + S (S = circle points) forces (0,0) and (8/9,0).

F = the separating formula (open 4H4 + S, (0,0) = colour 0, (8/9,0) = colour 1, colour 3 banned at one neighbour of
(8/9,0): sound by the 2<->3 swap). The clauses that mention points of S are guarded by a selector `sel`. R = a fixed
"far region" of interior points. One incremental CaDiCaL instance alternates:
  (i)  solve with sel OFF: a colouring of the open gadget (S ignored) that obeys every blocking clause so far; read off
       its pattern P on R. If there is none, F is unsatisfiable: FORCED.
  (ii) solve with sel ON and R fixed to P. A model is a separating colouring of open 4H4 + S: it is re-checked on the
       COMPLETE unit-distance graph (tools/check_mono_colouring.py) and then NOT forced. If unsatisfiable, the solver's
       core C (a sub-pattern of P) cannot be part of any model of F, so the clause "not C" is implied by F; add it.
Why (i) failing proves F unsatisfiable: a model of F would colour the open gadget and satisfy every implied blocking
clause, so (i) would have a model. A FORCED answer is a single-solver (CaDiCaL) answer until it is re-proved by Kissat
(the blocking clauses are written to a file so the whole argument can be re-checked independently).
Usage: python -I tools/far_cores.py OUTDIR NAME "a,b,c,..." [--hops 5] [--minutes 30] [--seed-colouring ext_24]
       python -I tools/far_cores.py --selftest
"""
import argparse, glob, os, subprocess, sys, time
from collections import deque
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
from pysat.solvers import Solver


def minimize(s, sel, core, budget):
    """Deletion-based shrinking of an UNSAT core of assumptions: a literal is dropped only when the solver PROVES the
    smaller set still unsatisfiable (a trial that runs out of budget keeps the literal), so the result is still a core."""
    core = list(core); i = 0
    while i < len(core):
        trial = core[:i] + core[i + 1:]
        s.conf_budget(budget); r = s.solve_limited(assumptions=[sel] + trial)
        if r is False:
            c2 = set(s.get_core() or [])
            core = [l for l in trial if l in c2] if c2 - {sel} else trial
        else:
            i += 1
    return core


def cegar(nv, base, guarded, Rvars, minutes, log, blockfile=None, phases=None, mini=0, preload=(), local=None):
    """Rvars: list of [lits of colour 0..K-1] for each far vertex. Returns (verdict, model, stats)."""
    sel = nv + 1; t0 = time.time()
    s = Solver(name="cadical195", bootstrap_with=base)
    for c in guarded:
        s.add_clause(c + [-sel])
    for c in preload:                 # blocking clauses from an earlier run: each is implied by F (an UNSAT core)
        s.add_clause(c)
    if phases:
        s.set_phases(phases)          # warm start only: phases never change the answer
    it, sizes, t1s, t2s, raws, used, blocks_so_far = 0, [], [], [], [], set(), [list(c) for c in preload]
    bf = open(blockfile, "w") if blockfile else None
    try:
        while time.time() - t0 < 60 * minutes:
            a = time.time(); r1 = s.solve(assumptions=[-sel]); t1s.append(time.time() - a)
            if not r1:
                return "FORCED", None, dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
            m = s.get_model(); tr = {x for x in m if x > 0}
            P = [next(l for l in lits if l in tr) for lits in Rvars]
            L = None
            if local is not None:                      # small far-region solver, rest of THIS colouring frozen
                L = Solver(name="cadical195", bootstrap_with=local(m) + blocks_so_far)
            while True:
                a = time.time(); r2 = s.solve(assumptions=[sel] + P); t2s.append(time.time() - a)
                if r2:
                    if L: L.delete()
                    return "SAT", s.get_model(), dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
                core = [l for l in (s.get_core() or []) if l != sel]
                raw = len(core)
                if mini and core:
                    core = minimize(s, sel, core, mini)
                blk = [-l for l in core]; raws.append(raw)
                it += 1; sizes.append(len(blk))
                if bf:
                    bf.write(" ".join(map(str, blk)) + " 0\n"); bf.flush()
                if not blk:
                    if L: L.delete()
                    return "FORCED", None, dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
                s.add_clause(blk); used |= {abs(l) for l in blk}; blocks_so_far.append(blk)
                if it <= 5 or it % 10 == 0:
                    log(f"  iteration {it}: core of {len(blk)} far-region literals (check {t2s[-1]:.1f}s; elapsed {time.time() - t0:.0f}s; "
                        f"raw core {raws[-1]}; {len({(x - 1) // 4 for x in used})} far vertices used so far{'; local' if L else ''})")
                if L is None or time.time() - t0 > 60 * minutes:
                    break
                L.add_clause(blk)
                if not L.solve():                      # local proposals exhausted: back to a global colouring
                    break
                lm = {x for x in L.get_model() if x > 0}; P = [next(l for l in lits if l in lm) for lits in Rvars]
            if L: L.delete()
            continue
        return "UNKNOWN", None, dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
    finally:
        s.delete()
        if bf:
            bf.close()


def selftest(log):
    ok = True
    # Moser spindle: not 3-colourable, 4-colourable. Guard the edge D-G (without it the graph is 3-colourable).
    E = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (0, 4), (0, 5), (4, 5), (4, 6), (5, 6)]
    for K, want in ((3, "FORCED"), (4, "SAT")):
        lit = lambda v, c: K * v + c + 1
        base = [[lit(v, c) for c in range(K)] for v in range(7)] + [[-lit(a, c), -lit(b, c)] for a, b in E for c in range(K)]
        guarded = [[-lit(3, c), -lit(6, c)] for c in range(K)]
        v, m, st = cegar(7 * K, base, guarded, [[lit(1, c) for c in range(K)], [lit(3, c) for c in range(K)]], 1, log)
        good = v == want
        if v == "SAT":
            tr = {x for x in m if x > 0}; col = [next(c for c in range(K) if lit(x, c) in tr) for x in range(7)]
            good &= all(col[a] != col[b] for a, b in E + [(3, 6)])
        log(f"SELFTEST spindle with {K} colours: {v} after {st['iterations']} blocking clauses (want {want}) -> {'ok' if good else 'WRONG'}")
        ok &= good
    log("SELFTEST " + ("PASSED" if ok else "FAILED"))
    return ok


def formula(spec):
    """The separating formula for open 4H4 + the circle points of `spec`: base clauses (open gadget, (0,0) = colour 0,
    (8/9,0) = colour 1, colour 3 banned at the first neighbour w of (8/9,0)) and the clauses that mention S (guarded)."""
    sys.path.insert(0, HERE); import pair_cegar as PC
    angs = [float(x) for x in spec.split(",")]
    S = sorted((c for c in PC.SPOKES if any(abs(((PC.ANG[c] - t + 180) % 360) - 180) < 0.05 for t in angs)), key=lambda c: PC.ANG[c])
    assert len(S) == len(angs)
    n = len(PC.O); idx = {c: n + k for k, c in enumerate(S)}; m = n + len(S)
    lit = lambda v, c: 4 * v + c + 1
    adj = [[] for _ in range(n)]
    for u, v in PC.EDGES:
        adj[u].append(v); adj[v].append(u)
    base = [[lit(v, c) for c in range(4)] for v in range(n)] + [[-lit(u, c), -lit(v, c)] for u, v in PC.EDGES for c in range(4)]
    base += [[lit(PC.Z0, 0)], [lit(PC.Z1, 1)]]
    w = next(v for v in adj[PC.Z1]); base.append([-lit(w, 3)])
    guarded = []
    for s in S:
        guarded.append([lit(idx[s], c) for c in range(4)])
        guarded += [[-lit(idx[s], c), -lit(j, c)] for j in PC.NB[s] for c in range(4)]
        guarded += [[-lit(idx[s], c), -lit(idx[d], c)] for d in PC.CC[s] if d in idx and idx[d] > idx[s] for c in range(4)]
    return PC, S, idx, m, base, guarded, adj, w


def main():
    log = lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
    if sys.argv[1:2] == ["--selftest"]:
        selftest(log); return
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("name"); ap.add_argument("spec")
    ap.add_argument("--hops", default="5", help="an integer, or auto = the largest h whose far region has >= --minfar points")
    ap.add_argument("--minfar", type=int, default=400); ap.add_argument("--minutes", type=float, default=30)
    ap.add_argument("--seed-colouring", default="ext_24")
    ap.add_argument("--preload", default=None, help="blocking clauses of an earlier run on the SAME formula")
    ap.add_argument("--minimize", type=int, default=0, help="conflict budget per core-shrinking trial (0 = off)")
    ap.add_argument("--local", action="store_true", help="after each global pattern, let a small far-region solver propose more")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    PC, S, idx, m, base, guarded, adj, w = formula(a.spec)
    O, n = PC.O, len(PC.O)
    lit = lambda v, c: 4 * v + c + 1
    # far region: points at >= hops steps from the interior neighbours of the arc point that the seed colouring misses
    cf = a.seed_colouring if os.sep in a.seed_colouring else os.path.join(ROOT, "runs/mono/hitting_all", a.seed_colouring + "_colouring.txt")
    col = [int(x) for x in open(cf).read().split()][:n]
    ch = PC.maxadd(col)[0]; missed = [s for s in S if s not in ch] or S[:1]
    seed = sorted({j for s in missed for j in PC.NB[s]} - {PC.Z0, PC.Z1})
    dist = {v: 0 for v in seed}; q = deque(seed)
    while q:
        x = q.popleft()
        for y in adj[x]:
            if y not in dist and y not in (PC.Z0, PC.Z1):
                dist[y] = dist[x] + 1; q.append(y)
    far = lambda h: [v for v in range(n) if v not in (PC.Z0, PC.Z1) and dist.get(v, 10 ** 9) >= h]
    if a.hops == "auto":
        h = max([h for h in range(1, 12) if len(far(h)) >= a.minfar] or [1])
    else:
        h = int(a.hops)
    a.hops = h; R = far(h)
    a0, b0 = col[PC.Z0], col[PC.Z1]; rest = [x for x in range(4) if x not in (a0, b0)]
    if col[w] == rest[1]:
        rest = rest[::-1]
    perm = {a0: 0, b0: 1, rest[0]: 2, rest[1]: 3}
    phases = [l for v in range(n) for c in range(4) for l in [lit(v, c) if perm[col[v]] == c else -lit(v, c)]]
    phases += [lit(idx[s], perm[ch[s]]) for s in S if s in ch]
    log(f"{a.name}: open 4H4 + {len(S)} circle points ({m} points); seed colouring {a.seed_colouring} misses "
        f"{', '.join(f'{PC.ANG[s]:.1f}' for s in missed)} deg; far region = {len(R)} interior points at >= {a.hops} hops; "
        f"{len(base)} base + {len(guarded)} guarded clauses")
    Rset = set(R)
    def local_clauses(model):
        tr = {x for x in model if x > 0}; col_ = lambda u: next(c for c in range(4) if lit(u, c) in tr)
        cl = []
        for v in R:
            cl.append([lit(v, c) for c in range(4)])
            for u in adj[v]:
                if u in Rset:
                    if u > v:
                        cl += [[-lit(v, c), -lit(u, c)] for c in range(4)]
                else:
                    cl.append([-lit(v, col_(u))])      # a neighbour outside the far region keeps its colour
        if w in Rset:
            cl.append([-lit(w, 3)])
        return cl
    verdict, model, st = cegar(4 * m, base, guarded, [[lit(v, c) for c in range(4)] for v in R], a.minutes, log, local=local_clauses if a.local else None,
                               blockfile=os.path.join(a.out, a.name + "_blocking.cnf"), phases=phases, mini=a.minimize,
                               preload=[list(map(int, l.split()))[:-1] for l in open(a.preload) if l.strip()] if a.preload else ())
    t1, t2 = st["t1"], st["t2"]
    log(f"{a.name}: {verdict} after {st['iterations']} blocking clauses; pattern generation {sum(t1):.0f}s total, "
        f"checks {sum(t2):.0f}s total; core sizes {('min %d median %d max %d' % (min(st['core_sizes']), sorted(st['core_sizes'])[len(st['core_sizes']) // 2], max(st['core_sizes']))) if st['core_sizes'] else '-'}")
    if verdict == "SAT":
        tr = {x for x in model if x > 0}; colour = [next(c for c in range(4) if lit(v, c) in tr) for v in range(m)]
        pf, cfo = os.path.join(a.out, a.name + "_points.txt"), os.path.join(a.out, a.name + "_colouring.txt")
        with open(pf, "w") as f:
            f.write(f"# open 4H4 plus circle points at {a.spec} deg\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
            f.write("".join(" ".join(map(str, p)) + "\n" for p in O + S))
        open(cfo, "w").write("".join(f"{x}\n" for x in colour))
        v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cfo, "--pair"],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        ok = "ALL CHECKS PASSED" in v
        log(f"RESULT: {a.name}: " + ("NOT forced (colouring verified on the complete graph)" if ok else "colouring FAILED the complete-graph check"))
    elif verdict == "FORCED":
        log(f"RESULT: {a.name}: FORCED according to the CaDiCaL CEGAR ({st['iterations']} implied blocking clauses in "
            f"{a.name}_blocking.cnf) - must be re-proved independently (Kissat) before any claim")
    else:
        log(f"RESULT: {a.name}: undecided after {a.minutes} min")


if __name__ == "__main__":
    main()
