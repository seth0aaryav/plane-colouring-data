"""
far_cores with a FREE CANDIDATE POOL (idea 79, 30 Nov 12:25). In tools/far_cores.py almost all the time goes into the
open-gadget solve that proposes the next unrefuted far-region pattern (W_A: 25,651 s of pattern generation vs 109 s of
checks). But open 4H4 is exactly invariant under the 60-deg rotation and the mirror, and its centre is isolated, so every
verified family colouring gives up to 36 genuine separating colourings for free (mirror x 6 rotations x centre colour
!= colour of (8/9,0)); 1,248 of these 2,808 were NOT yet refuted by W_A's 5,482 clauses.
This runs far_cores.main() unchanged except that its CEGAR first takes such pool colourings as candidate patterns (after
normalising colours exactly as the formula does: (0,0) -> 0, (8/9,0) -> 1, colour 3 not at w), skipping every candidate
whose far pattern already violates a known blocking clause, and checks each one in the same mode-(ii) solve. Soundness is
unchanged: a candidate is only an assumption set; a blocking clause is written only from an UNSAT core of the full formula
(open 4H4 + S), exactly as before, and a SAT answer goes through far_cores' own complete-graph check. When the pool is
used up, the original loop (open-gadget solve, local proposer) continues.
Usage: same arguments as tools/far_cores.py, plus optional --reverse-pool (try the pool in reverse order).
"""
import glob, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
from fractions import Fraction as F
import far_cores as FC
import pair_cegar as PC
from pysat.solvers import Solver


def pool():
    n = len(PC.O); idx = {p: i for i, p in enumerate(PC.O)}
    def mul(u, v):
        a, b, c, d = u; e, f, g, h = v
        return (a*e + 3*b*f + 11*c*g + 33*d*h, a*f + b*e + 11*c*h + 11*d*g, a*g + c*e + 3*b*h + 3*d*f, a*h + d*e + b*g + c*f)
    add = lambda u, v: tuple(x + y for x, y in zip(u, v)); neg = lambda u: tuple(-x for x in u)
    cmul = lambda z, w: (add(mul(z[0], w[0]), neg(mul(z[1], w[1]))), add(mul(z[0], w[1]), mul(z[1], w[0])))
    e60 = ((F(1, 2), 0, 0, 0), (0, F(1, 2), 0, 0))
    img = lambda p: (lambda q: tuple(int(x) for x in tuple(q[0]) + tuple(q[1])))(cmul((p[:4], p[4:]), e60))
    rho = [idx[img(p)] for p in PC.O]; rho_inv = [0] * n
    for i, r in enumerate(rho):
        rho_inv[r] = i
    mir = [idx[tuple(p[:4]) + tuple(-x for x in p[4:])] for p in PC.O]
    adj = [[] for _ in range(n)]
    for u, v in PC.EDGES:
        adj[u].append(v); adj[v].append(u)
    assert not adj[PC.Z0], "the centre must be isolated in the open gadget"
    w = adj[PC.Z1][0]
    def normal(c):
        a, b = c[PC.Z0], c[PC.Z1]; rest = [x for x in range(4) if x not in (a, b)]
        if c[w] == rest[1]:
            rest = rest[::-1]
        pi = {a: 0, b: 1, rest[0]: 2, rest[1]: 3}; return [pi[x] for x in c]
    out, seen = [], set()
    for cf in sorted(glob.glob(os.path.join(ROOT, "runs/mono/hitting_all/ext_*_colouring.txt"))):
        if "/ext_fc" in cf and not os.path.exists(cf + ".ok"):
            continue
        col = [int(x) for x in open(cf).read().split()][:n]
        for m in (0, 1):
            cur = col if m == 0 else [col[mir[i]] for i in range(n)]
            for j in range(6):
                for z in range(4):
                    if z == cur[PC.Z1]:
                        continue
                    c2 = list(cur); c2[PC.Z0] = z; c2 = normal(c2)
                    assert all(c2[u] != c2[v] for u, v in PC.EDGES) and c2[PC.Z0] == 0 and c2[PC.Z1] == 1 and c2[w] != 3
                    key = tuple(c2)
                    if key not in seen:
                        seen.add(key); out.append(c2)
                cur = [cur[rho_inv[i]] for i in range(n)]
    return out


POOL = []


def cegar_fed(nv, base, guarded, Rvars, minutes, log, blockfile=None, phases=None, mini=0, preload=(), local=None):
    sel = nv + 1; t0 = time.time()
    s = Solver(name="cadical195", bootstrap_with=base)
    for c in guarded:
        s.add_clause(c + [-sel])
    for c in preload:
        s.add_clause(c)
    if phases:
        s.set_phases(phases)
    it, sizes, t1s, t2s, raws, used, blocks_so_far = 0, [], [], [], [], set(), [list(c) for c in preload]
    bf = open(blockfile, "w") if blockfile else None
    vof = [(lits[0] - 1) // 4 for lits in Rvars]
    def refuted(Pset):
        return any(all(-l in Pset for l in blk) for blk in blocks_so_far)
    def record(blk, raw, tag):
        nonlocal it
        it += 1; sizes.append(len(blk)); raws.append(raw)
        if bf:
            bf.write(" ".join(map(str, blk)) + " 0\n"); bf.flush()
        s.add_clause(blk); used.update(abs(l) for l in blk); blocks_so_far.append(blk)
        if it <= 5 or it % 10 == 0:
            log(f"  iteration {it} ({tag}): core of {len(blk)} far-region literals (check {t2s[-1]:.1f}s; elapsed {time.time() - t0:.0f}s; raw core {raw})")
    try:
        # phase 1: free candidates from the symmetry pool
        tried = skipped = 0
        for c in POOL:
            if time.time() - t0 > 60 * minutes:
                break
            P = [lits[c[v]] for lits, v in zip(Rvars, vof)]
            if refuted(set(P)):
                skipped += 1; continue
            tried += 1
            a = time.time(); r2 = s.solve(assumptions=[sel] + P); t2s.append(time.time() - a)
            if r2:
                log(f"  pool candidate {tried}: the full formula is SATISFIABLE under its far pattern")
                return "SAT", s.get_model(), dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
            core = [l for l in (s.get_core() or []) if l != sel]; raw = len(core)
            if mini and core:
                core = FC.minimize(s, sel, core, mini)
            blk = [-l for l in core]
            if not blk:
                return "FORCED", None, dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
            record(blk, raw, "pool")
        log(f"  pool phase done: {tried} candidates checked, {skipped} already refuted, {it} new blocking clauses, {time.time() - t0:.0f}s")
        # phase 2: the original loop of tools/far_cores.cegar
        while time.time() - t0 < 60 * minutes:
            a = time.time(); r1 = s.solve(assumptions=[-sel]); t1s.append(time.time() - a)
            if not r1:
                return "FORCED", None, dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
            m = s.get_model(); tr = {x for x in m if x > 0}
            P = [next(l for l in lits if l in tr) for lits in Rvars]
            L = Solver(name="cadical195", bootstrap_with=local(m) + blocks_so_far) if local is not None else None
            while True:
                a = time.time(); r2 = s.solve(assumptions=[sel] + P); t2s.append(time.time() - a)
                if r2:
                    if L: L.delete()
                    return "SAT", s.get_model(), dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
                core = [l for l in (s.get_core() or []) if l != sel]; raw = len(core)
                if mini and core:
                    core = FC.minimize(s, sel, core, mini)
                blk = [-l for l in core]
                if not blk:
                    if L: L.delete()
                    return "FORCED", None, dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
                record(blk, raw, "local" if L else "global")
                if L is None or time.time() - t0 > 60 * minutes:
                    break
                L.add_clause(blk)
                if not L.solve():
                    break
                lm = {x for x in L.get_model() if x > 0}; P = [next(l for l in lits if l in lm) for lits in Rvars]
            if L: L.delete()
        return "UNKNOWN", None, dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
    finally:
        s.delete()
        if bf:
            bf.close()


if __name__ == "__main__":
    if sys.argv[1:2] == ["--selftest"]:
        FC.selftest(print)                       # the original CEGAR self-test (spindle) still passes...
        POOL[:] = []; FC.cegar = cegar_fed       # ...and so does the fed version with an empty pool
        FC.selftest(print)
        sys.exit(0)
    rev = "--reverse-pool" in sys.argv
    if rev:
        sys.argv.remove("--reverse-pool")          # optional: take the pool from the other end (a second run on the same target)
    t = time.time(); POOL[:] = pool()
    if rev:
        POOL.reverse()
    print(f"[{time.strftime('%H:%M:%S')}] candidate pool: {len(POOL)} distinct normalised separating colourings ({time.time() - t:.0f}s)", flush=True)
    FC.cegar = cegar_fed
    FC.main()
