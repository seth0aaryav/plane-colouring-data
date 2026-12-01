"""
far_cores_fed2 (30 Nov 14:40): tools/far_cores_fed.py plus three things for the W_A push.
 --pool-shard i/K   take only every K-th pool colouring (offset i), so K workers split the free candidates;
 --refill DIR       when the free candidates are used up and the open-gadget solve finds a NEW separating colouring, save it
                    to DIR (one line of colours) and also try its up-to-36 symmetry variants (mirror x 6 rotations x centre
                    colour) as free candidates before the next expensive solve - one solve buys up to 36 cheap refutations;
                    colourings saved in DIR by any worker join the pool of every later run;
 (the local far-region proposer of far_cores is kept after each new colouring).
Soundness is exactly that of far_cores: candidates are only assumption sets; every blocking clause is the negation of
an UNSAT core of the full formula (open 4H4 + S, pair separated, colour 3 banned at w), and a SAT answer goes through
far_cores' own complete-graph check. Self-test: python -I tools/far_cores_fed2.py --selftest (spindle, original + fed2).
Usage: same arguments as tools/far_cores.py, plus [--pool-shard i/K] [--refill DIR] [--reverse-pool]
"""
import glob, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
from fractions import Fraction as F
import far_cores as FC
import pair_cegar as PC
from pysat.solvers import Solver

N = len(PC.O)
_SYM = {}


def sym():
    if _SYM:
        return _SYM
    idx = {p: i for i, p in enumerate(PC.O)}
    def mul(u, v):
        a, b, c, d = u; e, f, g, h = v
        return (a*e + 3*b*f + 11*c*g + 33*d*h, a*f + b*e + 11*c*h + 11*d*g, a*g + c*e + 3*b*h + 3*d*f, a*h + d*e + b*g + c*f)
    add = lambda u, v: tuple(x + y for x, y in zip(u, v)); neg = lambda u: tuple(-x for x in u)
    cmul = lambda z, w: (add(mul(z[0], w[0]), neg(mul(z[1], w[1]))), add(mul(z[0], w[1]), mul(z[1], w[0])))
    e60 = ((F(1, 2), 0, 0, 0), (0, F(1, 2), 0, 0))
    img = lambda p: (lambda q: tuple(int(x) for x in tuple(q[0]) + tuple(q[1])))(cmul((p[:4], p[4:]), e60))
    rho = [idx[img(p)] for p in PC.O]; rho_inv = [0] * N
    for i, r in enumerate(rho):
        rho_inv[r] = i
    mir = [idx[tuple(p[:4]) + tuple(-x for x in p[4:])] for p in PC.O]
    adj = [[] for _ in range(N)]
    for u, v in PC.EDGES:
        adj[u].append(v); adj[v].append(u)
    assert not adj[PC.Z0], "the centre must be isolated in the open gadget"
    _SYM.update(rho_inv=rho_inv, mir=mir, w=adj[PC.Z1][0]); return _SYM


def normal(c):
    w = sym()["w"]; a, b = c[PC.Z0], c[PC.Z1]; rest = [x for x in range(4) if x not in (a, b)]
    if c[w] == rest[1]:
        rest = rest[::-1]
    pi = {a: 0, b: 1, rest[0]: 2, rest[1]: 3}; return [pi[x] for x in c]


def variants(col):
    """all normalised colourings obtained from col by mirror, 60-deg rotations and recolouring the isolated centre"""
    S = sym(); out, seen = [], set()
    for m in (0, 1):
        cur = list(col) if m == 0 else [col[S["mir"][i]] for i in range(N)]
        for j in range(6):
            for z in range(4):
                if z == cur[PC.Z1]:
                    continue
                c2 = list(cur); c2[PC.Z0] = z; c2 = normal(c2); key = tuple(c2)
                if key not in seen:
                    seen.add(key); out.append(c2)
            cur = [cur[S["rho_inv"][i]] for i in range(N)]
    return out


def proper(c):
    return all(c[u] != c[v] for u, v in PC.EDGES) and c[PC.Z0] == 0 and c[PC.Z1] == 1 and c[sym()["w"]] != 3


def pool(refill_dir=None):
    out, seen = [], set()
    files = [cf for cf in sorted(glob.glob(os.path.join(ROOT, "runs/mono/hitting_all/ext_*_colouring.txt")))
             if not ("/ext_fc" in cf and not os.path.exists(cf + ".ok"))]
    cols = [[int(x) for x in open(cf).read().split()][:N] for cf in files]
    if refill_dir and os.path.isdir(refill_dir):
        for f in sorted(glob.glob(os.path.join(refill_dir, "*.txt"))):
            c = [int(x) for x in open(f).read().split()]
            if len(c) == N:
                cols.append(c)
    for col in cols:
        for v in variants(col):
            if proper(v) and tuple(v) not in seen:
                seen.add(tuple(v)); out.append(v)
    return out


POOL = []; REFILL = [None]


def cegar_fed2(nv, base, guarded, Rvars, minutes, log, blockfile=None, phases=None, mini=0, preload=(), local=None):
    sel = nv + 1; t0 = time.time()
    s = Solver(name="cadical195", bootstrap_with=base)
    for c in guarded:
        s.add_clause(c + [-sel])
    for c in preload:
        s.add_clause(c)
    if phases:
        s.set_phases(phases)
    it, sizes, t1s, t2s, blocks_so_far = 0, [], [], [], [list(c) for c in preload]
    st = lambda: dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
    bf = open(blockfile, "w") if blockfile else None
    vof = [(lits[0] - 1) // 4 for lits in Rvars]
    refuted = lambda Pset: any(all(-l in Pset for l in blk) for blk in blocks_so_far)
    timeup = lambda: time.time() - t0 > 60 * minutes
    def check(P, tag):
        """mode (ii) on the far pattern P: ('SAT', model) / ('FORCED', None) / (None, None) after recording a new clause"""
        nonlocal it
        a = time.time(); r2 = s.solve(assumptions=[sel] + P); t2s.append(time.time() - a)
        if r2:
            return "SAT", s.get_model()
        core = [l for l in (s.get_core() or []) if l != sel]; raw = len(core)
        if mini and core:
            core = FC.minimize(s, sel, core, mini)
        blk = [-l for l in core]
        if not blk:
            return "FORCED", None
        it += 1; sizes.append(len(blk))
        if bf:
            bf.write(" ".join(map(str, blk)) + " 0\n"); bf.flush()
        s.add_clause(blk); blocks_so_far.append(blk)
        if it <= 5 or it % 10 == 0:
            log(f"  iteration {it} ({tag}): core of {len(blk)} far-region literals (check {t2s[-1]:.1f}s; elapsed {time.time() - t0:.0f}s; raw core {raw})")
        return None, blk
    def run_candidates(cands, tag):
        n_try = n_skip = 0
        for c in cands:
            if timeup():
                break
            P = [lits[c[v]] for lits, v in zip(Rvars, vof)]
            if refuted(set(P)):
                n_skip += 1; continue
            n_try += 1; v, x = check(P, tag)
            if v:
                return v, x, n_try, n_skip
        return None, None, n_try, n_skip
    try:
        v, x, a, b = run_candidates(POOL, "pool")
        if v:
            return v, x, st()
        log(f"  pool phase done: {a} candidates checked, {b} already refuted, {it} new blocking clauses, {time.time() - t0:.0f}s")
        k = 0
        while not timeup():
            a1 = time.time(); r1 = s.solve(assumptions=[-sel]); t1s.append(time.time() - a1)
            if not r1:
                return "FORCED", None, st()
            m = s.get_model(); tr = {x for x in m if x > 0}
            P0 = [next(l for l in lits if l in tr) for lits in Rvars]
            v, x = check(P0, "global")
            if v:
                return v, x, st()
            if REFILL[0] and nv >= 4 * N:              # 4H4 runs only (the spindle self-test has no symmetry pool)
                col = [next(c for c in range(4) if 4 * u + c + 1 in tr) for u in range(N)]
                if proper(col):
                    k += 1; os.makedirs(REFILL[0], exist_ok=True)
                    open(os.path.join(REFILL[0], f"col_{time.strftime('%H%M%S')}_{os.getpid()}_{k}.txt"), "w").write(" ".join(map(str, col)) + "\n")
                    v, x, a, b = run_candidates(variants(col), "refill")
                    if v:
                        return v, x, st()
                    log(f"  refill from a new colouring: {a} variants checked, {b} already refuted ({it} clauses so far)")
            if local is not None and not timeup():
                L = Solver(name="cadical195", bootstrap_with=local(m) + blocks_so_far)
                try:
                    while not timeup() and L.solve():
                        lm = {x for x in L.get_model() if x > 0}; P = [next(l for l in lits if l in lm) for lits in Rvars]
                        v, x = check(P, "local")
                        if v:
                            return v, x, st()
                        L.add_clause(x)
                finally:
                    L.delete()
        return "UNKNOWN", None, st()
    finally:
        s.delete()
        if bf:
            bf.close()


if __name__ == "__main__":
    if sys.argv[1:2] == ["--selftest"]:
        FC.selftest(print)
        POOL[:] = []; REFILL[0] = None; FC.cegar = cegar_fed2
        FC.selftest(print)
        c0 = [int(x) for x in open(os.path.join(ROOT, "runs/mono/hitting_all/ext_0_colouring.txt")).read().split()][:N]
        vs = variants(c0)
        print(f"variants of ext_0: {len(vs)}, all proper with (0,0)=0, (8/9,0)=1, w != 3: {all(proper(v) for v in vs)}")
        sys.exit(0)
    shard = None
    if "--pool-shard" in sys.argv:
        k = sys.argv.index("--pool-shard"); i, K = map(int, sys.argv[k + 1].split("/")); del sys.argv[k:k + 2]; shard = (i, K)
    if "--refill" in sys.argv:
        k = sys.argv.index("--refill"); REFILL[0] = sys.argv[k + 1]; del sys.argv[k:k + 2]
    rev = "--reverse-pool" in sys.argv
    if rev:
        sys.argv.remove("--reverse-pool")
    t = time.time(); POOL[:] = pool(REFILL[0])
    if shard:
        POOL[:] = POOL[shard[0]::shard[1]]
    if rev:
        POOL.reverse()
    print(f"[{time.strftime('%H:%M:%S')}] candidate pool: {len(POOL)} colourings (shard {shard}, refill dir {REFILL[0]}) ({time.time() - t:.0f}s)", flush=True)
    FC.cegar = cegar_fed2
    FC.main()
