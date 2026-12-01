"""
far_cores_fed3 (30 Nov 15:30): tools/far_cores_fed2.py plus LIVE CLAUSE SHARING (idea 88).
 --skip-full   (or "skip_full": true for this worker in runs/mono/wa_drive/next_round.json) also skip candidates
                already excluded by ANY known clause as a full colouring (clauses of other far regions included)
 --cubes DIR    (or "cubes": DIR in runs/mono/wa_drive/next_round.json) cube-and-conquer: claim a cube of the
                tree made by tools/wa_cubes.py, search counterexamples only inside it, close it when none is left
 --share GLOB   every ~30 s, read the clauses that other workers have appended to the files matching GLOB (complete lines
                only, own blocking file excluded) and add them to this worker's solver and refutation list.
Soundness: every shared clause is a blocking clause written by another far_cores worker on the SAME formula (open 4H4 +
the same circle points, pair separated, colour 3 banned at w), i.e. the negation of an UNSAT core of that formula, so
it is implied by the formula; adding implied clauses never changes satisfiability. Only files of the same target may be
matched by GLOB (the driver passes runs/mono/wa_drive/*/w*/WA_blocking.cnf etc. for W_A only).
Everything else (pool, shards, refill, local proposer, FORCED/SAT handling) is far_cores_fed2 unchanged.
Self-test: python -I tools/far_cores_fed3.py --selftest (spindle with the original, fed2 and fed3 CEGARs).
"""
import glob, os, random, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import far_cores as FC
import far_cores_fed2 as F2
from pysat.solvers import Solver

SHARE = [None]; SKIPFULL = [False]; CUBES = [None]


# ---- cube-and-conquer (30 Nov 17:15): the cube tree of tools/wa_cubes.py; claims are atomic renames ----
def _cube_log(D, cid, what):
    with open(os.path.join(D, "log", cid + ".txt"), "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {what} pid {os.getpid()}\n")


def cube_claim(D):
    """claim an open cube: (cid, literals, claim path), or None when no cube is open"""
    opens = glob.glob(os.path.join(D, "open", "*.cube")); random.shuffle(opens)
    for p in opens:
        cid = os.path.basename(p)[:-len(".cube")]; dst = os.path.join(D, "claimed", f"{cid}.cube.{os.getpid()}")
        try:
            os.rename(p, dst)
        except OSError:
            continue                                   # another worker was faster
        os.utime(dst); _cube_log(D, cid, "claim")
        return cid, [int(x) for x in open(dst).read().split()], dst
    return None


def cube_close(D, cube, info):
    """the open-gadget solve is unsatisfiable under the cube; record it even if the manager split the cube meanwhile
    (then the record closes the whole subtree)"""
    cid, lits, path = cube
    with open(os.path.join(D, "closed", cid + ".txt"), "w") as f:
        f.write(info + "\n")
    try:
        os.rename(path, os.path.join(D, "closed", cid + ".cube"))
    except OSError:
        pass
    _cube_log(D, cid, "closed")


def cube_release(D, cube):
    cid, lits, path = cube
    try:
        os.rename(path, os.path.join(D, "open", cid + ".cube")); _cube_log(D, cid, "release")
    except OSError:
        pass


class Sharer:
    def __init__(self, pattern, own):
        self.pattern, self.own, self.pos, self.t = pattern, os.path.abspath(own) if own else None, {}, 0.0
    def poll(self, force=False):
        """new complete clauses from other workers' files (list of lists), at most every 30 s"""
        if not self.pattern or (not force and time.time() - self.t < 30):
            return []
        self.t = time.time(); out = []
        for f in glob.glob(self.pattern):
            if self.own and os.path.abspath(f) == self.own:
                continue
            try:
                with open(f, "rb") as fh:
                    fh.seek(self.pos.get(f, 0)); data = fh.read()
            except OSError:
                continue
            k = data.rfind(b"\n")
            if k < 0:
                continue
            self.pos[f] = self.pos.get(f, 0) + k + 1
            for line in data[:k + 1].split(b"\n"):
                t = line.split()
                if t and t[-1] == b"0" and len(t) > 1:
                    c = [int(x) for x in t[:-1]]
                    if all(x < 0 for x in c):
                        out.append(c)
        return out


def cegar_fed3(nv, base, guarded, Rvars, minutes, log, blockfile=None, phases=None, mini=0, preload=(), local=None):
    sel = nv + 1; t0 = time.time()
    s = Solver(name="cadical195", bootstrap_with=base)
    for c in guarded:
        s.add_clause(c + [-sel])
    for c in preload:
        s.add_clause(c)
    if phases:
        s.set_phases(phases)
    it, sizes, t1s, t2s, blocks_so_far = 0, [], [], [], [list(c) for c in preload]
    shared = [0]; sh = Sharer(SHARE[0], blockfile)
    st = lambda: dict(iterations=it, core_sizes=sizes, t1=t1s, t2=t2s)
    bf = open(blockfile, "w") if blockfile else None
    # phase of every clause (pool / refill / global / local), one line per clause, same order (30 Nov 16:55)
    tf = open(blockfile[:-len("_blocking.cnf")] + "_blocking_phase.txt", "w") if blockfile and blockfile.endswith("_blocking.cnf") else None
    counts = {}
    cube, cube_note = [None], [False]                  # the claimed cube (cid, literals, path), if any
    vof = [(lits[0] - 1) // 4 for lits in Rvars]
    refuted = lambda Pset: any(all(-l in Pset for l in blk) for blk in blocks_so_far)
    # a candidate is a FULL colouring: it is already excluded when it agrees with every literal of some known clause,
    # also of clauses from other far regions (other seeds) that the far-pattern test above cannot see (30 Nov 16:50)
    full_refuted = lambda c: any(all(c[(-l - 1) >> 2] == (-l - 1) & 3 for l in blk) for blk in blocks_so_far)
    timeup = lambda: time.time() - t0 > 60 * minutes
    def sync(force=False):
        new = sh.poll(force)
        for c in new:
            s.add_clause(c); blocks_so_far.append(c)
        if new:
            shared[0] += len(new)
    def check(P, tag):
        nonlocal it
        sync()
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
        if tf:
            tf.write(tag + "\n"); tf.flush()
        counts[tag] = counts.get(tag, 0) + 1
        s.add_clause(blk); blocks_so_far.append(blk)
        if it <= 5 or it % 10 == 0:
            log(f"  iteration {it} ({tag}): core of {len(blk)} far-region literals (check {t2s[-1]:.1f}s; elapsed {time.time() - t0:.0f}s; "
                f"raw core {raw}; {shared[0]} clauses received from other workers)")
        return None, blk
    def run_candidates(cands, tag):
        n_try = n_skip = 0
        for c in cands:
            if timeup():
                break
            sync()
            P = [lits[c[v]] for lits, v in zip(Rvars, vof)]
            if refuted(set(P)) or (SKIPFULL[0] and full_refuted(c)):
                n_skip += 1; continue
            n_try += 1; v, x = check(P, tag)
            if v:
                return v, x, n_try, n_skip
        return None, None, n_try, n_skip
    try:
        sync(force=True)
        v, x, a, b = run_candidates(F2.POOL, "pool")
        if v:
            return v, x, st()
        log(f"  pool phase done: {a} candidates checked, {b} already refuted, {it} new blocking clauses, {shared[0]} received, {time.time() - t0:.0f}s")
        k = 0
        while not timeup():
            sync(force=True)
            if CUBES[0]:
                if cube[0] and not os.path.exists(cube[0][2]):
                    log(f"  cube {cube[0][0]} was split or closed by the cube manager - moving on"); cube[0] = None
                if cube[0] is None:
                    cube[0] = cube_claim(CUBES[0])
                    if cube[0]:
                        log(f"  cube {cube[0][0]} claimed (literals {cube[0][1]})")
                    elif not cube_note[0]:
                        cube_note[0] = True; log("  no open cube left - searching the whole space")
            assum = [-sel] + (cube[0][1] if cube[0] else [])
            a1 = time.time(); r1 = s.solve(assumptions=assum); t1s.append(time.time() - a1)
            if not r1:
                core = set(s.get_core() or [])
                if cube[0] and core & set(cube[0][1]):
                    cube_close(CUBES[0], cube[0], f"closed {time.strftime('%Y-%m-%d %H:%M:%S')} by pid {os.getpid()} ({blockfile}): "
                               f"open-gadget solve UNSAT under the cube in {t1s[-1]:.1f}s with {len(blocks_so_far)} clauses known; "
                               f"failed assumptions {sorted(core)}")
                    log(f"  CUBE {cube[0][0]} CLOSED: no counterexample left inside it ({t1s[-1]:.1f}s; {it} clauses so far)")
                    cube[0] = None; continue
                return "FORCED", None, st()
            m = s.get_model(); tr = {x for x in m if x > 0}
            P0 = [next(l for l in lits if l in tr) for lits in Rvars]
            v, x = check(P0, "global")
            if v:
                return v, x, st()
            if F2.REFILL[0] and nv >= 4 * F2.N:
                col = [next(c for c in range(4) if 4 * u + c + 1 in tr) for u in range(F2.N)]
                if F2.proper(col):
                    k += 1; os.makedirs(F2.REFILL[0], exist_ok=True)
                    open(os.path.join(F2.REFILL[0], f"col_{time.strftime('%H%M%S')}_{os.getpid()}_{k}.txt"), "w").write(" ".join(map(str, col)) + "\n")
                    v, x, a, b = run_candidates(F2.variants(col), "refill")
                    if v:
                        return v, x, st()
                    log(f"  refill from a new colouring: {a} variants checked, {b} already refuted ({it} clauses, {shared[0]} received)")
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
        if CUBES[0] and cube[0]:
            cube_release(CUBES[0], cube[0]); log(f"  cube {cube[0][0]} released (time up)")
        s.delete()
        if bf:
            bf.close()
        if tf:
            tf.close()
        log("  clauses by phase: " + (", ".join(f"{k} {v}" for k, v in sorted(counts.items())) or "none"))


def cube_selftest():
    """spindles in cube mode: 3 colours must end FORCED with no cube left claimed; 4 colours must end SAT; claim /
    release / close move the files exactly; a second claimer never gets a claimed cube"""
    import tempfile
    E = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (0, 4), (0, 5), (4, 5), (4, 6), (5, 6)]
    res = []
    for K, want in ((3, "FORCED"), (4, "SAT")):
        lit = lambda v, c: K * v + c + 1
        base = [[lit(v, c) for c in range(K)] for v in range(7)] + [[-lit(a, c), -lit(b, c)] for a, b in E for c in range(K)]
        guarded = [[-lit(3, c), -lit(6, c)] for c in range(K)]
        with tempfile.TemporaryDirectory() as d:
            for sub in ("open", "claimed", "closed", "split", "log"):
                os.makedirs(os.path.join(d, sub))
            for c in range(K):
                open(os.path.join(d, "open", f"c{c}.cube"), "w").write(f"{lit(0, c)}\n")
            CUBES[0] = d; F2.POOL[:] = []; F2.REFILL[0] = None; SHARE[0] = None
            v, m, st = cegar_fed3(7 * K, base, guarded, [[lit(1, c) for c in range(K)], [lit(3, c) for c in range(K)]], 0.5, lambda x: None,
                                  blockfile=os.path.join(d, "t_blocking.cnf"))
            left = os.listdir(os.path.join(d, "claimed")); n_closed = len(glob.glob(os.path.join(d, "closed", "*.cube")))
            res.append((f"spindle {K} colours in cube mode -> {v} (want {want}); cubes closed {n_closed}, still claimed {len(left)}",
                        v == want and not left))
            # unit test of the file protocol
        if K == 3:
            with tempfile.TemporaryDirectory() as d:                                  # a clean tree for the protocol test
                for sub in ("open", "claimed", "closed", "split", "log"):
                    os.makedirs(os.path.join(d, sub))
                open(os.path.join(d, "open", "u.cube"), "w").write("7 8\n")
                a = cube_claim(d); b = cube_claim(d)
                ok = a is not None and a[0] == "u" and a[1] == [7, 8] and b is None and os.path.exists(a[2])
                cube_release(d, a); ok = ok and os.path.exists(os.path.join(d, "open", "u.cube"))
                a = cube_claim(d); cube_close(d, a, "test"); ok = ok and os.path.exists(os.path.join(d, "closed", "u.cube")) \
                    and open(os.path.join(d, "closed", "u.txt")).read().strip() == "test" and not os.listdir(os.path.join(d, "claimed"))
                res.append(("claim / second claim / release / close file protocol", ok))
    CUBES[0] = None
    for name, ok in res:
        print(("ok   " if ok else "FAIL ") + name)
    print("CUBE SELFTEST " + ("PASSED" if all(ok for _, ok in res) else "FAILED"))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--selftest"]:
        FC.selftest(print)
        F2.POOL[:] = []; F2.REFILL[0] = None; SHARE[0] = None; FC.cegar = cegar_fed3
        FC.selftest(print)
        # sharing: a clause file written by "another worker" is picked up, its own file is ignored
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            a, b = os.path.join(d, "w0_blocking.cnf"), os.path.join(d, "w1_blocking.cnf")
            open(a, "w").write("-1 -2 0\n-3 0\n-4"); open(b, "w").write("-9 0\n")
            got = Sharer(os.path.join(d, "*_blocking.cnf"), b).poll(force=True)
            print(f"sharing self-test: read {got} from the other worker's file (expected [[-1, -2], [-3]]; the partial line is held back)"
                  f" -> {'ok' if got == [[-1, -2], [-3]] else 'WRONG'}")
        cube_selftest()
        sys.exit(0)
    if "--cubes" in sys.argv:
        k = sys.argv.index("--cubes"); CUBES[0] = os.path.abspath(sys.argv[k + 1]); del sys.argv[k:k + 2]
    if "--skip-full" in sys.argv:
        sys.argv.remove("--skip-full"); SKIPFULL[0] = True
    if "--share" in sys.argv:
        k = sys.argv.index("--share"); SHARE[0] = sys.argv[k + 1]; del sys.argv[k:k + 2]
    shard = None
    if "--pool-shard" in sys.argv:
        k = sys.argv.index("--pool-shard"); i, K = map(int, sys.argv[k + 1].split("/")); del sys.argv[k:k + 2]; shard = (i, K)
    if "--refill" in sys.argv:
        k = sys.argv.index("--refill"); F2.REFILL[0] = sys.argv[k + 1]; del sys.argv[k:k + 2]
    rev = "--reverse-pool" in sys.argv
    if rev:
        sys.argv.remove("--reverse-pool")
    if shard and not SKIPFULL[0] and "wa_drive" in (sys.argv[1] if len(sys.argv) > 1 else ""):
        try:                                         # A/B switch from the round plan (tools/wa_autopilot.py)
            import json
            cfg0 = json.load(open(os.path.join(os.path.dirname(HERE), "runs/mono/wa_drive/next_round.json")))
            pw = cfg0.get("per_worker") or []
            # a worker beyond the plan's list (autopilot top-up) takes the plan's "defaults" (17:55)
            me0 = pw[shard[0]] if shard[0] < len(pw) and isinstance(pw[shard[0]], dict) else (cfg0.get("defaults") or {})
            SKIPFULL[0] = me0.get("skip_full") is True
        except Exception:
            pass
    if not CUBES[0] and "wa_drive" in (sys.argv[1] if len(sys.argv) > 1 else ""):
        try:                                         # cube mode switched on by the round plan (tools/wa_autopilot.py)
            import json
            cfg = json.load(open(os.path.join(os.path.dirname(HERE), "runs/mono/wa_drive/next_round.json")))
            cd, pw = cfg.get("cubes"), cfg.get("per_worker") or []
            me = pw[shard[0]] if shard and shard[0] < len(pw) and isinstance(pw[shard[0]], dict) else (cfg.get("defaults") or {})
            # per-worker "cube": false keeps this worker on the whole space (cube A/B from round 6, 17:35)
            if isinstance(cd, str) and os.path.isfile(os.path.join(os.path.dirname(HERE), cd, "manifest.json")) and me.get("cube", True) is not False:
                CUBES[0] = os.path.join(os.path.dirname(HERE), cd)
        except Exception:
            pass
    print(f"[{time.strftime('%H:%M:%S')}] pool skip mode: full-colouring check {'ON' if SKIPFULL[0] else 'OFF'}", flush=True)
    print(f"[{time.strftime('%H:%M:%S')}] cube mode: {CUBES[0] or 'off'}", flush=True)
    t = time.time(); F2.POOL[:] = F2.pool(F2.REFILL[0])
    if shard:
        F2.POOL[:] = F2.POOL[shard[0]::shard[1]]
    if rev:
        F2.POOL.reverse()
    print(f"[{time.strftime('%H:%M:%S')}] candidate pool: {len(F2.POOL)} colourings (shard {shard}, refill {F2.REFILL[0]}, share {SHARE[0]}) ({time.time() - t:.0f}s)", flush=True)
    FC.cegar = cegar_fed3
    FC.main()
