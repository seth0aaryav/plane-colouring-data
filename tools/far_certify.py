"""
Independent (second-solver) check of a FORCED answer from tools/far_cores.py.

far_cores proves "open 4H4 + S forces the pair" by (1) a list of blocking clauses B, each claimed to follow from the
formula F (F plus the far-region pattern refuted by B is unsatisfiable), and (2) the claim that the open-gadget clauses
plus all blocking clauses are unsatisfiable. This tool re-proves BOTH parts with another solver (Kissat by default),
from scratch: for every B it solves F + (the pattern B forbids) and needs UNSAT; then it solves base + all B and needs
UNSAT. If both hold, F is unsatisfiable by an argument checked entirely by the second solver. (F contains the colour-3 ban
at one neighbour of (8/9,0), which is sound by the 2<->3 colour swap.)
Usage: python -I tools/far_certify.py "a,b,c,..." BLOCKS.cnf [MORE.cnf ...] [--solver kissat404] [--jobs 2] [--cubes DIR]
       python -I tools/far_certify.py --selftest
"""
import argparse, os, sys, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from pysat.solvers import Solver

_F = None; _SOLVER = None


def _init(spec, solver):
    global _F, _SOLVER
    import far_cores as FC
    PC, S, idx, m, base, guarded, adj, w = FC.formula(spec); _F = base + guarded; _SOLVER = solver


def _check(B):
    with Solver(name=_SOLVER, bootstrap_with=_F + [[-l] for l in B]) as s:
        return not s.solve()


def certify(F, base, blocks, solver, log, jobs=1, spec=None):
    t0 = time.time()
    if any(len(B) == 0 for B in blocks):
        # far_cores stopped with an EMPTY core: F itself was refuted, so the second solver must refute F directly
        with Solver(name=solver, bootstrap_with=F) as s:
            sat = s.solve()
        log(f"F alone: {'SATISFIABLE - NOT certified' if sat else 'UNSATISFIABLE'} according to {solver} ({time.time() - t0:.0f}s)")
        return not sat
    if jobs > 1 and spec is not None:
        with Pool(jobs, initializer=_init, initargs=(spec, solver)) as p:
            ok = p.map(_check, blocks, chunksize=4)
    else:
        global _F, _SOLVER
        _F, _SOLVER = F, solver; ok = [_check(B) for B in blocks]
    bad = [i for i, x in enumerate(ok) if not x]
    log(f"blocking clauses implied by F according to {solver}: {len(ok) - len(bad)} of {len(ok)} ({time.time() - t0:.0f}s)"
        + (f"; NOT implied: {bad[:10]}" if bad else ""))
    with Solver(name=solver, bootstrap_with=base + blocks) as s:
        master_sat = s.solve()
    log(f"open-gadget clauses + all blocking clauses: {'SATISFIABLE - the argument is incomplete' if master_sat else 'UNSATISFIABLE'} "
        f"according to {solver} ({time.time() - t0:.0f}s)")
    return not bad and not master_sat


def selftest(log):
    import far_cores as FC
    E = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (0, 4), (0, 5), (4, 5), (4, 6), (5, 6)]
    K = 3; lit = lambda v, c: K * v + c + 1
    base = [[lit(v, c) for c in range(K)] for v in range(7)] + [[-lit(a, c), -lit(b, c)] for a, b in E for c in range(K)]
    guarded = [[-lit(3, c), -lit(6, c)] for c in range(K)]
    bf = "/tmp/far_certify_selftest_blocks.cnf"
    v, m, st = FC.cegar(7 * K, base, guarded, [[lit(1, c) for c in range(K)], [lit(3, c) for c in range(K)]], 1, log, blockfile=bf)
    blocks = [list(map(int, l.split()))[:-1] for l in open(bf) if l.strip()]
    ok1 = v == "FORCED" and certify(base + guarded, base, blocks, "kissat404", log)
    # negative control: a clause that is NOT implied (the 4-colourable spindle with vertex 1 = colour 0 is satisfiable)
    K = 4; lit = lambda v, c: K * v + c + 1
    base4 = [[lit(v, c) for c in range(K)] for v in range(7)] + [[-lit(a, c), -lit(b, c)] for a, b in E + [(3, 6)] for c in range(K)]
    ok2 = not certify(base4, base4, [[-lit(1, 0)]], "kissat404", log)
    # third control: master-refutation path. Spindle with 3 colours, guard the edge (0,1): the guarded clauses alone do not
    # make F unsatisfiable without the far pattern, so the argument must end with the master step
    K = 3; lit = lambda v, c: K * v + c + 1
    E2 = [e for e in E if e != (0, 1)]
    base3 = [[lit(v, c) for c in range(K)] for v in range(7)] + [[-lit(a, c), -lit(b, c)] for a, b in E2 + [(3, 6)] for c in range(K)]
    g3 = [[-lit(0, c), -lit(1, c)] for c in range(K)]
    v3, _, _ = FC.cegar(7 * K, base3, g3, [[lit(v, c) for c in range(K)] for v in range(7)], 1, log, blockfile=bf)
    b3 = [list(map(int, l.split()))[:-1] for l in open(bf) if l.strip()]
    ok3 = v3 == "FORCED" and certify(base3 + g3, base3, b3, "kissat404", log)
    log(f"SELFTEST {'PASSED' if ok1 and ok2 and ok3 else 'FAILED'} (spindle 3 colours certified: {ok1}; bogus clause rejected: {ok2}; "
        f"master-path run certified: {ok3}, {len(b3)} blocking clauses, {sum(1 for b in b3 if not b)} empty)")


# ---- cube-partitioned master step (30 Nov 17:20, for tools/wa_cubes.py + far_cores_fed3 --cubes) ----
_BASE, _BLOCKS = None, None


def _init_cubes(spec, solver, blocks):
    global _F, _SOLVER, _BASE, _BLOCKS
    import far_cores as FC
    PC, S, idx, m, base, guarded, adj, w = FC.formula(spec); _F = base + guarded; _BASE = base; _BLOCKS = blocks; _SOLVER = solver


def _check_leaf(lits):
    with Solver(name=_SOLVER, bootstrap_with=_BASE + _BLOCKS + [[l] for l in lits]) as s:
        return not s.solve()


def certify_cubes(F, base, blocks, solver, log, cubedir, jobs=1, spec=None, edges=None):
    """instead of one master solve of base + blocks: the cube tree covers every assignment of its split vertices (each
    assignment is a leaf or contradicts an edge of the gadget), every leaf is closed, base + blocks + leaf is UNSAT
    for every leaf, every edge-refuted assignment contradicts base, and every blocking clause is implied by F"""
    import json
    import wa_cubes as WC
    t0 = time.time()
    ok_cov, counts, probs = WC.verify(cubedir, edges=edges)
    log(f"cube tree coverage: {'OK' if ok_cov else 'FAILED ' + str(probs[:3])}; leaves {counts}")
    man = json.load(open(os.path.join(cubedir, "manifest.json")))
    leaves = [cid for cid, nd in man["nodes"].items() if not nd["children"]]
    open_leaves = [cid for cid in leaves if WC.status_of(cubedir, cid) != "closed"]
    if open_leaves:
        log(f"leaves not closed: {open_leaves[:10]} ({len(open_leaves)} of {len(leaves)})")
    leaf_lits = [[int(x) for x in open(os.path.join(cubedir, "closed", cid + ".cube")).read().split()] for cid in leaves if cid not in open_leaves]
    bad_ref = 0
    for r in man["refuted"]:
        with Solver(name=solver, bootstrap_with=base + [[l] for l in r["lits"]]) as s:
            bad_ref += bool(s.solve())
    log(f"edge-refuted assignments that contradict the open gadget: {len(man['refuted']) - bad_ref} of {len(man['refuted'])}")
    if jobs > 1 and spec is not None:
        with Pool(jobs, initializer=_init_cubes, initargs=(spec, solver, blocks)) as p:
            okc = p.map(_check, blocks, chunksize=4); okl = p.map(_check_leaf, leaf_lits, chunksize=1)
    else:
        global _F, _SOLVER, _BASE, _BLOCKS
        _F, _SOLVER, _BASE, _BLOCKS = F, solver, base, blocks
        okc = [_check(B) for B in blocks]; okl = [_check_leaf(L) for L in leaf_lits]
    badc = [i for i, x in enumerate(okc) if not x]; badl = [i for i, x in enumerate(okl) if not x]
    log(f"blocking clauses implied by F according to {solver}: {len(okc) - len(badc)} of {len(okc)}" + (f"; NOT implied: {badc[:10]}" if badc else ""))
    log(f"leaf cubes where open gadget + blocking clauses is UNSATISFIABLE according to {solver}: {len(okl) - len(badl)} of {len(okl)} "
        f"({time.time() - t0:.0f}s)")
    return ok_cov and not open_leaves and not bad_ref and not badc and not badl and len(leaf_lits) == len(leaves) > 0


def cube_selftest(log):
    import tempfile
    import wa_cubes as WC
    K = 4; lit = lambda v, c: K * v + c + 1
    def colouring(n, E):
        return [[lit(v, c) for c in range(K)] for v in range(n)] + [[-lit(a, c), -lit(b, c)] for a, b in E for c in range(K)]
    K5 = [(a, b) for a in range(5) for b in range(a + 1, 5)]; K4 = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    res = []
    for name, n, E, want, close_all in (("K5 (not 4-colourable)", 5, K5, True, True), ("K4 (4-colourable)", 4, K4, False, True),
                                        ("K5 with one leaf left open", 5, K5, False, False)):
        base = colouring(n, E); edges = {(min(a, b), max(a, b)) for a, b in E}
        with tempfile.TemporaryDirectory() as t:
            D = os.path.join(t, "cubes"); WC.init(D, 2, freq={0: 9, 1: 8, 2: 7}, edges=edges, banned=set())
            leaves = sorted(os.listdir(os.path.join(D, "open")))
            for f in (leaves if close_all else leaves[1:]):
                os.replace(os.path.join(D, "open", f), os.path.join(D, "closed", f))
            got = certify_cubes(base, base, [], "kissat404", lambda x: None, D, edges=edges)
        res.append((f"{name}: certified {got} (want {want})", got == want))
    for name, ok in res:
        log(("ok   " if ok else "FAIL ") + name)
    log("CUBE CERTIFY SELFTEST " + ("PASSED" if all(ok for _, ok in res) else "FAILED"))


def main():
    log = lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
    if sys.argv[1:2] == ["--selftest"]:
        selftest(log); cube_selftest(log); return
    ap = argparse.ArgumentParser(); ap.add_argument("spec"); ap.add_argument("blocks", nargs="+")
    ap.add_argument("--solver", default="kissat404"); ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--cubes", default=None, help="cube tree of tools/wa_cubes.py: certify the master step per leaf cube")
    a = ap.parse_args()
    import far_cores as FC
    PC, S, idx, m, base, guarded, adj, w = FC.formula(a.spec)
    blocks = [list(map(int, l.split()))[:-1] for f in a.blocks for l in open(f) if l.strip()]
    log(f"{len(S)} circle points; {len(blocks)} blocking clauses from {len(a.blocks)} file(s)")
    if a.cubes:
        ok = certify_cubes(base + guarded, base, blocks, a.solver, log, a.cubes, jobs=a.jobs, spec=a.spec)
    else:
        ok = certify(base + guarded, base, blocks, a.solver, log, jobs=a.jobs, spec=a.spec)
    log("RESULT: " + ("CERTIFIED by " + a.solver + ": open 4H4 + these circle points FORCES the pair" + (" (cube-partitioned)" if a.cubes else "")
                      if ok else "NOT certified"))


if __name__ == "__main__":
    main()
