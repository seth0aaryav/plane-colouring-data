"""
Cube-and-conquer for "does open 4H4 + one full hexagon of circle points force (0,0) and (8/9,0)?".

The 6 points of a hexagon are all adjacent to (0,0), which has colour 0, and consecutive ones (60 deg apart) are adjacent,
so in any separating colouring they carry one of the 66 proper colourings of the 6-cycle with colours 1, 2, 3. Each such
colouring is a cube (6 assumptions); together the cubes cover every case exactly. Workers solve the cubes incrementally
(CaDiCaL, assumptions; learned clauses carry over between cubes, which is sound) in 50,000-conflict slices until a
per-cube time budget runs out. All 66 UNSAT = forced according to CaDiCaL (then re-prove every cube with Kissat: tools
/far_certify-style independent run). Any SAT cube = a separating colouring of open 4H4 + the hexagon; it is re-checked on
the COMPLETE unit-distance graph by tools/check_mono_colouring.py before it is reported.
Formula: tools/far_cores.formula (pair fixed to colours 0, 1; colour 3 banned at one neighbour of (8/9,0), sound by the
2<->3 swap - which is why the 66 cubes are not reduced further).
Usage: python -I tools/cube_hex.py NAME "a,b,c,d,e,f" OUTDIR [--workers 3] [--cube-minutes 20] [--minutes 480] [--only i,j,..]
"""
import argparse, itertools, os, subprocess, sys, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)

G = {}


def init(spec):
    import far_cores as FC
    PC, S, idx, m, base, guarded, adj, w = FC.formula(spec)
    from pysat.solvers import Solver
    G.update(PC=PC, S=S, idx=idx, m=m, s=Solver(name="cadical195", bootstrap_with=base + guarded))


def run_cube(job):
    i, cube, budget, deadline = job
    s, idx, S = G["s"], G["idx"], G["S"]
    lits = [4 * idx[p] + c + 1 for p, c in zip(S, cube)]
    t = time.time(); r = None
    while r is None and time.time() - t < budget and time.time() < deadline:
        s.conf_budget(50000); r = s.solve_limited(assumptions=lits)
    model = s.get_model() if r else None
    return i, cube, ("UNSAT" if r is False else "SAT" if r else "unknown"), time.time() - t, model


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("name"); ap.add_argument("spec"); ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=3); ap.add_argument("--cube-minutes", type=float, default=20)
    ap.add_argument("--minutes", type=float, default=480); ap.add_argument("--only", default=None)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); t0 = time.time()
    log = lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
    import far_cores as FC
    PC, S, idx, m, base, guarded, adj, w = FC.formula(a.spec)
    assert len(S) == 6
    for p in S:                                         # sanity: consecutive hexagon points are adjacent
        assert sum(1 for d in S if d in PC.CC[p]) == 2
    cubes = [c for c in itertools.product((1, 2, 3), repeat=6) if all(c[k] != c[(k + 1) % 6] for k in range(6))]
    assert len(cubes) == 66
    todo = list(range(66)) if a.only is None else [int(x) for x in a.only.split(",")]
    log(f"{a.name}: hexagon {', '.join(f'{PC.ANG[p]:.1f}' for p in S)}; {len(cubes)} cubes; solving {len(todo)} with {a.workers} workers, "
        f"<= {a.cube_minutes} min per cube")
    deadline = t0 + 60 * a.minutes
    res = open(os.path.join(a.out, a.name + "_cubes.txt"), "a")
    with Pool(a.workers, initializer=init, initargs=(a.spec,)) as pool:
        for i, cube, verdict, sec, model in pool.imap_unordered(run_cube, [(i, cubes[i], 60 * a.cube_minutes, deadline) for i in todo]):
            res.write(f"{i} {''.join(map(str, cube))} {verdict} {sec:.0f}\n"); res.flush()
            log(f"  cube {i:2d} colours {''.join(map(str, cube))}: {verdict} ({sec:.0f}s)")
            if verdict == "SAT":
                tr = {x for x in model if x > 0}; col = [next(c for c in range(4) if 4 * v + c + 1 in tr) for v in range(m)]
                pf, cf = os.path.join(a.out, a.name + "_points.txt"), os.path.join(a.out, a.name + "_colouring.txt")
                with open(pf, "w") as f:
                    f.write(f"# open 4H4 plus the hexagon {a.spec}\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
                    f.write("".join(" ".join(map(str, p)) + "\n" for p in PC.O + S))
                open(cf, "w").write("".join(f"{x}\n" for x in col))
                v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cf, "--pair"],
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
                ok = "ALL CHECKS PASSED" in v
                log(f"RESULT: {a.name}: " + ("NOT forced - separating colouring of open 4H4 + the hexagon VERIFIED on the complete graph" if ok
                                             else "colouring found but it FAILED the complete-graph check"))
                pool.terminate(); return
    done = [l.split() for l in open(os.path.join(a.out, a.name + "_cubes.txt")) if l.strip()]
    st = {}
    for i, c, v, sec in done:
        st[int(i)] = v                                  # the last verdict per cube counts
    nu = sum(1 for i in range(66) if st.get(i) == "UNSAT")
    log(f"RESULT: {a.name}: {nu} of 66 cubes UNSAT, {sum(1 for i in range(66) if st.get(i) == 'unknown')} unknown, "
        f"{66 - len(st)} not yet run" + (" - FORCED according to CaDiCaL: re-prove every cube with Kissat before any claim" if nu == 66 else ""))


if __name__ == "__main__":
    main()
