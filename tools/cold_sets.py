"""
Settle sets of circle points of 4H4 with COLD solver runs (no warm start): open 4H4 + S, does it force the pair?
For each set: the formula is written (all exact edges: the 54 spokes of H4 are the only unit vectors), CaDiCaL 1.9.5 runs
first (tools/solve_cnf.py, model checked on every clause), then Kissat 4.0.4 if CaDiCaL times out. A colouring found is
re-checked on the complete unit-distance graph by tools/check_mono_colouring.py and saved as an ext_* file usable by
tools/hitting_bound.py / tools/pair_cegar.py. "UNSAT" from a solver = forced (to be re-proved by both solvers).
Usage: python -I tools/cold_sets.py OUTDIR "a,b,c" ["a,b,c" ...] [--jobs 3] [--minutes 12]
"""
import argparse, os, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC


def settle(args):
    out, spec, minutes = args
    angs = [float(x) for x in spec.split(",")]
    S = sorted(c for c in PC.SPOKES if any(abs(((PC.ANG[c] - a + 180) % 360) - 180) < 0.05 for a in angs))
    assert len(S) == len(angs), spec
    O, n = PC.O, len(PC.O); idx = {c: n + k for k, c in enumerate(S)}; m = n + len(S)
    E = list(PC.EDGES)
    for c in S:
        E += [(j, idx[c]) for j in PC.NB[c]] + [(idx[c], idx[d]) for d in PC.CC[c] if d in idx and idx[d] > idx[c]]
    F = [[4 * v + x + 1 for x in range(4)] for v in range(m)] + [[-(4 * a + x + 1), -(4 * b + x + 1)] for a, b in E for x in range(4)]
    F += [[4 * PC.Z0 + 1], [4 * PC.Z1 + 2]]
    name = "c_" + "_".join(f"{a:.1f}" for a in angs)
    cnf, pts = os.path.join(out, name + ".cnf"), os.path.join(out, name + "_points.txt")
    with open(cnf, "w") as f:
        f.write(f"p cnf {4 * m} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
    with open(pts, "w") as f:
        f.write(f"# open 4H4 plus circle points at {spec} deg\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
        f.write("".join(" ".join(map(str, p)) + "\n" for p in O + S))
    for solver, mins in [("cadical195", minutes), ("kissat404", minutes * 1.5)]:
        try:
            r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "solve_cnf.py"), cnf, solver], stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, text=True, timeout=mins * 60).stdout
        except subprocess.TimeoutExpired:
            continue
        if "UNSATISFIABLE" in r:
            return spec, f"{solver} says FORCED (UNSAT) - re-prove with the other solver!"
        true = set(int(x) for x in open(cnf[:-4] + f"_{solver}.model").read().split() if int(x) > 0)
        col = [next(x for x in range(4) if 4 * v + x + 1 in true) for v in range(m)]
        cf = os.path.join(out, "ext_" + name + "_colouring.txt"); pf = os.path.join(out, "ext_" + name + "_points.txt")
        open(cf, "w").write("".join(f"{x}\n" for x in col))
        os.replace(pts, pf)
        v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cf, "--pair"],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        return spec, (f"NOT forced ({solver}; colouring verified on the complete graph)" if "ALL CHECKS PASSED" in v
                      else f"{solver} colouring FAILED the complete-graph check")
    return spec, "unknown (both solvers timed out)"


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("sets", nargs="+")
    ap.add_argument("--jobs", type=int, default=3); ap.add_argument("--minutes", type=float, default=12)
    a = ap.parse_args(); t0 = time.time(); os.makedirs(a.out, exist_ok=True)
    with ProcessPoolExecutor(a.jobs) as ex:
        for spec, verdict in ex.map(settle, [(a.out, s, a.minutes) for s in a.sets]):
            print(f"circle points {spec}: {verdict} ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
