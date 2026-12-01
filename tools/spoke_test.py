"""
Does 4H4 strictly inside the unit circle PLUS a few chosen circle points force (0,0) and (8/9,0)?

If a set S of circle points inside an open half-plane H forces the pair, and so does a set S' inside H - theta
(theta = 2 arcsin(9/16)), then copy 1 (interior + S) and the theta-rotation of copy 2 (interior + S') have all their
circle points in H, the union is not 4-colourable (the two far points are 1 apart), and moving the centre a little
into H puts it strictly inside a disk of radius < 1: r5 < 1. A single circle point is always in an open half-plane.

For each requested angle set: the point file (open 4H4 + the chosen circle points) is written, tools/monopair.py builds
the peeled 4-colouring formula, Kissat looks for a separating colouring (tools/solve_cnf.py checks it on every clause),
and tools/edge_complete_check.py re-checks it on the COMPLETE unit-distance graph of all points.
  NOT forced  = verified separating colouring;  "UNSAT" = Kissat says forced (to be re-proved by both solvers);
  unknown = time limit.
Usage: python -I tools/spoke_test.py OUTDIR "0" "180" "0,60,120" ... [--minutes 20] [--jobs 2]
"""
import argparse, math, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import monopair as M

S3, S11 = math.sqrt(3), math.sqrt(11)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("sets", nargs="+")
    ap.add_argument("--minutes", type=float, default=20); ap.add_argument("--jobs", type=int, default=2); ap.add_argument("--solver", default="cadical195")
    a = ap.parse_args(); t0 = time.time(); os.makedirs(a.out, exist_ok=True)
    O = [l for l in open(os.path.join(ROOT, "runs/mono/4H4_open1.txt")) if l.strip() and not l.startswith("#")]
    C = [tuple(map(int, l.split())) for l in open(os.path.join(ROOT, "runs/mono/m_1_points.txt")) if l.strip() and not l.startswith("#")]
    circ = [p for p in C if M.sq_norm_num(p) == [M.DEN * M.DEN, 0, 0, 0]]
    fl = lambda c: (c[0] + c[1] * S3 + c[2] * S11 + c[3] * S3 * S11) / M.DEN
    ang = {p: math.degrees(math.atan2(fl(p[4:]), fl(p[:4]))) % 360 for p in circ}

    def run(spec):
        want = [float(x) for x in spec.split(",")]
        S = [p for p in circ if any(abs(((ang[p] - w + 180) % 360) - 180) < 0.05 for w in want)]
        assert len(S) == len(want), f"{spec}: matched {len(S)} circle points"
        tag = "s_" + "_".join(f"{w:.1f}" for w in want)
        src = os.path.join(a.out, tag + "_src.txt"); pre = os.path.join(a.out, tag)
        with open(src, "w") as f:
            f.write(f"# open 4H4 plus circle points at {spec} deg\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
            f.write("".join(O) + "".join(" ".join(map(str, p)) + "\n" for p in S))
        subprocess.run([sys.executable, "-I", os.path.join(HERE, "monopair.py"), src, "1", pre], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        try:
            r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "solve_cnf.py"), pre + ".cnf", a.solver],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=a.minutes * 60).stdout
        except subprocess.TimeoutExpired:
            return spec, f"unknown (no answer in {a.minutes:g} min)"
        if "UNSATISFIABLE" in r:
            return spec, f"UNSAT according to {a.solver} - FORCED? re-prove with both solvers"
        v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "edge_complete_check.py"), src, pre + "_points.txt", pre + ".cnf",
                            pre + f"_{a.solver}.model", "--save", pre + "_colouring.txt"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        return spec, ("NOT forced (colouring verified on the complete graph)" if "RESULT: VERIFIED" in v else "SAT but NOT verified:\n" + v[-400:])

    with ThreadPoolExecutor(a.jobs) as ex:
        for spec, verdict in ex.map(run, a.sets):
            print(f"circle points at {spec} deg: {verdict} ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
