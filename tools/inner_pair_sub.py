"""
Is the pair (8/9, 0) ~ y_A (distance 0.449, both in 8M) forced by a sub-gadget of the open gadget O?  (1 Dec 2026)
Sub-gadget: the points of O within distance rho of a centre point (default: the midpoint of the pair). Writes the formula
"properly 4-coloured, colour(8/9) = 0, colour(y_A) != 0" and runs CaDiCaL with a time limit. SAT: not forced by that
sub-gadget (model checked by the caller if needed). UNSAT: forced - re-check with Kissat and a DRAT proof.
Usage: python -I tools/inner_pair_sub.py OUTDIR RHO [RHO ...] [--seconds 120]
"""
import math, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
out = sys.argv[1]; args = sys.argv[2:]
secs = 120
if "--seconds" in args:
    k = args.index("--seconds"); secs = int(args[k + 1]); args = args[:k] + args[k + 2:]
D = 2592
def flt(p):
    return ((p[0] + p[3] * math.sqrt(33)) / D, (p[5] * math.sqrt(3) + p[6] * math.sqrt(11)) / D)
a, b = PC.Z1, PC.OIDX[(-1728, 0, 0, 576, 0, -576, 576, 0)]
pa, pb = flt(PC.O[a]), flt(PC.O[b]); m = ((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2)
os.makedirs(out, exist_ok=True)
for rho in map(float, args):
    keep = [i for i, p in enumerate(PC.O) if math.dist(flt(p), m) <= rho]
    ki = {i: t for t, i in enumerate(keep)}
    E = [(ki[i], ki[j]) for i, j in PC.EDGES if i in ki and j in ki]
    x = lambda i, col: 4 * i + col + 1
    cls = [[x(i, col) for col in range(4)] for i in range(len(keep))]
    for i, j in E:
        cls += [[-x(i, col), -x(j, col)] for col in range(4)]
    cls += [[x(ki[a], 0)], [-x(ki[b], 0)]]
    f = os.path.join(out, f"sub_rho{rho}.cnf")
    with open(f, "w") as g:
        g.write(f"p cnf {4 * len(keep)} {len(cls)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cls))
    t = time.time()
    r = subprocess.run(["/opt/homebrew/bin/cadical", "-q", "-t", str(secs), f], capture_output=True, text=True)
    ans = "SAT (not forced)" if "s SATISFIABLE" in r.stdout else ("UNSAT (FORCED)" if "s UNSATISFIABLE" in r.stdout else "UNKNOWN")
    print(f"{time.strftime('%H:%M')} rho {rho}: {len(keep)} points, {len(E)} edges: {ans} ({time.time() - t:.0f}s)", flush=True)
