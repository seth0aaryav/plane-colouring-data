"""
One unlimited solve of "open 4H4 + a set S of its circle points: is the pair (0,0), (8/9,0) forced?" with one solver.

The formula is the one of tools/cold_sets.py (all exact unit-distance edges: the 54 spokes of H4 are the only unit vectors
of 4H4; (0,0) gets colour 0 and (8/9,0) colour 1, which is no loss since colours can be renamed). With --wban, colour 3 is
also banned at one neighbour w of (8/9,0): sound, because once those two colours are fixed, colours 2 and 3 can be swapped
everywhere, and w cannot have colour 1, so any colouring with w = 3 becomes one with w = 2.
A model is checked on every clause (tools/solve_cnf.py) and the colouring is then re-checked on the COMPLETE
unit-distance graph by tools/check_mono_colouring.py before "NOT forced" is printed. "FORCED" means: this solver says UNSAT
(to be confirmed by the other solver before anything is claimed).
Usage: python -I tools/window_solve.py OUTDIR "a,b,c,..." SOLVER --name NAME [--wban]
"""
import argparse, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("spec"); ap.add_argument("solver")
    ap.add_argument("--name", required=True); ap.add_argument("--wban", action="store_true")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); t0 = time.time()
    angs = [float(x) for x in a.spec.split(",")]
    S = sorted(c for c in PC.SPOKES if any(abs(((PC.ANG[c] - t + 180) % 360) - 180) < 0.05 for t in angs))
    assert len(S) == len(angs), "angle list does not match the circle points"
    O, n = PC.O, len(PC.O); idx = {c: n + k for k, c in enumerate(S)}; m = n + len(S)
    E = list(PC.EDGES)
    for c in S:
        E += [(j, idx[c]) for j in PC.NB[c]] + [(idx[c], idx[d]) for d in PC.CC[c] if d in idx and idx[d] > idx[c]]
    F = [[4 * v + x + 1 for x in range(4)] for v in range(m)] + [[-(4 * u + x + 1), -(4 * v + x + 1)] for u, v in E for x in range(4)]
    F += [[4 * PC.Z0 + 1], [4 * PC.Z1 + 2]]
    note = ""
    if a.wban:
        w = next(v if u == PC.Z1 else u for u, v in E if PC.Z1 in (u, v))
        F.append([-(4 * w + 4)]); note = f"; colour 3 banned at vertex {w} (a neighbour of (8/9,0))"
    cnf, pts = os.path.join(a.out, a.name + ".cnf"), os.path.join(a.out, a.name + "_points.txt")
    with open(cnf, "w") as f:
        f.write(f"p cnf {4 * m} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
    with open(pts, "w") as f:
        f.write(f"# open 4H4 plus circle points at {a.spec} deg\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
        f.write("".join(" ".join(map(str, p)) + "\n" for p in O + S))
    print(f"{time.strftime('%H:%M')} {a.name}: open 4H4 + {len(S)} circle points ({m} points, {len(E)} edges, {len(F)} clauses{note}); "
          f"solving with {a.solver}, no time limit", flush=True)
    r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "solve_cnf.py"), cnf, a.solver],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    print(r.strip(), flush=True)
    if "UNSATISFIABLE" in r:
        print(f"{time.strftime('%H:%M')} RESULT: {a.name}: FORCED according to {a.solver} (UNSAT) - confirm with the other solver ({time.time() - t0:.0f}s)", flush=True)
        return
    if "SATISFIABLE" not in r:
        print(f"{time.strftime('%H:%M')} RESULT: {a.name}: solver FAILED (no answer) ({time.time() - t0:.0f}s)", flush=True)
        return
    true = set(int(x) for x in open(cnf[:-4] + f"_{a.solver}.model").read().split() if int(x) > 0)
    col = [next(x for x in range(4) if 4 * v + x + 1 in true) for v in range(m)]
    cf = os.path.join(a.out, a.name + f"_{a.solver}_colouring.txt")
    open(cf, "w").write("".join(f"{x}\n" for x in col))
    v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pts, cf, "--pair"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    print(v.strip()[-600:], flush=True)
    ok = "ALL CHECKS PASSED" in v
    print(f"{time.strftime('%H:%M')} RESULT: {a.name}: " + ("NOT forced (colouring verified on the complete graph)" if ok
          else "colouring FAILED the complete-graph check") + f" ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
