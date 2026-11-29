"""
Is the shift route to r5 < 1 closed for 4H4?  Test every maximal open-half-plane window of circle points.

If copy 1 = open 4H4 + S1 forces the pair with S1 inside an open half-plane H, and copy 2 = open 4H4 + S2 forces it with
S2 inside H - theta, then copy 1 and the theta-rotation of copy 2 have all circle points in H and a small shift of the
centre gives r5 < 1. Every such S lies inside one of the maximal window sets W (circle points in some open half-plane;
28 up to the mirror y -> -y). If open 4H4 + W does NOT force the pair for every W, no subset does, and the shift route is
closed for this gadget.
Each W is solved by CaDiCaL warm-started (phases) from the verified colouring whose blocked set meets W least
(tools/pair_cegar.py's solve); every colouring is checked on every clause and then on the complete unit-distance graph by
tools/check_mono_colouring.py. UNSAT = W forces (to be re-proved by both solvers).
Usage: python -I tools/window_warm.py OUTDIR EXT_DIR [EXT_DIR ...] [--workers 3] [--budget 4000000]
"""
import argparse, glob, os, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC


def job(args):
    W, warm, budget = args
    return W, PC.solve(W, warm, budget)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("ext", nargs="+")
    ap.add_argument("--workers", type=int, default=3); ap.add_argument("--budget", type=int, default=4000000)
    a = ap.parse_args(); t0 = time.time(); os.makedirs(a.out, exist_ok=True)
    fam = []
    for d in a.ext:
        for cf in sorted(glob.glob(os.path.join(d, "ext_*_colouring.txt"))):
            col = [int(x) for x in open(cf).read().split()][:len(PC.O)]
            fam.append((cf, col, PC.maxadd(col)[1]))
    S = PC.SPOKES; ang = PC.ANG
    mir = {c: next(d for d in S if d[:4] == c[:4] and d[4:] == tuple(-x for x in c[4:])) for c in S}
    wins = {frozenset(d for d in S if (ang[d] - ang[c]) % 360 < 180 - 1e-9) for c in S}
    wins = [W for W in wins if not any(W < V for V in wins)]
    canon = {}
    for W in wins:
        canon.setdefault(min(tuple(sorted(W)), tuple(sorted(mir[c] for c in W))), W)
    tests = list(canon.values())
    print(f"{len(fam)} verified colourings; {len(tests)} maximal half-plane windows (up to the mirror), sizes {sorted({len(W) for W in tests})}", flush=True)
    jobs = [(sorted(W), min(fam, key=lambda f: len(W & f[2]))[1], a.budget) for W in tests]
    res = {"not": 0, "forced": 0, "unknown": 0}
    with ProcessPoolExecutor(a.workers) as ex:
        for W, (r, col) in ex.map(job, jobs):
            lo = min(ang[c] for c in W); name = f"w_{len(W)}_" + "_".join(f"{ang[c]:.1f}" for c in sorted(W, key=lambda c: ang[c]))[:60]
            if r is False:
                res["forced"] += 1; print(f"  window {sorted(ang[c] for c in W)}: CaDiCaL says FORCED - re-prove!", flush=True); continue
            if r is None:
                res["unknown"] += 1; print(f"  window starting {lo}: unknown (budget) ({time.time() - t0:.0f}s)", flush=True); continue
            pf = os.path.join(a.out, name + "_points.txt"); cf = os.path.join(a.out, name + "_colouring.txt")
            with open(pf, "w") as f:
                f.write(f"# open 4H4 plus the {len(W)} circle points of one open half-plane\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
                f.write("".join(" ".join(map(str, p)) + "\n" for p in PC.O + sorted(W)))
            open(cf, "w").write("".join(f"{x}\n" for x in col))
            v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cf, "--pair"],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
            ok = "ALL CHECKS PASSED" in v
            res["not" if ok else "unknown"] += 1
            print(f"  window of {len(W)} circle points from {lo:.1f} deg: {'NOT forced (verified on the complete graph)' if ok else 'colouring FAILED check'} "
                  f"({time.time() - t0:.0f}s)", flush=True)
    print(f"RESULT: {res['not']} of {len(tests)} windows NOT forced (verified), {res['forced']} forced?, {res['unknown']} unknown")


if __name__ == "__main__":
    main()
