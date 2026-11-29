"""
Large-neighbourhood search ("shrink and regrow") for small 5-chromatic unit-distance graphs in a disk.

Plain vertex deletion stops at a graph in which every vertex is essential (a local minimum). Each LNS cycle:
  1. REMOVE: take the current best graph and delete a random local patch (the k points nearest a random vertex);
  2. REGROW: tools/cegar_disk.py refills the disk from the damaged graph (points p + u along Shukla's unit vectors,
     added when they block the current 4-colouring) until no 4-colouring exists;
  3. SHRINK: tools/shrink.py (proof cores, then single-vertex deletion with a time budget);
  4. ACCEPT if the result has fewer vertices than the current best.
Accepted graphs are saved as OUTDIR/best_<N>_points.txt. Nothing here is a certificate: every accepted graph must be
re-proved by tools/certify.py (both solvers) before it counts.

Usage: python -I tools/lns.py GRAPH.txt OUTDIR --cx 0.4375 --cy -0.3386 --R 1.15 [--frac 0.04] [--grow-min 30]
                               [--shrink-min 40] [--cycles 50] [--seed 1]
"""
import argparse, glob, os, random, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import udg

PY = sys.executable


def run(cmd, log_path, minutes):
    with open(log_path, "w") as f:
        try:
            subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, timeout=60 * minutes)
            return True
        except subprocess.TimeoutExpired:
            return False


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("graph"); ap.add_argument("outdir")
    ap.add_argument("--cx", type=float, required=True); ap.add_argument("--cy", type=float, required=True); ap.add_argument("--R", type=float, required=True)
    ap.add_argument("--frac", type=float, default=0.04); ap.add_argument("--grow-min", type=float, default=30); ap.add_argument("--shrink-min", type=float, default=40)
    ap.add_argument("--cycles", type=int, default=50); ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); rng = random.Random(a.seed); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    best = udg.load_points(a.graph)
    log(f"start: {len(best)} points; disk centre ({a.cx}, {a.cy}) radius {a.R}; remove {a.frac:.0%} per cycle")
    for c in range(1, a.cycles + 1):
        d = os.path.join(a.outdir, f"cycle_{c:03d}"); os.makedirs(d, exist_ok=True)
        F = udg.to_float(best); n = len(best); k = max(5, int(a.frac * n))
        p = rng.randrange(n); near = np.argsort(np.hypot(*(F - F[p]).T))[:k]
        keep = np.setdiff1d(np.arange(n), near)
        udg.save_points(os.path.join(d, "seed.txt"), best[keep])
        grow = os.path.join(d, "grow")
        run([PY, "-I", os.path.join(HERE, "cegar_disk.py"), grow, "--radius", str(a.R), "--centre", str(a.cx), str(a.cy),
             "--seed-graph", "none", "--seed-file", os.path.join(d, "seed.txt"), "--kissat", "--kempe", "--batch", "40",
             "--hours", str(a.grow_min / 60)], os.path.join(d, "grow.log"), a.grow_min + 5)
        pts = os.path.join(grow, "points.txt")
        if not os.path.exists(pts):
            log(f"cycle {c}: removed {k} points around vertex {p}; regrowth did not close in {a.grow_min} min"); continue
        g = udg.load_points(pts)
        run([PY, "-I", os.path.join(HERE, "shrink.py"), pts, os.path.join(d, "shrink"), "--seed", str(c),
             "--phase-b-minutes", str(a.shrink_min * 0.6)], os.path.join(d, "shrink.log"), a.shrink_min)
        bf = os.path.join(d, "shrink", "best_graph.txt")
        res = udg.load_points(bf) if os.path.exists(bf) else g
        msg = f"cycle {c}: removed {k} around vertex {p}; regrown to {len(g)}; shrunk to {len(res)} (best {len(best)})"
        if len(res) < len(best):
            best = res; out = os.path.join(a.outdir, f"best_{len(best)}_points.txt"); udg.save_points(out, best)
            log(msg + f" -> ACCEPTED, saved {out} (certify before use)")
        else:
            log(msg)
    log(f"done: best {len(best)} points")


if __name__ == "__main__":
    main()
