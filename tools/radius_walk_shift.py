"""
Off-centre radius walk (tools/radius_walk.py, plus: before every step the disk centre is re-chosen, on a grid of
+-0.02 in steps of 0.001 around the current centre, to drop the fewest points at the new radius). Step files are named
step_<k>_r<radius>_c<cx>_<cy>_<N>_points.txt with the centre rounded to 4 decimals (certify at that exact centre).

Radius walk (continuation in the radius): from a 5-chromatic unit-distance graph G in an open disk of radius r0, step
the radius down by dr. At each step keep only the points of the current graph strictly inside the new disk and let
tools/cegar_disk.py regrow it (adding points along the unit vectors that block the solver's current 4-colouring)
until no 4-colouring exists; --prune keeps only the solver's unsatisfiable core. Each step starts from an almost
complete graph, so it only has to repair the few points that fell outside - unlike one big jump in radius.

Every closed step is saved as OUTDIR/step_<k>_r<radius>_<N>_points.txt and logged in OUTDIR/progress.jsonl. These are
CANDIDATES: each must be re-proved by tools/certify.py with both solvers before it counts. If a step does not close
within --step-min minutes, dr is halved and the step is retried from the last closed graph; the walk stops when dr
falls below --dr-min (that radius is a wall for this method) or the target radius is reached.

Usage: python -I tools/radius_walk.py GRAPH.txt OUTDIR --cx 0 --cy 0 --r0 1.15 --r-end 0.99 --dr 0.01
                                      [--dr-min 0.0025] [--step-min 45] [--batch 40]
"""
import argparse, json, os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import udg

PY = sys.executable
RES = re.compile(r"RESULT: radius ([0-9.]+): (\d+) points -> (NOT 4-colourable|4-COLOURABLE|unknown)")
K = 4


def _core_child(src, dst):
    """Child process: one CaDiCaL solve with a selector per vertex and a triangle fixed to colours 0,1,2. If UNSAT,
    write the vertices whose selectors are in the failed-assumption core (plus the triangle), peeled of vertices of
    degree < 4, to dst. If SAT (should not happen for a closed step), write nothing."""
    from pysat.solvers import Cadical195
    G = udg.load_points(src); n = len(G); E = [tuple(map(int, e)) for e in udg.unit_edges(G)]
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    tri = next(((i, j, k) for i, j in E for k in sorted(adj[i] & adj[j]) if k > j), ())
    SEL = K * n + 1
    s = Cadical195()
    for v in range(n):
        s.add_clause([-(SEL + v)] + [K * v + c + 1 for c in range(K)])
    for i, j in E:
        for c in range(K):
            s.add_clause([-(K * i + c + 1), -(K * j + c + 1)])
    for c, v in enumerate(tri):
        s.add_clause([K * v + c + 1])
    if s.solve(assumptions=[SEL + v for v in range(n)]):
        return
    alive = {l - SEL for l in (s.get_core() or []) if l >= SEL} | set(tri)
    d = {v: len(adj[v] & alive) for v in alive}
    stack = [v for v in alive if d[v] <= 3 and v not in tri]
    while stack:
        v = stack.pop()
        if v not in alive:
            continue
        alive.discard(v)
        for w in adj[v]:
            if w in alive:
                d[w] -= 1
                if d[w] == 3 and w not in tri:
                    stack.append(w)
    udg.save_points(dst, G[sorted(alive)])


def core_prune(G, minutes, log, workdir):
    """Trim G to a solver core in a child process with a hard time limit (PySAT's CaDiCaL cannot be interrupted).
    The trimmed graph is still not 4-colourable (the core alone forces UNSAT); it remains a candidate for
    tools/certify.py. On timeout, or if no core file appears, G is returned unchanged."""
    src, dst = os.path.join(workdir, "trim_in.txt"), os.path.join(workdir, "trim_out.txt")
    udg.save_points(src, G); t1 = time.time()
    try:
        subprocess.run([PY, "-I", os.path.abspath(__file__), "--core-child", src, dst], timeout=60 * minutes,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except subprocess.TimeoutExpired:
        log(f"  core trim: no answer within {minutes} min; keeping {len(G)} points"); return G
    if not os.path.exists(dst):
        log(f"  core trim: no core written; keeping {len(G)} points"); return G
    T = udg.load_points(dst)
    log(f"  core trim: {len(G)} -> {len(T)} points ({time.time() - t1:.0f}s)")
    return T


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("graph"); ap.add_argument("outdir")
    ap.add_argument("--cx", type=float, default=0.0); ap.add_argument("--cy", type=float, default=0.0)
    ap.add_argument("--r0", type=float, required=True); ap.add_argument("--r-end", type=float, required=True)
    ap.add_argument("--dr", type=float, default=0.01); ap.add_argument("--dr-min", type=float, default=0.0025)
    ap.add_argument("--step-min", type=float, default=45); ap.add_argument("--batch", type=int, default=40)
    ap.add_argument("--trim-min", type=float, default=8, help="time cap for the core trim after each closed step (0 = off)")
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    prog = open(os.path.join(a.outdir, "progress.jsonl"), "a")
    G = udg.load_points(a.graph); r, dr, k = a.r0, a.dr, 0
    log(f"start: {len(G)} points, radius {r}, centre ({a.cx}, {a.cy}); target {a.r_end}, dr {dr}")
    while r - 1e-12 > a.r_end and dr >= a.dr_min - 1e-12:
        rn = round(max(r - dr, a.r_end), 4); k += 1
        F = udg.to_float(G); best = None
        for gx in np.arange(-20, 21) * 0.001:
            for gy in np.arange(-20, 21) * 0.001:
                cx, cy = round(a.cx + gx, 4), round(a.cy + gy, 4)
                d = int((np.hypot(F[:, 0] - cx, F[:, 1] - cy) >= rn).sum())
                if best is None or d < best[0]:
                    best = (d, cx, cy)
        a.cx, a.cy = best[1], best[2]
        log(f"step {k}: centre ({a.cx}, {a.cy}) drops {best[0]} points at radius {rn:.4f}")
        F = udg.to_float(G); inside = np.hypot(F[:, 0] - a.cx, F[:, 1] - a.cy) < rn
        d = os.path.join(a.outdir, f"step_{k:03d}_r{rn:.4f}"); os.makedirs(d, exist_ok=True)
        seed = os.path.join(d, "seed.txt"); udg.save_points(seed, G[inside])
        t1 = time.time()
        with open(os.path.join(d, "grow.log"), "w") as f:
            try:
                subprocess.run([PY, "-I", os.path.join(HERE, "cegar_disk.py"), os.path.join(d, "grow"), "--radius", f"{rn:.4f}",
                                "--centre", str(a.cx), str(a.cy), "--seed-graph", "none", "--seed-file", seed, "--kissat",
                                "--kempe", "--prune", "--batch", str(a.batch), "--hours", str(a.step_min / 60)],
                               stdout=f, stderr=subprocess.STDOUT, timeout=60 * (a.step_min + 10))
            except subprocess.TimeoutExpired:
                pass
        m = None
        for line in open(os.path.join(d, "grow.log")):
            mm = RES.search(line); m = mm or m
        pts = os.path.join(d, "grow", "points.txt")
        if m and m.group(3) == "NOT 4-colourable" and os.path.exists(pts):
            G = udg.load_points(pts); r = rn
            if a.trim_min > 0:
                G = core_prune(G, a.trim_min, log, d)
            out = os.path.join(a.outdir, f"step_{k:03d}_r{rn:.4f}_c{a.cx:.4f}_{a.cy:.4f}_{len(G)}_points.txt"); udg.save_points(out, G)
            rec = {"time": time.strftime("%Y-%m-%d %H:%M:%S"), "step": k, "radius": rn, "centre": [a.cx, a.cy], "points": len(G),
                   "seed_inside": int(inside.sum()), "minutes": round((time.time() - t1) / 60, 1), "file": out}
            prog.write(json.dumps(rec) + "\n"); prog.flush()
            log(f"step {k}: radius {rn:.4f} CLOSED with {len(G)} points (seed {int(inside.sum())} inside; "
                f"{rec['minutes']} min) -> {out} (certify before use)")
        else:
            why = m.group(3) if m else "no result line"
            dr /= 2
            log(f"step {k}: radius {rn:.4f} did not close ({why}, {(time.time() - t1) / 60:.1f} min); halving dr to {dr:g}")
    log(f"done: last closed radius {r} with {len(G)} points" + ("" if r <= a.r_end + 1e-12 else f" (wall: dr < {a.dr_min})"))


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--core-child":
        _core_child(sys.argv[2], sys.argv[3])
    else:
        main()
