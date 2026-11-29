"""
Rigorous lower bound on the obstruction scale of a finite unit-distance graph G.

Lemma. Let O be any point and theta_1, theta_2, theta_3 unit directions 120 degrees apart. Let
C_k(t) = {p in G : (p - O) . theta_k >= t}. If G - C_k(t) is 4-colourable for k = 1, 2, 3, then every
subgraph of G contained in a disk of radius rho < t is 4-colourable.
Proof. Let D have centre c and radius rho < t. Some theta_k is within 60 degrees of -(c - O), so
(c - O) . theta_k <= 0, and every p in D has (p - O) . theta_k <= rho < t; hence D misses C_k(t), and
the subgraph of G in D is a subgraph of the 4-colourable graph G - C_k(t).

So rho_obs(G) >= t, certified by three explicit 4-colourings (checked edge by edge here, and saved).
Points are put in the caps with a 1e-9 safety margin (a slightly larger cap only weakens what is removed
from consideration, never the conclusion), and the claimed bound is t - 1e-6.

Usage: python -I tools/obstruction_scale.py POINTS.txt OUTDIR --centre CX CY
                                           [--steps 0.002 0.005 0.01 0.02 0.04] [--rotations 6] [--timeout 1800]
"""
import argparse, json, math, multiprocessing as mp, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import udg
K = 4


def _solve(clauses, q):
    from pysat.solvers import Solver
    s = Solver(name="kissat404", bootstrap_with=clauses)
    ok = s.solve(); q.put(s.get_model() if ok else None); s.delete()


def colour(n, E, timeout):
    """4-colouring of the graph (n vertices, edge list E), or None if not 4-colourable, or 'timeout'."""
    var = lambda v, c: K * v + c + 1
    cl = [[var(v, c) for c in range(K)] for v in range(n)] + [[-var(i, c), -var(j, c)] for i, j in E for c in range(K)]
    q = mp.Queue(); p = mp.Process(target=_solve, args=(cl, q)); p.start(); p.join(timeout)
    if p.is_alive():
        p.terminate(); p.join(); return "timeout"
    m = q.get()
    if m is None:
        return None
    col = [0] * n
    for lit in m:
        if 0 < lit <= K * n:
            v, c = divmod(lit - 1, K); col[v] = c
    return col


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("points"); ap.add_argument("outdir")
    ap.add_argument("--centre", type=float, nargs=2, required=True)
    ap.add_argument("--steps", type=float, nargs="+", default=[0.002, 0.005, 0.01, 0.02, 0.04, 0.08])
    ap.add_argument("--rotations", type=int, default=6)
    ap.add_argument("--timeout", type=float, default=1800)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)
    A = udg.load_points(a.points); F = udg.to_float(A); E = udg.unit_edges(A); n = len(A)
    O = np.array(a.centre); R = float(np.max(np.hypot(F[:, 0] - O[0], F[:, 1] - O[1])))
    log(f"{n} points, {len(E)} edges, all within {R:.5f} of the centre")
    best = None
    for h in a.steps:                                   # try t = R - h, from the largest t downwards
        t = R - h
        for r in range(a.rotations):
            phi = 2 * math.pi * r / (3 * a.rotations)
            certs, ok = [], True
            for k in range(3):
                th = phi + 2 * math.pi * k / 3
                proj = (F[:, 0] - O[0]) * math.cos(th) + (F[:, 1] - O[1]) * math.sin(th)
                keep = np.nonzero(proj < t - 1e-9)[0]
                idx = {v: i for i, v in enumerate(keep.tolist())}
                Es = [(idx[i], idx[j]) for i, j in E if i in idx and j in idx]
                col = colour(len(keep), Es, a.timeout)
                if col is None or col == "timeout":
                    log(f"t = R - {h} (= {t:.5f}), rotation {r}: direction {k}: "
                        f"{'NOT 4-colourable' if col is None else 'no answer in time'} ({len(keep)} points)")
                    ok = False; break
                assert udg.is_proper(col, Es), "colouring check failed"
                certs.append({"direction_rad": th, "kept_points": keep.tolist(), "colouring": col})
            if ok:
                best = t - 1e-6
                with open(os.path.join(a.outdir, "certificate.json"), "w") as f:
                    json.dump({"points_file": os.path.abspath(a.points), "centre": list(O), "t": t, "claimed_bound": best,
                               "certificates": certs}, f)
                log(f"PROVED: every subgraph in a disk of radius < {t:.5f} is 4-colourable "
                    f"(R = {R:.5f}, gap {h}); certificate saved")
                break
        if best is not None:
            break
    log(f"RESULT: rho_obs >= {best:.5f} (enclosing radius {R:.5f})" if best is not None else "RESULT: no bound proved")


if __name__ == "__main__":
    main()
