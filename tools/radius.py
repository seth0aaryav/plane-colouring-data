"""
Smaller-disk search: find a 5-chromatic subgraph that fits in a SMALLER disk.

Idea: keep only the points within distance r of a centre c, and ask whether what is left
still cannot be 4-coloured. More points never make colouring easier, so the answer is
monotone in r and a binary search finds the smallest r that works for that centre.
Then the centre is moved to the middle of the surviving points and the search repeats.

Only sets PROVEN not 4-colourable (solver says UNSAT) are ever saved. A test that hits its
time limit counts as "not proven", so the saved radius is always valid but may not be the
smallest possible. certify.py re-checks any result from the point file alone.

Usage:
  python -I tools/radius.py GRAPH.txt OUTDIR [--minutes-per-test 40] [--hours 6]
"""

import argparse
import json
import math
import os
import random
import sys
import time
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pysat.solvers import Solver

import udg

K = 4


def enclosing_circle(P, seed=0):
    """Smallest enclosing circle of float points (Welzl, move-to-front). Returns (cx, cy, r)."""
    pts = [tuple(p) for p in P.tolist()]
    random.Random(seed).shuffle(pts)

    def circ2(a, b):
        return ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, math.dist(a, b) / 2)

    def circ3(a, b, c):
        d = 2 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]))
        if abs(d) < 1e-14:
            return max((circ2(a, b), circ2(a, c), circ2(b, c)), key=lambda t: t[2])
        ux = ((a[0] ** 2 + a[1] ** 2) * (b[1] - c[1]) + (b[0] ** 2 + b[1] ** 2) * (c[1] - a[1])
              + (c[0] ** 2 + c[1] ** 2) * (a[1] - b[1])) / d
        uy = ((a[0] ** 2 + a[1] ** 2) * (c[0] - b[0]) + (b[0] ** 2 + b[1] ** 2) * (a[0] - c[0])
              + (c[0] ** 2 + c[1] ** 2) * (b[0] - a[0])) / d
        return (ux, uy, math.dist((ux, uy), a))

    inside = lambda c, p: math.dist((c[0], c[1]), p) <= c[2] + 1e-12
    c = (pts[0][0], pts[0][1], 0.0)
    for i, p in enumerate(pts):
        if inside(c, p):
            continue
        c = (p[0], p[1], 0.0)
        for j in range(i):
            q = pts[j]
            if inside(c, q):
                continue
            c = circ2(p, q)
            for k in range(j):
                s = pts[k]
                if not inside(c, s):
                    c = circ3(p, q, s)
    return c


def rational_disk(A, cx, cy):
    """A rational centre near (cx, cy) and a rational radius R (5 decimals) such that every
    point is PROVABLY strictly inside the open disk."""
    fx, fy = Fraction(round(cx * 10 ** 5), 10 ** 5), Fraction(round(cy * 10 ** 5), 10 ** 5)
    worst = udg.max_sq_dist_from(A, fx, fy)
    R = Fraction(math.isqrt(int(worst * 10 ** 10)) + 2, 10 ** 5)
    assert worst < R * R
    return fx, fy, R


def plain_search(args, E, adj, P, circle, best, save, out_of_time, log):
    """Smaller-disk search with a fresh solver and NO assumptions for every test. Each test is
    several times faster than in the incremental search, but nothing is reused between tests.
    A saved set is ALL points within the tested radius (after removing points with at most 3
    neighbours, which never matter for 4-colourability), proven not 4-colourable. Cutting the
    number of points in it is a separate job (shrink.py)."""
    cx, cy, r_full = circle
    var = lambda v, c: v * K + c + 1

    def peel(active):
        active = set(active)
        deg = {v: len(adj[v] & active) for v in active}
        stack = [v for v in active if deg[v] <= K - 1]
        while stack:
            v = stack.pop()
            if v not in active:
                continue
            active.discard(v)
            for u in adj[v] & active:
                deg[u] -= 1
                if deg[u] <= K - 1:
                    stack.append(u)
        return active

    def clip(centre, r):
        d = np.hypot(P[:, 0] - centre[0], P[:, 1] - centre[1])
        return peel(np.nonzero(d <= r)[0].tolist()), d

    def test(active, d):
        """'unsat' = proven not 4-colourable, 'sat' = a 4-colouring exists, 'unknown' = time limit."""
        if not active:
            return "sat", 0.0
        t = time.time()
        tri = None
        for i in sorted(active, key=lambda v: d[v])[:300]:      # a triangle near the centre
            ni = adj[i] & active
            for j in ni:
                common = ni & adj[j]
                if common:
                    tri = (i, j, next(iter(common)))
                    break
            if tri:
                break
        clauses = [[var(v, c) for c in range(K)] for v in active]
        if tri:
            clauses += [[var(v, c)] for c, v in enumerate(tri)]
        for i, j in E:
            if i in active and j in active:
                clauses += [[-var(i, c), -var(j, c)] for c in range(K)]
        solver = Solver(name=args.solver, bootstrap_with=clauses)
        try:
            while True:
                solver.conf_budget(500000)
                res = solver.solve_limited()
                if res is not None:
                    return ("sat" if res else "unsat"), time.time() - t
                if (time.time() - t) / 60 > args.minutes_per_test:
                    return "unknown", time.time() - t
        finally:
            solver.delete()

    centre, r_ok, shift, it = (cx, cy), r_full, 0.012, 0
    while not out_of_time():
        it += 1
        # 1. shrink the radius around this centre: growing steps while it works, then bisect
        r_fail, step = None, args.first_step
        while not out_of_time():
            if r_fail is None:
                r_try, step = r_ok - step, step * 2
            else:
                if r_ok - r_fail < args.min_gap:
                    break
                r_try = (r_ok + r_fail) / 2
            keep, d = clip(centre, r_try)
            res, secs = test(keep, d)
            log(f"centre {it} ({centre[0]:.5f}, {centre[1]:.5f}): all points within {r_try:.5f} ({len(keep)} pts) -> {res} ({secs:.0f}s)")
            if res == "unsat":
                r_ok = min(r_try, float(d[sorted(keep)].max()))
                save(keep, f"all points within {r_try:.5f} of ({centre[0]:.5f}, {centre[1]:.5f})")
            else:
                r_fail = r_try
        if out_of_time():
            break
        # 2. move to the middle of the best set, if that is somewhere else
        if best["r"] <= r_full:
            c = best["circle"]
            if math.dist(c[:2], centre) > 2e-4:
                centre, r_ok = (c[0], c[1]), c[2] + 1e-9
                continue
        # 3. try the same disk, slightly smaller, shifted in 8 directions
        r_base = min(best["r"], r_full)
        moved = False
        for k in range(8):
            if out_of_time():
                break
            a = 2 * math.pi * (k + 0.5 * (it % 2)) / 8
            c2 = (centre[0] + shift * math.cos(a), centre[1] + shift * math.sin(a))
            r_try = r_base - args.min_gap
            keep, d = clip(c2, r_try)
            res, secs = test(keep, d)
            log(f"shifted centre ({c2[0]:.5f}, {c2[1]:.5f}): all points within {r_try:.5f} ({len(keep)} pts) -> {res} ({secs:.0f}s)")
            if res == "unsat":
                save(keep, f"all points within {r_try:.5f} of ({c2[0]:.5f}, {c2[1]:.5f})")
                centre, r_ok, moved = c2, min(r_try, float(d[sorted(keep)].max())), True
                break
        if not moved:
            shift /= 2
            if shift < 0.003:
                log("no shifted disk works either; stopping")
                break


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("graph")
    ap.add_argument("outdir")
    ap.add_argument("--solver", default="cadical195")
    ap.add_argument("--minutes-per-test", type=float, default=40)
    ap.add_argument("--hours", type=float, default=6)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--plain", action="store_true",
                    help="fresh solver and no assumptions for every test (faster per test)")
    ap.add_argument("--first-step", type=float, default=0.004)
    ap.add_argument("--min-gap", type=float, default=0.002)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    rng = random.Random(args.seed)
    A = udg.load_points(args.graph)
    n = len(A)
    E = udg.unit_edges(A)
    adj = udg.adjacency(n, E)
    P = udg.to_float(A)
    t0 = time.time()

    def log(msg):
        print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {msg}", flush=True)

    cx, cy, r_full = enclosing_circle(P)
    log(f"{n} points, {len(E)} edges; smallest enclosing circle: centre ({cx:.5f}, {cy:.5f}), radius {r_full:.5f}")

    best = {"r": r_full + 1}

    def save(verts, note):
        verts = sorted(verts)
        c = enclosing_circle(P[verts])
        if c[2] >= best["r"] - 1e-9:
            return
        fx, fy, R = rational_disk(A[verts], c[0], c[1])
        best.update(r=c[2], circle=c)
        udg.save_points(os.path.join(args.outdir, "best_graph.txt"), A[verts])
        info = {"time": time.strftime("%Y-%m-%d %H:%M:%S"), "minutes": round((time.time() - t0) / 60, 1),
                "vertices": len(verts), "radius_float": round(c[2], 6),
                "disk_centre": [str(fx), str(fy)], "disk_radius": str(R), "note": note}
        with open(os.path.join(args.outdir, "best.json"), "w") as f:
            json.dump(info, f, indent=1)
        with open(os.path.join(args.outdir, "progress.jsonl"), "a") as f:
            f.write(json.dumps(info) + "\n")
        log(f"SAVED {len(verts)} vertices in a disk of radius {float(R):.5f} ({note})")

    out_of_time = lambda: (time.time() - t0) / 3600 > args.hours
    if args.plain:
        plain_search(args, E, adj, P, (cx, cy, r_full), best, save, out_of_time, log)
        log(f"FINISHED: best radius {best['r']:.5f}" if best["r"] <= r_full else "FINISHED: no smaller disk found")
        return

    # permanent triangle: the one closest to the centre, so it survives every clipping
    best_tri, best_d = None, 1e9
    dist_c = np.hypot(P[:, 0] - cx, P[:, 1] - cy)
    for i in np.argsort(dist_c)[:400]:
        for j in adj[i]:
            for k in adj[i] & adj[j]:
                d = max(dist_c[i], dist_c[j], dist_c[k])
                if d < best_d:
                    best_tri, best_d = (int(i), int(j), int(k)), d
    tri = best_tri
    assert tri is not None, "no triangle near the centre"
    tri_set = set(tri)

    def peel(active):
        active = set(active) | tri_set
        deg = {v: len(adj[v] & active) for v in active}
        stack = [v for v in active if deg[v] <= K - 1 and v not in tri_set]
        while stack:
            v = stack.pop()
            if v not in active:
                continue
            active.discard(v)
            for u in adj[v] & active:
                deg[u] -= 1
                if deg[u] <= K - 1 and u not in tri_set:
                    stack.append(u)
        return active

    var = lambda v, c: v * K + c + 1
    sel = lambda v: n * K + v + 1
    solver = Solver(name=args.solver)
    for v in range(n):
        if v in tri_set:
            solver.add_clause([var(v, tri.index(v))])
        else:
            solver.add_clause([-sel(v)] + [var(v, c) for c in range(K)])
    for i, j in E:
        for c in range(K):
            solver.add_clause([-var(i, c), -var(j, c)])

    def test(active):
        """'unsat' (+core) if proven not 4-colourable, 'sat' if a 4-colouring exists,
        'unknown' if the time limit was hit."""
        assum = [sel(v) for v in active if v not in tri_set]
        rng.shuffle(assum)
        t = time.time()
        while True:
            solver.conf_budget(200000)
            res = solver.solve_limited(assumptions=assum)
            if res is not None:
                break
            if (time.time() - t) / 60 > args.minutes_per_test:
                return "unknown", None, time.time() - t
        if res:
            return "sat", None, time.time() - t
        return "unsat", {lit - n * K - 1 for lit in (solver.get_core() or [])} | tri_set, time.time() - t

    centre = (cx, cy)
    for it in range(1, 30):
        if out_of_time():
            break
        d = np.hypot(P[:, 0] - centre[0], P[:, 1] - centre[1])
        r_ok = min(best["r"], r_full)      # clipping at r_ok around this centre is known to work
        if max(d[list(tri_set)]) > r_ok - 0.01:
            log("the fixed triangle no longer fits; stopping")
            break
        # Step down from r_ok in growing steps while it keeps working (each success is saved),
        # then bisect between the last success and the first failure.
        r_fail, step, found = None, 0.004, None
        while not out_of_time():
            if r_fail is None:
                r_try, step = r_ok - step, step * 2
            else:
                if r_ok - r_fail < 0.002:
                    break
                r_try = (r_ok + r_fail) / 2
            if r_try <= 0.5:
                break
            keep = peel(set(np.nonzero(d <= r_try)[0].tolist()))
            res, core, secs = test(keep)
            log(f"centre {it}: clip at radius {r_try:.5f} ({len(keep)} pts) -> {res} ({secs:.0f}s)")
            if res == "unsat":
                found = peel(core)
                r_ok = min(r_try, float(d[sorted(found)].max()))
                save(found, f"centre {it}, clipped at {r_try:.5f}")
            else:
                r_fail = r_try
        if found is None:
            log(f"centre {it}: no smaller disk proven from this centre; stopping")
            break
        c = enclosing_circle(P[sorted(found)])
        if math.dist(c[:2], centre) < 2e-4:
            log("centre has converged")
            break
        centre = (c[0], c[1])

    log(f"FINISHED: best radius {best['r']:.5f}" if best["r"] <= r_full else "FINISHED: no smaller disk found")


if __name__ == "__main__":
    main()
