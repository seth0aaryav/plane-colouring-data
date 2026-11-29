"""
Shrink a 5-chromatic unit-distance graph: find a smaller set of its points that still
cannot be coloured with 4 colours. A subset of points inside a disk is still inside the
disk, so every smaller set found is a new graph for the same disk.

Method (one incremental SAT solver for the whole run):
  * every vertex v gets a switch s_v; the clause "v has one of 4 colours" only applies
    when s_v is switched on. Edge clauses always apply.
  * one triangle is kept permanently and given colours 1, 2, 3 (removes the 24-fold
    colour symmetry; valid because the triangle is part of the graph).
  * Phase A (cores): ask "can the switched-on vertices be 4-coloured?". The answer
    UNSAT comes with a CORE: a subset of switches that is already enough for the
    contradiction. Keep only the core, and repeat until it stops shrinking.
  * Peeling: a vertex with at most 3 neighbours left can always be coloured, so it is
    never needed; such vertices are removed in cascades.
  * Phase B (one at a time): try switching off each remaining vertex. If the rest is
    still not 4-colourable, the vertex is dropped for good (and the new core is kept).
    If the rest IS 4-colourable, the vertex is essential and is never tested again
    (a subgraph of a 4-colourable graph is 4-colourable, so it stays essential).
Every improvement is saved immediately, so the run can be stopped at any time.
The search is NOT the proof: certify.py re-checks any result from the point file alone.

Usage:
  python -I tools/shrink.py GRAPH.txt OUTDIR [--solver cadical195] [--seed 0]
"""

import argparse
import json
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pysat.solvers import Solver

import udg

K = 4


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("graph")
    ap.add_argument("outdir")
    ap.add_argument("--solver", default="cadical195")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--start", default=None, help="resume: file listing vertex indices to start from")
    ap.add_argument("--phase-b-minutes", type=float, default=1e9, help="stop phase B after this long")
    args = ap.parse_args()

    rng = random.Random(args.seed)
    os.makedirs(args.outdir, exist_ok=True)
    A = udg.load_points(args.graph)
    n = len(A)
    E = udg.unit_edges(A)
    adj = udg.adjacency(n, E)
    t0 = time.time()

    def log(msg):
        print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {msg}", flush=True)

    start = set(range(n))
    if args.start:
        start = {int(x) for x in open(args.start).read().split()}
    tri = udg.best_triangle(adj, sorted(start))
    assert tri is not None, "no triangle in the graph"
    tri_set = set(tri)

    def peel(active):
        """Remove (in cascade) non-triangle vertices with <= 3 neighbours inside `active`.
        The triangle is permanent, so it is never removed and always counts as a neighbour."""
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

    active = peel(start)
    log(f"{n} points, {len(E)} edges; start {len(active)} after peeling; triangle {tri}")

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

    best = {"size": n + 1}

    def save(active, note):
        verts = sorted(active)
        if len(verts) >= best["size"]:
            return
        best["size"] = len(verts)
        with open(os.path.join(args.outdir, "best_vertices.txt"), "w") as f:
            f.write("\n".join(map(str, verts)) + "\n")
        udg.save_points(os.path.join(args.outdir, "best_graph.txt"), A[verts])
        with open(os.path.join(args.outdir, "progress.jsonl"), "a") as f:
            f.write(json.dumps({"time": time.strftime("%Y-%m-%d %H:%M:%S"), "minutes": round((time.time() - t0) / 60, 1),
                                "vertices": len(verts), "note": note}) + "\n")
        log(f"SAVED {len(verts)} vertices ({note})")

    def not_4_colourable(active):
        """(True, core) if the graph on `active` has no 4-colouring, else (False, None)."""
        assum = [sel(v) for v in active if v not in tri_set]
        rng.shuffle(assum)
        if solver.solve(assumptions=assum):
            return False, None
        core = {lit - n * K - 1 for lit in (solver.get_core() or [])}
        return True, core

    # ---------------- Phase A: shrink by cores ----------------
    stuck = 0
    rounds = 0
    while stuck < 3:
        rounds += 1
        t = time.time()
        unsat, core = not_4_colourable(active)
        if not unsat:
            raise SystemExit("ERROR: the graph is 4-colourable (it should not be)")
        new = peel(core)
        log(f"A round {rounds}: {len(active)} -> {len(new)} vertices ({time.time() - t:.0f}s)")
        if len(new) < len(active):
            stuck = 0
            active = new
            save(active, f"phase A round {rounds}")
        else:
            stuck += 1

    # ---------------- Phase B: one vertex at a time ----------------
    essential = set()
    order = [v for v in active if v not in tri_set]
    rng.shuffle(order)
    tb = time.time()
    tested = 0
    for v in order:
        if (time.time() - tb) / 60 > args.phase_b_minutes:
            log("phase B time limit reached")
            break
        if v not in active or v in essential:
            continue
        trial = peel(active - {v})
        t = time.time()
        unsat, core = not_4_colourable(trial)
        tested += 1
        if unsat:
            active = peel(core)
            save(active, f"phase B dropped vertex {v}")
        else:
            essential.add(v)
        if tested % 25 == 0:
            log(f"B: tested {tested}, {len(active)} vertices, {len(essential)} proven essential "
                f"(last test {time.time() - t:.1f}s)")

    rest = [v for v in active if v not in tri_set]
    done = all(v in essential for v in rest)
    log(f"FINISHED: {len(active)} vertices; {sum(v in essential for v in rest)} of {len(rest)} non-triangle "
        f"vertices proven essential{' (all)' if done else ''}")
    with open(os.path.join(args.outdir, "progress.jsonl"), "a") as f:
        f.write(json.dumps({"time": time.strftime("%Y-%m-%d %H:%M:%S"), "minutes": round((time.time() - t0) / 60, 1),
                            "vertices": len(active), "note": "finished",
                            "all_non_triangle_vertices_essential": done, "triangle_original_indices": list(tri)}) + "\n")


if __name__ == "__main__":
    main()
