"""
Independent check of a claimed 5-chromatic unit-distance graph in a disk.

Starts again from the point file only (nothing is trusted from the search):
  1. the points are distinct and every point is strictly inside the open disk (exact);
  2. edges = all pairs at distance exactly 1 (exact);
  3. NOT 4-colourable: a fresh, non-incremental SAT run per solver; each must say UNSAT;
  4. 5-colourable: every point is matched to a point of the parent graph and the parent's
     published 5-colouring is checked to be proper on this graph (or, without a parent,
     a 5-colouring is found by SAT and checked).
With --cnf it also writes the 4-colouring formula so anyone can re-check it with their
own solver and proof checker.

Usage:
  python -I tools/certify.py GRAPH.txt CX CY R [--parent P.txt --parent-colouring C.txt]
                             [--solvers cadical195 glucose4] [--cnf out.cnf]
"""

import argparse
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pysat.solvers import Solver

import udg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("graph")
    ap.add_argument("cx")
    ap.add_argument("cy")
    ap.add_argument("r")
    ap.add_argument("--solvers", nargs="+", default=["cadical195", "glucose4"])
    ap.add_argument("--cnf", default=None)
    ap.add_argument("--parent", default=None)
    ap.add_argument("--parent-colouring", default=None)
    # argparse would read a negative fraction such as -1693/5000 as an unknown option
    neg = re.compile(r"^-(\d+/\d+)$")
    args = ap.parse_args([neg.sub(r"neg\1", a) for a in sys.argv[1:]])
    for k in ("cx", "cy", "r"):
        if getattr(args, k).startswith("neg"):
            setattr(args, k, "-" + getattr(args, k)[3:])

    A = udg.load_points(args.graph)
    n = len(A)
    E = udg.unit_edges(A)
    adj = udg.adjacency(n, E)
    inside = udg.inside_open_disk(A, args.cx, args.cy, args.r)
    print(f"points: {n} (distinct) | edges: {len(E)} | min degree {min(map(len, adj))}")
    print(f"strictly inside the open disk, centre ({args.cx}, {args.cy}), radius {args.r}: {inside}")
    ok = inside

    tri = udg.best_triangle(adj)
    cnf4 = udg.colouring_cnf(n, E, 4, tri)
    if args.cnf:
        with open(args.cnf, "w") as f:
            f.write(f"p cnf {n * 4} {len(cnf4)}\n")
            for c in cnf4:
                f.write(" ".join(map(str, c)) + " 0\n")
        print(f"wrote {args.cnf} ({n * 4} variables, {len(cnf4)} clauses; triangle {tri} fixed)")

    for name in args.solvers:
        t = time.time()
        with Solver(name=name, bootstrap_with=cnf4) as s:
            sat = s.solve()
        print(f"4-colourable according to {name}: {sat}   ({time.time() - t:.0f}s)", flush=True)
        ok = ok and (sat is False)

    if bool(args.parent) != bool(args.parent_colouring):
        ap.error("--parent and --parent-colouring must be provided together")
    if args.parent and args.parent_colouring:
        P = udg.load_points(args.parent)
        index = {tuple(r): i for i, r in enumerate(P.tolist())}
        pcol = [int(x) for x in open(args.parent_colouring).read().split()]
        subset = all(tuple(r) in index for r in A.tolist())
        print(f"every point is a point of {os.path.basename(args.parent)}: {subset}")
        five = subset and len(pcol) == len(P) and set(pcol) <= set(range(5)) and udg.is_proper([pcol[index[tuple(r)]] for r in A.tolist()], E)
        print(f"the parent's published 5-colouring is proper on this graph: {five}")
    else:
        with Solver(name=args.solvers[0], bootstrap_with=udg.colouring_cnf(n, E, 5, None)) as s:
            five = s.solve()
            if five:
                model = {l for l in s.get_model() if l > 0}
                col = [next(c for c in range(5) if v * 5 + c + 1 in model) for v in range(n)]
                five = udg.is_proper(col, E)
        print(f"5-colouring found by SAT and checked proper: {five}")
    ok = ok and bool(five)
    print("RESULT:", f"CERTIFIED 5-chromatic unit-distance graph, {n} points, in the disk" if ok else "NOT certified")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
