"""
Time one solver set-up on one formula, to find a faster way to prove "no 4-colouring".

Every shrinking step costs one such proof (about an hour on the 4,3xx-point graphs), so a
set-up that is twice as fast makes the whole search twice as fast.

Usage:
  python -I tools/bench_solver.py formula.cnf [--solver cadical195] [--amo] [--opt stabilize=0 walk=0]

  --amo   also say "at most one colour per point" (variables 4v+1 .. 4v+4 belong to point v).
          This does not change whether a 4-colouring exists; it only gives the solver more to
          propagate with.
  --opt   solver options, set before the formula is loaded.
"""

import argparse
import time

from pysat.formula import CNF
from pysat.solvers import Solver


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cnf")
    ap.add_argument("--solver", default="cadical195")
    ap.add_argument("--amo", action="store_true")
    ap.add_argument("--opt", nargs="*", default=[])
    a = ap.parse_args()

    formula = CNF(from_file=a.cnf)
    clauses = list(formula.clauses)
    if a.amo:
        for v in range(formula.nv // 4):
            for i in range(1, 5):
                for j in range(i + 1, 5):
                    clauses.append([-(4 * v + i), -(4 * v + j)])

    solver = Solver(name=a.solver)
    if a.opt:
        solver.configure({k: int(x) for k, x in (o.split("=") for o in a.opt)})
    solver.append_formula(clauses)
    t0 = time.time()
    answer = solver.solve()
    print(f"RESULT {a.solver} amo={a.amo} opts={' '.join(a.opt) or '-'}: "
          f"4-colourable={answer} in {time.time() - t0:.0f}s", flush=True)
    solver.delete()


if __name__ == "__main__":
    main()
