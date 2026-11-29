"""Solve a DIMACS CNF with one PySAT solver and report SAT/UNSAT and time. When satisfiable, the model is checked
against every clause and saved (F.model), so a "not forced" answer comes with a checkable certificate.
Usage: python -I tools/solve_cnf.py F.cnf SOLVER"""
import sys, time
from pysat.formula import CNF
from pysat.solvers import Solver
f, name = sys.argv[1], sys.argv[2]
t = time.time(); cnf = CNF(from_file=f)
print(f"{time.strftime('%H:%M')} {f}: {cnf.nv} variables, {len(cnf.clauses)} clauses; solving with {name}", flush=True)
with Solver(name=name, bootstrap_with=cnf.clauses) as s:
    sat = s.solve(); model = s.get_model() if sat else None
if sat:
    true = {l for l in model if l > 0}
    ok = all(any((l > 0 and l in true) or (l < 0 and -l not in true) for l in c) for c in cnf.clauses)
    with open(f[:-4] + f"_{name}.model", "w") as g:
        g.write(" ".join(map(str, model)) + "\n")
    print(f"model checked against all {len(cnf.clauses)} clauses: {ok}; saved {f[:-4]}_{name}.model", flush=True)
print(f"{time.strftime('%H:%M')} RESULT: {f} with {name}: {'SATISFIABLE (pair NOT forced)' if sat else 'UNSATISFIABLE (pair FORCED)'} ({time.time() - t:.0f}s)", flush=True)
