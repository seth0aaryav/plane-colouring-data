"""
Independent re-check of the counterexample-guided search for the inner pair (1 Dec 2026).

1. Every learned clause (learned.cnf: one clause per line, negated colour literals x(i, c) = 4 i + c + 1 of points of O)
   must be implied by "O is properly 4-coloured": the formula O + the clause's negation (unit clauses) must be UNSAT.
   Checked with the CaDiCaL binary and with Kissat (PySAT), each with a time limit.
2. If final_generator.cnf exists (written when the generator became UNSAT), it must be UNSAT for both solvers; with 1.
   this proves that O forces (8/9, 0) and y_A to share a colour. A DRAT proof of the final generator formula, checked
   by drat-trim, is written when --drat is given.
Usage: python -I tools/certify_inner_pair.py DIR [--seconds 120] [--drat]
"""
import os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
from pysat.solvers import Solver

d = sys.argv[1]; secs = int(sys.argv[sys.argv.index("--seconds") + 1]) if "--seconds" in sys.argv else 120
n = len(PC.O)
x = lambda i, c: 4 * i + c + 1
base = [[x(i, c) for c in range(4)] for i in range(n)]
base += [[-x(i, c1), -x(i, c2)] for i in range(n) for c1 in range(4) for c2 in range(c1 + 1, 4)]
for i, j in PC.EDGES:
    base += [[-x(i, c), -x(j, c)] for c in range(4)]
learned = [[int(t) for t in l.split()[:-1]] for l in open(os.path.join(d, "learned.cnf")) if l.strip()]
print(f"{len(learned)} learned clauses; base formula: {n} points, {len(base)} clauses", flush=True)
tmp = os.path.join(d, "check.cnf")
bad = 0
for k, cl in enumerate(learned):
    units = [[-l] for l in cl]
    with open(tmp, "w") as g:
        g.write(f"p cnf {4 * n} {len(base) + len(units)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in base + units))
    r1 = subprocess.run(["/opt/homebrew/bin/cadical", "-q", "-t", str(secs), tmp], capture_output=True, text=True).stdout
    with Solver(name="kissat404", bootstrap_with=base + units) as s:
        r2 = s.solve()
    ok = "s UNSATISFIABLE" in r1 and r2 is False
    bad += not ok
    print(f"clause {k + 1} ({len(cl)} literals): CaDiCaL {'UNSAT' if 's UNSATISFIABLE' in r1 else 'NOT UNSAT'}, "
          f"Kissat {'UNSAT' if r2 is False else 'NOT UNSAT'}", flush=True)
fg = os.path.join(d, "final_generator.cnf")
if os.path.exists(fg):
    r1 = subprocess.run(["/opt/homebrew/bin/cadical", "-q", fg] + ([os.path.join(d, "final_generator.drat")] if "--drat" in sys.argv else []),
                        capture_output=True, text=True).stdout
    from pysat.formula import CNF
    with Solver(name="kissat404", bootstrap_with=CNF(from_file=fg).clauses) as s:
        r2 = s.solve()
    print(f"final generator: CaDiCaL {'UNSAT' if 's UNSATISFIABLE' in r1 else 'NOT UNSAT'}, Kissat {'UNSAT' if r2 is False else 'NOT UNSAT'}")
    if "--drat" in sys.argv:
        r3 = subprocess.run([os.path.expanduser("~/Desktop/plane-colouring/third_party/bin/drat-trim"), fg,
                             os.path.join(d, "final_generator.drat")], capture_output=True, text=True).stdout
        print("drat-trim:", [l for l in r3.splitlines() if l.startswith("s ")])
print("RESULT:", "all learned clauses re-checked by both solvers" if bad == 0 else f"{bad} clauses NOT confirmed")
