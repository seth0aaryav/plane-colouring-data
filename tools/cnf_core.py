"""
Generic proof-core trimming of a k-colouring formula (vertex v <-> variables k*v+1..k*v+k, DIMACS file as written by
our tools): CaDiCaL 1.9.5 writes a DRAT proof, drat-trim verifies it and writes the core, and the vertices whose
all-positive clause (vertex clause or fixed-colour unit clause) is in the core are listed. The graph induced on
those vertices is not k-colourable (a colouring of it, with every other vertex left uncoloured, would satisfy the
core) - a CANDIDATE, to be re-proved from its point file by the field's certifier.

Usage: python -I tools/cnf_core.py FORMULA.cnf OUTDIR [--k 4]
"""
import argparse, os, subprocess, sys, time
from pysat.formula import CNF
from pysat.solvers import Cadical195

DRAT_TRIM = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "third_party", "bin", "drat-trim")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cnf"); ap.add_argument("outdir"); ap.add_argument("--k", type=int, default=4)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    F = CNF(from_file=a.cnf)
    log(f"{F.nv} variables ({F.nv // a.k} vertices), {len(F.clauses)} clauses; CaDiCaL solving with proof")
    s = Cadical195(bootstrap_with=F.clauses, with_proof=True); sat = s.solve()
    log(f"CaDiCaL: {'SATISFIABLE - the graph IS k-colourable' if sat else 'UNSAT'}")
    if sat: return
    prf = s.get_proof(); s.delete()
    drat = os.path.join(a.outdir, "proof.drat"); open(drat, "w").write("\n".join(prf) + "\n")
    log(f"proof {len(prf)} lines, {os.path.getsize(drat) / 1e9:.2f} GB; drat-trim")
    core = os.path.join(a.outdir, "core.cnf")
    r = subprocess.run([DRAT_TRIM, a.cnf, drat, "-c", core, "-t", "200000"], capture_output=True, text=True)
    if "s VERIFIED" not in r.stdout:
        log("drat-trim: NOT VERIFIED"); print(r.stdout[-1500:]); return
    V = set()
    for line in open(core):
        if not line.strip() or line.startswith(("p", "c")): continue
        lits = [int(x) for x in line.split()[:-1]]
        if lits and all(l > 0 for l in lits):
            V.add((lits[0] - 1) // a.k)
    V = sorted(V)
    open(os.path.join(a.outdir, "core_vertices.txt"), "w").write("\n".join(map(str, V)) + "\n")
    log(f"RESULT: drat-trim VERIFIED; the proof core uses {len(V)} of {F.nv // a.k} vertices (indices in core_vertices.txt)")


if __name__ == "__main__":
    main()
