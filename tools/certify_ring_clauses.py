"""
Certify the clauses derived by tools/ring_cegar.py (1 Dec 2026). Each derived clause C says: in every 4-colouring of open
4H4 the listed core points do not all carry the listed colours. For each distinct C, the formula "open 4H4 graph AND
those colours" (the negation of C as unit clauses) must be unsatisfiable. It is written to OUTDIR/clause_<k>.cnf and
re-proved by (1) CaDiCaL 1.9.5 with a DRAT proof checked by drat-trim (tools/drat_check.py) and (2) Kissat 4.0.4
(tools/solve_cnf.py). Results: OUTDIR/certified.tsv (clause number, literals, CaDiCaL+drat-trim, Kissat).
Usage: python -I tools/certify_ring_clauses.py OUTDIR [--part i/k] [--window ANGLES --clauses GLOB]
(--window: certify clauses derived by tools/ring_cegar_wa.py against their window formula WF(S) instead of open 4H4)
"""
import glob, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC


def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    part = sys.argv[sys.argv.index("--part") + 1] if "--part" in sys.argv else "0/1"
    window = sys.argv[sys.argv.index("--window") + 1] if "--window" in sys.argv else None      # window clauses: their own formula
    cglob = sys.argv[sys.argv.index("--clauses") + 1] if "--clauses" in sys.argv else os.path.join(ROOT, "runs", "mono", "ring_cegar_W10_*", "clauses.txt")
    pi, pk = map(int, part.split("/"))
    O = PC.O; n = len(O)
    x = lambda v, y: 4 * v + y + 1
    F = [[x(v, y) for y in range(4)] for v in range(n) if v != PC.Z0] + [[-x(i, y), -x(j, y)] for i, j in PC.EDGES for y in range(4)]
    nvars = 4 * n
    if window:                                         # WF(S): open 4H4 + the circle points S, centre 0, (8/9,0) 1
        from wa_flip_core import wa_formula
        _O, _S, _n, m, _E, F = wa_formula([float(t) for t in window.split(",")]); nvars = 4 * m
    base = "".join(" ".join(map(str, c)) + " 0\n" for c in F)
    cls = set()
    for f in sorted(glob.glob(cglob)):
        for line in open(f):
            if ":" in line and line.endswith("\n"):
                c = tuple(sorted(int(t) for t in line.split(":", 1)[1].split()))
                if c: cls.add(c)
    done = set()                                       # skip clauses already certified in an earlier run
    for f in glob.glob(os.path.join(out, "certified_part*.tsv")):
        for line in open(f):
            t = line.rstrip("\n").split("\t")
            if len(t) == 5 and t[2] == "VERIFIED" and t[3] == "UNSAT":
                done.add(tuple(sorted(int(v) for v in t[4].split())))
    cls = sorted((c for c in cls if c not in done), key=lambda c: (len(c), c))
    print(f"{len(cls)} clauses to certify ({len(done)} already certified)", flush=True)
    tsv = open(os.path.join(out, f"certified_part{pi}.tsv"), "a")
    for k, c in enumerate(cls):
        if k % pk != pi: continue
        cnf = os.path.join(out, f"clause_b{len(done)}_{k}.cnf")
        with open(cnf, "w") as f:
            f.write(f"p cnf {nvars} {len(F) + len(c)}\n" + base + "".join(f"{-l} 0\n" for l in c))
        d = subprocess.run([sys.executable, "-I", os.path.join(HERE, "drat_check.py"), cnf, "--proof-dir", os.path.join(out, "proofs")],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        dv = "VERIFIED" if "RESULT: PROOF VERIFIED" in d else "NOT VERIFIED" if "NOT VERIFIED" in d else "other"
        kz = subprocess.run([sys.executable, "-I", os.path.join(HERE, "solve_cnf.py"), cnf, "kissat404"],
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        kv = "UNSAT" if "UNSATISFIABLE" in kz else "SAT" if "SATISFIABLE" in kz else "other"
        tsv.write(f"{k}\t{len(c)}\t{dv}\t{kv}\t{' '.join(map(str, c))}\n"); tsv.flush()
        print(f"[{time.strftime('%H:%M:%S')}] clause {k} ({len(c)} literals): CaDiCaL+drat-trim {dv}; Kissat {kv}", flush=True)
    print(f"[{time.strftime('%H:%M:%S')}] DONE part {part}", flush=True)


if __name__ == "__main__":
    main()
