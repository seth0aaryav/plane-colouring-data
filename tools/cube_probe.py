"""
Cube probe (30 Nov 17:20). How hard is the FULL W_A formula F (open 4H4 + the 27 circle points, pair separated, colour
3 banned at w - far_cores.formula) inside single cubes of runs/mono/wa_cubes? Kissat has run 19 h on F as a whole
without an answer; if single cubes of F are solved in minutes, direct cube-and-conquer on F is a second route to
deciding W_A, next to the CEGAR.
Each cube: F + the cube's literals as unit clauses, solved by CaDiCaL in 50k-conflict slices with the wall clock
checked between slices (no process is killed). UNSAT = this cube of F is closed. SAT = a colouring of open 4H4 + W_A with the
pair separated inside the cube - that would mean W_A is NOT forced; the model is saved and must be verified on the
complete graph before anything is claimed.
Usage: python -I tools/cube_probe.py CUBEDIR c000,c017 [--limit 240] [--jobs 2] [--lemmas CLAUSES.cnf]
"""
import glob, os, sys, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
from pysat.solvers import Solver
SPEC = open(os.path.join(ROOT, "runs/mono/far_ladder_WA_only.txt")).read().split()[1]
OUT = os.path.join(ROOT, "runs/mono/cube_probe")
_F = None; LEMMAS = [None]


def _init(lemmas=None):
    """F; with --lemmas also every clause of that file (W_A blocking clauses: each is implied by F, so F + cube and
    F + lemmas + cube are satisfiable together - the lemmas can only prune the search; 17:55)"""
    global _F
    import far_cores as FC
    PC, S, idx, m, base, guarded, adj, w = FC.formula(SPEC); _F = base + guarded
    if lemmas:
        data = open(lemmas).read()
        _F = _F + [[int(x) for x in l.split()[:-1]] for l in data[:data.rfind("\n") + 1].split("\n") if l.split() and l.split()[-1] == "0"]


def _probe(args):
    cid, lits, limit = args
    t = time.time()
    with Solver(name="cadical195", bootstrap_with=_F + [[l] for l in lits]) as s:
        # conflict-budget slices, the clock checked between slices (17:30: a threading.Timer + interrupt() never fired -
        # the solve call blocks the timer thread - so the first probe ran its cubes to completion)
        r = None
        while r is None and time.time() - t < limit:
            s.conf_budget(50000); r = s.solve_limited()
        if r:
            model = s.get_model()
            with open(os.path.join(OUT, f"{cid}_MODEL_unverified.txt"), "w") as f:
                f.write(" ".join(map(str, model)) + "\n")
    return cid, r, time.time() - t


def main():
    D, ids = sys.argv[1], sys.argv[2].split(",")
    limit = float(sys.argv[sys.argv.index("--limit") + 1]) if "--limit" in sys.argv else 240
    jobs = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 2
    lem = sys.argv[sys.argv.index("--lemmas") + 1] if "--lemmas" in sys.argv else None
    os.makedirs(OUT, exist_ok=True); tasks = []
    for cid in ids:
        f = (glob.glob(os.path.join(D, "*", cid + ".cube")) + glob.glob(os.path.join(D, "claimed", cid + ".cube.*")))[0]
        tasks.append((cid, [int(x) for x in open(f).read().split()], limit))
    t0 = time.time()
    print(f"[{time.strftime('%H:%M:%S')}] probing {len(tasks)} cubes of the full W_A formula{' + lemmas ' + lem if lem else ''}, {limit:.0f} s each, {jobs} processes", flush=True)
    with Pool(jobs, initializer=_init, initargs=(lem,)) as p:
        for cid, r, dt in p.imap_unordered(_probe, tasks):
            verdict = "UNSAT (cube of F closed)" if r is False else ("SAT - model saved, UNVERIFIED" if r else "unknown (time limit)")
            print(f"[{time.strftime('%H:%M:%S')}] cube {cid}: {verdict} after {dt:.0f} s", flush=True)
    print(f"[{time.strftime('%H:%M:%S')}] done in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
