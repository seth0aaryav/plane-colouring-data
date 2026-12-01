"""
W_A progress meter (30 Nov 16:20). Counts the known separating colourings of open 4H4 + W_A that NO W_A blocking clause
found so far refutes. Known colourings = the free candidate pool of tools/far_cores_fed2.py (every ext_* colouring and
every refill colouring in runs/mono/wa_newcols, times mirror x 6 rotations x centre colour, normalised). Clauses = every
complete line of runs/mono/far_ladder_*/WA_{blocking,preload}.cnf and runs/mono/wa_drive/r*/w*/WA_blocking.cnf.
A clause (all literals negative, literal -(4v+k+1) = "vertex v has colour k") refutes a colouring when the colouring
agrees with every literal of the clause's far-region pattern.
The count is not monotone: each new refill colouring adds up to 36 new pool members. 0 does NOT mean W_A is forced (the
pool is only the colourings seen so far); only far_cores' FORCED answer, re-proved by tools/far_certify.py, decides it.
Read-only. Usage: python -I tools/wa_meter.py
"""
import glob, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import far_cores_fed2 as F2
ROOT = F2.ROOT


def clauses():
    files = sorted(glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*/WA_blocking.cnf")) +
                   glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*/WA_preload.cnf")) +
                   glob.glob(os.path.join(ROOT, "runs/mono/wa_drive/r*/w*/WA_blocking.cnf")))
    seen = set()
    for f in files:
        data = open(f, errors="replace").read()
        for l in data[:data.rfind("\n") + 1].split("\n"):      # complete lines only (workers may be appending)
            t = l.split()
            if t and t[-1] == "0":
                key = tuple(sorted(int(x) for x in t[:-1]))
                assert all(x < 0 for x in key), f"non-negative literal in {f}"
                seen.add(key)
    return seen, len(files)


def main():
    t0 = time.time(); cl, nf = clauses()
    newcols = os.path.join(ROOT, "runs/mono/wa_newcols")
    P = np.array(F2.pool(newcols), dtype=np.int8); alive = np.ones(len(P), bool)
    for c in cl:
        if not c:
            alive[:] = False; break
        v = np.array([(-x - 1) // 4 for x in c]); k = np.array([(-x - 1) % 4 for x in c], dtype=np.int8)
        alive &= ~np.all(P[:, v] == k, axis=1)
    print(f"[{time.strftime('%H:%M:%S')}] W_A meter: {int(alive.sum())} of {len(P)} known colourings unrefuted; "
          f"{len(cl)} distinct clauses from {nf} files; {len(glob.glob(os.path.join(newcols, '*.txt')))} refill colourings "
          f"({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
