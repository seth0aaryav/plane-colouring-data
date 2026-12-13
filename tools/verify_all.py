"""
Re-check the headline results of this repository from the published files alone.

    python -I tools/verify_all.py --quick      # seconds: checksums + exact structure + stored 5-colourings (no SAT)
    python -I tools/verify_all.py --graph 1    # --quick, then certify graph 1 (the smallest) with both SAT solvers
    python -I tools/verify_all.py --all        # --quick, then certify all distinct graphs with both solvers (many hours)

What each step proves, for every graph listed in results/HEADLINE.tsv:
  1. checksums   each listed file is byte-identical to the published one (CHECKSUMS.sha256);
  2. structure   in exact arithmetic (tools/udg.py): the number of distinct points, the number of pairs at distance
                 exactly 1, and that every point lies strictly inside the stated open disk;
  3. 5-colouring the stored colouring in results/colourings5/ uses at most 5 colours and is proper on every
                 unit-distance edge (so the chromatic number is at most 5);
  4. certify     tools/certify.py: CaDiCaL 1.9.5 and Kissat 4.0.4 each report that no 4-colouring exists
                 (so the chromatic number is exactly 5). Steps 1-3 need only numpy and scipy; step 4 needs PySAT.
Exit code 0 only if every requested check passes.
"""
import argparse
import hashlib
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)


def say(msg):
    print(msg, flush=True)


def manifest():
    rows = []
    with open(os.path.join(ROOT, "results", "HEADLINE.tsv")) as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            if line.strip():
                rows.append(dict(zip(head, line.rstrip("\n").split("\t"))))
    if len(rows) != 21 or len({r["point_file"] for r in rows}) != 19:
        raise ValueError("expected 21 result rows covering 19 distinct point files")
    return rows


def check_checksums():
    path = os.path.join(ROOT, "CHECKSUMS.sha256")
    bad = n = 0
    for line in open(path):
        if not line.strip():
            continue
        digest, name = line.rstrip("\n").split("  ", 1)
        n += 1
        h = hashlib.sha256()
        with open(os.path.join(ROOT, name), "rb") as g:
            for block in iter(lambda: g.read(1 << 20), b""):
                h.update(block)
        if h.hexdigest() != digest:
            bad += 1
            say(f"  CHECKSUM MISMATCH: {name}")
    say(f"1. checksums: {n - bad} of {n} files match CHECKSUMS.sha256")
    return bad == 0


def check_structure(rows):
    import udg
    from check_edges import integer_edges
    ok_all = True
    say("2-3. exact structure and stored 5-colourings:")
    for i, r in enumerate(rows, 1):
        A = udg.load_points(os.path.join(ROOT, r["point_file"]))
        E = udg.unit_edges(A)
        if E != integer_edges(A):
            raise ValueError(f"row {i}: integer scan disagrees with the edge list")
        inside = udg.inside_open_disk(A, r["centre_x"], r["centre_y"], r["radius"])
        col = [int(x) for x in open(os.path.join(ROOT, r["five_colouring"])).read().split()]
        five = len(col) == len(A) and set(col) <= set(range(5)) and udg.is_proper(col, E)
        ok = len(A) == int(r["points"]) and len(E) == int(r["edges"]) and inside and five
        ok_all &= ok
        say(f"  {i:2d}. radius {r['radius']:>12} centre ({r['centre_x']}, {r['centre_y']}): {len(A)} points, "
            f"{len(E)} unit edges, strictly inside: {inside}, 5-colouring proper: {five}  -> {'ok' if ok else 'FAILED'}")
    return ok_all


def certify(i, r):
    cmd = [sys.executable, "-I", os.path.join(HERE, "certify.py"), os.path.join(ROOT, r["point_file"]),
           r["centre_x"], r["centre_y"], r["radius"], "--solvers", "cadical195", "kissat404"]
    t = time.time()
    result = subprocess.run(cmd, capture_output=True, text=True)
    out = result.stdout
    ok = (result.returncode == 0 and "RESULT: CERTIFIED" in out and "4-colourable according to cadical195: False" in out
          and "4-colourable according to kissat404: False" in out)
    say(f"4. graph {i} ({r['points']} points, radius {r['radius']}): "
        f"{'CERTIFIED: not 4-colourable (CaDiCaL and Kissat), 5-colouring checked' if ok else 'NOT certified'}"
        f"  ({time.time() - t:.0f}s)")
    if not ok:
        say(out + result.stderr)
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--quick", action="store_true", help="checksums, exact structure, 5-colourings (default)")
    g.add_argument("--graph", type=int, help="also certify this row of results/HEADLINE.tsv (1 = smallest)")
    g.add_argument("--all", action="store_true", help="also certify every graph (many hours)")
    a = ap.parse_args()
    rows = manifest()
    if a.graph is not None and not 1 <= a.graph <= len(rows):
        ap.error(f"--graph must be between 1 and {len(rows)}")
    if not check_checksums():
        sys.exit("Checksum verification failed")
    ok = check_structure(rows)
    if ok and (a.graph or a.all):
        picks = range(1, len(rows) + 1) if a.all else [a.graph]
        seen = set()
        for i in picks:
            path = rows[i - 1]["point_file"]
            if path not in seen:
                ok &= certify(i, rows[i - 1])
                seen.add(path)
            else:
                say(f"4. row {i} uses the same point file already tested. Skipping duplicate solve.")
    say("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
