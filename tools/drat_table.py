"""
Checked DRAT proofs for the headline rows (results/HEADLINE.tsv) that so far rest on the two-solver check only.

For each graph: re-check that its points lie in the open disk (exact), write its 4-colouring formula exactly as
certify.py writes it (same triangle fixed), then run tools/drat_check.py, which has CaDiCaL write a DRAT proof and
drat-trim check it and report the core points. A core with fewer points is a smaller 5-chromatic graph by the core
lemma (it is certified by the same checked proof). Up to --workers graphs at a time; logs in runs/drat_table/.

Usage: python -I tools/drat_table.py [--workers 3] [--only NAME ...]
"""
import argparse, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import udg

R = lambda f: os.path.join(ROOT, "results", f)
TABLE = [  # name, point file, centre x, centre y, radius (as in Table 1)
    ("t2172_r115", R("disk115_2172_points_grow_r115_g1911.txt"), "0", "0", "23/20"),
    ("t2278_r114", R("walk_2172_step_001_r1.1400_2278_points.txt"), "0", "0", "114/100"),
    ("t2292_r1125", R("walk_1872_scout_step_003_r1.1250_2292_points.txt"), "0", "0", "1125/1000"),
    ("t2339_r11125", R("walk_1872_step_012_r1.1125_2339_points.txt"), "0", "0", "11125/10000"),
    ("t2730_r111", R("disk111shift_2730_points.txt"), "-4/1000", "1/100", "111/100"),
    ("t2803_r11075", R("walkshift_step_002_r1.1075_c-0.0090_0.0140_2803_points.txt"), "-9/1000", "14/1000", "11075/10000"),
    ("t2996_r1105", R("walkshift_step_003_r1.1050_c-0.0120_0.0190_2996_points.txt"), "-12/1000", "19/1000", "1105/1000"),
    ("t3205_r11025", R("walkshift_step_004_r1.1025_c-0.0110_0.0200_3205_points.txt"), "-11/1000", "20/1000", "11025/10000"),
    ("t3226_r110", R("disk110shift_3226_points.txt"), "-12/1000", "15/1000", "110/100"),
    ("t3420_r10975", R("walkshift_step_006_r1.0975_c-0.0150_0.0160_3420_points.txt"), "-15/1000", "16/1000", "10975/10000"),
    ("t3482_r10938", R("walkshift_step_009_r1.0938_c-0.0170_0.0180_3482_points.txt"), "-17/1000", "18/1000", "10938/10000"),
]
OUT = os.path.join(ROOT, "runs", "drat_table"); PROOFS = os.path.join(OUT, "proofs")


def say(log, msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True); log.write(line + "\n"); log.flush()


def one(item):
    name, pts, cx, cy, r = item
    cnf = os.path.join(OUT, f"{name}.cnf")
    with open(os.path.join(OUT, f"{name}.log"), "a") as log:
        A = udg.load_points(pts); n = len(A); E = udg.unit_edges(A); adj = udg.adjacency(n, E)
        inside = udg.inside_open_disk(A, cx, cy, r)
        say(log, f"{name}: {n} points, {len(E)} edges, inside the open disk centre ({cx}, {cy}) radius {r}: {inside}")
        if not inside:
            say(log, "RESULT: STOPPED - a point is not inside the disk"); return name, "outside"
        tri = udg.best_triangle(adj); cnf4 = udg.colouring_cnf(n, E, 4, tri)
        with open(cnf, "w") as f:
            f.write(f"p cnf {n * 4} {len(cnf4)}\n")
            for c in cnf4: f.write(" ".join(map(str, c)) + " 0\n")
        say(log, f"wrote {os.path.relpath(cnf, ROOT)} ({n * 4} variables, {len(cnf4)} clauses; triangle {tri} fixed)")
        r_ = subprocess.run([sys.executable, "-I", os.path.join(HERE, "drat_check.py"), cnf, "--points", pts,
                             "--proof-dir", PROOFS, "--max-proof-gb", "8", "--check-hours", "48"],
                            stdout=log, stderr=subprocess.STDOUT, cwd=ROOT)
        say(log, f"drat_check exit code {r_.returncode}")
        return name, r_.returncode


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3); ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    os.makedirs(PROOFS, exist_ok=True)
    items = [t for t in TABLE if not a.only or t[0] in a.only]
    for t in items:
        if not os.path.exists(t[1]): raise SystemExit(f"missing point file {t[1]}")
    with ThreadPoolExecutor(a.workers) as ex:
        for name, res in ex.map(one, items):
            print(f"[{time.strftime('%H:%M:%S')}] done {name}: {res}", flush=True)


if __name__ == "__main__":
    main()
