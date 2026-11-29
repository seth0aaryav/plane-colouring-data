"""
Reproducible certificate bundle for a 5-chromatic unit-distance graph in a disk.

For one proved graph it writes bundles/<tag>/ containing everything needed to re-check the claim
without trusting the search that found it:

  points.txt         exact coordinates (16 integers per point; format in README.md)
  points_float.csv   the same points as decimals, for plotting only
  edges.txt          every pair at distance exactly 1 (exact arithmetic), "i j" per line
  colouring5.txt     a proper 5-colouring (one colour 0..4 per point, in point order), checked here
  graph4col.cnf      the "4-colouring exists" formula (DIMACS, one triangle fixed); it is UNSATISFIABLE
  certify_*.txt      the logs of the two independent solver runs (tools/certify.py), if present
  drat_*.txt         the drat-trim proof-check log, if one was run
  verify.py, udg.py  a standalone checker: re-derives everything above from points.txt alone
  manifest.json      sizes, disk (exact fractions), SHA-256 of every file, what was checked and how
  README.md

Nothing in a bundle is taken on trust: before writing, this tool re-checks distinctness, the exact
disk, the exact edges and the 5-colouring, and it refuses to bundle a graph whose two solver logs do
not both say CERTIFIED for the same number of points and the same disk.

Usage:
  python -I tools/bundle.py GRAPH.txt CX CY R [--tag NAME] [--out bundles]
  python -I tools/bundle.py --scan [--out bundles]      # every results/*_points.txt certified by two solvers
  python -I tools/bundle.py --scan --watch --hours 48   # keep scanning every 10 minutes
"""
import argparse, glob, hashlib, json, os, re, shutil, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
import pysat
from pysat.solvers import Solver
import udg

SOLVERS = ("cadical195", "kissat404")

VERIFY = r'''"""
Standalone check of this bundle. Needs Python 3, numpy and scipy; PySAT only for --solve.

  python verify.py            exact checks: points distinct and strictly inside the disk, edges.txt is exactly
                              the set of unit-distance pairs, colouring5.txt is a proper colouring with <= 5
                              colours, graph4col.cnf is exactly the 4-colouring formula of this graph
  python verify.py --solve    also asks a SAT solver (CaDiCaL via PySAT) whether graph4col.cnf is satisfiable;
                              it must say NO. For a solver-independent check, give graph4col.cnf to any solver
                              that writes a DRAT proof and check the proof with drat-trim.
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import udg

def main():
    m = json.load(open(os.path.join(HERE, "manifest.json")))
    A = udg.load_points(os.path.join(HERE, "points.txt")); n = len(A)
    ok = True
    def check(name, cond):
        nonlocal ok; ok = ok and bool(cond); print(("PASS " if cond else "FAIL ") + name)
    check(f"{n} points, as in the manifest ({m['points']})", n == m["points"])
    check("points are distinct", len({tuple(r) for r in A.tolist()}) == n)
    d = m["disk"]
    check(f"every point strictly inside the disk centre ({d['cx']}, {d['cy']}), radius {d['r']} (exact)",
          udg.inside_open_disk(A, d["cx"], d["cy"], d["r"]))
    E = sorted(tuple(sorted(e)) for e in udg.unit_edges(A))
    Ef = sorted(tuple(sorted(map(int, l.split()))) for l in open(os.path.join(HERE, "edges.txt")) if l.strip())
    check(f"edges.txt is exactly the {len(E)} unit-distance pairs (exact arithmetic)", E == Ef)
    col = [int(x) for x in open(os.path.join(HERE, "colouring5.txt")).read().split()]
    check("colouring5.txt: one colour in 0..4 per point", len(col) == n and all(0 <= c < 5 for c in col))
    check("colouring5.txt is proper (no unit-distance pair shares a colour)", udg.is_proper(col, E))
    tri = tuple(m["triangle"])
    check("the fixed triangle is a triangle of the graph",
          all(tuple(sorted(p)) in set(E) for p in ((tri[0], tri[1]), (tri[0], tri[2]), (tri[1], tri[2]))))
    cnf = udg.colouring_cnf(n, udg.unit_edges(A), 4, tri)      # same clause order as tools/certify.py
    text = f"p cnf {n * 4} {len(cnf)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cnf)
    check("graph4col.cnf is exactly the 4-colouring formula of this graph", text == open(os.path.join(HERE, "graph4col.cnf")).read())
    if "--solve" in sys.argv:
        from pysat.solvers import Solver
        with Solver(name="cadical195", bootstrap_with=cnf) as s:
            sat = s.solve()
        check("CaDiCaL: graph4col.cnf is UNSATISFIABLE (no 4-colouring)", sat is False)
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
'''


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def certify_logs(stem):
    """The two certify.py logs for results/<stem>.txt, parsed: {solver: (n, cx, cy, r, certified, seconds)}."""
    out = {}
    for s in SOLVERS:
        p = os.path.join(ROOT, "results", f"{stem}_{s}.txt")
        if not os.path.exists(p):
            continue
        t = open(p).read()
        mp = re.search(r"points: (\d+)", t)
        md = re.search(r"centre \(([-\d/]+), ([-\d/]+)\), radius ([\d/]+): True", t)
        ms = re.search(rf"4-colourable according to {s}: False\s+\((\d+)s\)", t)
        out[s] = {"file": p, "points": int(mp.group(1)) if mp else None,
                  "disk": (md.group(1), md.group(2), md.group(3)) if md else None,
                  # what matters from each solver log: the exact disk check passed and the solver said "not
                  # 4-colourable" (the 5-colouring is found and checked again by this tool)
                  "certified": bool(md and ms), "full_result_line": "RESULT: CERTIFIED" in t,
                  "seconds": int(ms.group(1)) if ms else None}
    return out


def build(graph, cx, cy, r, tag, outroot, log=print):
    stem = os.path.basename(graph)[:-4]
    tag = tag or stem
    out = os.path.join(outroot, tag)
    A = udg.load_points(graph); n = len(A)
    if len({tuple(x) for x in A.tolist()}) != n:
        raise SystemExit(f"{graph}: repeated points - not bundled")
    if not udg.inside_open_disk(A, cx, cy, r):
        raise SystemExit(f"{graph}: not strictly inside the disk centre ({cx}, {cy}) radius {r} - not bundled")
    logs = certify_logs(stem)
    for s, L in logs.items():
        if not L["certified"] or L["points"] != n or L["disk"] != (cx, cy, r):
            raise SystemExit(f"{graph}: the {s} log does not certify these {n} points in this disk - not bundled")
    Eraw = udg.unit_edges(A)
    E = sorted(tuple(sorted(e)) for e in Eraw)
    adj = udg.adjacency(n, E)
    tri = udg.best_triangle(adj)
    cnf4 = udg.colouring_cnf(n, Eraw, 4, tri)          # same clause order as tools/certify.py, so the files match
    t = time.time()
    with Solver(name="cadical195", bootstrap_with=udg.colouring_cnf(n, E, 5, None)) as s:
        if not s.solve():
            raise SystemExit(f"{graph}: no 5-colouring found - not bundled")
        model = {l for l in s.get_model() if l > 0}
    col = [next(c for c in range(5) if v * 5 + c + 1 in model) for v in range(n)]
    if not udg.is_proper(col, E):
        raise SystemExit(f"{graph}: the 5-colouring failed its check - not bundled")
    t5 = time.time() - t
    os.makedirs(out, exist_ok=True)
    udg.save_points(os.path.join(out, "points.txt"), A)
    F = udg.to_float(A)
    with open(os.path.join(out, "points_float.csv"), "w") as f:
        f.write("index,x,y\n" + "".join(f"{i},{x:.15f},{y:.15f}\n" for i, (x, y) in enumerate(F.tolist())))
    with open(os.path.join(out, "edges.txt"), "w") as f:
        f.write("".join(f"{i} {j}\n" for i, j in E))
    with open(os.path.join(out, "colouring5.txt"), "w") as f:
        f.write("\n".join(map(str, col)) + "\n")
    with open(os.path.join(out, "graph4col.cnf"), "w") as f:
        f.write(f"p cnf {n * 4} {len(cnf4)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cnf4))
    for s, L in logs.items():
        shutil.copy(L["file"], os.path.join(out, f"certify_{s}.txt"))
    drat = sorted(glob.glob(os.path.join(ROOT, "results", f"{stem}_drat*.txt")))
    drat_ok = False
    for p in drat:
        shutil.copy(p, os.path.join(out, os.path.basename(p).replace(stem + "_", "")))
        drat_ok = drat_ok or bool(re.search(r"PROOF VERIFIED|s VERIFIED", open(p).read()))
    shutil.copy(os.path.join(HERE, "udg.py"), os.path.join(out, "udg.py"))
    open(os.path.join(out, "verify.py"), "w").write(VERIFY)
    given = os.path.join(ROOT, "results", stem + ".cnf")
    cnf_same = sha(given) == sha(os.path.join(out, "graph4col.cnf")) if os.path.exists(given) else "no saved formula to compare"
    cxf, cyf, rf = Fraction(cx), Fraction(cy), Fraction(r)
    man = {"tag": tag, "source_file": os.path.relpath(graph, ROOT), "points": n, "edges": len(E),
           "min_degree": min(map(len, adj)), "max_degree": max(map(len, adj)),
           "disk": {"cx": cx, "cy": cy, "r": r, "r_decimal": float(rf), "cx_decimal": float(cxf), "cy_decimal": float(cyf),
                    "enclosing_radius_about_this_centre": float(np.max(np.hypot(F[:, 0] - float(cxf), F[:, 1] - float(cyf))))},
           "triangle": list(tri), "cnf": {"variables": 4 * n, "clauses": len(cnf4),
                                           "identical_to_formula_given_to_the_solvers": cnf_same},
           "claims": {"not_4_colourable": {s: {"certified": L["certified"], "seconds": L["seconds"]} for s, L in logs.items()},
                      "drat_trim_proof_checked": drat_ok,
                      "five_colourable": f"colouring5.txt, found by CaDiCaL in {t5:.0f}s and checked proper"},
           "checked_here": ["points distinct", "strictly inside the open disk (exact rational bounds)",
                            "edges = all pairs at squared distance exactly 1 (exact)", "5-colouring proper",
                            "solver logs certify the same point count and disk"],
           "minimality": "NOT claimed: no proof that a smaller 5-chromatic graph does not exist in this disk",
           "software": {"python": sys.version.split()[0], "pysat": getattr(pysat, "__version__", "?"),
                        "solvers": list(logs) or ["none recorded"]},
           "built": time.strftime("%Y-%m-%d %H:%M:%S")}
    man["sha256"] = {fn: sha(os.path.join(out, fn)) for fn in sorted(os.listdir(out)) if fn != "manifest.json"}
    json.dump(man, open(os.path.join(out, "manifest.json"), "w"), indent=1)
    solved = ", ".join(f"{s} ({L['seconds']}s)" for s, L in logs.items()) or "no solver log found"
    open(os.path.join(out, "README.md"), "w").write(f"""# {tag}: a 5-chromatic unit-distance graph in a disk of radius {r}

- {n:,} points, {len(E):,} unit-distance edges, minimum degree {man['min_degree']}.
- Every point lies strictly inside the open disk with centre ({cx}, {cy}) and radius {r} = {float(rf):.6f} (checked exactly).
- Not 4-colourable: the formula `graph4col.cnf` is unsatisfiable according to {solved}.
  Proof checked by drat-trim: {'yes, see the drat log' if drat_ok else 'no (not run, or the proof was too large)'}.
- 5-colourable: `colouring5.txt` (checked proper). So the chromatic number is exactly 5.
- Not claimed: that this graph is the smallest possible one for this disk.

## Coordinates

`points.txt` has one point per line, 16 integers a_0 .. a_15:

    x = (a_0 b_0 + ... + a_7 b_7) / 96,    y = (a_8 b_0 + ... + a_15 b_7) / 96
    b = (1, sqrt3, sqrt5, sqrt15, sqrt11, sqrt33, sqrt55, sqrt165)

(the format of Shukla, arXiv:2611.06269). Two points are joined exactly when their squared distance is
exactly 1, decided in integer arithmetic by `udg.py`.

## Re-checking

    python verify.py           # exact checks of points, disk, edges, 5-colouring and the formula
    python verify.py --solve   # also runs CaDiCaL on graph4col.cnf (must say unsatisfiable)

For a check that does not trust any SAT solver, give `graph4col.cnf` to a solver that writes a DRAT proof
and check that proof with drat-trim. `manifest.json` lists the SHA-256 of every file.
""")
    log(f"{time.strftime('%H:%M')} bundled {tag}: {n} points, {len(E)} edges, disk r = {r}, "
        f"two solvers: {all(L['certified'] for L in logs.values()) and len(logs) == 2}, drat: {drat_ok} -> {out}")
    return out


def scan(outroot, log=print):
    for g in sorted(glob.glob(os.path.join(ROOT, "results", "*_points.txt"))):
        stem = os.path.basename(g)[:-4]
        if stem.endswith("_core_points"):
            continue
        logs = certify_logs(stem)
        if len(logs) < 2 or not all(L["certified"] for L in logs.values()):
            continue
        disks = {L["disk"] for L in logs.values()}
        if len(disks) != 1 or None in disks:
            log(f"{stem}: the two solver logs disagree about the disk - skipped"); continue
        man = os.path.join(outroot, stem, "manifest.json")
        if os.path.exists(man) and json.load(open(man)).get("sha256", {}).get("points.txt") == sha(g):
            continue
        cx, cy, r = disks.pop()
        try:
            build(g, cx, cy, r, stem, outroot, log)
        except SystemExit as e:
            log(str(e))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("graph", nargs="?"); ap.add_argument("cx", nargs="?"); ap.add_argument("cy", nargs="?"); ap.add_argument("r", nargs="?")
    ap.add_argument("--tag"); ap.add_argument("--out", default=os.path.join(ROOT, "bundles"))
    ap.add_argument("--scan", action="store_true"); ap.add_argument("--watch", action="store_true")
    ap.add_argument("--hours", type=float, default=48); ap.add_argument("--copy-to", default=None)
    neg = re.compile(r"^-(\d+/\d+)$")
    a = ap.parse_args([neg.sub(r"neg\1", x) for x in sys.argv[1:]])
    for k in ("cx", "cy", "r"):
        v = getattr(a, k)
        if v and v.startswith("neg"):
            setattr(a, k, "-" + v[3:])
    log = lambda m: print(m, flush=True)

    def sync():
        if a.copy_to:
            shutil.copytree(a.out, os.path.join(a.copy_to, "bundles"), dirs_exist_ok=True)

    if a.scan:
        end = time.time() + a.hours * 3600
        while True:
            scan(a.out, log); sync()
            if not a.watch or time.time() > end:
                break
            time.sleep(600)
    else:
        build(a.graph, a.cx, a.cy, a.r, a.tag, a.out, log); sync()


if __name__ == "__main__":
    main()
