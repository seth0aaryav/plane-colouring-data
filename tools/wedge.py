"""
Angular (cyclic) structure of a 4-colouring obstruction.

Split the plane around a centre O into m equal angular sectors S_0, ..., S_{m-1}. For each k, test whether
G - S_k (the graph without the points of one sector) is 4-colourable, saving each colouring found.

Consequences (all rigorous, certified by the saved colourings):
  * if G - S_k is 4-colourable for every k, then every union of fewer than m sectors is 4-colourable,
    while all m together are not (G is 5-chromatic): the obstruction has consistency depth m for this cover -
    it needs the full circle;
  * removing ANY wedge of angle >= 2 * 360/m (at any position) makes G 4-colourable, because such a wedge
    contains a whole sector S_k.

Usage: python -I tools/wedge.py POINTS.txt OUTDIR --centre CX CY --m 6 12 24 [--timeout 2400] [--workers 2]
"""
import argparse, json, math, multiprocessing as mp, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import udg
from obstruction_scale import colour


def job(args):
    n_keep, Es, timeout = args
    return colour(n_keep, Es, timeout)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("points"); ap.add_argument("outdir")
    ap.add_argument("--centre", type=float, nargs=2, required=True)
    ap.add_argument("--m", type=int, nargs="+", default=[6, 12])
    ap.add_argument("--timeout", type=float, default=2400)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); t0 = time.time()
    log = lambda s: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {s}", flush=True)
    A = udg.load_points(a.points); F = udg.to_float(A); E = udg.unit_edges(A)
    ang = np.mod(np.arctan2(F[:, 1] - a.centre[1], F[:, 0] - a.centre[0]), 2 * math.pi)
    log(f"{len(A)} points, {len(E)} edges")
    summary = []
    for m in a.m:
        w = 2 * math.pi / m
        sector = np.floor(ang / w).astype(int) % m
        results = []
        for k in range(m):
            keep = np.nonzero(sector != k)[0]
            idx = {v: i for i, v in enumerate(keep.tolist())}
            Es = [(idx[i], idx[j]) for i, j in E if i in idx and j in idx]
            col = colour(len(keep), Es, a.timeout)
            if col is None:
                verdict = "NOT 4-colourable"
            elif col == "timeout":
                verdict = "no answer in time"
            else:
                assert udg.is_proper(col, Es)
                verdict = "4-colourable"
                with open(os.path.join(a.outdir, f"m{m}_sector{k}.json"), "w") as f:
                    json.dump({"centre": a.centre, "m": m, "removed_sector": k, "kept_points": keep.tolist(), "colouring": col}, f)
            results.append(verdict)
            log(f"m = {m} sectors ({360 / m:.1f} degrees each): without sector {k} ({len(A) - len(keep)} points removed): {verdict}")
        allok = all(r == "4-colourable" for r in results)
        summary.append((m, results, allok))
        log(f"m = {m}: {sum(r == '4-colourable' for r in results)} of {m} sector removals give a 4-colourable graph"
            + (f" -> PROVED: consistency depth {m}; removing any wedge of {720 / m:.1f} degrees makes G 4-colourable" if allok else ""))
    with open(os.path.join(a.outdir, "summary.txt"), "w") as f:
        for m, results, allok in summary:
            f.write(f"m={m}: {results} {'ALL 4-colourable' if allok else ''}\n")


if __name__ == "__main__":
    main()
