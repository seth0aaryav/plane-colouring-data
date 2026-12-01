"""
Centre-pair screen for a big mono-pair formula, with Kissat and exact verification of every colouring.

Question: in the gadget FULL (points strictly inside the unit circle), is some point y with 1/2 <= |y| < 1 forced to
share the centre's colour? (Rotating such a gadget about the centre keeps it in the disk, so a forced (0, y) would
give a 5-chromatic graph strictly inside the unit disk.)
Loop: take the farthest candidate of the formula's core not yet separated; write the formula with the far point's unit
clause replaced by "y is not colour 0"; Kissat 4.0.4 solves it (tools/solve_cnf.py checks the model on every clause);
then tools/edge_complete_check.py verifies the colouring on the COMPLETE unit-distance graph of FULL (all points,
peeled ones included) and lists every candidate it separates. UNSAT for some y would make y FORCED (re-prove with
both solvers before believing it); a time-out leaves y undecided.
Usage: python -I tools/centre_screen_kissat.py PREFIX FULL.txt OUTDIR [--minutes 20] [--rounds 12]
"""
import argparse, math, os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))


def pts(f):
    den, P = None, []
    for l in open(f):
        if l.startswith("#"):
            m = re.search(r"\)\s*/\s*(\d+)", l)
            if m and den is None:
                den = int(m.group(1))
        elif l.strip():
            P.append(tuple(map(int, l.split())))
    return P, den


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("prefix"); ap.add_argument("full"); ap.add_argument("out")
    ap.add_argument("--minutes", type=float, default=20); ap.add_argument("--rounds", type=int, default=12); ap.add_argument("--seed", nargs="*", default=[]); ap.add_argument("--order", default="far", choices=["far", "near"])
    a = ap.parse_args(); t0 = time.time(); os.makedirs(a.out, exist_ok=True)
    lines = [l for l in open(a.prefix + ".cnf") if l.strip() and l[0] not in "c"]
    head, body = lines[0], lines[1:]
    Q, den = pts(a.prefix + "_points.txt"); FULL, den2 = pts(a.full)
    assert den == den2
    s = [1, math.sqrt(3), math.sqrt(11), math.sqrt(33)]
    rad = lambda p: math.hypot(sum(x * y for x, y in zip(p[:4], s)), sum(x * y for x, y in zip(p[4:], s))) / den
    fidx = {p: i for i, p in enumerate(FULL)}
    rq = [rad(p) for p in Q]; rf = [rad(p) for p in FULL]
    z0 = fidx[(0,) * 8]
    cand_full = {i for i in range(len(FULL)) if 0.5 - 1e-9 <= rf[i] < 1 and i != z0}
    far_unit = [l for l in body if len(l.split()) == 2 and int(l.split()[0]) > 0 and (int(l.split()[0]) - 1) % 4 == 1]
    assert len(far_unit) == 1, f"expected one far-point unit clause, found {len(far_unit)}"
    base = [l for l in body if l != far_unit[0]]
    sep, forced, undecided = set(), [], []
    n0 = len(cand_full)
    for model in a.seed:                      # colourings already found for this formula (e.g. its own SAT model)
        sf = os.path.join(a.out, os.path.basename(model) + "_sep.txt")
        v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "edge_complete_check.py"), a.full, a.prefix + "_points.txt",
                            a.prefix + ".cnf", model, "--no-far", "--sep", sf], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        if "RESULT: VERIFIED" in v:
            new = {int(x) for x in open(sf).read().split()} & cand_full
            sep |= new
            print(f"  seed {os.path.basename(model)}: verified on the complete graph, separates {len(new)}; {len(cand_full - sep)} left", flush=True)
        else:
            print(f"  seed {model}: NOT verified, ignored", flush=True)
    print(f"{a.prefix}: core {len(Q)} points; FULL {len(FULL)} points, {len(cand_full)} candidates with 1/2 <= |y| < 1", flush=True)
    for rnd in range(a.rounds):
        left = cand_full - sep
        if not left:
            break
        core_left = [k for k, p in enumerate(Q) if fidx[p] in left]
        if not core_left:
            print(f"  only peeled candidates left ({len(left)}): {sorted(left)[:10]}", flush=True)
            break
        k = max(core_left, key=lambda v: rq[v]) if a.order == "far" else min(core_left, key=lambda v: rq[v])
        f = os.path.join(a.out, f"y{k}.cnf")
        with open(f, "w") as g:
            g.write(f"p cnf {head.split()[2]} {len(base) + 1}\n" + "".join(base) + f"-{4 * k + 1} 0\n")
        try:
            r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "solve_cnf.py"), f, "kissat404"],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=a.minutes * 60).stdout
        except subprocess.TimeoutExpired:
            print(f"  round {rnd}: candidate {k} (|y| = {rq[k]:.6f}) undecided in {a.minutes:g} min", flush=True)
            undecided.append(fidx[Q[k]]); cand_full.discard(fidx[Q[k]]); continue
        if "UNSATISFIABLE" in r:
            print(f"  round {rnd}: candidate {k} (|y| = {rq[k]:.6f}): Kissat says FORCED - re-prove with both solvers", flush=True)
            forced.append(fidx[Q[k]]); cand_full.discard(fidx[Q[k]]); continue
        model = f[:-4] + "_kissat404.model"
        sf = f[:-4] + "_sep.txt"
        v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "edge_complete_check.py"), a.full, a.prefix + "_points.txt",
                            f, model, "--no-far", "--sep", sf], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        if "RESULT: VERIFIED" not in v:
            print(f"  round {rnd}: colouring for {k} NOT verified on the complete graph:\n{v[-600:]}", flush=True)
            break
        new = {int(x) for x in open(sf).read().split()} & cand_full
        sep |= new
        print(f"  round {rnd}: y = {k} (|y| = {rq[k]:.6f}) -> verified colouring separates {len(new)} more; "
              f"{len(cand_full - sep)} left ({time.time() - t0:.0f}s)", flush=True)
    left = cand_full - sep
    print(f"RESULT: {len(cand_full & sep)} of {n0} candidates separated from the centre by colourings verified on the complete "
          f"graph; {len(forced)} forced by Kissat {forced[:10]}; {len(undecided)} undecided {undecided[:10]}; {len(left)} not reached {sorted(left)[:10]}")


if __name__ == "__main__":
    main()
