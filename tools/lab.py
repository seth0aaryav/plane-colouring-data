"""
The lab notebook: one place that turns every run, test and proof into evidence.

It reads
  * certified graphs: results/<tag>_cadical195.txt / _kissat404.txt (tools/certify.py), drat logs, bundles/;
  * searches: runs/densify_*.log (guided search tools/cegar_disk.py and blind densification tools/densify.py);
  * head-to-head tests: runs/bench/*.log;
  * minimisers: runs/radius_shrink_*/progress.jsonl, runs/minimal_*.log;
and writes
  * results/LAB.md            - the Pareto frontier of CERTIFIED graphs over (radius, points, proof time), the
                                strategy scoreboard, the below-1 portfolio, the head-to-head evidence and the
                                next-experiment recommendation;
  * results/lab_records.jsonl - an append-only record: every new certified graph, finished test or search
                                result is appended once (keyed by the SHA-256 of its point file or its log line)
                                and never rewritten.

Rules it follows (the point of the whole lab):
  * only graphs proved by two independent solvers inside an exact disk count as discoveries; a search that
    merely says "not 4-colourable" is a CANDIDATE until tools/certify.py agrees;
  * a strategy is judged by verified outcomes (points and time needed to reach a proved 5-chromatic graph in
    the same setting as its rival), never by how many candidates it generates;
  * a comparison needs at least three settings before it is called evidence.

Usage: python -I tools/lab.py [--copy-to PROJECT]
"""
import argparse, glob, hashlib, json, os, re, shutil, subprocess, sys, time
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
SOLVERS = ("cadical195", "kissat404")


def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def certified():
    out = []
    for g in sorted(glob.glob(os.path.join(ROOT, "results", "*_points.txt"))):
        stem = os.path.basename(g)[:-4]
        if stem.endswith("_core_points"):
            continue
        logs = {}
        for s in SOLVERS:
            p = os.path.join(ROOT, "results", f"{stem}_{s}.txt")
            if os.path.exists(p):
                t = open(p).read()
                md = re.search(r"points: (\d+).*?centre \(([-\d/]+), ([-\d/]+)\), radius ([\d/]+): True", t, re.S)
                ms = re.search(rf"4-colourable according to {s}: False\s+\((\d+)s\)", t)
                logs[s] = (md.groups() if md else None, int(ms.group(1)) if ms else None)
        done = [s for s, (d, sec) in logs.items() if d and sec is not None]
        if not done:
            continue
        d = logs[done[0]][0]
        drat = any(re.search(r"PROOF VERIFIED|s VERIFIED", open(p).read())
                   for p in glob.glob(os.path.join(ROOT, "results", f"{stem}_drat*.txt")))
        out.append({"tag": stem, "points": int(d[0]), "cx": d[1], "cy": d[2], "r": d[3], "R": float(Fraction(d[3])),
                    "solvers": done, "proof_seconds": sum(logs[s][1] for s in done), "two_solvers": len(done) == 2,
                    "drat": drat, "bundle": os.path.exists(os.path.join(ROOT, "bundles", stem, "manifest.json")),
                    "sha256": sha_file(g)})
    return out


def pareto(items):
    """Non-dominated items over (R, points, proof_seconds), all minimised."""
    keep = []
    for a in items:
        ka = (a["R"], a["points"], a["proof_seconds"])
        dom = False
        for b in items:
            kb = (b["R"], b["points"], b["proof_seconds"])
            if b is not a and all(x <= y for x, y in zip(kb, ka)) and kb != ka:
                dom = True; break
        if not dom:
            keep.append(a)
    return sorted(keep, key=lambda x: (x["R"], x["points"]))


def strategy_of(args):
    """A short label for a guided-search command line."""
    if not args:
        return "?"
    if args.startswith("heptagon"):
        return "heptagram seed/126dir (Q(xi_42))/" + args.split()[1]
    seed = ("core7097" if "disk108_7097" in args else "full17687" if "disk108_17687" in args else
            "g773" if "g773" in args else "g5713" if "g5713" in args else "g8168")
    units = "704dir" if "sym12_expanded374" in args else "374dir" if "units_expanded" in args else "252dir" if "sym12_base118" in args else "118dir"
    rank = "kempe" if "--kempe" in args else "triangles" if "triangles" in args else "degree"
    m = re.search(r"--multi (\d+)", args); b = re.search(r"--batch (\d+)", args)
    return f"{seed}/{units}/{rank}" + (f"/multi{m.group(1)}" if m and m.group(1) != "1" else "") + (f"/batch{b.group(1)}" if b else "")


def processes():
    """run folder -> (pid, paused?, rss MB, cpu %, full args) for the research jobs that are alive."""
    out = {}
    ps = subprocess.run(["ps", "-Ao", "pid=,stat=,rss=,pcpu=,args="], capture_output=True, text=True).stdout
    for line in ps.splitlines():
        p = line.split(None, 4)
        if len(p) < 5 or "tools/" not in p[4]:
            continue
        m = re.search(r"tools/(cegar_disk|hept_cegar|hept_grow|densify|radius_shrink|shrink|certify|interface|locality)\.py (\S+)( \S+)?", p[4])
        if m:
            key = m.group(3).strip() if m.group(1) in ("radius_shrink",) and m.group(2) == "all" else m.group(2)
            out[key] = (int(p[0]), p[1].startswith("T"), int(p[2]) // 1024, float(p[3]), p[4])
    return out


def search_runs(procs):
    rows = []
    logs = sorted(glob.glob(os.path.join(ROOT, "runs", "densify_*.log"))) + sorted(glob.glob(os.path.join(ROOT, "runs", "hept", "*.log")))
    for log in logs:
        run = os.path.relpath(log[:-4], ROOT)
        t = open(log, errors="replace").read()
        hept = "/hept/" in log
        if hept:
            m_ = re.search(r"radius ([\d/]+) = ([\d.]+)", t) or re.search(r"disk \|x\| < ([\d/]+)", t)
            if not m_ or "safe" in run or "repro" in run:
                continue
            first = type("M", (), {"group": staticmethod(lambda k, v=(float(Fraction(m_.group(1)))): str(v))})()
        else:
            first = re.search(r"radius ([\d.]+), centre", t)
        if not first:
            continue
        its = re.findall(r"iteration (\d+): (\d+) points, solve ([\d.]+)s; (\d+) uncolourable", t)
        if hept and not its:
            its = [(st, pts_, sec, "0") for st, pts_, sec in re.findall(r"step (\d+): (\d+) points.*?\((\d+)s Kissat\)", t)]
        res = re.search(r"RESULT: radius [\d.]+: (\d+) points -> (.+?) \(", t)
        cmdf = os.path.join(ROOT, run + ".cmd")
        pr = procs.get(run)
        args = pr[4] if pr else (open(cmdf).read() if os.path.exists(cmdf) else "")
        kind = "guided" if "cegar" in args or its else "blind"
        if hept:
            kind = "guided"; args = "heptagon greedy" if "greedy" in run else "heptagon kempe"
        state = ("crashed after success - rescue" if "solver: NOT 4-colourable" in t and not res else
                 res.group(2) if res else "paused" if pr and pr[1] else "running" if pr else "stopped")
        rows.append({"run": run, "radius": float(first.group(1)), "kind": kind, "strategy": strategy_of(args) if kind == "guided" else "blind densify",
                     "rounds": int(its[-1][0]) if its else None, "points": int(its[-1][1]) if its else (int(res.group(1)) if res else None),
                     "last_solve_s": float(its[-1][2]) if its else None, "blocked": int(its[-1][3]) if its else None,
                     "state": state, "rss_mb": pr[2] if pr else None, "result_points": int(res.group(1)) if res else None,
                     "mtime": os.path.getmtime(log)})
    return rows


def bench():
    """Head-to-head tests: setting -> {variant: (points to a proved 5-chromatic graph, seconds)}."""
    table = {}
    for log in sorted(glob.glob(os.path.join(ROOT, "runs", "bench", "*.log"))):
        name = os.path.basename(log)[:-4]
        variant, setting = name.rsplit("_", 1) if "_" in name else (name, "?")
        t = open(log, errors="replace").read()
        res = re.search(r"RESULT: radius [\d.]+: (\d+) points -> NOT 4-colourable.*?\((\d+)s\)", t)
        last = re.findall(r"iteration \d+: (\d+) points", t)
        table.setdefault(setting, {})[variant] = (int(res.group(1)), int(res.group(2))) if res else ("running", int(last[-1]) if last else 0)
    return table


def verdicts(table, a, b):
    """Compare variants a and b on every setting where both finished: (a wins, b wins, ties, settings)."""
    wa = wb = tie = 0
    for setting, v in table.items():
        if a in v and b in v and v[a][0] != "running" and v[b][0] != "running":
            if v[a][0] < v[b][0]:
                wa += 1
            elif v[b][0] < v[a][0]:
                wb += 1
            else:
                tie += 1
    return wa, wb, tie, wa + wb + tie


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--copy-to", default=None); a = ap.parse_args()
    os.chdir(ROOT)
    C = certified(); P = pareto([c for c in C if c["two_solvers"]]); procs = processes(); S = search_runs(procs); B = bench()
    now = time.strftime("%Y-%m-%d %H:%M")
    L = [f"# Lab notebook (updated {now})", "",
         "Only graphs proved by two independent solvers inside an exact disk count as discoveries.", "",
         "## Pareto frontier of certified 5-chromatic graphs", "",
         "Minimising disk radius R, number of points |V| and proof time T (CaDiCaL + Kissat seconds). No graph on this list is beaten on all three by another.", "",
         "| Graph | Disk radius | Points | Proof time (s) | drat-trim checked | Bundle |", "|---|---|---|---|---|---|"]
    for c in P:
        L.append(f"| {c['tag']} | {c['r']} = {c['R']:.4f} | {c['points']:,} | {c['proof_seconds']:,} | {'yes' if c['drat'] else 'no'} | {'yes' if c['bundle'] else 'not yet'} |")
    L += ["", "All certified graphs (two solvers unless marked):", ""]
    for c in sorted(C, key=lambda c: (c["R"], c["points"])):
        L.append(f"- {c['tag']}: R = {c['R']:.4f}, {c['points']:,} points" + ("" if c["two_solvers"] else f" - only {', '.join(c['solvers'])} so far"))
    best1 = [c for c in C if c["two_solvers"] and c["R"] < 1]
    L += ["", f"**Below radius 1: {'CERTIFIED - ' + best1[0]['tag'] if best1 else 'no certified graph yet'}.**", ""]
    # strategy scoreboard for the guided searches below radius 1
    L += ["## Below-1 portfolio (guided searches)", "",
          "No below-1 search has reached a proof yet, so no search has a verified result to rank by. What is shown is the state of each search;"
          " a growing solve time means the solver is finding the graph harder to colour, a weak sign only.", "",
          "| Run | Radius | Strategy | Rounds | Points | Last solve (s) | Blocking candidates | State | Memory (MB) |", "|---|---|---|---|---|---|---|---|---|"]
    for r in sorted([r for r in S if r["radius"] < 1.0 + 1e-9], key=lambda r: (r["state"] != "running", r["radius"])):
        L.append(f"| {r['run'].replace('runs/', '')} | {r['radius']} | {r['strategy']} | {r['rounds'] or '-'} | {r['points'] or '-'} | "
                 f"{r['last_solve_s'] or '-'} | {r['blocked'] or '-'} | {r['state']} | {r['rss_mb'] or '-'} |")
    # head-to-head evidence
    L += ["", "## Head-to-head tests (same seed, radius and centre; fewer points to a proved 5-chromatic graph is better)", "",
          "| Setting | " + " | ".join(sorted({v for s in B.values() for v in s})) + " |", "|---|" + "---|" * len({v for s in B.values() for v in s})]
    variants = sorted({v for s in B.values() for v in s})
    for setting, v in sorted(B.items()):
        cells = []
        for var in variants:
            x = v.get(var)
            cells.append("-" if x is None else f"running ({x[1]} pts)" if x[0] == "running" else f"{x[0]:,} pts, {x[1]}s")
        L.append(f"| {setting} | " + " | ".join(cells) + " |")
    L += [""]
    rec = []
    for a_, b_ in (("kempe", "base"), ("multi4", "base"), ("kempemulti4", "kempe"), ("u374", "base"), ("u704", "base")):
        wa, wb, tie, n = verdicts(B, a_, b_)
        if n:
            word = "EVIDENCE" if n >= 3 else "too few settings to conclude"
            L.append(f"- {a_} vs {b_}: {a_} better in {wa}, {b_} better in {wb}, equal in {tie} of {n} settings ({word})")
            rec.append((a_, b_, wa, wb, tie, n))
    # recommendation
    L += ["", "## Next experiment (selector)", ""]
    adv = [x for x in rec if x[5] >= 3 and x[2] > x[3] and x[2] >= 2 * max(1, x[3])]
    if adv:
        for a_, b_, wa, wb, tie, n in adv:
            L.append(f"- Adopt **{a_}** over {b_} for new below-1 runs (better in {wa} of {n} settings).")
    else:
        L.append("- No variant has shown a clear verified advantage over the baseline yet: keep the baseline, run more head-to-head settings.")
    for a_, b_, wa, wb, tie, n in rec:
        if n >= 3 and tie == n:
            L.append(f"- **{a_}** changed nothing in {n} settings: no evidence that it helps; do not spend CPU on it.")
    md = "\n".join(L) + "\n"
    open(os.path.join(ROOT, "results", "LAB.md"), "w").write(md)
    # append-only records
    rp = os.path.join(ROOT, "results", "lab_records.jsonl")
    seen = set()
    if os.path.exists(rp):
        for line in open(rp):
            try:
                seen.add(json.loads(line)["key"])
            except Exception:
                pass
    new = []
    for c in C:
        k = f"certified:{c['sha256']}:{'+'.join(sorted(c['solvers']))}"
        if k not in seen:
            new.append({"key": k, "type": "certified graph", "time": now, **c})
    for s in S:
        if s["result_points"] is not None or s["state"].startswith("crashed"):
            k = f"search:{s['run']}:{s['state']}:{s['result_points']}"
            if k not in seen:
                new.append({"key": k, "type": "search result", "time": now, **{x: y for x, y in s.items() if x != "mtime"}})
    for setting, v in B.items():
        for var, x in v.items():
            if x[0] != "running":
                k = f"bench:{var}_{setting}:{x[0]}"
                if k not in seen:
                    new.append({"key": k, "type": "head-to-head test", "time": now, "variant": var, "setting": setting, "points": x[0], "seconds": x[1]})
    with open(rp, "a") as f:
        for r in new:
            f.write(json.dumps(r) + "\n")
    if a.copy_to:
        for fn in ("LAB.md", "lab_records.jsonl"):
            shutil.copy(os.path.join(ROOT, "results", fn), os.path.join(a.copy_to, "results", fn))
    print(md)
    print(f"{len(new)} new records appended to results/lab_records.jsonl")


if __name__ == "__main__":
    main()
