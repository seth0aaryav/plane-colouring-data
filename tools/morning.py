"""
Check-and-report job: collect the best graphs found so far, re-check each one from scratch,
write RESULTS.md.

  1. waits until --at HH:MM (or until every search has finished, whichever comes first);
  2. stops the searches that have already saved a result (they can be resumed); a search
     still working on its first answer is left running, because stopping it would lose it;
  3. copies the best graph for each target into results/;
  4. certifies each with two different SAT solvers, in parallel, until --deadline HH:MM;
  5. writes RESULTS.md (a first version before certifying, the final one after).

Usage:
  python -I tools/morning.py --at 07:00 --deadline 09:45 [--label morning]
  python -I tools/morning.py --selftest        (quick end-to-end test on the 773-point graph)
"""

import argparse
import glob
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ANC = os.path.join(ROOT, "data", "shukla_2611.06269", "anc")
PY = sys.executable

CFG = {"runs": os.path.join(ROOT, "runs"), "out": os.path.join(ROOT, "results"),
       "report": os.path.join(ROOT, "RESULTS.md"), "stop_searches": True}
TARGETS = {
    "g8168": {"disk": ("7/16", "-1693/5000", "23/20"), "disk_text": "radius 23/20 = 1.15", "previous": 8168},
    "g5713": {"disk": ("0", "0", "5/4"), "disk_text": "radius 5/4 = 1.25", "previous": 5713},
}


def seconds_until(hhmm):
    h, m = map(int, hhmm.split(":"))
    now = time.localtime()
    target = time.mktime((now.tm_year, now.tm_mon, now.tm_mday, h, m, 0, 0, 0, -1))
    if target < time.time() - 12 * 3600:      # the time is early tomorrow
        target += 24 * 3600
    return target - time.time()


def search_processes():
    """Running search programs: list of (pid, output directory)."""
    out = subprocess.run(["ps", "-eo", "pid=,command="], capture_output=True, text=True).stdout
    found = []
    for line in out.splitlines():
        pid, _, cmd = line.strip().partition(" ")
        for script in ("tools/shrink.py ", "tools/radius.py "):
            if script in cmd and "python" in cmd.split(script)[0].rsplit("/", 1)[-1]:
                args = cmd.split(script, 1)[1].split()
                if len(args) >= 2 and os.path.isdir(os.path.join(ROOT, args[1])):
                    found.append((int(pid), os.path.join(ROOT, args[1])))
    return found


def stop_searches_with_results():
    stopped, left = [], []
    for pid, outdir in search_processes():
        if os.path.exists(os.path.join(outdir, "progress.jsonl")):
            try:
                os.kill(pid, signal.SIGTERM)
                stopped.append(os.path.basename(outdir))
            except OSError:
                pass
        else:
            left.append(os.path.basename(outdir))
    time.sleep(3)
    return stopped, left


def count_rows(path):
    with open(path) as f:
        return sum(1 for line in f if line.strip())


def stable_copy(src, dst):
    """Copy a file that a search might be rewriting: retry until two reads agree."""
    for _ in range(20):
        a = open(src).read()
        time.sleep(1)
        if a.strip() and a == open(src).read():
            with open(dst, "w") as f:
                f.write(a)
            return True
    return False


def last_lines(path, k=2):
    try:
        return [l.rstrip() for l in open(path).read().splitlines()[-k:]]
    except OSError:
        return []


def frac_to_float(s):
    a, _, b = s.partition("/")
    return float(a) / float(b or 1)


def best_candidate(patterns):
    cands = []
    for pat in patterns:
        for p in glob.glob(os.path.join(CFG["runs"], pat, "best_graph.txt")):
            try:
                cands.append((count_rows(p), p))
            except OSError:
                pass
    return min(cands) if cands else None


def collect():
    """Pick the best saved graph per target. Returns the list of jobs."""
    os.makedirs(CFG["out"], exist_ok=True)
    jobs = []
    for name, t in TARGETS.items():
        logs = {os.path.basename(p): last_lines(p) for p in sorted(glob.glob(os.path.join(CFG["runs"], f"{name}_*.log")))
                if "radius" not in p and "smaller_disk" not in p}
        job = {"kind": "count", "name": name, "parent": name, "disk": t["disk"], "disk_text": t["disk_text"],
               "previous": t["previous"], "logs": logs, "points": None}
        best = best_candidate([f"{name}_seed*", f"{name}_resume*"])
        if best:
            dst = os.path.join(CFG["out"], f"{name}_shrunk.txt")
            if stable_copy(best[1], dst):
                job.update(points=count_rows(dst), file=dst, source=os.path.relpath(best[1], ROOT),
                           source_dir=os.path.dirname(best[1]))
        jobs.append(job)
    # smaller-disk searches. For g5713 the comparison is the 8,168-point graph, which already
    # fits in radius 1.15, so a g5713 result is a record only if it has fewer points than the
    # best radius-1.15 graph.
    for name, previous in (("g8168", 31171), ("g5713", 8168)):
        if name not in TARGETS:
            continue
        rdir = os.path.join(CFG["runs"], f"{name}_radius")
        logs = {os.path.basename(p): last_lines(p, 3) for p in sorted(glob.glob(os.path.join(CFG["runs"], f"{name}_*.log")))
                if "radius" in p or "smaller_disk" in p}
        job = {"kind": "radius", "name": f"{name}_smaller_disk", "parent": name, "points": None, "previous": previous,
               "disk_text": f"a disk smaller than {TARGETS[name]['disk_text']}", "logs": logs}
        best = best_candidate([f"{name}_radius", f"{name}_smaller_disk_shrink*"])
        if best and os.path.exists(os.path.join(rdir, "best.json")):
            dst = os.path.join(CFG["out"], f"{name}_smaller_disk.txt")
            tmp = dst + ".new"
            if stable_copy(best[1], tmp):
                os.replace(tmp, dst)
                info = json.load(open(os.path.join(rdir, "best.json")))
                job.update(points=count_rows(dst), file=dst, radius=info["disk_radius"],
                           disk=(info["disk_centre"][0], info["disk_centre"][1], info["disk_radius"]),
                           disk_text=f"NEW smaller disk: radius {frac_to_float(info['disk_radius']):.5f} (from {name})",
                           source=os.path.relpath(best[1], ROOT), source_dir=os.path.dirname(best[1]))
        jobs.append(job)
    return jobs


def write_report(jobs, stage, stopped_at, note=""):
    L = ["# Plane-colouring: results", "",
         f"Written {time.strftime('%Y-%m-%d %H:%M')} ({stage}). Searches with a saved result were stopped at {stopped_at}.", ""]
    if note:
        L += [note, ""]
    L += ["## Summary", "",
          "| Target disk | Previous best | Found | Solver 1: not 4-colourable | Solver 2: not 4-colourable | 5-colouring valid | Inside the disk |",
          "|---|---|---|---|---|---|---|"]
    for j in jobs:
        if j["points"] is None:
            L.append(f"| {j['disk_text']} | {j['previous']:,} points | nothing smaller found yet | - | - | - | - |")
            continue
        c = j.get("cert", {})
        L.append(f"| {j['disk_text']} | {j['previous']:,} points | **{j['points']:,} points** | {c.get('solver1', 'not checked yet')} | "
                 f"{c.get('solver2', 'not checked yet')} | {c.get('five', 'not checked yet')} | {c.get('inside', 'not checked yet')} |")
    L += ["",
          "- **Previous best:** Shukla, arXiv:2611.06269 (5,713 and 8,168 points). For disks smaller than radius 1.15 the "
          "only earlier example has 31,171 points, on a disk of radius 1.",
          "- **Not 4-colourable:** a SAT solver proved that no 4-colouring exists, starting again from the point file alone.",
          "- **A row is a new record only if** both solver columns say *proved* and the last two columns say *yes*.", ""]
    # notes.md: a hand-written "what this means" section, kept across rewrites of this report
    for extra in (os.path.join(CFG["out"], "notes.md"), os.path.join(CFG["out"], "next_steps.md")):
        if os.path.exists(extra):
            L += [open(extra).read().rstrip(), ""]
    L += ["## Before claiming a record publicly", "",
          "1. Check each result with an independent proof checker (a DRAT proof checked by drat-trim). Not done yet.",
          "2. Search arXiv again for newer results on these disks.",
          "3. The searches were stopped part-way, so the graphs are smaller but probably not the smallest possible.", "",
          "## Files", ""]
    for j in jobs:
        if j["points"] is not None:
            b = os.path.basename(j["file"])
            L.append(f"- `results/{b}`: {j['points']:,} points, in the paper's 16-integer format (from `{j['source']}`). "
                     f"Check output: `results/{b[:-4]}_certify.txt`. Formula: `results/{b[:-4]}.cnf`.")
    L += ["", "## How far each search got", ""]
    for j in jobs:
        for log, tail in j["logs"].items():
            L.append(f"- `{log}`: " + (" / ".join(t[:160] for t in tail) if tail else "no output"))
    L.append("")
    with open(CFG["report"], "w") as f:
        f.write("\n".join(L))


def parse_cert(text, solver):
    out = {}
    for line in text.splitlines():
        if line.startswith(f"4-colourable according to {solver}:"):
            out["proved"] = "False" in line.split(":")[1]
            out["secs"] = line.split("(")[-1].rstrip(")").strip()
        if "5-colouring is proper on this graph:" in line or "5-colouring found by SAT" in line:
            out["five"] = line.strip().endswith("True")
        if line.startswith("strictly inside the open disk"):
            out["inside"] = line.strip().endswith("True")
    return out


def certify_command(job, solver, extra=()):
    return [PY, "-I", os.path.join(HERE, "certify.py"), job["file"], *job["disk"],
            "--parent", os.path.join(ANC, f"{job['parent']}.txt"),
            "--parent-colouring", os.path.join(ANC, f"{job['parent']}_5colouring.txt"),
            "--solvers", solver, *extra]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--at", default="07:00")
    ap.add_argument("--deadline", default="09:45")
    ap.add_argument("--label", default="morning")
    ap.add_argument("--selftest", action="store_true")
    # second opinion: Kissat is a different program from CaDiCaL and about as fast on these graphs;
    # glucose4 is about 3 times slower (timed on the 773-point graph) and would miss the deadline
    ap.add_argument("--solver2", default="kissat404")
    args = ap.parse_args()

    if args.selftest:
        tmp = tempfile.mkdtemp(prefix="morning_selftest_")
        CFG.update(runs=os.path.join(tmp, "runs"), out=os.path.join(tmp, "results"),
                   report=os.path.join(tmp, "RESULTS.md"), stop_searches=False)
        TARGETS.clear()
        TARGETS["g773"] = {"disk": ("0", "0", "3/2"), "disk_text": "radius 3/2 (self-test)", "previous": 773}
        os.makedirs(os.path.join(CFG["runs"], "g773_seed0"))
        shutil.copy(os.path.join(ANC, "g773.txt"), os.path.join(CFG["runs"], "g773_seed0", "best_graph.txt"))
        start = time.time()
        deadline_secs = lambda: start + 240 - time.time()
        print("search processes seen (not touched in the self-test):", [os.path.basename(d) for _, d in search_processes()])
    else:
        wait = seconds_until(args.at)
        while wait > 0 and search_processes():
            time.sleep(min(60, wait))
            wait = seconds_until(args.at)
        deadline_secs = lambda: seconds_until(args.deadline)
    stopped_at = time.strftime("%H:%M")
    left = []
    if CFG["stop_searches"]:
        _, left = stop_searches_with_results()

    jobs = collect()
    note = "**Checks are still running. This file is rewritten when they finish.**"
    write_report(jobs, f"{args.label}, before checking", stopped_at, note)

    procs = []
    for j in jobs:
        if j["points"] is None:
            continue
        base = j["file"][:-4]
        for tag, solver, extra in [("solver1", "cadical195", ["--cnf", base + ".cnf"]), ("solver2", args.solver2, [])]:
            path = f"{base}_{tag}.tmp"
            f = open(path, "w")
            p = subprocess.Popen(certify_command(j, solver, extra), stdout=f, stderr=subprocess.STDOUT)
            procs.append((j, tag, solver, path, p, f))

    while any(p.poll() is None for *_, p, _ in procs) and deadline_secs() > 0:
        time.sleep(5)
    for j, tag, solver, path, p, f in procs:
        if p.poll() is None:
            p.kill()
            p.wait()
        f.close()
        r = parse_cert(open(path).read(), solver)
        c = j.setdefault("cert", {})
        if "proved" in r:
            c[tag] = f"**proved** ({solver}, {r['secs']})" if r["proved"] else f"FAILED: {solver} found a 4-colouring"
        else:
            c[tag] = f"not finished in time ({solver})"
        if "five" in r:
            c["five"] = "yes" if r["five"] else "NO"
        if "inside" in r:
            c["inside"] = "yes" if r["inside"] else "NO"
    for j in jobs:      # one combined check file per graph
        if j["points"] is None:
            continue
        base = j["file"][:-4]
        parts = [f"{base}_solver1.tmp", f"{base}_solver2.tmp"]
        with open(f"{base}_certify.txt", "w") as f:
            f.write("\n".join(open(p).read() for p in parts if os.path.exists(p)))
        for p in parts:
            if os.path.exists(p):
                os.remove(p)
    note = ""
    if left:
        note = ("Still running because they have not produced a first answer yet (stopping them would lose the work): "
                + ", ".join(f"`{x}`" for x in left) + ".")
    write_report(jobs, f"{args.label}, final", stopped_at, note)
    print(open(CFG["report"]).read())
    if args.selftest:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:      # always leave a note behind
        with open(CFG["report"], "a") as f:
            f.write(f"\n\n**The check-and-report job stopped with an error: {e!r}**\n")
        raise
