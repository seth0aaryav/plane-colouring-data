"""
Automatic follow-up, run once the morning report is final:

  1. a third, different SAT solver re-checks every graph found (extra evidence);
  2. shrinking resumes from each best graph, to make it smaller still;
  3. if a smaller disk was found, a search starts to cut the number of points in it;
  4. in the evening, everything found during the day is checked again and RESULTS.md is
     rewritten (tools/morning.py --label evening).

Nothing here is sent anywhere or downloaded: it only runs programs on this computer.

Usage:
  python -I tools/next_steps.py [--evening-at 18:00 --evening-deadline 20:00] [--dry-run]
"""

import argparse
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import morning as M

ROOT, PY = M.ROOT, M.PY
NICE = ["nice", "-n", "15"]
# third opinion from a third solver family; glucose4 is about 3 times slower than CaDiCaL here, so it gets 6 hours
THIRD, THIRD_HOURS = "glucose4", 6


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evening-at", default="18:00")
    ap.add_argument("--evening-deadline", default="20:00")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    report = M.CFG["report"]

    waited = 0
    while not args.dry_run and not (os.path.exists(report) and "(morning, final)" in open(report).read()):
        time.sleep(60)
        waited += 1
        if waited > 14 * 60:
            raise SystemExit("the morning report never became final")

    jobs = M.collect()
    found = [j for j in jobs if j["points"] is not None]
    notes = [f"## Automatic next steps (started {time.strftime('%H:%M')})", ""]
    checks, launches = [], []

    for j in found:                              # 1. a third solver
        path = j["file"][:-4] + "_extra_check.txt"
        checks.append((j, path, NICE + M.certify_command(j, THIRD)))
    for j in found:                              # 2 and 3. keep shrinking
        if j["kind"] == "count":
            outdir = f"runs/{j['name']}_resume1"
            start = os.path.relpath(os.path.join(j["source_dir"], "best_vertices.txt"), ROOT)
            cmd = NICE + [PY, "-I", "tools/shrink.py", f"data/shukla_2611.06269/anc/{j['name']}.txt", outdir,
                          "--start", start, "--seed", "11"]
            text = f"Resumed shrinking the {j['disk_text']} graph from {j['points']:,} points (`{outdir}`)."
        else:
            outdir = f"runs/{j['parent']}_smaller_disk_shrink"
            cmd = NICE + [PY, "-I", "tools/shrink.py", os.path.relpath(j["file"], ROOT), outdir, "--seed", "12"]
            text = f"Started cutting the number of points in the smaller disk, from {j['points']:,} (`{outdir}`)."
        if not os.path.exists(os.path.join(ROOT, outdir)):
            launches.append((outdir, cmd, text))

    if args.dry_run:
        for _, path, cmd in checks:
            print("CHECK ", " ".join(cmd[3:]), "->", os.path.relpath(path, ROOT))
        for outdir, cmd, text in launches:
            print("LAUNCH", " ".join(cmd[3:]), "|", text)
        print("found:", [(j["name"], j["points"]) for j in found] or "nothing yet")
        return

    running = []
    for j, path, cmd in checks:
        running.append((j, path, subprocess.Popen(cmd, stdout=open(path, "w"), stderr=subprocess.STDOUT, cwd=ROOT)))
    for outdir, cmd, text in launches:
        subprocess.Popen(cmd, stdout=open(os.path.join(ROOT, outdir + ".log"), "w"), stderr=subprocess.STDOUT, cwd=ROOT)
        notes.append(f"- {text}")
    if not found:
        notes.append("- No smaller graph had been found by the morning check, so there was nothing to re-check or resume. "
                     "Searches that had not produced a first answer were left running.")
    notes.append(f"- Everything found during the day is checked again at {args.evening_at}, and this file is rewritten.")

    def write_notes():
        with open(os.path.join(M.CFG["out"], "next_steps.md"), "w") as f:
            f.write("\n".join(notes) + "\n")

    os.makedirs(M.CFG["out"], exist_ok=True)
    write_notes()
    with open(report, "a") as f:
        f.write("\n" + "\n".join(notes) + "\n")

    t0 = time.time()                             # wait for the third solver
    while any(p.poll() is None for *_, p in running) and time.time() - t0 < THIRD_HOURS * 3600:
        time.sleep(20)
    for j, path, p in running:
        if p.poll() is None:
            p.kill()
            p.wait()
        r = M.parse_cert(open(path).read(), THIRD)
        verdict = ("**proved** not 4-colourable" if r.get("proved") else
                   "FAILED: found a 4-colouring" if "proved" in r else f"did not finish in {THIRD_HOURS} hours")
        notes.append(f"- Third solver ({THIRD}) on the {j['points']:,}-point graph for {j['disk_text']}: {verdict}.")
    write_notes()
    if running:
        with open(report, "a") as f:
            f.write("\n".join(notes[-len(running):]) + "\n")

    subprocess.run([PY, "-I", os.path.join(HERE, "morning.py"), "--at", args.evening_at,
                    "--deadline", args.evening_deadline, "--label", "evening"], cwd=ROOT)


if __name__ == "__main__":
    main()
