"""
Unattended manager for the smaller-disk search (tools/densify.py runs).

Every minute it looks at runs/densify_*.log:
  * a run that says "NOT 4-colourable" is re-proved exactly with tools/certify.py
    (all unit distances exact, exact rational disk, CaDiCaL and Kissat, checked 5-colouring);
  * a run below radius 1 that says "4-COLOURABLE" is retried once with a denser graph
    (one more round, neighbours >= 4, twice as many new points), if memory allows.
Certified graphs are copied to results/ and to --copy-to.

Usage:  python -I tools/auto_disk.py [--copy-to DIR] [--hours 10]
"""

import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PY = sys.executable
DEFAULT_CENTRE = ("0.4376726", "-0.3379010")


def say(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def frac(x):
    f = Fraction(x)
    return f"{f.numerator}/{f.denominator}" if f.denominator != 1 else str(f.numerator)


def free_gb():
    out = subprocess.run(["vm_stat"], stdout=subprocess.PIPE, text=True).stdout
    pages = {k: int(v.strip(".")) for k, v in re.findall(r"Pages (free|inactive|speculative):\s+(\d+\.)", out)}
    return sum(pages.values()) * 16384 / 1e9


def args_of(log):
    """Recover radius, centre and options of a densify run from its first log line and command line."""
    head = open(log).read()
    m = re.search(r"radius ([\d.]+), centre \(([-\d.e]+), ([-\d.e]+)\)", head)
    if m:
        return m.group(1), (m.group(2), m.group(3))
    m = re.search(r"radius ([\d.]+):", head)
    return (m.group(1) if m else None), DEFAULT_CENTRE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--copy-to", default=None)
    ap.add_argument("--hours", type=float, default=10)
    ap.add_argument("--no-retry", action="store_true", help="never start denser retries")
    a = ap.parse_args()
    done = set()
    end = time.time() + a.hours * 3600
    os.chdir(ROOT)
    while time.time() < end:
        for log in sorted(glob.glob("runs/densify_*.log")):
            if log in done:
                continue
            text = open(log).read()
            res = re.search(r"RESULT: radius ([\d.]+): (\d+) points -> (.+?) \(", text)
            if not res:
                continue
            done.add(log)
            radius, n, verdict = res.group(1), int(res.group(2)), res.group(3)
            run = log[:-4]
            r, (cx, cy) = args_of(log)
            tag = f"disk{float(radius):.2f}".replace(".", "") + f"_{n}_points"
            if tag + "_cadical195.txt" in os.listdir("results"):
                continue
            if verdict.startswith("NOT"):
                say(f"{log}: radius {radius}, {n} points NOT 4-colourable -> exact check with two solvers")
                shutil.copyfile(os.path.join(run, "points.txt"), f"results/{tag}.txt")
                procs = []
                for s in ("cadical195", "kissat404"):
                    cmd = [PY, "-I", "tools/certify.py", f"results/{tag}.txt", frac(cx), frac(cy), frac(radius),
                           "--solvers", s] + (["--cnf", f"results/{tag}.cnf"] if s == "kissat404" else [])
                    procs.append(subprocess.Popen(cmd, stdout=open(f"results/{tag}_{s}.txt", "w"), stderr=subprocess.STDOUT))
                for p in procs:
                    p.wait()
                outs = [open(f"results/{tag}_{s}.txt").read() for s in ("cadical195", "kissat404")]
                ok = all("RESULT: CERTIFIED" in o for o in outs)
                say(f"{tag}: {'CERTIFIED by both solvers' if ok else 'NOT certified - see results/' + tag + '_*.txt'}")
                with open("results/AUTO_DISK_SUMMARY.txt", "a") as f:
                    f.write(f"{time.strftime('%H:%M')} radius {radius} centre ({cx}, {cy}) {n} points: "
                            f"{'CERTIFIED' if ok else 'not certified'}\n")
                if a.copy_to:
                    for p in glob.glob(f"results/{tag}*") + ["results/AUTO_DISK_SUMMARY.txt"]:
                        shutil.copy(p, os.path.join(a.copy_to, "results"))
            elif not a.no_retry and verdict.startswith("4-COL") and float(radius) < 1.0 and "_denser" not in run:
                if free_gb() < 2.0:
                    say(f"{log}: 4-colourable at radius {radius}; memory too low for a denser retry")
                    continue
                cmd = [PY, "-I", "tools/densify.py", run + "_denser", "--radius", radius, "--centre", cx, cy,
                       "--rounds", "4", "--min-deg", "4", "--max-new", "100000", "--solver", "kissat404",
                       "--minutes", "900"]
                if "g5713" in run:
                    cmd += ["--seed-graph", "g5713"]
                elif "both" in run:
                    cmd += ["--seed-graph", "both"]
                subprocess.Popen(cmd, stdout=open(run + "_denser.log", "w"), stderr=subprocess.STDOUT)
                say(f"{log}: 4-colourable at radius {radius}; started a denser retry ({run}_denser)")
        time.sleep(60)
    say("AUTO_DISK_FINISHED")


if __name__ == "__main__":
    main()
