"""
Overnight supervisor for the far-cores climbs (checks every 5 minutes until 15:00; never kills or pauses anything).
  - when a climb reports "STOP: NAME is FORCED", it runs tools/far_certify.py (Kissat re-proves every blocking clause and
    the final step) on that target and logs the outcome - nothing is announced before a manual check;
  - when the planned climbs of a stage have all finished, it starts the next stage (new lock folder, longer time),
    keeping at most 4 climbs running;
  - after each finished climb it re-runs tools/mirror_family.py so mirrored colourings reach the family.
Every action is written to runs/PAUSED_FOR_4H4.txt.
Usage: python -I tools/overnight_supervisor.py
"""
import os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
PY = sys.executable
STAGES = [  # (name, climbs that must have finished, new climbs, targets, minutes, locks)
    ("decisive window W_A, long, inheriting clauses from its sub-arcs", [], ["WAL2"], None, 640, "runs/mono/far_ladder_locks_dec2"),
    ("the other 26 half-plane windows, inheriting", [], ["Y1b"], "runs/mono/far_ladder_windows26.txt", 60, "runs/mono/far_ladder_locks_win_b"),
    ("maximal arcs, pass 2 (rolling: starts as soon as a slot is free)", ["B2"], ["C1", "C2", "C3"], "runs/mono/far_ladder_arcs.txt", 120, "runs/mono/far_ladder_locks3"),
    ("other windows, pass 2", ["Y1b"], ["Y2"], "runs/mono/far_ladder_windows26.txt", 150, "runs/mono/far_ladder_locks_win2"),
    ("maximal arcs, pass 3", ["C1", "C2", "C3"], ["D1", "D2", "D3"], "runs/mono/far_ladder_arcs.txt", 240, "runs/mono/far_ladder_locks4"),
]
TARGETS_OF = {"WAL2": "runs/mono/far_ladder_WA_only.txt", "WBL": "runs/mono/far_ladder_WB_only.txt"}
MAXCLIMBS = 6


def act(msg):
    with open(os.path.join(ROOT, "runs/PAUSED_FOR_4H4.txt"), "a") as f:
        f.write(f"{time.strftime('%H:%M')} supervisor: {msg}\n")


def logtext(tag):
    p = os.path.join(ROOT, f"runs/mono/far_ladder_{tag}.log")
    return open(p).read() if os.path.exists(p) else ""


def finished(tag):
    t = logtext(tag)
    return "done; undecided" in t or "STOP:" in t


def climbs_running():
    out = subprocess.run("ps -Ao stat=,args=", shell=True, stdout=subprocess.PIPE, text=True).stdout
    return sum(1 for l in out.splitlines() if "far_ladder.py" in l and not l.split()[0].startswith("T"))


def main():
    os.chdir(ROOT); certified, mirrored = set(), set()
    # restart-safe: a climb whose log already shows its start line counts as started
    started = {t for s in STAGES for t in s[2] if "verified colourings in the family" in logtext(t)}
    act("started (checks every 5 min until 15:00; plan: " + "; ".join(s[0] for s in STAGES) + ")")
    while time.strftime("%H:%M") < "15:00" or time.strftime("%d") != "30":
        if time.strftime("%d") == "30" and time.strftime("%H:%M") >= "15:00":
            break
        for tag in sorted({os.path.basename(f)[11:-4] for f in __import__("glob").glob(os.path.join(ROOT, "runs/mono/far_ladder_*.log"))}):
            t = logtext(tag)
            for name in re.findall(r"STOP: (\S+) is FORCED", t):
                if name in certified:
                    continue
                certified.add(name)
                targets = dict(l.split()[:2] for f in ("runs/mono/far_ladder_arcs.txt", "runs/mono/far_ladder_windows28.txt",
                                                       "runs/mono/far_ladder_windows.txt", "runs/mono/far_ladder_windows26.txt") for l in open(f) if l.strip())
                d = f"runs/mono/far_ladder_{tag}"      # the proof = this run's clauses + the clauses it preloaded
                bf = [os.path.join(d, name + x) for x in ("_blocking.cnf", "_preload.cnf") if os.path.exists(os.path.join(d, name + x))]
                act(f"climb {tag} says {name} is FORCED (CaDiCaL); running far_certify with Kissat")
                r = subprocess.run([PY, "-I", os.path.join(HERE, "far_certify.py"), targets[name]] + bf + ["--jobs", "2"],
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
                open(f"runs/mono/far_certify_{name}.log", "w").write(r)
                act(f"far_certify on {name}: " + ((re.findall(r"RESULT: .*", r) or ["no RESULT line"])[-1])[:160])
            if finished(tag) and tag not in mirrored:
                mirrored.add(tag)
                subprocess.run([PY, "-I", os.path.join(HERE, "mirror_family.py")], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        for name, need, new, targets, minutes, locks in STAGES:
            if not all(finished(t) for t in need):
                continue
            for tag in new:
                if tag in started or climbs_running() >= MAXCLIMBS:
                    continue
                subprocess.Popen(["nice", PY, "-I", "tools/far_ladder.py", TARGETS_OF.get(tag, targets), f"runs/mono/far_ladder_{tag}",
                                  "--minutes", str(minutes), "--tag", tag, "--locks", locks],
                                 stdout=open(f"runs/mono/far_ladder_{tag}.log", "a"), stderr=subprocess.STDOUT, start_new_session=True)
                started.add(tag); time.sleep(5)
                act(f"stage '{name}': started climb {tag} ({minutes} min per target, locks {locks})")
        time.sleep(300)
    act("stopped at 15:00")


if __name__ == "__main__":
    main()
