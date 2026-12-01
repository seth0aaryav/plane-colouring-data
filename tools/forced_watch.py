"""
Certification watcher for climbs the overnight supervisor cannot certify (audit, 30 Nov 11:20): the supervisor looks
target specs up only in far_ladder_arcs/windows28/windows/windows26.txt, so a "STOP: NAME is FORCED" from a climb on any
other target list (s8_*, p9_*, f10*) would raise a KeyError in it before tools/far_certify.py runs.
Every 2 minutes this scans runs/mono/far_ladder_*.log; for each new FORCED claim it takes the spec from far_ladder.KNOWN
(all runs/mono/far_ladder_*.txt target lists), and - unless the supervisor is alive and knows the name - runs
tools/far_certify.py (Kissat re-proves every blocking clause and the final step) on the climb's blocking + preload files,
writing runs/mono/far_certify_NAME.log and a line in runs/PAUSED_FOR_4H4.txt. It only orchestrates; it proves nothing
itself. A FORCED claim stays a single-solver claim until far_certify says so.
Usage: python -I tools/forced_watch.py [--until 15:30] [--supervisor-pid 6614]
"""
import argparse, glob, os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import far_ladder as FL

SUPERVISOR_FILES = ("far_ladder_arcs.txt", "far_ladder_windows28.txt", "far_ladder_windows.txt", "far_ladder_windows26.txt")


def note(s):
    line = f"{time.strftime('%H:%M')} {s}"
    print(line, flush=True); open(os.path.join(ROOT, "runs/PAUSED_FOR_4H4.txt"), "a").write(line + "\n")


def alive(pid):
    try:
        os.kill(pid, 0); return True
    except OSError:
        return False


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--until", default="15:30"); ap.add_argument("--supervisor-pid", type=int, default=6614)
    a = ap.parse_args(); done = set()
    sup_names = {l.split()[0] for f in SUPERVISOR_FILES for l in open(os.path.join(ROOT, "runs/mono", f)) if l.strip()}
    print(f"[{time.strftime('%H:%M')}] watching runs/mono/far_ladder_*.log for FORCED claims until {a.until}", flush=True)
    while time.strftime("%H:%M") < a.until:
        for lf in sorted(glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*.log"))):
            tag = os.path.basename(lf)[len("far_ladder_"):-len(".log")]
            for name in re.findall(r"STOP: (\S+) is FORCED", open(lf, errors="replace").read()):
                if name in done:
                    continue
                done.add(name)
                if name in sup_names and alive(a.supervisor_pid):
                    note(f"FORCED claim (CaDiCaL) for {name} by climb {tag}: the supervisor certifies this one"); continue
                spec = FL.KNOWN.get(name)
                d = os.path.join(ROOT, f"runs/mono/far_ladder_{tag}")
                bf = [os.path.join(d, name + x) for x in ("_blocking.cnf", "_preload.cnf") if os.path.exists(os.path.join(d, name + x))]
                if spec is None or not bf:
                    note(f"FORCED claim (CaDiCaL) for {name} by climb {tag}: cannot certify automatically (spec {spec is not None}, files {len(bf)})"); continue
                note(f"FORCED claim (CaDiCaL) for {name} by climb {tag}: running far_certify with Kissat on {len(bf)} clause file(s)")
                r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "far_certify.py"), spec] + bf + ["--jobs", "2"],
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
                open(os.path.join(ROOT, f"runs/mono/far_certify_{name}.log"), "w").write(r)
                note(f"far_certify on {name}: " + ((re.findall(r"RESULT: .*", r) or ["no RESULT line"])[-1])[:200])
        time.sleep(120)
    print(f"[{time.strftime('%H:%M')}] done", flush=True)


if __name__ == "__main__":
    main()
