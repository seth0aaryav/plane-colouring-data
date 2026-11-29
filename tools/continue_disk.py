"""
Continuation: walk the radius down from a proved graph, one small step at a time.

Start from a graph proved 5-chromatic in a disk of radius r0. For r = r0 - step, r0 - 2*step, ...:
keep its points inside radius r (the graph is now usually 4-colourable again), then repair it with the
counterexample-guided duel (tools/cegar_disk.py, seeded with those points) until it is again not
4-colourable, and use the result as the start of the next step. Each step only has to repair a small
break instead of building a structure from nothing.

Logs are runs/densify_cont_r*.log, so tools/auto_disk.py re-proves every step exactly.
Usage: python -I tools/continue_disk.py START_POINTS.txt --start 1.08 [--step 0.01] [--stop 0.87]
                                        [--units runs/units_expanded.txt] [--hours-per-step 4]
"""
import argparse, os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); PY = sys.executable

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("start_points"); ap.add_argument("--start", type=float, required=True)
    ap.add_argument("--step", type=float, default=0.01); ap.add_argument("--stop", type=float, default=0.87)
    ap.add_argument("--units", default=None); ap.add_argument("--hours-per-step", type=float, default=4)
    ap.add_argument("--tag", default="cont")
    a = ap.parse_args(); os.chdir(ROOT)
    say = lambda m: print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)
    seed, r, step = a.start_points, a.start, a.step
    while r - step >= a.stop - 1e-9:
        nr = round(r - step, 4)
        name = f"runs/densify_{a.tag}_r{str(nr).replace('.', '')}"
        cmd = [PY, "-I", "tools/cegar_disk.py", name, "--radius", str(nr), "--seed-graph", "none",
               "--seed-file", seed, "--batch", "200", "--hours", str(a.hours_per_step)]
        if a.units: cmd += ["--units", a.units]
        say(f"radius {nr}: repairing from {seed}")
        with open(name + ".log", "w") as f:
            subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
        text = open(name + ".log").read()
        m = re.search(r"RESULT: radius [\d.]+: (\d+) points -> (.+?) \(", text)
        if m and m.group(2).startswith("NOT"):
            say(f"radius {nr}: NOT 4-colourable with {m.group(1)} points"); seed, r = os.path.join(name, "points.txt"), nr
        elif step > 0.0026:
            step = round(step / 2, 4); say(f"radius {nr}: no success ({m.group(2) if m else 'no result'}); halving the step to {step}")
        else:
            say(f"radius {nr}: no success with a small step; stopping at {r}"); break
    say(f"CONTINUATION_FINISHED: smallest radius reached {r}")

if __name__ == "__main__":
    main()
