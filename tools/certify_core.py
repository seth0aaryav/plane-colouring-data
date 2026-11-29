"""
After tools/drat_check.py has verified a proof for a disk graph, prove its core graph separately.

Waits until results/<name>_drat.txt reports "PROOF VERIFIED" and proofs/<name>_core_points.txt exists,
then runs tools/certify.py on the core with CaDiCaL and Kissat in parallel (exact edges, exact disk,
checked 5-colouring), saves everything as results/disk<RR>_<N>_points* and copies it to --copy-to.

Usage: python -I tools/certify_core.py disk110_18901_points --radius 110/100 [--copy-to DIR]
"""
import argparse, os, re, shutil, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); PY = sys.executable
CENTRE = ("4376726/10000000", "-3379010/10000000")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name"); ap.add_argument("--radius", required=True); ap.add_argument("--copy-to", default=None)
    a = ap.parse_args(); os.chdir(ROOT)
    log_path = f"results/{a.name}_drat.txt"; core_path = f"proofs/{a.name}_core_points.txt"
    while True:
        text = open(log_path).read() if os.path.exists(log_path) else ""
        if "PROOF VERIFIED" in text and os.path.exists(core_path):
            break
        if "NOT VERIFIED" in text or "NOT CHECKED" in text:
            print(f"{a.name}: proof not usable, nothing to certify"); return
        time.sleep(60)
    n = sum(1 for line in open(core_path) if line.strip())
    tag = re.sub(r"_\d+_points$", f"_{n}_points", a.name)
    shutil.copyfile(core_path, f"results/{tag}.txt")
    procs = []
    for s in ("cadical195", "kissat404"):
        cmd = [PY, "-I", "tools/certify.py", f"results/{tag}.txt", CENTRE[0], CENTRE[1], a.radius, "--solvers", s]
        if s == "kissat404":
            cmd += ["--cnf", f"results/{tag}.cnf"]
        procs.append(subprocess.Popen(cmd, stdout=open(f"results/{tag}_{s}.txt", "w"), stderr=subprocess.STDOUT))
    for p in procs:
        p.wait()
    ok = all("RESULT: CERTIFIED" in open(f"results/{tag}_{s}.txt").read() for s in ("cadical195", "kissat404"))
    print(f"{tag}: {'CERTIFIED by both solvers' if ok else 'NOT certified'}")
    if a.copy_to:
        for f in os.listdir("results"):
            if f.startswith(tag) or f.startswith(a.name + "_drat"):
                shutil.copy(os.path.join("results", f), os.path.join(a.copy_to, "results"))

if __name__ == "__main__":
    main()
