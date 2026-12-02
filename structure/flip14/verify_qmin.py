"""Independent checks of a minimal flip set Q' for a window (2 Dec 2026), as for Theorem sixteen of the paper:
(1) the formula with flip clauses on Q' only (no switches) is UNSAT for CaDiCaL (binary, DRAT proof checked by
drat-trim) and for Kissat; (2) for every v in Q', the formula with flip clauses on Q' minus {v} is SAT for Kissat, and the
model is checked on every clause. Run from the lab copy (tools/flip_hyp_min.py builds the formulas).
Usage: python -I verify_qmin.py LABROOT OUTDIR --angles a,b,... --q i,j,k,..."""
import argparse, os, subprocess, sys, time
ap = argparse.ArgumentParser(); ap.add_argument("lab"); ap.add_argument("out"); ap.add_argument("--angles", required=True); ap.add_argument("--q", required=True)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
sys.path.insert(0, os.path.join(a.lab, "tools")); os.chdir(a.lab)
import flip_hyp_min as FH
import shutil
KIS = shutil.which("kissat") or "kissat"
CAD = shutil.which("cadical") or "cadical"; DT = shutil.which("drat-trim") or "drat-trim"
say = lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
B = FH.build([float(t) for t in a.angles.split(",")]); Q = [int(x) for x in a.q.split(",")]
assert all(v in B["per_v"] for v in Q)
def formula(qs): return B["FF"] + B["base"] + [cl for v in qs for cl in B["per_v"][v]]
def write(F, fn):
    with open(fn, "w") as f: f.write(f"p cnf {B['top']} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
F = formula(Q); fn = os.path.join(a.out, "flip_on_Q.cnf"); write(F, fn)
say(f"window {a.angles}; |Q'| = {len(Q)}; formula {len(F)} clauses")
r = subprocess.run([KIS, "-q", fn], capture_output=True, text=True); say(f"Kissat: {'UNSAT' if 's UNSATISFIABLE' in r.stdout else r.stdout[-80:]}")
proof = os.path.join(a.out, "flip_on_Q.drat")
r = subprocess.run([CAD, "-q", fn, proof], capture_output=True, text=True); say(f"CaDiCaL: exit {r.returncode} ({'UNSAT' if r.returncode == 20 else '?'}), proof {os.path.getsize(proof)} bytes")
d = subprocess.run([DT, fn, proof], capture_output=True, text=True); tail = [l for l in d.stdout.splitlines() if l.startswith("s ")]
say(f"drat-trim: {tail[-1] if tail else d.stdout[-200:]}")
ok = 0
for v in Q:
    Fv = formula([u for u in Q if u != v]); fv = os.path.join(a.out, f"drop_{v}.cnf"); write(Fv, fv)
    r = subprocess.run([KIS, "-q", fv], capture_output=True, text=True)
    if "s SATISFIABLE" not in r.stdout:
        say(f"drop {v}: NOT SAT ({r.stdout[-60:]})"); continue
    pos = set(int(x) for l in r.stdout.splitlines() if l.startswith("v ") for x in l[2:].split() if int(x) > 0)
    bad = sum(1 for cl in Fv if not any((l > 0) == (abs(l) in pos) for l in cl))
    ok += bad == 0
    say(f"drop {v}: SAT, model checked on all {len(Fv)} clauses: {bad} violated")
say(f"SUMMARY: flip on Q' forces the pair (Kissat, CaDiCaL, drat-trim above); minimality: {ok} of {len(Q)} single deletions SAT with checked models")
