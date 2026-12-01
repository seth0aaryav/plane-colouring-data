#!/usr/bin/env python3
"""Live progress view of the overnight searches. Refreshes every 2 s; Ctrl-C closes the view, the searches keep running.

It finds the running jobs itself every refresh, so anything started later shows up and paused jobs drop out.
  - far-region core searches: every ruled-out colour pattern of the far points is one line in the search's blocking
    file, so the counter climbs while it works, and each new one is written into the activity feed;
  - SAT solvers (CaDiCaL, Kissat) print nothing until they finish, so their CPU time is shown;
  - activity feed: new ruled-out patterns, verdicts from the climbs and the solvers, and every action taken (action log).
"""
import os, re, subprocess, time
from collections import deque


def sh(cmd):
    return subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout


def cwd_of(pid):
    for l in sh(f"lsof -a -p {pid} -d cwd -Fn").splitlines():
        if l.startswith("n"):
            return l[1:]
    return None


def secs(e):
    d = 0
    if "-" in e:
        d, e = e.split("-"); d = int(d)
    p = list(map(int, e.split(":")))
    while len(p) < 3:
        p.insert(0, 0)
    return ((d * 24 + p[0]) * 60 + p[1]) * 60 + p[2]


def hms(s):
    h, r = divmod(int(s), 3600); m, s = divmod(r, 60)
    return f"{h}:{m:02d}:{s:02d}"


feed, seen, base = deque(maxlen=18), {}, None


def fresh(path, seed=0):
    """Lines added to a file since the last look (on the first look: its last `seed` lines)."""
    try:
        with open(path, errors="replace") as h:
            L = h.readlines()
    except OSError:
        return []
    k = seen.get(path); seen[path] = len(L)
    return L[-seed:] if k is None and seed else ([] if k is None else L[k:])


def now():
    return time.strftime("%H:%M:%S")


while True:
    fc, solvers, others = [], [], []
    for r in sh("ps -Ao pid=,stat=,etime=,time=,args=").splitlines():
        f = r.split(None, 4)
        if len(f) < 5 or "T" in f[1]:
            continue                                   # paused jobs are not shown
        pid, stat, et, cpu, args = f
        a = args.split()
        if any(x.endswith("far_cores.py") for x in a) and "--selftest" not in a:
            i = next(k for k, x in enumerate(a) if x.endswith("far_cores.py"))
            fc.append((pid, et, a[i + 1], a[i + 2]))
        elif "solve_cnf.py" in args or "core_forcing.py" in args:
            m = re.search(r"([^/ ]+)\.cnf (\w+)", args)
            solvers.append((pid, et, cpu, (m.group(1)[:34] + "  " + m.group(2)) if m else "core_forcing (closed 4H4)"))
        elif stat.startswith("R") and re.search(r"tools/\w+\.py", args) and "watch_progress" not in args:
            others.append((et, cpu, re.search(r"tools/(\w+)\.py", args).group(1)))
    if base is None:
        for pid in [x[0] for x in fc] + [x[0] for x in solvers]:
            base = cwd_of(pid)
            if base:
                break
    rows = []
    for pid, et, outdir, name in fc:
        bf = os.path.join(base, outdir, name + "_blocking.cnf") if base else ""
        new = fresh(bf) if bf else []
        n = seen.get(bf, 0)
        for j, l in enumerate(new):
            feed.append(f"{now()}  {name:<9} ruled out far pattern #{n - len(new) + j + 1} (reason uses {len(l.split()) - 1} far points)")
        last = 0
        if bf and os.path.exists(bf) and n:
            with open(bf) as h:
                L = h.readlines()
            last = len(L[-1].split()) - 1
        rows.append(f"  {name:<10} {hms(secs(et)):>9} {n:>11} {n / max(1, secs(et)) * 60:>9.1f} {last:>12}")
    if base:
        mono = os.path.join(base, "runs/mono")
        for lf in sorted(os.listdir(mono)):
            if lf.startswith("far_ladder_") and lf.endswith(".log"):
                fp = os.path.join(mono, lf)
                for l in fresh(fp, seed=1 if time.time() - os.path.getmtime(fp) < 600 else 0):
                    if l.strip():
                        feed.append(f"{now()}  climb {lf[11:-4]:<3} {re.sub(r'^\[[0-9:]+\] ', '', l.strip())[:100]}")
        for d in ("windows_sym", "windows_dense", "arcs_full"):
            dd = os.path.join(mono, d)
            for lf in sorted(os.listdir(dd)) if os.path.isdir(dd) else []:
                if lf.endswith(".log"):
                    for l in fresh(os.path.join(dd, lf)):
                        if "RESULT" in l:
                            feed.append(f"{now()}  solver   {l.strip()[:100]}")
        for l in fresh(os.path.join(base, "runs/PAUSED_FOR_4H4.txt"), seed=2):
            if l.strip():
                feed.append(f"{now()}  action   {l.strip()[:100]}")
    os.system("clear")
    print(now(), "  live view - refreshes every 2 s; new jobs appear by themselves (Ctrl-C closes this view only)\n")
    print("FAR-REGION CORE SEARCHES        running  ruled out  per min  last reason")
    print("\n".join(rows) if rows else "  (none running)")
    if base:
        hd = os.path.join(base, "runs/mono/hitting_all")
        ok = [x for x in os.listdir(hd) if x.startswith("ext_fc") and x.endswith(".ok")] if os.path.isdir(hd) else []
        print(f"  new colourings found tonight and verified on the complete graph: {len(ok)}")
    print("\nSAT SOLVERS (silent until they finish; CPU time is their progress)")
    for pid, et, cpu, label in solvers:
        print(f"  {label:<42} running {hms(secs(et)):>10}   CPU {cpu}")
    for et, cpu, label in others:
        print(f"  {label + ' (other tool)':<42} running {hms(secs(et)):>10}   CPU {cpu}")
    print("\nACTIVITY (newest at the bottom)")
    for l in feed:
        print(" ", l)
    time.sleep(2)
