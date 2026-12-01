"""
W_A autopilot v2 (30 Nov 16:40). A local, rule-based supervisor: plain Python, no network.
EVERY 3 SECONDS it
  - scans every log under runs/ and results/ (about 1,000 files, ~30 ms) and raises a macOS notification (plus a line
    in runs/mono/AUTOPILOT_EVENTS.log) when any job prints a RESULT / CERTIFIED / NOT 4-colourable / FORCED line or a
    Python traceback; decisive lines (FORCED, NOT forced, CERTIFIED, NOT 4-colourable) come with a sound;
  - refreshes the dashboard runs/mono/AUTOPILOT_STATUS.md.
EVERY 30 SECONDS it
  - updates the W_A meter INCREMENTALLY (new clauses and new colourings only: milliseconds instead of 40 s; a full
    recount in a background thread every 2 h checks it) -> runs/mono/autopilot_meter.csv;
  - KEEPS W_A RUNNING: restarts tools/wa_driver2.py if no W_A driver, launcher, worker or certifier has been active for
    3 minutes while W_A is undecided (at most 3 restarts an hour); starts tools/far_certify.py itself if a FORCED claim
    has no certification 3 minutes later; if a worker of the current round dies without a RESULT line while the round
    still has >= 8 minutes to go, starts a replacement worker (same pool shard, next-best seed) for the rest of it;
  - TUNES the search: rewrites runs/mono/wa_drive/next_round.json, which the driver reads at the start of each round
    (worker count from the free cores; two thirds of the workers on the best measured seed colouring + minimisation
    budget, one third exploring by Thompson sampling; reward = core-size-weighted clause rate relative to the median
    worker of the same round);
  - reports round starts (with the plan), round ends, stalled workers (nothing written for 20 min), new colourings, low
    memory, and once an hour a digest.
Hard limits, by construction: it never deletes a file, never kills or pauses a process, never edits a tool and never
sends anything anywhere. It writes only its own files and next_round.json, and starts only the W_A driver, W_A
workers or far_certify. A FORCED answer is reported as a claim until far_certify (Kissat) prints CERTIFIED.
Hand-over: each autopilot writes its pid to runs/mono/autopilot.pid; an older one that sees a newer pid there exits.
Usage: python -I tools/wa_autopilot.py [--once] [--no-notify] [--test-notify] [--selftest-meter]
"""
import glob, json, math, os, random, re, statistics, subprocess, sys, threading, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
PY = sys.executable
D = os.path.join(ROOT, "runs/mono/wa_drive"); NEWCOLS = os.path.join(ROOT, "runs/mono/wa_newcols")
EVENTS = os.path.join(ROOT, "runs/mono/AUTOPILOT_EVENTS.log"); STATUS = os.path.join(ROOT, "runs/mono/AUTOPILOT_STATUS.md")
METER_CSV = os.path.join(ROOT, "runs/mono/autopilot_meter.csv"); STATE = os.path.join(ROOT, "runs/mono/autopilot_state.json")
NEXT = os.path.join(D, "next_round.json"); DRIVER_LOG = os.path.join(ROOT, "runs/mono/wa_drive_driver2.log")
PIDFILE = os.path.join(ROOT, "runs/mono/autopilot.pid")
CUBEDIR_REL = "runs/mono/wa_cubes"; CUBEDIR = os.path.join(ROOT, CUBEDIR_REL)          # cube-and-conquer tree (tools/wa_cubes.py)
SPEC = open(os.path.join(ROOT, "runs/mono/far_ladder_WA_only.txt")).read().split()[1]
SEEDS = [f"ext_{i}" for i in range(40) if os.path.exists(os.path.join(ROOT, "runs/mono/hitting_all", f"ext_{i}_colouring.txt"))]
MINIS = [1000, 3000, 10000]
CORES = os.cpu_count() or 11
FAST, MEDIUM, FULLCHECK, DIGEST = 0.5, 30, 7200, 3600
WALK, PSEVERY, HOT = 15, 3, 7200      # full file walk every 15 s; ps + dashboard every 3 s; "hot" = changed in the last 2 h
DRY = [False]; NOTIFY = [True]
IMPORTANT = re.compile(r"CERTIFIED by|PROOF VERIFIED|NOT 4-colourable|FORCED according|NOT forced|W_A is NOT forced|NOT certified")
INTEREST = re.compile(r"RESULT:|CERTIFIED|NOT 4-colourable|PROOF VERIFIED|FORCED according|NOT forced|Traceback")
WD_RE = re.compile(r"wa_drive/(r\d+/w[^/\s]+)")


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S")


def notify(msg, important=False, banner=True):
    line = f"{now()} {'!!! ' if important else ''}{msg}"
    print(line, flush=True)
    if DRY[0]:
        return
    with open(EVENTS, "a") as f:
        f.write(line + "\n")
    if NOTIFY[0] and banner:
        esc = lambda s: s.replace("\\", "\\\\").replace('"', '\\"')
        scr = f'display notification "{esc(msg[:240])}" with title "{"W_A - IMPORTANT" if important else "W_A autopilot"}"'
        scr += ' sound name "Glass"' if important else ""
        try:
            subprocess.run(["osascript", "-e", scr], timeout=15, capture_output=True)
        except Exception:
            pass


def procs():
    out = subprocess.run(["ps", "-Ao", "pid=,stat=,pcpu=,args="], capture_output=True, text=True).stdout
    L = []
    for line in out.splitlines():
        t = line.split(None, 3)
        if len(t) == 4 and t[0].isdigit():
            L.append(dict(pid=int(t[0]), stat=t[1], cpu=float(t[2]), args=t[3]))
    return L


def active(p):
    return not p["stat"].startswith(("T", "Z"))


def wd_of(p):
    m = WD_RE.search(p["args"])
    return os.path.join(D, m.group(1)) if m else None


def atomic_json(path, obj):
    if DRY[0]:
        return
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, path)


# ------------------------------------------------------------------------------------------------- every 3 s: watch
def watched_files():
    for dp, dn, fn in os.walk(os.path.join(ROOT, "runs")):
        for f in fn:
            if f.endswith(".log") or (f.endswith(".txt") and ("CERTIFY" in f or f.startswith("RESULT"))):
                yield os.path.join(dp, f)
    for dp, dn, fn in os.walk(os.path.join(ROOT, "results")):
        for f in fn:
            if f.endswith((".txt", ".log")):
                yield os.path.join(dp, f)


def scan_logs(st, baseline=False, files=None):
    """new complete lines of interest in the given (default: every watched) file since the last scan"""
    pos = st.setdefault("pos", {}); hits = []
    for f in (watched_files() if files is None else files):
        if f == EVENTS:
            continue
        try:
            sz = os.path.getsize(f)
        except OSError:
            continue
        old = pos.get(f)
        if old is None:
            pos[f] = sz if baseline else 0
            if baseline:
                continue
            old = 0
        if sz < old:
            old = 0
        if sz == old:
            continue
        try:
            with open(f, "rb") as h:
                h.seek(old); data = h.read(min(sz - old, 4_000_000))
        except OSError:
            continue
        k = data.rfind(b"\n")
        if k < 0:
            continue
        pos[f] = old + k + 1
        for line in data[:k + 1].decode("utf-8", "replace").splitlines():
            if INTEREST.search(line):
                hits.append((os.path.relpath(f, ROOT), line.strip()))
    return hits


def report_hits(hits):
    routine = []
    for f, line in hits:
        wa = re.search(r"wa_drive/r\d+/w[^/]+/WA\.log$", f) or f.endswith("wa_drive_driver2.log")
        if wa and not IMPORTANT.search(line) and not any(x in line for x in ("Traceback", "crashed", "FAILED")):
            continue                                   # routine W_A worker results are summarised per round instead
        if "FORCED according" in line and "CERTIFIED" not in line:
            line = "CLAIM (CaDiCaL only, not yet certified): " + line
        if IMPORTANT.search(line):
            notify(f"{f}: {line[:300]}", important=True)
        else:
            routine.append((f, line))
    for f, line in routine:                            # every line goes to the event log; at most 2 banners per cycle
        notify(f"{f}: {line[:300]}", banner=len(routine) <= 2)
    if len(routine) > 2:
        notify(f"{len(routine)} new results in {len({f for f, _ in routine})} logs (see runs/mono/AUTOPILOT_EVENTS.log)", banner=True)


# ----------------------------------------------------------------------------------------------------- W_A state
def last_result(path):
    try:
        txt = open(path, errors="replace").read()
    except OSError:
        return ""
    return (re.findall(r"RESULT: .*", txt) or [""])[-1]


def rounds():
    out = []
    for rd in glob.glob(os.path.join(D, "r*")):
        m = re.search(r"/r(\d+)$", rd)
        if m and os.path.isdir(rd):
            out.append((int(m.group(1)), rd))
    return sorted(out)


def wa_decision():
    forced, notforced, cert = [], [], None
    for r, rd in rounds():
        for wd in sorted(glob.glob(os.path.join(rd, "w*"))):
            res = last_result(os.path.join(wd, "WA.log"))
            if "FORCED according" in res:
                forced.append((r, rd, wd))
            elif "NOT forced" in res:
                notforced.append((r, rd, wd))
        for cf in glob.glob(os.path.join(rd, "far_certify*.log")):
            res = last_result(cf)
            if res:
                cert = (r, cf, res)
    return forced, notforced, cert


def snapshot_blocks(rd, out):
    seen = set()
    with open(out, "w") as g:
        for f in sorted(glob.glob(os.path.join(rd, "w*", "WA_blocking.cnf"))):
            data = open(f, errors="replace").read()
            for l in data[:data.rfind("\n") + 1].split("\n"):
                t = l.split()
                if t and t[-1] == "0":
                    key = tuple(sorted(int(x) for x in t[:-1]))
                    if key not in seen:
                        seen.add(key); g.write(" ".join(map(str, key + (0,))) + "\n")
    return len(seen)


def keep_running(st, ps, plan_workers):
    drivers = [p for p in ps if "wa_driver2.py" in p["args"] and active(p)]
    launchers = [p for p in ps if "wa_round4_launcher.sh" in p["args"] and active(p)]
    workers = [p for p in ps if "far_cores_fed3.py" in p["args"] and "wa_drive/r" in p["args"] and active(p)]
    certs = [p for p in ps if "far_certify.py" in p["args"] and active(p)]
    forced, notforced, cert = wa_decision()
    decided = bool(forced or notforced)
    if forced and not certs and not cert:                 # safety net: a FORCED claim must get its second-solver check
        r, rd, wd = forced[0]; key = f"forced:{wd}"
        first = st.setdefault("first_seen", {}).setdefault(key, time.time())
        if time.time() - first > 180 and not st.setdefault("autocert_started", {}).get(rd):
            if DRY[0]:
                print(f"[dry] would start far_certify for {wd}")
            else:
                snap = os.path.join(rd, "WA_round_blocking_snapshot_autopilot.cnf"); n = snapshot_blocks(rd, snap)
                subprocess.Popen([PY, "-I", os.path.join(HERE, "far_certify.py"), SPEC, os.path.join(rd, "WA_preload.cnf"), snap, "--jobs", "4"],
                                 stdout=open(os.path.join(rd, "far_certify_autopilot.log"), "w"), stderr=subprocess.STDOUT,
                                 stdin=subprocess.DEVNULL, start_new_session=True, cwd=ROOT)
                st["autocert_started"][rd] = now()
                notify(f"W_A FORCED claim in {os.path.relpath(wd, ROOT)} had no certification after 3 min - started far_certify "
                       f"(Kissat) on the round preload + {n} clauses of all round-{r} workers", important=True)
    idle = not (drivers or launchers or workers or certs) and not decided
    if not idle:
        st.pop("idle_since", None)
    else:
        since = st.setdefault("idle_since", time.time())
        recent = [t for t in st.setdefault("restarts", []) if time.time() - t < 3600]
        if time.time() - since >= 180:
            if len(recent) >= 3:
                key = f"driver_dies:{int(time.time() // 3600)}"
                if key not in st.setdefault("told", []):
                    st["told"].append(key)
                    notify("the W_A driver stopped 3 times within an hour - not restarting again this hour; needs attention", important=True)
            elif DRY[0]:
                print("[dry] would restart tools/wa_driver2.py")
            else:
                subprocess.Popen([PY, "-I", os.path.join(HERE, "wa_driver2.py"), "--workers", str(plan_workers), "--round-minutes", "45"],
                                 stdout=open(DRIVER_LOG, "a"), stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                 start_new_session=True, cwd=ROOT)
                st["restarts"] = recent + [time.time()]; st.pop("idle_since", None)
                notify(f"no W_A driver, launcher or worker was active for 3 minutes and W_A is undecided - restarted "
                       f"tools/wa_driver2.py with {plan_workers} workers")
    return dict(drivers=drivers, launchers=launchers, workers=workers, certs=certs, forced=forced, notforced=notforced, cert=cert)


def watch_workers(st, w, ps, ps_seed, first=False):
    told = st.setdefault("told", [])
    for p in w["workers"]:                                # stalls: nothing written for 20 min
        wd = wd_of(p)
        if not wd:
            continue
        ts = [os.path.getmtime(f) for f in (os.path.join(wd, "WA.log"), os.path.join(wd, "WA_blocking.cnf")) if os.path.exists(f)]
        if ts and time.time() - max(ts) > 1200:
            key = f"stall:{wd}:{int(max(ts))}"
            if key not in told:
                told.append(key)
                notify(f"W_A worker {os.path.relpath(wd, ROOT)} (pid {p['pid']}) has written nothing for {int((time.time() - max(ts)) / 60)} min")
    for r, rd in rounds():
        if os.path.exists(os.path.join(rd, "plan.json")) and f"round_start:{r}" not in told:
            told.append(f"round_start:{r}")
            if not first:
                try:
                    pj = json.load(open(os.path.join(rd, "plan.json")))
                    notify(f"W_A round {r} started: {len(pj['workers'])} workers, {pj['minutes']} min - " +
                           ", ".join(f"{q['seed']}/m{q['minimize']}" for q in pj["workers"]))
                except Exception:
                    pass
        wds = sorted(glob.glob(os.path.join(rd, "w*")))
        if not wds:
            continue
        res = [last_result(os.path.join(wd, "WA.log")) for wd in wds]
        key = f"round_done:{r}"
        if all(res) and key not in told:
            told.append(key)
            if first:
                continue
            nc = sum(sum(1 for _ in open(os.path.join(wd, "WA_blocking.cnf"))) for wd in wds if os.path.exists(os.path.join(wd, "WA_blocking.cnf")))
            kinds = {}
            for x in res:
                m = re.search(r"RESULT: \S+: (\S+)", x); k = m.group(1) if m else "?"
                kinds[k] = kinds.get(k, 0) + 1
            notify(f"W_A round {r} finished: {len(wds)} workers ({', '.join(f'{v} {k}' for k, v in kinds.items())}), {nc} new clauses")
    replace_crashed(st, w, ps, ps_seed)


def top_up(st, w, ps, ps_seed, target):
    """keep the cores busy INSIDE a running round: when fewer W_A workers of the newest round run than the free cores
    allow (target) on two checks in a row and >= 10 min are left, start extra workers for the rest of the round
    (same command as the driver's, next unused seed; at most 2 per check, at most 10 W_A workers in all)"""
    R = rounds()
    if not R or not w["drivers"]:
        return
    r, rd = R[-1]
    try:
        pj = json.load(open(os.path.join(rd, "plan.json")))
        end = time.mktime(time.strptime(pj["started"], "%Y-%m-%d %H:%M:%S")) + 60 * float(pj["minutes"])
    except Exception:
        return
    left = (end - time.time()) / 60
    running = [p for p in w["workers"] if (wd_of(p) or "").startswith(rd + os.sep)]
    need = min(target, 10) - len(running); key = f"deficit:{r}"
    if left < 10 or need <= 0:
        st.pop(key, None); return
    st[key] = st.get(key, 0) + 1
    if st[key] < 2:
        return                                         # the deficit must persist for two checks (30-60 s)
    st[key] = 0
    used = {q["seed"] for q in pj["workers"]}
    for lf in glob.glob(os.path.join(rd, "w*", "WA.log")):
        m = re.search(r"seed colouring (\S+) misses", open(lf, errors="replace").read(20000))
        if m:
            used.add(m.group(1))
    import wa_driver2 as DRV
    for _ in range(min(need, 2)):
        seed = next((x for x in sorted(ps_seed, key=lambda x: -ps_seed[x][0]) if x not in used), None)
        if not seed:
            return
        used.add(seed); K = len(pj["workers"])
        while os.path.exists(os.path.join(rd, f"w{K}")):
            K += 1
        wd2 = os.path.join(rd, f"w{K}"); p2 = dict(seed=seed, minimize=pj["workers"][0]["minimize"], reverse=False)
        if DRY[0]:
            print(f"[dry] would top up round {r}: {wd2} ({seed}, {left:.0f} min; {len(running)} running, target {target})"); continue
        os.makedirs(wd2, exist_ok=True)
        cmd = DRV.worker_cmd(wd2, rd, os.path.join(rd, "WA_preload.cnf"), K, K + 1, p2, round(left, 1))
        subprocess.Popen(cmd, stdout=open(os.path.join(wd2, "WA.log"), "w"), stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                         start_new_session=True, cwd=ROOT)
        notify(f"round {r} had {len(running)} W_A workers for {target} free cores - started {os.path.relpath(wd2, ROOT)} ({seed}) "
               f"for the remaining {left:.0f} min")


def replace_crashed(st, w, ps, ps_seed):
    """a worker of the newest round died without a RESULT line (process gone) while the round has >= 8 min left:
    start a replacement with the same pool shard and the best seed not yet used in the round (<= 2 per round)"""
    R = rounds()
    if not R:
        return
    r, rd = R[-1]
    try:
        pj = json.load(open(os.path.join(rd, "plan.json")))
        end = time.mktime(time.strptime(pj["started"], "%Y-%m-%d %H:%M:%S")) + 60 * float(pj["minutes"])
    except Exception:
        return
    left = (end - time.time()) / 60
    if left < 8 or not (w["drivers"] or w["workers"]):
        return
    alive_wds = {wd_of(p) for p in ps if wd_of(p)}       # every W_A worker process, also stopped ones
    used = {q["seed"] for q in pj["workers"]}
    for i, q in enumerate(pj["workers"]):
        wd = os.path.join(rd, f"w{i}"); lf = os.path.join(wd, "WA.log")
        if wd in alive_wds or not os.path.exists(lf) or last_result(lf) or time.time() - os.path.getmtime(lf) < 60:
            continue
        if any(os.path.join(rd, f"w{i}x{j}") in alive_wds for j in range(1, 4)):
            continue
        key = f"replaced:{wd}"; n = st.setdefault("repl_count", {}).get(str(r), 0)
        if key in st.setdefault("told", []) or n >= 2:
            continue
        st["told"].append(key); st["repl_count"][str(r)] = n + 1
        seed = next((s for s in sorted(ps_seed, key=lambda s: -ps_seed[s][0]) if s not in used), q["seed"])
        j = 1
        while os.path.exists(os.path.join(rd, f"w{i}x{j}")):
            j += 1
        wd2 = os.path.join(rd, f"w{i}x{j}"); p2 = dict(seed=seed, minimize=q["minimize"], reverse=q.get("reverse", False))
        if DRY[0]:
            print(f"[dry] would replace {wd} by {wd2} ({seed}, {left:.0f} min)"); continue
        import wa_driver2 as DRV
        os.makedirs(wd2, exist_ok=True)
        cmd = DRV.worker_cmd(wd2, rd, os.path.join(rd, "WA_preload.cnf"), i, len(pj["workers"]), p2, round(left, 1))
        subprocess.Popen(cmd, stdout=open(os.path.join(wd2, "WA.log"), "w"), stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                         start_new_session=True, cwd=ROOT)
        notify(f"W_A worker {os.path.relpath(wd, ROOT)} died without a result - started {os.path.relpath(wd2, ROOT)} "
               f"({seed}, shard {i}/{len(pj['workers'])}) for the remaining {left:.0f} min")


# ------------------------------------------------------------------------------------------------------ the tuner
def worker_yields():
    """(round, seed, minimize, minutes, value) per W_A worker with >= 5 min of work; value = sum over its blocking
    clauses of 2^-(len-20)/4 per minute (a size-16 core counts 2x a size-20 one, a size-28 one 1/4)"""
    out = []
    for r, rd in rounds():
        try:
            plan = json.load(open(os.path.join(rd, "plan.json")))["workers"]
        except Exception:
            plan = None
        for wd in sorted(glob.glob(os.path.join(rd, "w*"))):
            lf, bf = os.path.join(wd, "WA.log"), os.path.join(wd, "WA_blocking.cnf")
            if not os.path.exists(lf):
                continue
            head = open(lf, errors="replace").read(20000)
            ms = re.search(r"seed colouring (\S+) misses", head)
            if not ms:
                continue
            seed, mini = ms.group(1), 3000
            mk = re.search(r"pool skip mode: full-colouring check (ON|OFF)", head); skip = bool(mk and mk.group(1) == "ON")
            wi = re.search(r"/w(\d+)$", wd)
            if plan and wi and int(wi.group(1)) < len(plan) and plan[int(wi.group(1))].get("seed") == seed:
                mini = plan[int(wi.group(1))].get("minimize", 3000)
            s0 = os.stat(lf); t0 = getattr(s0, "st_birthtime", s0.st_ctime)
            done = bool(last_result(lf))
            t1 = max(os.path.getmtime(f) for f in (lf, bf) if os.path.exists(f)) if done else time.time()
            minutes = (t1 - t0) / 60
            if minutes < 5:
                continue
            val = 0.0
            if os.path.exists(bf):
                data = open(bf, errors="replace").read()
                for l in data[:data.rfind("\n") + 1].split("\n"):
                    t = l.split()
                    if t and t[-1] == "0":
                        val += 2.0 ** (-(len(t) - 1 - 20) / 4)
            tags = open(os.path.join(wd, "WA_blocking_phase.txt")).read().split() if os.path.exists(os.path.join(wd, "WA_blocking_phase.txt")) else None
            body = open(lf, errors="replace").read()
            out.append(dict(round=r, seed=seed, minimize=mini, skip=skip, minutes=minutes, value=val / minutes, done=done,
                            clauses=sum(1 for _ in open(bf)) if os.path.exists(bf) else 0,
                            nonpool=None if tags is None else sum(1 for t in tags if t != "pool"),
                            newcols=body.count("refill from a new colouring"), pooldone="pool phase done" in body))
    return out


def posterior(ys, key, arms, cur_round):
    """discounted mean of the relative reward per arm, shrunk to 1.0; returns {arm: (mean, std, weight)}"""
    by_round = {}
    for y in ys:
        by_round.setdefault(y["round"], []).append(y)
    stats = {a: [0.0, 0.0] for a in arms}
    for r, L in by_round.items():
        med = statistics.median(y["value"] for y in L) if L else 0
        if med <= 0:
            continue
        wgt = 0.85 ** max(0, cur_round - r)
        for y in L:
            if y[key] in stats:
                stats[y[key]][0] += wgt * min(y["value"] / med, 4.0); stats[y[key]][1] += wgt
    k0, s0 = 1.0, 0.5
    return {a: ((sw + k0 * 1.0) / (n + k0), s0 / math.sqrt(n + k0), n) for a, (sw, n) in stats.items()}


def make_plan(st, ps):
    ys = worker_yields(); cur = max([r for r, _ in rounds()] + [0])
    research = ("python", "kissat", "cadical", "drat-trim")              # macOS background daemons do not count
    other = sum(1 for p in ps if p["cpu"] > 50 and active(p) and any(x in p["args"] for x in research) and "far_cores_fed3.py" not in p["args"]
                and "wa_driver2.py" not in p["args"] and "wa_autopilot.py" not in p["args"])
    hist = st.setdefault("free_hist", []); hist.append(max(0, CORES - 1 - other)); del hist[:-10]
    # 17:55: workers of a round whose planned end has passed (stragglers inside a long solve) keep their cores
    strag = 0
    for p in ps:
        if "far_cores_fed3.py" in p["args"] and active(p) and wd_of(p):
            try:
                pj = json.load(open(os.path.join(os.path.dirname(wd_of(p)), "plan.json")))
                if time.time() > time.mktime(time.strptime(pj["started"], "%Y-%m-%d %H:%M:%S")) + 60 * float(pj["minutes"]):
                    strag += 1
            except Exception:
                pass
    st["stragglers"] = strag
    nw = max(3, min(10, int(statistics.median(hist)) - strag))
    fin = [y for y in ys if y["done"]]                 # learn from FINISHED workers only (partial rounds are noisy)
    ps_seed, ps_min = posterior(fin, "seed", SEEDS, cur), posterior(fin, "minimize", MINIS, cur)
    ps_skip = posterior(fin, "skip", [False, True], cur)
    # A/B test of the full-colouring skip (16:50). No automatic adoption: the clause-rate reward is biased against
    # skipping (skipping workers spend their time on slower global solves), so the result is reviewed by hand using the
    # per-phase clause tags (rN/wK/WA_blocking_phase.txt) - set ab_done by hand after that review.
    ab_done = False
    best_skip = max(ps_skip, key=lambda k: ps_skip[k][0])
    rng = random.Random()
    # two thirds EXPLOIT (best measured seeds, best measured budget); one third EXPLORE (Thompson draws, untried allowed)
    measured = sorted([s for s, (m, sd, n) in ps_seed.items() if n >= 0.5], key=lambda s: -ps_seed[s][0])
    mmeas = [k for k, (m, sd, n) in ps_min.items() if n >= 2 or k == 3000]
    best_m = max(mmeas, key=lambda k: ps_min[k][0])    # a budget replaces the default 3000 only with >= 2 finished workers
    exploit = measured[:nw - max(2, nw // 3)]
    draw = {s: rng.gauss(m, sd) for s, (m, sd, n) in ps_seed.items() if s not in exploit}
    explore = sorted(draw, key=draw.get, reverse=True)[:nw - len(exploit)]
    per = [dict(seed=s, minimize=best_m, reverse=bool((i // 2) % 2), why="exploit") for i, s in enumerate(exploit)]
    for s in explore:
        dm = {mv: rng.gauss(m, sd) for mv, (m, sd, n) in ps_min.items()}
        per.append(dict(seed=s, minimize=max(dm, key=dm.get), reverse=bool((len(per) // 2) % 2), why="explore"))
    for i, q in enumerate(per):
        # 17:35: skip A/B ended - skip ON for everyone (skip-OFF workers spent ~20 min per round refuting colourings that
        # were already excluded, which cannot bring the open-gadget UNSAT any closer). New A/B: cube mode for odd
        # workers, the whole space for even ones (cube-restricted generation was much slower in round 5).
        q["skip_full"] = True
        # 17:55: round workers search the whole space; cube work is left to long-lived workers (stragglers / grinders),
        # because a cube solve can outlast any round
        q["cube"] = False
    plan = dict(workers=nw, per_worker=per, written=now(), by="tools/wa_autopilot.py",
                note="read by tools/wa_driver2.py at the start of each round; invalid fields fall back to the defaults")
    plan["skip_ab"] = {str(k): [round(m, 2), round(n, 1)] for k, (m, sd, n) in ps_skip.items()}
    plan["defaults"] = dict(skip_full=True, cube=False)   # for workers beyond per_worker (top-ups, replacements)
    if os.path.isfile(os.path.join(CUBEDIR, "manifest.json")):
        plan["cubes"] = CUBEDIR_REL                   # read by every far_cores_fed3 worker at its start
    # 60-min rounds (17:30): a restart costs every worker its warm solver, its cube progress and a 765k-clause rebuild;
    # live sharing already spreads clauses inside a round, so fewer restarts lose little (driver accepts 10-180)
    plan["minutes"] = 60
    return plan, ps_seed, ps_min, ys


# ------------------------------------------------------------------------------------------------------ the meter
class Meter:
    """incremental W_A meter: the pool of known colourings only grows by new refill colourings and the clause set only
    by new complete lines, so an update costs milliseconds; full() recounts from scratch (used as a check)"""

    def __init__(self, F2=None):
        self.F2 = F2; self.P = None; self.rows = set(); self.refills = set(); self.cl = set(); self.CL = []
        self.alive = None; self.fpos = {}

    def _clause_files(self):
        return sorted(glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*/WA_blocking.cnf")) +
                      glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*/WA_preload.cnf")) +
                      glob.glob(os.path.join(D, "r*/w*/WA_blocking.cnf")))

    def _new_clauses(self):
        new = []
        for f in self._clause_files():
            try:
                sz = os.path.getsize(f)
            except OSError:
                continue
            old = self.fpos.get(f, 0)
            if sz < old:
                old = 0
            if sz == old:
                continue
            with open(f, "rb") as h:
                h.seek(old); data = h.read(sz - old)
            k = data.rfind(b"\n")
            if k < 0:
                continue
            self.fpos[f] = old + k + 1
            for l in data[:k + 1].decode("ascii", "replace").split("\n"):
                t = l.split()
                if t and t[-1] == "0":
                    key = tuple(sorted(int(x) for x in t[:-1]))
                    if key not in self.cl:
                        self.cl.add(key); new.append(key)
        return new

    def run(self):
        import numpy as np
        if self.F2 is None:
            import far_cores_fed2 as F2
            self.F2 = F2
        F2 = self.F2; files = sorted(glob.glob(os.path.join(NEWCOLS, "*.txt")))
        if self.P is None:
            self.P = np.array(F2.pool(NEWCOLS), dtype=np.int8); self.rows = {row.tobytes() for row in self.P}
            self.refills = {f for f in files}; self.alive = np.ones(len(self.P), bool)
        else:
            add = []
            for f in files:
                if f in self.refills:
                    continue
                self.refills.add(f)
                try:
                    c = [int(x) for x in open(f).read().split()]
                except Exception:
                    continue
                if len(c) != F2.N:
                    continue
                for v in F2.variants(c):
                    if F2.proper(v):
                        a = np.array(v, dtype=np.int8); b = a.tobytes()
                        if b not in self.rows:
                            self.rows.add(b); add.append(a)
            if add:
                Q = np.vstack(add); qa = np.ones(len(Q), bool)
                for v, k in self.CL:
                    qa &= ~np.all(Q[:, v] == k, axis=1)
                self.P = np.vstack([self.P, Q]); self.alive = np.concatenate([self.alive, qa])
        for c in self._new_clauses():
            v = np.array([(-x - 1) // 4 for x in c], dtype=np.int64); k = np.array([(-x - 1) % 4 for x in c], dtype=np.int8)
            self.CL.append((v, k)); self.alive &= ~np.all(self.P[:, v] == k, axis=1)
        return int(self.alive.sum()), len(self.P), len(self.cl), len(self.refills)


def full_check(st, meter):
    """background thread: a from-scratch recount; if it disagrees with the incremental meter, adopt it"""
    def job():
        try:
            m2 = Meter(meter.F2); m2.run(); st["_fullcheck"] = m2
        except Exception as e:
            st["_fullcheck_err"] = f"{type(e).__name__}: {e}"
    threading.Thread(target=job, daemon=True).start()


# ------------------------------------------------------------------------------------------------------ dashboard
def cube_counts():
    if not os.path.isdir(CUBEDIR):
        return {}
    return {sub: len(glob.glob(os.path.join(CUBEDIR, sub, "*.cube" + (".*" if sub == "claimed" else ""))))
            for sub in ("open", "claimed", "closed", "split")}


SPLIT_AFTER = 40 * 60        # a leaf cube worked on for 40 min in total without closing is split on one more vertex


def _cube_events(cid):
    """(seconds worked so far, last event) from the cube's log: claim -> release / closed intervals"""
    f = os.path.join(CUBEDIR, "log", cid + ".txt")
    if not os.path.exists(f):
        return 0.0, None
    total, start, last = 0.0, None, None
    for line in open(f):
        t = line.split()
        if len(t) < 3:
            continue
        try:
            ts = time.mktime(time.strptime(t[0] + " " + t[1], "%Y-%m-%d %H:%M:%S"))
        except ValueError:
            continue
        last = t[2]
        if t[2] == "claim":
            start = ts
        elif start is not None:
            total += ts - start; start = None
    if start is not None:
        total += time.time() - start
    return total, last


def _descendant_leaves(nodes, cid):
    out, stack = [], [cid]
    while stack:
        x = stack.pop(); ch = nodes.get(x, {}).get("children") or []
        if ch:
            stack += ch
        elif x != cid:
            out.append(x)
    return out


def cube_manager(st, ps, first):
    """the autopilot's active part in cube-and-conquer (see tools/wa_cubes.py): release claims of dead workers, close
    the subtree of a cube closed after it was split, split cubes that stay hard, report progress, and start the
    cube-partitioned Kissat certification when every leaf is closed. Only renames files and writes new ones."""
    man_path = os.path.join(CUBEDIR, "manifest.json")
    if not os.path.isfile(man_path):
        return
    import wa_cubes as WC
    nodes = json.load(open(man_path))["nodes"]
    alive = {p["pid"] for p in ps if not p["stat"].startswith("Z")}
    for f in glob.glob(os.path.join(CUBEDIR, "claimed", "*.cube.*")):             # 1. dead workers' claims
        cid, pid = os.path.basename(f).rsplit(".cube.", 1); dst = os.path.join(CUBEDIR, "open", cid + ".cube")
        if pid.isdigit() and int(pid) not in alive and not os.path.exists(dst) and not DRY[0]:
            os.rename(f, dst)
            with open(os.path.join(CUBEDIR, "log", cid + ".txt"), "a") as g:
                g.write(f"{now()} release pid {pid} (worker gone; released by the autopilot)\n")
            notify(f"cube {cid}: claim of the vanished worker {pid} released", banner=False)
    for rec in glob.glob(os.path.join(CUBEDIR, "closed", "*.txt")):               # 2. closed after a split
        cid = os.path.basename(rec)[:-4]
        if cid in nodes and nodes[cid].get("children") and not DRY[0]:
            for leaf in _descendant_leaves(nodes, cid):
                s = WC.status_of(CUBEDIR, leaf)
                src = os.path.join(CUBEDIR, "open", leaf + ".cube") if s == "open" else \
                    (glob.glob(os.path.join(CUBEDIR, "claimed", leaf + ".cube.*")) or [None])[0] if s == "claimed" else None
                if src:
                    with open(os.path.join(CUBEDIR, "closed", leaf + ".txt"), "w") as g:
                        g.write(f"closed {now()} by the autopilot: its ancestor {cid} was closed ({os.path.basename(rec)})\n")
                    os.rename(src, os.path.join(CUBEDIR, "closed", leaf + ".cube"))
    leaves = [cid for cid, nd in nodes.items() if not nd.get("children")]
    splits = 0
    for cid in leaves:                                                            # 3. split the hard ones
        if splits >= 2 or DRY[0]:
            break
        if WC.status_of(CUBEDIR, cid) in ("open", "claimed"):
            holders = [int(f.rsplit(".", 1)[1]) for f in glob.glob(os.path.join(CUBEDIR, "claimed", cid + ".cube.*")) if f.rsplit(".", 1)[1].isdigit()]
            if any(p["pid"] in holders and p["stat"].startswith("T") for p in ps):
                continue                               # 18:03: a paused holder is not working on it - do not split
            worked, _ = _cube_events(cid)
            if worked > SPLIT_AFTER:
                kids = WC.split(CUBEDIR, cid)
                if kids:
                    splits += 1
                    notify(f"cube {cid} was worked on for {worked / 60:.0f} min without closing - split into {len(kids)} smaller cubes")
    if splits:
        nodes = json.load(open(man_path))["nodes"]; leaves = [cid for cid, nd in nodes.items() if not nd.get("children")]
    closed = sum(1 for cid in leaves if WC.status_of(CUBEDIR, cid) == "closed")   # 4. progress
    prev = st.get("cubes_closed")
    st["cubes_closed"] = closed; st["cube_leaves"] = len(leaves)
    hist = st.setdefault("cube_hist", []); hist.append([time.time(), closed, len(leaves)]); del hist[:-500]
    if prev is not None and closed > prev and not first:
        notify(f"{closed - prev} cube(s) closed - now {closed} of {len(leaves)} leaf cubes closed (no counterexample left inside them)")
    if leaves and closed == len(leaves) and not st.get("cube_cert") and not DRY[0]:  # 5. everything closed
        st["cube_cert"] = now()
        snap = os.path.join(CUBEDIR, "all_clauses_snapshot.cnf"); seen = set()
        with open(snap, "w") as g:
            for f in Meter()._clause_files():
                data = open(f, errors="replace").read()
                for l in data[:data.rfind("\n") + 1].split("\n"):
                    t = l.split()
                    if t and t[-1] == "0":
                        key = tuple(sorted(int(x) for x in t[:-1]))
                        if key not in seen:
                            seen.add(key); g.write(" ".join(map(str, key + (0,))) + "\n")
        subprocess.Popen([PY, "-I", os.path.join(HERE, "far_certify.py"), SPEC, snap, "--cubes", CUBEDIR, "--jobs", "4"],
                         stdout=open(os.path.join(CUBEDIR, "far_certify_cubes.log"), "w"), stderr=subprocess.STDOUT,
                         stdin=subprocess.DEVNULL, start_new_session=True, cwd=ROOT)
        notify(f"ALL {len(leaves)} CUBES CLOSED - CaDiCaL claims W_A FORCED (cube-partitioned). This is NOT certified yet: "
               f"started Kissat (far_certify --cubes) on {len(seen)} clauses; log runs/mono/wa_cubes/far_certify_cubes.log", important=True)


def mem_free_pct():
    try:
        out = subprocess.run(["memory_pressure"], capture_output=True, text=True, timeout=20).stdout
        m = re.search(r"free percentage: (\d+)%", out)
        return int(m.group(1)) if m else None
    except Exception:
        return None


def write_status(st, cache, ps):
    if not cache:
        return
    w, plan, ps_seed, ps_min, ys = cache["w"], cache["plan"], cache["ps_seed"], cache["ps_min"], cache["ys"]
    nwork = sum(1 for p in ps if "far_cores_fed3.py" in p["args"] and "wa_drive/r" in p["args"] and active(p))
    f, nf, c = w["forced"], w["notforced"], w["cert"]
    state = ("certification: " + c[2]) if c else ("FORCED claim (CaDiCaL) - awaiting Kissat" if f else
                                                 "NOT forced (separating colouring found)" if nf else "undecided")
    L = [f"# W_A autopilot - {now()} (checks every {FAST} s)", "", f"**W_A: {state}**", "",
         f"- driver {len(w['drivers'])}, launcher {len(w['launchers'])}, W_A workers running {nwork}, certifiers {len(w['certs'])}; "
         f"load {os.getloadavg()[0]:.1f} on {CORES} cores; memory free {st.get('memfree')}%", ""]
    mh = st.get("meter", [])[-10:]
    if mh:
        L += ["## Meter (known colourings still unrefuted)", "", "| time | unrefuted | pool | clauses | refill colourings |", "|---|---|---|---|---|"]
        L += [f"| {m['t'][11:16]} | {m['alive']} | {m['pool']} | {m['clauses']} | {m['refills']} |" for m in mh] + [""]
    cc = cube_counts()
    if cc:
        L += [f"## Cubes: {cc.get('closed', 0)} closed of {sum(cc.values()) - cc.get('split', 0)} leaves "
              f"({cc.get('claimed', 0)} being worked on, {cc.get('open', 0)} open, {cc.get('split', 0)} split)", ""]
    L += [f"## Plan for the next round ({plan['workers']} workers)", ""]
    L += [f"- w{i}: {p['seed']}, minimize {p['minimize']}{', pool reversed' if p['reverse'] else ''}{', skip-full ON' if p.get('skip_full') else ''} ({p['why']})" for i, p in enumerate(plan["per_worker"])]
    top = sorted(ps_seed.items(), key=lambda kv: -kv[1][0])[:8]
    L += ["", "## What the tuner has learned (relative yield, 1.0 = median worker of a round)", "",
          "seeds (best first): " + ", ".join(f"{s} {m:.2f} (n={n:.1f})" for s, (m, sd, n) in top),
          "minimize budgets: " + ", ".join(f"{k}: {m:.2f} (n={n:.1f})" for k, (m, sd, n) in ps_min.items()),
          "full-colouring skip (A/B): " + ", ".join(f"{'ON' if k == 'True' else 'OFF'}: {v[0]:.2f} (n={v[1]})" for k, v in plan.get("skip_ab", {}).items()),
          f"workers measured: {len(ys)}", ""]
    R = max([y["round"] for y in ys if y["nonpool"] is not None] or [0])
    if R:                                   # A/B review table for the full-colouring skip (per-phase clause tags)
        L += [f"## Skip A/B, round {R} (per worker: clauses/min, non-pool clauses/min, new colourings, pool phase done)", ""]
        for arm in (True, False):
            g = [y for y in ys if y["round"] == R and y["skip"] == arm and y["nonpool"] is not None]
            if g:
                L.append(f"- skip {'ON ' if arm else 'OFF'}: {len(g)} workers; " +
                         "; ".join(f"{y['seed']} {y['clauses'] / y['minutes']:.2f}/{y['nonpool'] / y['minutes']:.2f}/{y['newcols']}/{'y' if y['pooldone'] else 'n'}" for y in g))
        L.append("")
    L += ["## Last events", ""]
    try:
        L += ["    " + l.rstrip() for l in open(EVENTS).readlines()[-12:]]
    except OSError:
        L += ["    (none yet)"]
    if DRY[0]:
        print("\n".join(L)); return
    tmp = STATUS + ".tmp"
    open(tmp, "w").write("\n".join(L) + "\n"); os.replace(tmp, STATUS)


# ------------------------------------------------------------------------------------------------ every 30 s
def medium(st, meter, ps, cache, first):
    plan, ps_seed, ps_min, ys = make_plan(st, ps)
    w = keep_running(st, ps, plan["workers"])
    watch_workers(st, w, ps, ps_seed, first)
    cube_manager(st, ps, first)
    top_up(st, w, ps, ps_seed, plan["workers"])
    if not (w["forced"] or w["notforced"]):
        atomic_json(NEXT, plan)
    # meter (incremental) and its periodic from-scratch check
    if "_fullcheck" in st:
        m2 = st.pop("_fullcheck"); a2 = m2.run(); a1 = meter.run()
        if a2[:2] != a1[:2]:
            notify(f"meter self-check: incremental {a1[0]} of {a1[1]} vs full recount {a2[0]} of {a2[1]} - switched to the full count", banner=False)
            meter.__dict__.update(m2.__dict__)
    if "_fullcheck_err" in st:
        notify(f"meter self-check failed: {st.pop('_fullcheck_err')}", banner=False)
    alive, pool, ncl, ncols = meter.run()
    if not DRY[0] and time.time() - st.get("last_fullcheck", time.time()) > FULLCHECK:
        st["last_fullcheck"] = time.time(); full_check(st, meter)
    st.setdefault("last_fullcheck", time.time())
    mh = st.setdefault("meter", []); prev = mh[-1] if mh else None
    changed = not prev or (prev["alive"], prev["pool"]) != (alive, pool)
    if changed or time.time() - st.get("last_meter_row", 0) > 300:
        st["last_meter_row"] = time.time()
        mh.append(dict(t=now(), alive=alive, pool=pool, clauses=ncl, refills=ncols)); del mh[:-500]
        if not DRY[0]:
            new = not os.path.exists(METER_CSV)
            with open(METER_CSV, "a") as g:
                if new:
                    g.write("time,unrefuted,pool,clauses,refill_colourings\n")
                g.write(f"{now()},{alive},{pool},{ncl},{ncols}\n")
    if prev and ncols > prev["refills"] and not first:
        notify(f"{ncols - prev['refills']} new separating colouring(s) found by the W_A search (now {ncols}); meter {alive} of {pool} unrefuted")
    if prev and alive == 0 and prev["alive"] > 0:
        notify(f"every known colouring ({pool}) is now refuted by the {ncl} W_A clauses - not a decision: W_A is decided only "
               f"by a certified FORCED or a new separating colouring")
    if time.time() - st.get("last_mem", 0) > 300:
        st["last_mem"] = time.time(); st["memfree"] = mem_free_pct()
        if st["memfree"] is not None and st["memfree"] < 15:
            notify(f"memory is low: {st['memfree']}% free")
    if not DRY[0] and time.time() - st.setdefault("last_digest", time.time()) > DIGEST:
        st["last_digest"] = time.time()
        old = next((m for m in reversed(mh) if time.mktime(time.strptime(m["t"], "%Y-%m-%d %H:%M:%S")) <= time.time() - DIGEST), mh[0])
        notify(f"hourly digest: +{ncl - old['clauses']} W_A clauses, +{ncols - old['refills']} new colourings, meter "
               f"{old['alive']} of {old['pool']} -> {alive} of {pool}; {len(w['workers'])} workers running; W_A undecided")
    cache.update(w=w, plan=plan, ps_seed=ps_seed, ps_min=ps_min, ys=ys)


def main():
    if "--test-notify" in sys.argv:
        notify("test notification from tools/wa_autopilot.py - notifications work", important=True); return
    if "--selftest-meter" in sys.argv:
        t = time.time(); m = Meter(); a = m.run(); t1 = time.time() - t
        t = time.time(); b = m.run(); t2 = time.time() - t
        c = Meter(m.F2).run()
        print(f"incremental {a} ({t1:.1f}s first, {t2 * 1000:.0f} ms update); from scratch {c} -> {'SAME' if a[:2] == c[:2] or b[:2] == c[:2] else 'DIFFERENT'}")
        return
    DRY[0] = "--once" in sys.argv; NOTIFY[0] = "--no-notify" not in sys.argv
    try:
        st = json.load(open(STATE)) if os.path.exists(STATE) and not DRY[0] else {}
    except Exception:
        st = {}
    meter, cache = Meter(), {}
    if DRY[0]:
        st["pos"] = {}; scan_logs(st, baseline=True); ps = procs(); medium(st, meter, ps, cache, False); write_status(st, cache, ps); return
    first = "pos" not in st
    with open(PIDFILE, "w") as f:
        f.write(str(os.getpid()))
    notify(f"autopilot v3 started (pid {os.getpid()}): active logs checked every {FAST} s, all logs every {WALK} s, "
           f"meter, tuning and cube management every {MEDIUM} s")
    last_med, last_save, last_walk, last_ps, errs, hot, ps = 0.0, 0.0, 0.0, 0.0, {}, [], []
    while True:
        t0 = time.time()
        try:
            owner = open(PIDFILE).read().strip()
            if owner != str(os.getpid()):
                notify(f"autopilot pid {os.getpid()} hands over to pid {owner} and exits", banner=False)
                atomic_json(STATE, {k: v for k, v in st.items() if not k.startswith("_")}); return
            if time.time() - last_walk >= WALK:              # full walk: new files, and the set of recently active logs
                last_walk = time.time(); allf = list(watched_files())
                hot = [f for f in allf if os.path.exists(f) and time.time() - os.path.getmtime(f) < HOT]
                report_hits(scan_logs(st, baseline=first, files=allf))
            else:                                            # every 0.5 s: only the recently active logs (~100 files)
                report_hits(scan_logs(st, files=hot))
            if time.time() - last_ps >= PSEVERY or not ps:
                last_ps = time.time(); ps = procs()
            if time.time() - last_med >= MEDIUM:
                last_med = time.time(); medium(st, meter, ps, cache, first)
            first = False
            if time.time() - last_ps < FAST:                 # the dashboard follows the ps cadence (every 3 s)
                write_status(st, cache, ps)
            if time.time() - last_save >= MEDIUM:
                last_save = time.time(); atomic_json(STATE, {k: v for k, v in st.items() if not k.startswith("_")})
            if cache.get("w") and cache["w"]["cert"] and "CERTIFIED" in cache["w"]["cert"][2] and "NOT" not in cache["w"]["cert"][2] \
                    and "certified_told" not in st:
                st["certified_told"] = now()
                notify(f"W_A CERTIFIED FORCED by Kissat ({cache['w']['cert'][1]}) - the autopilot keeps watching the other jobs", important=True)
        except Exception as e:
            k = f"{type(e).__name__}: {e}"[:200]
            if time.time() - errs.get(k, 0) > 600:
                errs[k] = time.time(); notify(f"autopilot cycle error (it keeps running): {k}", banner=False)
        time.sleep(max(0.05, FAST - (time.time() - t0)))


if __name__ == "__main__":
    main()
