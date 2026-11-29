"""
Fast vertex-criticality certificates: a second worker beside tools/minimality.py.

Goal: for every vertex v of a 5-chromatic graph G, an explicit proper 4-colouring of G - v (then no vertex can be
removed while keeping G 5-chromatic). Every colouring is checked on EVERY edge of the exact edge list before it is
recorded, so a bug in the search can only waste time, never produce a false certificate.

Speed-ups over tools/minimality.py (one fresh Kissat solve per vertex plus a recolouring walk):
  1. Kempe exploration. If c is a proper 4-colouring of G - x, swapping two colours on a Kempe chain gives another
     one. Whenever a neighbour w of x is the only neighbour of x with its colour, giving x that colour and
     uncolouring w is a proper 4-colouring of G - w: it certifies w and moves the "hole" to w. A bounded
     breadth-first search over Kempe swaps certifies neighbours of x without any solver call.
  2. Two-hole Kempe search (uncolour the target v too) and LOCAL REPAIR: keep a known colouring of G - x far from
     v and x, re-solve the rest of G - v with CaDiCaL under a conflict budget (fast, often succeeds).
  2b. Only then a fresh Kissat 4.0.4 solve of G - v, with clique hints and a triangle away from v fixed to colours
     0, 1, 2 (valid: colours can be permuted).
  3. --sync FILE: reads other workers' colourings.jsonl (e.g. the running tools/minimality.py), re-checks each
     colouring on every edge, and skips vertices certified there. Solver targets come from the upper half of the
     index range first (minimality.py goes up from 0), so the two workers split the work.
A solver answer "G - v NOT 4-colourable" is NOT trusted here: v is reported as a CANDIDATE removable vertex, G - v is
saved, and it must be re-proved from its point file by the field's certifier with both solvers.

Usage: python -I tools/fastcrit.py POINTS.txt OUTDIR [--field hept|shukla] [--sync FILE ...]
       python -I tools/fastcrit.py --selftest
"""
import argparse, collections, json, os, sys, tempfile, time
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np

K = 4


class Crit:
    def __init__(self, n, E, outdir, log, sync=(), save_candidate=None):
        self.n = n
        self.E = sorted({(min(int(i), int(j)), max(int(i), int(j))) for i, j in E if int(i) != int(j)})
        self.adj = [[] for _ in range(n)]
        for i, j in self.E:
            self.adj[i].append(j); self.adj[j].append(i)
        adjset = [set(a) for a in self.adj]
        self.Ei = np.array([e[0] for e in self.E], dtype=np.int64)
        self.Ej = np.array([e[1] for e in self.E], dtype=np.int64)
        self.tris = sorted({tuple(sorted((i, j, k))) for i, j in self.E for k in adjset[i] & adjset[j]},
                           key=lambda t: (-sum(len(self.adj[v]) for v in t), t))
        self.outdir, self.log, self.save_candidate = outdir, log, save_candidate
        os.makedirs(outdir, exist_ok=True)
        self.out = open(os.path.join(outdir, "colourings.jsonl"), "a")
        self.done = {}                      # vertex -> (how, colouring of G - vertex), all checked on every edge
        self.cand = []                      # candidate removable vertices (solver: G - v not 4-colourable)
        self.sync = [[f, 0] for f in sync]  # [file, byte offset read so far]
        self.pending = {}                   # hole position x -> checked colouring of G - x, not yet explored
        self.nexp = collections.Counter()   # explorations per hole position (at most 2)
        self.solver, self.nsolve = None, 0
        self.tried2 = set()                 # (x, v) pairs already tried by explore2
        self.tried3 = set()                 # (x, v) pairs already tried by local repair
        self._dist = {}                     # cached BFS distances

    # ---------- exact checks ----------
    def check(self, col, x):
        """True iff col is a proper 4-colouring of G - x (col[x] = -1), tested on every edge."""
        c = np.asarray(col, dtype=np.int64)
        if c.shape != (self.n,) or c[x] != -1:
            return False
        rest = np.delete(c, x)
        if not np.all((rest >= 0) & (rest < K)):
            return False
        m = (self.Ei != x) & (self.Ej != x)
        return bool(np.all(c[self.Ei[m]] != c[self.Ej[m]]))

    def record(self, col, x, how):
        if x in self.done:
            return False
        if not self.check(col, x):
            self.log(f"CHECK FAILED for a {how} colouring of G - {x}: not recorded")
            return False
        self.done[x] = (how, [int(t) for t in col])
        if how != "sync":
            self.out.write(json.dumps({"removed": int(x), "how": how, "colouring": self.done[x][1]}) + "\n")
        return True

    def add_hole(self, col, x):
        if self.nexp[x] < 2 and x not in self.pending and self.check(col, x):
            self.pending[x] = [int(t) for t in col]

    def undone_nb(self, x):
        return sum(1 for w in self.adj[x] if w not in self.done)

    # ---------- Kempe exploration ----------
    def kempe(self, c, s, a, b):
        c2 = list(c); stack = [s]; seen = {s}
        while stack:
            u = stack.pop()
            c2[u] = b if c[u] == a else a
            for w in self.adj[u]:
                if w not in seen and c[w] in (a, b):
                    seen.add(w); stack.append(w)
        return c2

    def explore(self, c0, x, max_states=200, max_sec=8.0):
        t0, new = time.time(), 0
        seen = {tuple(c0)}; q = collections.deque([c0])
        while q:
            c = q.popleft()
            cnt = [0] * K
            for w in self.adj[x]:
                cnt[c[w]] += 1
            for w in self.adj[x]:
                if cnt[c[w]] == 1:
                    c2 = list(c); c2[x] = c[w]; c2[w] = -1
                    if w not in self.done and self.record(c2, w, "kempe"):
                        new += 1
                    self.add_hole(c2, w)
            if self.undone_nb(x) == 0 or len(seen) >= max_states or time.time() - t0 > max_sec:
                break
            for a, b in combinations(range(K), 2):
                moved = set()
                for s in self.adj[x]:
                    if c[s] not in (a, b) or s in moved:
                        continue
                    c2 = self.kempe(c, s, a, b)
                    moved.update(w for w in self.adj[x] if c2[w] != c[w])
                    t = tuple(c2)
                    if t not in seen:
                        seen.add(t); q.append(c2)
        return new

    def explore2(self, c0, x, v, max_states=400, max_sec=4.0):
        """Two holes. c0 is a proper 4-colouring of G - x; uncolour v as well and search Kempe swaps of G - {x, v}
        (chains cannot pass through x or v) for a colouring in which the neighbours of x other than v miss a colour
        a. Then giving x colour a is a proper 4-colouring of G - v: it certifies v (checked on every edge)."""
        if v in self.done or v == x:
            return False
        t0 = time.time()
        c = list(c0); c[v] = -1
        nx = [w for w in self.adj[x] if w != v]
        seen = {tuple(c)}; q = collections.deque([c])
        while q:
            c = q.popleft()
            used = {c[w] for w in nx}
            free = [a for a in range(K) if a not in used]
            if free:
                col = list(c); col[x] = free[0]
                if self.record(col, v, "kempe2"):
                    self.add_hole(col, v)
                    return True
                return False
            if len(seen) >= max_states or time.time() - t0 > max_sec:
                break
            for a, b in combinations(range(K), 2):
                moved = set()
                for s in nx:
                    if c[s] not in (a, b) or s in moved:
                        continue
                    c2 = self.kempe(c, s, a, b)
                    moved.update(w for w in nx if c2[w] != c[w])
                    t = tuple(c2)
                    if t not in seen:
                        seen.add(t); q.append(c2)
        return False

    def frontier_pass(self, budget_sec=900.0):
        """Try explore2 for every uncertified vertex v and certified neighbour x (each pair once)."""
        t0, got = time.time(), 0
        und = [v for v in range(self.n) if v not in self.done and v not in self.cand]
        und.sort(key=lambda v: -sum(1 for w in self.adj[v] if w in self.done))
        for v in und:
            for x in [w for w in self.adj[v] if w in self.done]:
                if v in self.done or time.time() - t0 > budget_sec:
                    break
                if (x, v) in self.tried2:
                    continue
                self.tried2.add((x, v))
                if self.explore2(self.done[x][1], x, v):
                    got += 1
            if time.time() - t0 > budget_sec:
                break
        return got

    # ---------- local repair ----------
    def dist(self, s):
        if s not in self._dist:
            d = {s: 0}; q = collections.deque([s])
            while q:
                u = q.popleft()
                for w in self.adj[u]:
                    if w not in d:
                        d[w] = d[u] + 1; q.append(w)
            self._dist[s] = d
        return self._dist[s]

    def repair(self, v, x, r, conf=20000):
        """Keep the known colouring of G - x on every vertex farther than r from both v and x; re-solve the rest of
        G - v with CaDiCaL (conflict budget conf). A solution is a proper 4-colouring of G - v (checked on every
        edge before it is recorded). UNSAT or budget exhausted -> no conclusion, nothing recorded."""
        from pysat.solvers import Cadical195
        col0 = self.done[x][1]; dv, dx = self.dist(v), self.dist(x)
        R = sorted(u for u in range(self.n) if u != v and (dv.get(u, 1 << 30) <= r or dx.get(u, 1 << 30) <= r))
        idx = {u: i for i, u in enumerate(R)}
        var = lambda u, k: K * idx[u] + k + 1
        cls = [[var(u, k) for k in range(K)] for u in R]
        for i, j in self.E:
            if v in (i, j):
                continue
            a, b = i in idx, j in idx
            if a and b:
                cls += [[-var(i, k), -var(j, k)] for k in range(K)]
            elif a:
                cls.append([-var(i, col0[j])])
            elif b:
                cls.append([-var(j, col0[i])])
        s = Cadical195(bootstrap_with=cls)
        s.conf_budget(conf); sat = s.solve_limited()
        if not sat:
            s.delete(); return False
        pos = set(l for l in s.get_model() if l > 0); s.delete()
        col = list(col0)
        for u in R:
            col[u] = next(k for k in range(K) if var(u, k) in pos)
        col[v] = -1
        if self.record(col, v, "repair"):
            self.add_hole(col, v)
            return True
        return False

    def repair_pass(self, budget_sec=900.0, nsrc=4, radii=(2, 3)):
        t0, got = time.time(), 0
        und = [v for v in range(self.n) if v not in self.done and v not in self.cand]
        und.sort(key=lambda v: min((self.dist(v).get(x, 1 << 30) for x in self.done), default=0))
        for v in und:
            if time.time() - t0 > budget_sec:
                break
            near = sorted(self.done, key=lambda x: self.dist(v).get(x, 1 << 30))
            near = [x for x in near if (x, v) not in self.tried3][:nsrc]
            for x in near:
                self.tried3.add((x, v))
                if any(self.repair(v, x, r) for r in radii):
                    got += 1
                    break
        return got

    # ---------- incremental SAT ----------
    def xv(self, v, c):
        return K * v + c + 1

    def av(self, v):
        return K * self.n + v + 1

    def build_solver(self):
        from pysat.solvers import Cadical195
        s = Cadical195()
        for v in range(self.n):
            s.add_clause([self.av(v)] + [self.xv(v, c) for c in range(K)])
        for i, j in self.E:
            for c in range(K):
                s.add_clause([self.av(i), self.av(j), -self.xv(i, c), -self.xv(j, c)])
        for t in self.tris:
            for p, q in combinations(range(K), 2):
                s.add_clause([self.av(v) for v in t] + [self.xv(v, c) for v in t for c in (p, q)])
        self.solver = s

    def warm_for(self, v):
        src = next((self.done[w][1] for w in self.adj[v] if w in self.done), None)
        if src is None:
            if not self.done:
                return None
            src = next(reversed(self.done.values()))[1]
        c = list(src); hole = c.index(-1)
        cnt = [0] * K
        for w in self.adj[hole]:
            if c[w] >= 0:
                cnt[c[w]] += 1
        c[hole] = int(np.argmin(cnt)); c[v] = -1
        return c

    def solve(self, v):
        """Fresh Kissat 4.0.4 on G - v with clique hints and a triangle away from v fixed to colours 0, 1, 2."""
        from pysat.solvers import Solver
        xv = self.xv
        cls = [[xv(u, c) for c in range(K)] for u in range(self.n) if u != v]
        cls += [[-xv(i, c), -xv(j, c)] for i, j in self.E if v not in (i, j) for c in range(K)]
        for t in self.tris:
            if v not in t:
                cls += [[xv(u, c) for u in t for c in (p, q)] for p, q in combinations(range(K), 2)]
        tri = next((t for t in self.tris if v not in t), None)
        if tri:
            cls += [[xv(u, c)] for c, u in enumerate(tri)]
        s = Solver(name="kissat404", bootstrap_with=cls)
        t0 = time.time(); sat = s.solve(); dt = time.time() - t0
        model = s.get_model() if sat else None; s.delete(); self.nsolve += 1
        if not sat:
            return None, dt
        pos = set(l for l in model if l > 0)
        col = [next((c for c in range(K) if xv(u, c) in pos), -1) for u in range(self.n)]
        col[v] = -1
        return col, dt

    def pick(self):
        und = [v for v in range(self.n) if v not in self.done and v not in self.cand]
        if not und:
            return None
        pool = [v for v in und if v >= self.n // 2] or und
        return max(pool, key=lambda v: (self.undone_nb(v), v))

    # ---------- other workers ----------
    def do_sync(self):
        got = 0
        for ent in self.sync:
            f, off = ent
            if not os.path.exists(f):
                continue
            with open(f, "rb") as fh:
                fh.seek(off); data = fh.read()
            end = data.rfind(b"\n")
            if end < 0:
                continue
            ent[1] = off + end + 1
            for line in data[: end + 1].decode().splitlines():
                try:
                    r = json.loads(line); x, col = int(r["removed"]), r["colouring"]
                except Exception:
                    continue
                if not (0 <= x < self.n) or not self.check(col, x):
                    self.log(f"sync: rejected a colouring for G - {x} from {f} (failed the edge check)")
                    continue
                if self.record(col, x, "sync"):
                    got += 1
                self.add_hole(col, x)
        return got

    # ---------- driver ----------
    def run(self):
        n = self.n
        self.log(f"{n} points, {len(self.E)} edges, {len(self.tris)} triangles; sync {[f for f, _ in self.sync]}")
        last_sync, dry = 0.0, 0
        while len(self.done) + len(self.cand) < n:
            if time.time() - last_sync > 60:
                g = self.do_sync(); last_sync = time.time()
                if g:
                    self.log(f"sync: +{g} checked colourings from other workers; {len(self.done)} of {n} certified")
            if self.pending and dry < 25:
                x = max(self.pending, key=lambda p: (self.undone_nb(p), -self.nexp[p], p))
                c = self.pending.pop(x); self.nexp[x] += 1
                got = self.explore(c, x)
                dry = 0 if got else dry + 1
                if got:
                    self.out.flush()
                    self.log(f"hole {x}: +{got} by Kempe recolouring; {len(self.done)} of {n} certified")
                continue
            g2 = self.frontier_pass()
            if g2:
                self.out.flush(); dry = 0
                self.log(f"two-hole Kempe pass: +{g2}; {len(self.done)} of {n} certified")
                continue
            g3 = self.repair_pass()
            if g3:
                self.out.flush(); dry = 0
                self.log(f"local-repair pass: +{g3}; {len(self.done)} of {n} certified")
                continue
            v = self.pick()
            if v is None:
                break
            col, dt = self.solve(v); dry = 0
            if col is None:
                self.cand.append(v)
                self.log(f"v = {v}: CaDiCaL says G - v is NOT 4-colourable ({dt:.0f}s) -> CANDIDATE removable vertex; "
                         f"re-prove with the field's certifier (both solvers) before believing it")
                if self.save_candidate:
                    self.save_candidate(v)
                continue
            if self.record(col, v, "solver"):
                self.add_hole(col, v)
            self.out.flush()
            self.log(f"solve {self.nsolve} (v = {v}, {dt:.0f}s): {len(self.done)} of {n} certified")
        self.out.flush()
        hows = collections.Counter(h for h, _ in self.done.values())
        if len(self.done) == n:
            cert = os.path.join(self.outdir, "certificate.jsonl")
            with open(cert, "w") as f:
                for v in range(n):
                    how, col = self.done[v]
                    assert self.check(col, v)
                    f.write(json.dumps({"removed": v, "how": how, "colouring": col}) + "\n")
            msg = (f"RESULT: VERTEX-CRITICAL - all {n} graphs G - v have 4-colourings checked on every edge "
                   f"({dict(hows)}; {self.nsolve} solver calls here); certificate {cert}")
        else:
            msg = (f"RESULT: {len(self.cand)} CANDIDATE removable vertices {self.cand[:20]} (solver: G - v not "
                   f"4-colourable; re-prove with the certifier); {len(self.done)} of {n} certified ({dict(hows)})")
        self.log(msg)
        open(os.path.join(self.outdir, "RESULT.txt"), "w").write(msg + "\n")
        return self


def selftest():
    quiet = lambda m: None
    complete = lambda m, off=0: [(i + off, j + off) for i in range(m) for j in range(i + 1, m)]
    C5 = [(i, (i + 1) % 5) for i in range(5)]

    def join(EA, nA, EB, nB):
        return nA + nB, EA + [(i + nA, j + nA) for i, j in EB] + [(i, nA + j) for i in range(nA) for j in range(nB)]

    def run(n, E, sync=()):
        return Crit(n, E, tempfile.mkdtemp(), quiet, sync=sync).run()

    ok = True
    r = run(5, complete(5))                                   # K5 is 5-critical
    ok &= len(r.done) == 5 and r.cand == []
    print("K5 (5-critical): all 5 certified:", len(r.done) == 5 and r.cand == [])
    r = run(6, complete(5) + [(0, 5)])                        # pendant vertex 5: G - 5 = K5 is not 4-colourable
    t = sorted(r.done) == [0, 1, 2, 3, 4] and r.cand == [5]
    ok &= t; print("K5 + pendant: pendant NOT certified, flagged as candidate; others certified:", t)
    n, E = join(C5, 5, [(0, 1)], 2)                           # C5 join K2: 5-critical, 7 vertices
    r = run(n, E); t = len(r.done) == 7 and r.cand == []
    ok &= t; print("C5 join K2 (5-critical): all 7 certified:", t)
    n, E = join(C5, 5, complete(3), 3)                        # C5 join K3: 6-chromatic, every G - v is 5-chromatic
    r = run(n, E); t = len(r.done) == 0 and sorted(r.cand) == list(range(8))
    ok &= t; print("C5 join K3 (6-chromatic): no vertex certified, all 8 flagged:", t)
    d = tempfile.mkdtemp(); f = os.path.join(d, "colourings.jsonl")
    with open(f, "w") as fh:                                  # a bad (improper) and a good colouring for K5
        fh.write(json.dumps({"removed": 0, "colouring": [-1, 0, 0, 1, 2]}) + "\n")
        fh.write(json.dumps({"removed": 1, "colouring": [0, -1, 1, 2, 3]}) + "\n")
    c = Crit(5, complete(5), tempfile.mkdtemp(), quiet, sync=[f]); c.do_sync()
    t = 0 not in c.done and c.done.get(1, ("",))[0] == "sync"
    ok &= t; print("sync: improper colouring rejected, proper one accepted:", t)
    print("SELFTEST", "PASSED" if ok else "FAILED")
    return ok


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("points", nargs="?"); ap.add_argument("outdir", nargs="?")
    ap.add_argument("--field", default="shukla", choices=["shukla", "hept"])
    ap.add_argument("--sync", nargs="*", default=[]); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(0 if selftest() else 1)
    if a.field == "hept":
        import hept_shrink  # noqa: F401  (patches udg's loader / exact edges / saver for the heptagon field)
    import udg
    t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    A = udg.load_points(a.points); n = len(A); E = udg.unit_edges(A)

    def save_candidate(v):
        path = os.path.join(a.outdir, f"candidate_minus_{v}_points.txt")
        udg.save_points(path, np.asarray(A)[[i for i in range(n) if i != v]])
        log(f"saved {path} ({n - 1} points) - certify it with both solvers before believing anything")

    Crit(n, E, a.outdir, log, sync=a.sync, save_candidate=save_candidate).run()


if __name__ == "__main__":
    main()
