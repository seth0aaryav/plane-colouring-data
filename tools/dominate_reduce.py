"""
Shrink a K-colouring formula without changing its answer: repeatedly delete
  (a) peeled vertices: at most K-1 neighbours left (they can always be coloured last), and
  (b) dominated vertices: v with N(v) contained in N(w) for another vertex w still present (then v can take w's colour:
      every neighbour of v is a neighbour of w, so none has w's colour; w is automatically not adjacent to v),
never touching a vertex that has a unit clause (fixed colours, colour bans). The reduced graph is an induced subgraph,
so a colouring of the original restricts to it; conversely a colouring of the reduced graph extends by re-adding the
deleted vertices in reverse order (peeled: a free colour; dominated: the colour of its dominator, which is re-added
earlier). Hence the reduced formula is satisfiable iff the original is.
Accepted formulas: variables K*v + c + 1; clauses = one "at least one colour" clause per vertex, binary edge clauses
-(Kv+c+1) -(Kw+c+1), and unit clauses. Anything else makes the tool stop.
Usage: python -I tools/dominate_reduce.py F.cnf OUT_PREFIX [--K 4]        -> OUT_PREFIX.cnf, OUT_PREFIX_map.txt
       python -I tools/dominate_reduce.py --extend F.cnf OUT_PREFIX MODEL OUT_COLOURING [--K 4]
       python -I tools/dominate_reduce.py --selftest
"""
import argparse, os, subprocess, sys, time


def parse(path, K):
    cls = [list(map(int, l.split()))[:-1] for l in open(path) if l.strip() and l[0] not in "pc"]
    nv = max(abs(x) for c in cls for x in c); N = nv // K
    assert nv == K * N, "variable count is not a multiple of K"
    adj = [set() for _ in range(N)]; units = []; alo = set()
    for c in cls:
        if len(c) == K and all(x > 0 for x in c) and len({(x - 1) // K for x in c}) == 1 and sorted((x - 1) % K for x in c) == list(range(K)):
            alo.add((c[0] - 1) // K)
        elif len(c) == 2 and c[0] < 0 and c[1] < 0 and (-c[0] - 1) % K == (-c[1] - 1) % K and (-c[0] - 1) // K != (-c[1] - 1) // K:
            a, b = (-c[0] - 1) // K, (-c[1] - 1) // K; adj[a].add(b); adj[b].add(a)
        elif len(c) == 1:
            units.append(c[0])
        else:
            raise SystemExit(f"unexpected clause {c[:6]}: not a plain colouring formula")
    alo |= {(u - 1) // K for u in units if u > 0}            # a fixed colour also gives the vertex a colour
    assert len(alo) == N, "a vertex has no at-least-one clause"
    # every edge must appear in all K colours, otherwise the graph reading is wrong
    edges = {(min(a, b), max(a, b)) for a in range(N) for b in adj[a]}
    cnt = {}
    for c in cls:
        if len(c) == 2 and c[0] < 0 and c[1] < 0:
            a, b = (-c[0] - 1) // K, (-c[1] - 1) // K
            cnt[(min(a, b), max(a, b))] = cnt.get((min(a, b), max(a, b)), 0) + 1
    assert all(cnt.get(e, 0) == K for e in edges), "an edge does not have all K colour clauses"
    return cls, N, adj, units


def reduce(N, adj, units, K):
    prot = {(abs(u) - 1) // K for u in units}
    nb = [set(s) for s in adj]; alive = [True] * N; order = []
    changed = True
    while changed:
        changed = False
        for v in range(N):
            if not alive[v] or v in prot:
                continue
            if len(nb[v]) <= K - 1:
                order.append(("peel", v, -1))
            else:
                u = min(nb[v], key=lambda x: len(nb[x]))
                w = next((w for w in nb[u] if w != v and len(nb[w]) >= len(nb[v]) and nb[v] <= nb[w]), None)
                if w is None:
                    continue
                order.append(("dom", v, w))
            alive[v] = False; changed = True
            for x in nb[v]:
                nb[x].discard(v)
            nb[v] = set()
    return alive, order


def write_reduced(path, out, K):
    cls, N, adj, units = parse(path, K)
    t = time.time(); alive, order = reduce(N, adj, units, K)
    keep = [v for v in range(N) if alive[v]]; new = {v: i for i, v in enumerate(keep)}
    F = [[K * new[v] + c + 1 for c in range(K)] for v in keep]
    F += [[-(K * new[a] + c + 1), -(K * new[b] + c + 1)] for a in keep for b in adj[a] if alive[b] and a < b for c in range(K)]
    for u in units:
        v, c = (abs(u) - 1) // K, (abs(u) - 1) % K
        F.append([(1 if u > 0 else -1) * (K * new[v] + c + 1)])
    with open(out + ".cnf", "w") as f:
        f.write(f"p cnf {K * len(keep)} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
    with open(out + "_map.txt", "w") as f:
        f.write(f"# reduced vertex -> original vertex ({len(keep)} kept of {N}); then the deletions in order: kind v dominator\n")
        f.write(" ".join(map(str, keep)) + "\n" + "".join(f"{k} {v} {w}\n" for k, v, w in order))
    npeel = sum(1 for o in order if o[0] == "peel")
    print(f"{path}: {N} vertices -> {len(keep)} kept ({npeel} peeled, {len(order) - npeel} dominated) in {time.time() - t:.0f}s; "
          f"{len(cls)} -> {len(F)} clauses; wrote {out}.cnf", flush=True)
    return len(keep), N


def extend(path, out, model, outcol, K):
    cls, N, adj, units = parse(path, K)
    lines = [l for l in open(out + "_map.txt") if not l.startswith("#")]
    keep = list(map(int, lines[0].split())); order = [l.split() for l in lines[1:] if l.strip()]
    true = {int(x) for x in open(model).read().split() if int(x) > 0}
    col = [-1] * N
    for i, v in enumerate(keep):
        col[v] = next(c for c in range(K) if K * i + c + 1 in true)
    for kind, v, w in reversed(order):
        v, w = int(v), int(w)
        if kind == "dom":
            col[v] = col[w]
        else:
            used = {col[x] for x in adj[v] if col[x] >= 0}
            col[v] = next(c for c in range(K) if c not in used)
    tr = {K * v + col[v] + 1 for v in range(N)}
    ok = all(any((x > 0 and x in tr) or (x < 0 and -x not in tr) for x in c) for c in cls)
    open(outcol, "w").write("".join(f"{c}\n" for c in col))
    print(f"extended colouring of all {N} vertices satisfies all {len(cls)} original clauses: {ok}", flush=True)
    return ok


def solve(cnf, solver="cadical195"):
    here = os.path.dirname(os.path.abspath(__file__))
    r = subprocess.run([sys.executable, "-I", os.path.join(here, "solve_cnf.py"), cnf, solver], stdout=subprocess.PIPE, text=True).stdout
    return "UNSAT" if "UNSATISFIABLE" in r else ("SAT" if "SATISFIABLE" in r else "FAILED")


def selftest():
    here = os.path.dirname(os.path.abspath(__file__)); root = os.path.dirname(here)
    d = os.path.join(root, "runs", "dominate_selftest"); os.makedirs(d, exist_ok=True); ok = True
    # 1. G773 (not 4-colourable): the reduced formula must stay UNSAT
    sys.path.insert(0, here); import udg
    A = udg.load_points(os.path.join(root, "data", "shukla_2611.06269", "anc", "g773.txt")); E773 = udg.unit_edges(A)
    g = os.path.join(d, "g773_full.cnf")
    F = [[4 * v + c + 1 for c in range(4)] for v in range(len(A))] + [[-(4 * a + c + 1), -(4 * b + c + 1)] for a, b in E773 for c in range(4)]
    with open(g, "w") as f:
        f.write(f"p cnf {4 * len(A)} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
    print(f"G773: {len(A)} points, {len(E773)} exact unit edges", flush=True)
    write_reduced(g, os.path.join(d, "g773"), 4)
    a = solve(os.path.join(d, "g773.cnf")); print("G773 reduced:", a, flush=True); ok &= a == "UNSAT"
    # 2. a 4-colourable graph: open 4H4 points with |p| < 0.8 (any UDG in a disk of radius < 0.869 is 4-colourable),
    #    centre fixed to colour 0; reduced must be SAT and the extended colouring must satisfy the ORIGINAL formula
    sys.path.insert(0, here); import pair_cegar as PC, math
    s = [1, math.sqrt(3), math.sqrt(11), math.sqrt(33)]
    r = lambda p: math.hypot(sum(x * y for x, y in zip(p[:4], s)), sum(x * y for x, y in zip(p[4:], s))) / 2592
    V = [i for i, p in enumerate(PC.O) if r(p) < 0.8]; idx = {v: k for k, v in enumerate(V)}
    E = [(idx[a], idx[b]) for a, b in PC.EDGES if a in idx and b in idx]
    F = [[4 * v + c + 1 for c in range(4)] for v in range(len(V))] + [[-(4 * a + c + 1), -(4 * b + c + 1)] for a, b in E for c in range(4)]
    F.append([4 * idx[PC.Z0] + 1])
    f4 = os.path.join(d, "disk08.cnf")
    with open(f4, "w") as f:
        f.write(f"p cnf {4 * len(V)} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
    write_reduced(f4, os.path.join(d, "disk08_red"), 4)
    b = solve(os.path.join(d, "disk08_red.cnf")); print("4H4 disk 0.8 reduced:", b, flush=True); ok &= b == "SAT"
    if b == "SAT":
        ok &= extend(f4, os.path.join(d, "disk08_red"), os.path.join(d, "disk08_red_cadical195.model"), os.path.join(d, "disk08_col.txt"), 4)
        with open(os.path.join(d, "disk08_points.txt"), "w") as f:
            f.write("# open 4H4 points with |p| < 0.8\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
            f.write("".join(" ".join(map(str, PC.O[v])) + "\n" for v in V))
        v = subprocess.run([sys.executable, "-I", os.path.join(here, "check_mono_colouring.py"), os.path.join(d, "disk08_points.txt"),
                            os.path.join(d, "disk08_col.txt")], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        c = "ALL CHECKS PASSED" in v; print("exact complete-graph check of the extended colouring:", c, flush=True); ok &= c
    print("SELFTEST", "PASSED" if ok else "FAILED", flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--selftest"]:
        selftest(); sys.exit()
    ap = argparse.ArgumentParser(); ap.add_argument("--extend", action="store_true"); ap.add_argument("--K", type=int, default=4)
    ap.add_argument("cnf"); ap.add_argument("out"); ap.add_argument("model", nargs="?"); ap.add_argument("outcol", nargs="?")
    a = ap.parse_args()
    if a.extend:
        extend(a.cnf, a.out, a.model, a.outcol, a.K)
    else:
        write_reduced(a.cnf, a.out, a.K)
