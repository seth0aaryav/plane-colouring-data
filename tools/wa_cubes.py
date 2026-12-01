"""
W_A cube-and-conquer: cube files, splitting and the coverage check (30 Nov 17:10).

The CEGAR decides W_A through G = open gadget clauses + all W_A blocking clauses (every blocking clause is implied by
the full formula F): W_A FORCES the pair as soon as G is unsatisfiable. Cube-and-conquer partitions G: choose k split
vertices; every assignment of colours to them is a CUBE. An assignment that gives two ADJACENT split vertices the same
colour contradicts an edge clause of the open gadget, so it needs no work - the edge is its certificate. Cubes plus
these refuted assignments cover all 4^k assignments, hence G is unsatisfiable iff G + cube is unsatisfiable for every
cube. A worker in cube mode (tools/far_cores_fed3.py --cubes DIR) searches counterexamples only inside its cube and
CLOSES it when the open-gadget solve is unsatisfiable under the cube; its blocking clauses stay unconditional (the
pattern checks do not assume the cube). A cube that stays open too long is SPLIT on one more vertex; the children
cover the parent the same way, so the leaves always cover everything.

Layout of DIR: open/ID.cube, claimed/ID.cube.PID, closed/ID.cube (+ closed/ID.txt), split/ID.cube, log/ID.txt,
manifest.json (split vertices, every node of the split tree, refuted assignments with their edge).
A .cube file holds one line: the cube's literals 4v+c+1 (vertex v has colour c).
Usage: python -I tools/wa_cubes.py init DIR [--k 3]   (refuses if DIR exists)
       python -I tools/wa_cubes.py verify DIR           (coverage of the tree; counts of open / claimed / closed leaves)
       python -I tools/wa_cubes.py split DIR ID         (split one cube on the most frequent vertex it does not fix)
       python -I tools/wa_cubes.py --selftest
"""
import glob, itertools, json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
lit = lambda v, c: 4 * v + c + 1


def clause_files():
    return sorted(glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*/WA_blocking.cnf")) +
                  glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*/WA_preload.cnf")) +
                  glob.glob(os.path.join(ROOT, "runs/mono/wa_drive/r*/w*/WA_blocking.cnf")))


def vertex_frequencies():
    freq = {}
    for f in clause_files():
        data = open(f, errors="replace").read()
        for l in data[:data.rfind("\n") + 1].split("\n"):
            t = l.split()
            if t and t[-1] == "0":
                for x in t[:-1]:
                    v = (-int(x) - 1) // 4
                    freq[v] = freq.get(v, 0) + 1
    return freq


def gadget():
    """edge set and the vertices that must never be split on (the pair)"""
    import pair_cegar as PC
    return {(min(a, b), max(a, b)) for a, b in PC.EDGES}, {PC.Z0, PC.Z1}


def refuting_edge(assign, edges):
    """an edge of the open gadget joining two vertices of the assignment that got the same colour, or None"""
    for (u, cu), (v, cv) in itertools.combinations(assign, 2):
        if cu == cv and (min(u, v), max(u, v)) in edges:
            return [u, v]
    return None


def write_cube(D, sub, cid, assign):
    with open(os.path.join(D, sub, cid + ".cube"), "w") as f:
        f.write(" ".join(str(lit(v, c)) for v, c in assign) + "\n")


def init(D, k, freq=None, edges=None, banned=None):
    if os.path.exists(D):
        raise SystemExit(f"{D} exists - refusing to overwrite (never delete files)")
    if edges is None:
        edges, banned = gadget()
    freq = vertex_frequencies() if freq is None else freq
    verts = [v for v in sorted(freq, key=lambda v: -freq[v]) if v not in banned][:k]
    for sub in ("open", "claimed", "closed", "split", "log"):
        os.makedirs(os.path.join(D, sub))
    nodes, refuted, n = {}, [], 0
    for cols in itertools.product(range(4), repeat=len(verts)):
        assign = list(zip(verts, cols)); e = refuting_edge(assign, edges)
        if e:
            refuted.append(dict(parent=None, assign=assign, edge=e, lits=[lit(v, c) for v, c in assign])); continue
        cid = f"c{n:03d}"; n += 1
        nodes[cid] = dict(assign=assign, parent=None, children=[]); write_cube(D, "open", cid, assign)
    man = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), vertices=verts, freq={str(v): freq[v] for v in verts},
               nodes=nodes, refuted=refuted, note=__doc__.split("Layout")[0].strip())
    json.dump(man, open(os.path.join(D, "manifest.json"), "w"), indent=1)
    return man


def status_of(D, cid):
    for sub, pat in (("open", ".cube"), ("closed", ".cube"), ("split", ".cube")):
        if os.path.exists(os.path.join(D, sub, cid + pat)):
            return sub
    return "claimed" if glob.glob(os.path.join(D, "claimed", cid + ".cube.*")) else "missing"


def verify(D, edges=None):
    """every assignment of the root vertices, and every colour of each split vertex, is covered by a node or refuted by
    an edge of the gadget; every leaf has exactly one state file. Returns (ok, counts, problems)."""
    if edges is None:
        edges, _ = gadget()
    man = json.load(open(os.path.join(D, "manifest.json"))); nodes = man["nodes"]; problems = []
    key = lambda a: tuple(sorted((int(v), int(c)) for v, c in a))
    have = {key(nd["assign"]): cid for cid, nd in nodes.items()}
    ref = {key(r["assign"]): r for r in man["refuted"]}
    for r in man["refuted"]:
        e = r["edge"]; cols = dict((int(v), int(c)) for v, c in r["assign"])
        if not ((min(e), max(e)) in edges and cols.get(e[0]) == cols.get(e[1]) is not None):
            problems.append(f"bad refutation {r}")
    def covered(assign):
        k = key(assign)
        return k in have or k in ref
    for cols in itertools.product(range(4), repeat=len(man["vertices"])):
        if not covered(list(zip(man["vertices"], cols))):
            problems.append(f"root assignment {cols} not covered")
    counts = {}
    for cid, nd in nodes.items():
        if nd["children"]:
            u = nd["split_on"]
            for c in range(4):
                if not covered(nd["assign"] + [[u, c]]):
                    problems.append(f"{cid}: colour {c} of vertex {u} not covered")
            if status_of(D, cid) != "split":
                problems.append(f"{cid} has children but is not in split/")
        else:
            s = status_of(D, cid); counts[s] = counts.get(s, 0) + 1
            if s in ("missing", "split"):
                problems.append(f"leaf {cid} is {s}")
    return not problems, counts, problems


def split(D, cid, edges=None, freq=None):
    """split cube cid on the most frequent vertex it does not fix; the parent moves to split/ (from open/ or claimed/)"""
    if edges is None:
        edges, banned = gadget()
    else:
        banned = set()
    man = json.load(open(os.path.join(D, "manifest.json"))); nd = man["nodes"][cid]
    if nd["children"]:
        return []
    freq = vertex_frequencies() if freq is None else freq
    fixed = {int(v) for v, c in nd["assign"]}
    u = next(v for v in sorted(freq, key=lambda v: -freq[v]) if v not in fixed and v not in banned)
    src = [os.path.join(D, "open", cid + ".cube")] + glob.glob(os.path.join(D, "claimed", cid + ".cube.*"))
    src = [p for p in src if os.path.exists(p)]
    if not src:
        return []
    kids = []
    for c in range(4):
        assign = nd["assign"] + [[u, c]]; e = refuting_edge(assign, edges)
        if e:
            man["refuted"].append(dict(parent=cid, assign=assign, edge=e, lits=[lit(int(v), int(c)) for v, c in assign])); continue
        kid = f"{cid}.{c}"; man["nodes"][kid] = dict(assign=assign, parent=cid, children=[]); kids.append(kid)
        write_cube(D, "open", kid, assign)
    nd["children"] = kids; nd["split_on"] = u; nd["split_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
    tmp = os.path.join(D, "manifest.json.tmp"); json.dump(man, open(tmp, "w"), indent=1); os.replace(tmp, os.path.join(D, "manifest.json"))
    os.replace(src[0], os.path.join(D, "split", cid + ".cube"))      # a worker on it notices its claim is gone
    return kids


def selftest():
    import tempfile
    edges = {(0, 1), (1, 2)}; freq = {0: 9, 1: 8, 2: 7, 3: 6}
    with tempfile.TemporaryDirectory() as t:
        D = os.path.join(t, "cubes"); man = init(D, 2, freq=freq, edges=edges, banned=set())
        ok1 = len(man["nodes"]) == 12 and len(man["refuted"]) == 4            # 16 assignments of (0,1), 4 equal-colour ones refuted
        ok2, counts, probs = verify(D, edges=edges)
        kids = split(D, "c000", edges=edges, freq=freq)                        # c000 = (0:0, 1:1); split on vertex 2 (adjacent to 1)
        ok3 = len(kids) == 3 and verify(D, edges=edges)[0]
        os.replace(os.path.join(D, "open", "c000.0.cube"), os.path.join(D, "closed", "c000.0.cube"))
        ok4, counts4, _ = verify(D, edges=edges)
        man2 = json.load(open(os.path.join(D, "manifest.json"))); man2["refuted"] = man2["refuted"][1:]
        json.dump(man2, open(os.path.join(D, "manifest.json"), "w"))
        ok5 = not verify(D, edges=edges)[0]                                    # dropping a refutation must be caught
    print(f"SELFTEST {'PASSED' if all([ok1, ok2, ok3, ok4, ok5]) else 'FAILED'}: init {ok1}, coverage {ok2}, split {ok3}, "
          f"after closing a child {ok4} {counts4}, missing refutation detected {ok5}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--selftest"]:
        selftest(); sys.exit(0)
    cmd, D = sys.argv[1], sys.argv[2]
    if cmd == "init":
        k = int(sys.argv[sys.argv.index("--k") + 1]) if "--k" in sys.argv else 3
        man = init(D, k); ok, counts, probs = verify(D)
        print(f"{len(man['nodes'])} cubes on vertices {man['vertices']} (clause frequencies {list(man['freq'].values())}); "
              f"{len(man['refuted'])} assignments refuted by an edge; coverage {'OK' if ok else 'FAILED ' + str(probs[:3])}")
    elif cmd == "verify":
        ok, counts, probs = verify(D)
        print(f"coverage {'OK' if ok else 'FAILED'}; leaves {counts}" + ("" if ok else f"; problems {probs[:5]}"))
    elif cmd == "split":
        print("children:", split(D, sys.argv[3]))
