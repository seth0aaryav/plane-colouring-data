#!/usr/bin/env python3
"""
indep_verify.py - an independent verifier for a unit-distance-graph bundle.

Usage
    python -I indep_verify.py BUNDLE_DIR [--pure] [--mutate] [--json]

    --pure     do the float screen in plain Python (default: numpy if importable)
    --mutate   after the real checks, re-run the checkers on deliberately corrupted
               in-memory copies of the data and confirm that every corruption is caught
    --json     also print a machine-readable summary at the end (stdout only)

Exit status 0 iff every check passes (and, with --mutate, every corruption is caught).
Nothing is written to disk.

Independence
    Written from the bundle's FILE FORMATS only (README.md / manifest.json of the bundle and the
    16-integer point format). It does not import, copy or call udg.py, certify.py, bundle.py or the
    bundle's verify.py. Standard library only; numpy is optional and used only to speed up the float
    screen (--pure gives the same answer without it).

Point format (one point per line, 16 integers a_0..a_15)
    x = (a_0 b_0 + ... + a_7 b_7) / 96,   y = (a_8 b_0 + ... + a_15 b_7) / 96,
    b = (1, sqrt3, sqrt5, sqrt15, sqrt11, sqrt33, sqrt55, sqrt165).

Checks (each printed PASS / FAIL)
    F0  SHA-256 of every file listed in manifest.json matches            (integrity only)
    P1  points.txt: n lines, each exactly 16 integers
    P2  the n points are pairwise distinct                                (exact)
    D1  every point lies strictly inside the open disk (cx, cy, r) of manifest.json   (exact)
    E1  edges.txt: well formed, indices in range, no loops, no repeated pair
    E2  {pairs at squared distance exactly 1} == edges.txt               (exact, all n(n-1)/2 pairs)
    C1  colouring5.txt: n integer labels, at most 5 distinct, proper on the edge set
    S1  graph4col.cnf is exactly the 4-colouring formula of the graph:
          header p cnf 4n C, variable of (point i, colour c) = 4i + c + 1, c in {0,1,2,3};
          clause multiset == { (x_i1 v x_i2 v x_i3 v x_i4) : every point i }
                           u { (-x_uc v -x_vc) : every edge uv, every c }
                           u { three positive unit clauses fixing three distinct colours on
                               three pairwise adjacent points (the manifest's triangle) },
          each clause exactly once, nothing else.
    M1  the counts recorded in manifest.json (points, edges, min/max degree, triangle, cnf size)
        agree with what was computed here.

NOT checked here: that graph4col.cnf is unsatisfiable. That claim rests on the SAT-solver runs
(and, where present, a DRAT proof check). What this program establishes is that IF graph4col.cnf
is unsatisfiable THEN the graph whose vertices are exactly the listed points (all strictly inside
the stated open disk) and whose edges are exactly the unit-distance pairs has chromatic number
exactly 5 (Lemma 4 + check C1).

Mathematics used (PROVED; short proofs)

Lemma 1 (basis). K = Q(sqrt3, sqrt5, sqrt11) has degree 8 over Q, and the eight numbers
    1, sqrt3, sqrt5, sqrt15, sqrt11, sqrt33, sqrt55, sqrt165 form a Q-basis of K.
  Proof. sqrt5 is not in Q(sqrt3): from sqrt5 = p + q sqrt3 (p, q rational) we get
  5 = p^2 + 3q^2 + 2pq sqrt3, so pq = 0, so 5 = p^2 or 5 = 3q^2, impossible in Q. Hence
  L = Q(sqrt3, sqrt5) has degree 4; it is Galois with group (Z/2)^2, so its only quadratic
  subfields are Q(sqrt3), Q(sqrt5), Q(sqrt15). If sqrt11 were in L, Q(sqrt11) would be one of
  them; but Q(sqrt m) = Q(sqrt m') only if m m' is a rational square, and 33, 55, 165 are not
  squares. So [K:Q] = 8. The eight products span K (they span Q[sqrt3,sqrt5,sqrt11]
  as a vector space, using (sqrt p)^2 = p), hence are a basis. QED.
  Consequences: (a) two 16-integer vectors describe the same point iff they are equal (P2);
  (b) an element sum c_k beta_k with integer c_k is 0 iff all c_k are 0 (used in D1 and E2).

Lemma 2 (multiplication). Index the basis by a bitmask k (bit0 = sqrt3, bit1 = sqrt5,
  bit2 = sqrt11), so beta_k = sqrt(R_k), R = (1,3,5,15,11,33,55,165): exactly the bundle's order.
  Then beta_a * beta_b = R_{a AND b} * beta_{a XOR b}, since R_a R_b = R_{a AND b}^2 R_{a XOR b}.
  All arithmetic below is integer arithmetic on coefficient vectors via this rule: exact.

Lemma 3 (sign of an element). For integer c_0..c_7 and precision P let
  L_k = floor(2^P beta_k) = isqrt(R_k 4^P) and U_k = L_k (if R_k 4^P is a square) else L_k + 1.
  Then sum_k c_k (L_k if c_k > 0 else U_k) <= 2^P * sum_k c_k beta_k <= sum_k c_k (U_k if c_k > 0
  else L_k). If the lower bound is > 0 the element is positive, if the upper bound is < 0 it is
  negative. If not all c_k = 0 the element is non-zero (Lemma 1b) and the bracket width
  (<= sum |c_k|) is eventually smaller than 2^P |element|, so doubling P terminates.
  D1: with M = lcm of the denominators of cx, cy, r, the integer vectors
  U = M*(a_0..a_7) - 96 M cx e_0, V = M*(a_8..a_15) - 96 M cy e_0 and the integer Q = 96 M r satisfy
  (96M)^2 ((x-cx)^2 + (y-cy)^2 - r^2) = U^2 + V^2 - Q^2, whose sign is decided exactly.
  The point is strictly inside the open disk iff that sign is -1.

Float screen (rigorous). u = 2^-53. Float coordinates are fsum(a_k * sqrt(R_k)) / 96 with the
  correctly rounded math.sqrt; with T = max over coordinates of sum |a_k| beta_k the absolute error
  of every float coordinate is at most Delta = 16 u T / 96 (generous: the true bound is ~5uT/96).
  With C = max |coordinate| + Delta, e = 2 Delta + 2uC and B = 2C + e, the float value of
  dx^2 + dy^2 for ANY pair differs from the true value by at most eps = 4eB + 6uB^2.
  The screen keeps every pair with 1 - tau < d2_float < 1 + tau (all n(n-1)/2 pairs are tested);
  tau is chosen with eps + 2u < tau/4, so every rejected pair has |d2 - 1| > 0, i.e. is NOT a unit
  pair. Every kept pair is then decided exactly: unit iff (dx)^2 + (dy)^2 == 96^2 in K.

Lemma 4 (the formula). Let F be the formula of S1. F is satisfiable iff G is 4-colourable.
  Proof. If f is a proper 4-colouring, the three triangle points get three distinct colours;
  composing f with a permutation of the 4 colours we may assume they are the colours fixed by the
  unit clauses; x_ic := [f(i) = c] satisfies every clause. Conversely, from a satisfying assignment
  give each point the least c with x_ic true (exists by its at-least-one clause); for an edge uv,
  the clause (-x_uc v -x_vc) forbids x_uc and x_vc both true, so u and v get different colours. QED.
"""

import argparse
import hashlib
import json
import math
import os
import sys
import time
from collections import Counter
from fractions import Fraction
from math import isqrt

# ----------------------------------------------------------------------------- field arithmetic

PRIMES = (3, 5, 11)
RAD = (1, 3, 5, 15, 11, 33, 55, 165)          # beta_k = sqrt(RAD[k]); bundle order


def _radicand(mask):
    r = 1
    for bit, p in enumerate(PRIMES):
        if (mask >> bit) & 1:
            r *= p
    return r


assert all(RAD[k] == _radicand(k) for k in range(8)), "basis order mismatch"

# MT[a][b] = (index of beta_a*beta_b's basis element, integer factor)
MT = tuple(tuple((a ^ b, RAD[a & b]) for b in range(8)) for a in range(8))
UNIT96 = [96 * 96, 0, 0, 0, 0, 0, 0, 0]       # 96^2 * 1


def kmul(u, v):
    """Exact product of two elements of K given as 8 integer (or Fraction) coefficients."""
    out = [0] * 8
    for a in range(8):
        ua = u[a]
        if ua:
            row = MT[a]
            for b in range(8):
                vb = v[b]
                if vb:
                    k, f = row[b]
                    out[k] += f * ua * vb
    return out


def kadd(u, v):
    return [p + q for p, q in zip(u, v)]


_BOUNDS = {}


def _root_bounds(P):
    b = _BOUNDS.get(P)
    if b is None:
        b = []
        for m in RAD:
            N = m << (2 * P)
            s = isqrt(N)
            b.append((s, s if s * s == N else s + 1))
        b = tuple(b)
        _BOUNDS[P] = b
    return b


def ksign(c):
    """Exact sign (-1, 0, +1) of sum_k c_k sqrt(RAD[k]) for integer c_k (Lemma 3)."""
    if not any(c):
        return 0
    P = 64
    while P <= (1 << 22):
        lo = hi = 0
        for ck, (L, U) in zip(c, _root_bounds(P)):
            if ck > 0:
                lo += ck * L
                hi += ck * U
            elif ck < 0:
                lo += ck * U
                hi += ck * L
        if lo > 0:
            return 1
        if hi < 0:
            return -1
        P *= 2
    raise RuntimeError("sign not resolved (should be impossible for a non-zero element)")


def is_unit_pair(a, b):
    """Exact: is the squared distance between points a, b (16-int vectors) exactly 1?"""
    dx = [a[k] - b[k] for k in range(8)]
    dy = [a[8 + k] - b[8 + k] for k in range(8)]
    return kadd(kmul(dx, dx), kmul(dy, dy)) == UNIT96


# ----------------------------------------------------------------------------- loading


class BundleError(Exception):
    pass


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_points(path):
    pts, problems = [], []
    with open(path) as f:
        lines = f.read().split("\n")
    while lines and lines[-1].strip() == "":
        lines.pop()
    for ln, line in enumerate(lines, 1):
        tok = line.split()
        if len(tok) != 16:
            problems.append("line %d: %d tokens (need 16)" % (ln, len(tok)))
            continue
        try:
            pts.append(tuple(int(t) for t in tok))
        except ValueError:
            problems.append("line %d: non-integer token" % ln)
    return pts, problems


def load_edges(path):
    edges, problems = [], []
    with open(path) as f:
        lines = f.read().split("\n")
    while lines and lines[-1].strip() == "":
        lines.pop()
    for ln, line in enumerate(lines, 1):
        tok = line.split()
        if len(tok) != 2:
            problems.append("line %d: %d tokens (need 2)" % (ln, len(tok)))
            continue
        try:
            edges.append((int(tok[0]), int(tok[1])))
        except ValueError:
            problems.append("line %d: non-integer token" % ln)
    return edges, problems


def load_colouring(path):
    with open(path) as f:
        tok = f.read().split()
    try:
        return [int(t) for t in tok], []
    except ValueError:
        return [], ["non-integer token in colouring file"]


def load_cnf(path):
    """Returns (nvars, nclauses_header, list of clauses as tuples, problems)."""
    problems = []
    header = None
    toks = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("c"):
                continue
            if s.startswith("p"):
                if header is not None:
                    problems.append("second header line")
                parts = s.split()
                if len(parts) != 4 or parts[1] != "cnf":
                    problems.append("malformed header: %r" % s)
                    continue
                header = (int(parts[2]), int(parts[3]))
                continue
            if header is None:
                problems.append("clause data before header")
            toks.extend(s.split())
    clauses, cur = [], []
    for t in toks:
        v = int(t)
        if v == 0:
            clauses.append(tuple(cur))
            cur = []
        else:
            cur.append(v)
    if cur:
        problems.append("last clause not terminated by 0")
    if header is None:
        problems.append("no header")
        header = (None, None)
    return header[0], header[1], clauses, problems


# ----------------------------------------------------------------------------- checks


def check_distinct(pts):
    c = Counter(pts)
    dup = [p for p, m in c.items() if m > 1]
    return (not dup), {"duplicates": len(dup)}


def check_disk(pts, cx, cy, r, indices=None):
    """Exact strict containment in the open disk; returns (ok, info)."""
    if r <= 0:
        return False, {"error": "non-positive radius"}
    M = math.lcm(cx.denominator, cy.denominator, r.denominator)
    CX, CY, Q = 96 * M * cx, 96 * M * cy, 96 * M * r
    assert CX.denominator == CY.denominator == Q.denominator == 1
    CX, CY, Q = int(CX), int(CY), int(Q)
    Q2 = Q * Q
    on, out = [], []
    idx = range(len(pts)) if indices is None else indices
    for i in idx:
        a = pts[i]
        U = [M * t for t in a[:8]]
        U[0] -= CX
        V = [M * t for t in a[8:]]
        V[0] -= CY
        E = kadd(kmul(U, U), kmul(V, V))
        E[0] -= Q2
        s = ksign(E)
        if s == 0:
            on.append(i)
        elif s > 0:
            out.append(i)
    return (not on and not out), {"on_circle": on[:10], "outside": out[:10],
                                  "n_on_circle": len(on), "n_outside": len(out)}


def float_coords(pts):
    SQ = [math.sqrt(m) for m in RAD]
    u = 2.0 ** -53
    xs, ys = [], []
    T = 0.0
    big = 0
    for a in pts:
        big = max(big, max(abs(t) for t in a))
        xs.append(math.fsum(a[k] * SQ[k] for k in range(8)) / 96.0)
        ys.append(math.fsum(a[8 + k] * SQ[k] for k in range(8)) / 96.0)
        T = max(T, math.fsum(abs(a[k]) * SQ[k] for k in range(8)),
                math.fsum(abs(a[8 + k]) * SQ[k] for k in range(8)))
    if big >= 2 ** 53:
        raise BundleError("coefficient too large for the float screen bound")
    T *= 1.001
    Delta = 16 * u * T / 96.0
    C = max(max(map(abs, xs)), max(map(abs, ys))) + Delta
    e = 2 * Delta + 2 * u * C
    B = 2 * C + e
    eps = 4 * e * B + 6 * u * B * B
    tau = max(1e-6, 4 * (eps + 2 * u))
    if tau > 1e-2:
        raise BundleError("float error bound too large (tau=%g)" % tau)
    return xs, ys, {"max_abs_coeff": big, "T": T, "Delta": Delta, "eps": eps, "tau": tau}


def screen_pairs(xs, ys, tau, use_numpy=True):
    lo, hi = 1.0 - tau, 1.0 + tau
    n = len(xs)
    cand = []
    np = None
    if use_numpy:
        try:
            import numpy as np  # noqa: F811
        except ImportError:
            np = None
    if np is not None:
        X = np.asarray(xs, dtype=np.float64)
        Y = np.asarray(ys, dtype=np.float64)
        for i in range(n - 1):
            dx = X[i + 1:] - X[i]
            dy = Y[i + 1:] - Y[i]
            d = dx * dx + dy * dy
            for k in np.flatnonzero((d > lo) & (d < hi)).tolist():
                cand.append((i, i + 1 + k))
        method = "numpy %s" % np.__version__
    else:
        for i in range(n - 1):
            xi, yi = xs[i], ys[i]
            cand.extend([(i, j) for j, xj, yj in zip(range(i + 1, n), xs[i + 1:], ys[i + 1:])
                         if lo < (xj - xi) * (xj - xi) + (yj - yi) * (yj - yi) < hi])
        method = "pure python"
    return cand, method, n * (n - 1) // 2


def compute_edges(pts, use_numpy=True):
    xs, ys, fb = float_coords(pts)
    t0 = time.time()
    cand, method, npairs = screen_pairs(xs, ys, fb["tau"], use_numpy)
    t1 = time.time()
    edges, near = set(), []
    for i, j in cand:
        if is_unit_pair(pts[i], pts[j]):
            edges.add((i, j))
        else:
            dx, dy = xs[i] - xs[j], ys[i] - ys[j]
            near.append((i, j, dx * dx + dy * dy - 1.0))
    t2 = time.time()
    info = dict(fb)
    info.update({"pairs_screened": npairs, "screen_method": method, "candidates": len(cand),
                 "exact_unit_pairs": len(edges), "near_misses": len(near),
                 "closest_near_miss": (min(abs(t[2]) for t in near) if near else None),
                 "screen_seconds": round(t1 - t0, 2), "exact_seconds": round(t2 - t1, 2)})
    return edges, xs, ys, info


def check_edge_list(listed, n):
    """Well-formedness of edges.txt; returns (ok, normalised set, info)."""
    bad_range = [e for e in listed if not (0 <= e[0] < n and 0 <= e[1] < n)]
    loops = [e for e in listed if e[0] == e[1]]
    norm = [(min(e), max(e)) for e in listed]
    c = Counter(norm)
    rep = [e for e, m in c.items() if m > 1]
    ok = not bad_range and not loops and not rep
    return ok, set(norm), {"lines": len(listed), "out_of_range": len(bad_range), "loops": len(loops),
                           "repeated_pairs": len(rep),
                           "all_lines_i_lt_j": all(e[0] < e[1] for e in listed)}


def compare_edges(computed, listed_set):
    missing = sorted(computed - listed_set)     # unit pairs absent from edges.txt
    extra = sorted(listed_set - computed)       # listed pairs that are not unit pairs
    return (not missing and not extra), {"unit_pairs_not_listed": len(missing),
                                         "listed_but_not_unit": len(extra),
                                         "examples_missing": missing[:5], "examples_extra": extra[:5]}


def check_colouring(col, edges, n, k=5):
    if len(col) != n:
        return False, {"error": "%d labels for %d points" % (len(col), n)}
    labels = sorted(set(col))
    bad = [(u, v) for (u, v) in edges if col[u] == col[v]]
    ok = len(labels) <= k and not bad
    return ok, {"distinct_labels": len(labels), "labels": labels[:10], "monochromatic_edges": len(bad),
                "examples": bad[:5]}


def check_cnf(nv, nc, clauses, n, edges, triangle_manifest):
    info = {"header_vars": nv, "header_clauses": nc, "clauses_read": len(clauses)}
    problems = []
    if nv != 4 * n:
        problems.append("header variables %s != 4n = %d" % (nv, 4 * n))
    if nc != len(clauses):
        problems.append("header clause count %s != clauses read %d" % (nc, len(clauses)))
    norm = []
    for cl in clauses:
        if any(abs(l) > 4 * n for l in cl):
            problems.append("literal outside 1..4n")
            break
        s = tuple(sorted(cl))
        if len(set(s)) != len(s):
            problems.append("repeated literal inside a clause: %r" % (cl,))
        if any(-l in s for l in s):
            problems.append("tautological clause: %r" % (cl,))
        norm.append(s)
    cnt = Counter(norm)
    dups = [c for c, m in cnt.items() if m > 1]
    if dups:
        problems.append("%d clauses occur more than once" % len(dups))

    def var(i, c):
        return 4 * i + c + 1

    # the unit clauses: exactly three, positive, distinct points, distinct colours, a triangle
    units = [c for c in cnt if len(c) == 1]
    tri = None
    if len(units) != 3 or any(c[0] < 0 for c in units):
        problems.append("unit clauses: %r (need exactly three positive ones)" % (units[:6],))
    else:
        dec = sorted(((c[0] - 1) // 4, (c[0] - 1) % 4) for c in units)
        pts_ = [p for p, _ in dec]
        cols = [c for _, c in dec]
        tri = pts_
        info["unit_clauses"] = [{"point": p, "colour": c} for p, c in dec]
        if len(set(pts_)) != 3 or len(set(cols)) != 3:
            problems.append("unit clauses do not fix three distinct colours on three distinct points")
        a, b, c = pts_
        if not ((a, b) in edges and (a, c) in edges and (b, c) in edges):
            problems.append("unit-clause points %r are not a triangle of the graph" % (pts_,))
        if triangle_manifest is not None and sorted(triangle_manifest) != pts_:
            problems.append("unit-clause points %r differ from manifest triangle %r"
                            % (pts_, triangle_manifest))

    expected = set()
    for i in range(n):
        expected.add(tuple(var(i, c) for c in range(4)))
    for (u, v) in edges:
        for c in range(4):
            expected.add(tuple(sorted((-var(u, c), -var(v, c)))))
    for cl in units:
        expected.add(cl)
    got = set(cnt)
    missing = expected - got
    extra = got - expected
    if missing:
        problems.append("%d required clauses missing" % len(missing))
    if extra:
        problems.append("%d clauses not part of the 4-colouring formula" % len(extra))
    info.update({"expected_clauses": len(expected), "missing": len(missing), "extra": len(extra),
                 "examples_missing": sorted(missing)[:3], "examples_extra": sorted(extra)[:3],
                 "problems": problems})
    return (not problems), info


# ----------------------------------------------------------------------------- self-test


def selftest():
    import random
    rnd = random.Random(20261127)
    SQ = [math.sqrt(m) for m in RAD]

    def ev(c):
        return math.fsum(c[k] * SQ[k] for k in range(8))

    ok = True
    # identities
    s3, s5, s15, s11 = [[0] * 8 for _ in range(4)]
    s3[1] = 1; s5[2] = 1; s15[3] = 1; s11[4] = 1
    ok &= kmul(s3, s3) == [3, 0, 0, 0, 0, 0, 0, 0]
    ok &= kmul(s3, s5) == s15
    t = kmul(s15, kmul(s3, s11)); ok &= t == [0, 0, 0, 0, 0, 0, 3, 0]     # sqrt15*sqrt33 = 3 sqrt55
    s165 = [0] * 7 + [1]; ok &= kmul(s165, s165) == [165, 0, 0, 0, 0, 0, 0, 0]
    # random products against floats, commutativity, associativity
    for _ in range(300):
        a = [rnd.randint(-50, 50) for _ in range(8)]
        b = [rnd.randint(-50, 50) for _ in range(8)]
        c = [rnd.randint(-50, 50) for _ in range(8)]
        ab = kmul(a, b)
        ok &= ab == kmul(b, a)
        ok &= kmul(ab, c) == kmul(a, kmul(b, c))
        ok &= abs(ev(ab) - ev(a) * ev(b)) < 1e-9 * (1 + abs(ev(a) * ev(b)))
        s = ksign(a)
        fa = ev(a)
        if abs(fa) > 1e-6:
            ok &= s == (1 if fa > 0 else -1)
    # delicate signs: 10^k sqrt165 vs floor
    for k in range(1, 30):
        N = 10 ** k
        fl = isqrt(165 * N * N)
        ok &= ksign([-fl, 0, 0, 0, 0, 0, 0, N]) == 1
        ok &= ksign([-(fl + 1), 0, 0, 0, 0, 0, 0, N]) == -1
    ok &= ksign([0] * 8) == 0
    # known unit pair (1/2, sqrt3/2) - (0,0), and a non-unit pair
    p0 = (0,) * 16
    p1 = (48,) + (0,) * 7 + (0, 48) + (0,) * 6
    p2 = (48,) + (0,) * 7 + (0, 47) + (0,) * 6
    ok &= is_unit_pair(p0, p1) and not is_unit_pair(p0, p2)
    return bool(ok)


# ----------------------------------------------------------------------------- mutation tests


def mutation_tests(pts, cx, cy, r, edges, listed_set, col, nv, nc, clauses, tri_manifest, xs, ys):
    """Each corrupted copy must be REJECTED by the corresponding checker."""
    res = []
    n = len(pts)
    elist = sorted(edges)

    def rec(name, caught):
        res.append((name, bool(caught)))

    # points
    rec("duplicate a point", not check_distinct(list(pts) + [pts[0]])[0])
    a, b = elist[0]
    q = list(pts[b]); q[0] += 1
    rec("perturb an endpoint of an edge by 1/96 in x -> pair no longer unit",
        not is_unit_pair(pts[a], tuple(q)))
    # disk: farthest point against a radius just below / above its distance
    dist = [math.hypot(xs[i] - float(cx), ys[i] - float(cy)) for i in range(n)]
    far = max(range(n), key=lambda i: dist[i])
    r_small = Fraction(dist[far]) - Fraction(1, 10 ** 9)
    r_big = Fraction(dist[far]) + Fraction(1, 10 ** 9)
    rec("radius 1e-9 below the farthest point's distance -> rejected",
        not check_disk(pts, cx, cy, r_small, [far])[0])
    rec("control: radius 1e-9 above -> farthest point accepted",
        check_disk(pts, cx, cy, r_big, [far])[0])
    # control: at radii placed in gaps (> 1e-6) of the sorted float distances, the exact
    # test must count exactly as many points inside as the float distances do
    ds = sorted(dist)
    agree = True
    tested = 0
    for qf in (0.1, 0.3, 0.5, 0.7, 0.9, 0.97, 0.99, 0.999):
        k = int(qf * (n - 1))
        while k + 1 < n and ds[k + 1] - ds[k] <= 1e-6:
            k += 1
        if k + 1 >= n:
            continue
        rt = Fraction((ds[k] + ds[k + 1]) / 2)
        inside = sum(1 for i in range(n)
                     if check_disk(pts, cx, cy, rt, [i])[0])
        agree &= inside == k + 1
        tested += 1
    rec("control: exact inside-count equals float inside-count at %d intermediate radii" % tested,
        agree and tested > 0)
    # the point exactly on a circle: radius = distance to an exact unit neighbour, centre = point
    cxa = Fraction(0); cya = Fraction(0)
    # a point at exact distance 1 from a lattice-free centre: take centre = pts[a] if rational
    if all(t == 0 for t in pts[a][1:8]) and all(t == 0 for t in pts[a][9:16]):
        cxa, cya = Fraction(pts[a][0], 96), Fraction(pts[a][8], 96)
        rec("point on the boundary circle (distance exactly r) -> rejected",
            not check_disk(pts, cxa, cya, Fraction(1), [b])[0])
    # edges
    rec("drop one edge from edges.txt", not compare_edges(edges, listed_set - {elist[0]})[0])
    nonedge = next((0, j) for j in range(1, n) if (0, j) not in edges)
    rec("add a non-unit pair to edges.txt", not compare_edges(edges, listed_set | {nonedge})[0])
    rec("repeat a line of edges.txt",
        not check_edge_list(sorted(listed_set) + [elist[0]], n)[0])
    # colouring
    c2 = list(col); c2[b] = c2[a]
    rec("make an edge monochromatic", not check_colouring(c2, edges, n)[0])
    c3 = list(col); c3[0] = max(col) + 1
    # a sixth label only fails if it is new and the others already use 5 labels
    if len(set(col)) == 5:
        rec("introduce a sixth colour", not check_colouring(c3, edges, n)[0])
    # cnf
    cl = list(clauses)
    idx = next(i for i, c in enumerate(cl) if len(c) == 2)
    rec("drop one edge clause", not check_cnf(nv, nc - 1, cl[:idx] + cl[idx + 1:], n, edges,
                                              tri_manifest)[0])
    rec("add an at-most-one clause (-x_01 v -x_02)",
        not check_cnf(nv, nc + 1, cl + [(-1, -2)], n, edges, tri_manifest)[0])
    units = [i for i, c in enumerate(cl) if len(c) == 1]
    cl2 = list(cl)
    v0 = cl[units[0]][0]
    cl2[units[1]] = (4 * ((cl[units[1]][0] - 1) // 4) + (v0 - 1) % 4 + 1,)
    rec("two triangle points forced to the same colour",
        not check_cnf(nv, nc, cl2, n, edges, tri_manifest)[0])
    rec("drop an at-least-one clause",
        not check_cnf(nv, nc - 1, [c for c in cl if c != (1, 2, 3, 4)], n, edges, tri_manifest)[0])
    return res


# ----------------------------------------------------------------------------- main


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("bundle")
    ap.add_argument("--pure", action="store_true")
    ap.add_argument("--mutate", action="store_true")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args(argv)
    B = args.bundle
    T0 = time.time()
    results = {}

    def report(key, ok, info):
        results[key] = {"pass": bool(ok), "info": info}
        print("%-4s %s  %s" % (key, "PASS" if ok else "FAIL", json.dumps(info, default=str)))
        sys.stdout.flush()

    st = selftest()
    report("T0", st, {"field arithmetic / sign / unit-test self-test": st})

    with open(os.path.join(B, "manifest.json")) as f:
        man = json.load(f)

    # F0 integrity
    sh = man.get("sha256", {})
    mism = [fn for fn, h in sh.items()
            if not os.path.exists(os.path.join(B, fn)) or sha256_file(os.path.join(B, fn)) != h]
    report("F0", not mism and bool(sh), {"files_listed": len(sh), "mismatched_or_missing": mism})

    # P1 / P2
    pts, prob = load_points(os.path.join(B, "points.txt"))
    n = len(pts)
    report("P1", not prob and n > 0, {"points": n, "problems": prob[:5]})
    ok, info = check_distinct(pts)
    report("P2", ok, info)

    # D1
    d = man["disk"]
    cx, cy, r = Fraction(d["cx"]), Fraction(d["cy"]), Fraction(d["r"])
    t0 = time.time()
    ok, info = check_disk(pts, cx, cy, r)
    info["disk"] = "centre (%s, %s), radius %s" % (cx, cy, r)
    info["seconds"] = round(time.time() - t0, 2)
    # informational float margin
    xs_, ys_, _ = float_coords(pts)
    far = max(math.hypot(x - float(cx), y - float(cy)) for x, y in zip(xs_, ys_))
    info["max_float_distance_from_centre"] = far
    info["float_margin_r_minus_max"] = float(r) - far
    report("D1", ok, info)

    # E1 / E2
    listed, prob = load_edges(os.path.join(B, "edges.txt"))
    ok1, listed_set, info = check_edge_list(listed, n)
    info["problems"] = prob[:5]
    report("E1", ok1 and not prob, info)
    edges, xs, ys, cinfo = compute_edges(pts, use_numpy=not args.pure)
    ok, info = compare_edges(edges, listed_set)
    info.update(cinfo)
    report("E2", ok, info)

    # informational: compare with points_float.csv if present (not a check of anything exact)
    fcsv = os.path.join(B, "points_float.csv")
    if os.path.exists(fcsv):
        mx = 0.0
        with open(fcsv) as f:
            next(f)
            for line in f:
                i, x, y = line.strip().split(",")
                i = int(i)
                mx = max(mx, abs(float(x) - xs[i]), abs(float(y) - ys[i]))
        print("info points_float.csv max |difference| from coordinates computed here: %.3g" % mx)

    # C1
    col, prob = load_colouring(os.path.join(B, "colouring5.txt"))
    ok, info = check_colouring(col, edges, n)
    info["problems"] = prob
    if ok and info["distinct_labels"] <= 4:
        info["WARNING"] = "a proper colouring with <= 4 colours: the graph is 4-colourable"
    report("C1", ok and not prob, info)

    # S1
    nv, nc, clauses, prob = load_cnf(os.path.join(B, "graph4col.cnf"))
    tri_m = man.get("triangle")
    ok, info = check_cnf(nv, nc, clauses, n, edges, tri_m)
    info["parse_problems"] = prob
    report("S1", ok and not prob, info)

    # M1
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    want = {"points": n, "edges": len(edges), "min_degree": min(deg), "max_degree": max(deg)}
    got = {k: man.get(k) for k in want}
    cnfm = man.get("cnf", {})
    mm = {k: (got[k], want[k]) for k in want if got[k] != want[k]}
    if cnfm.get("variables") != nv:
        mm["cnf.variables"] = (cnfm.get("variables"), nv)
    if cnfm.get("clauses") != len(clauses):
        mm["cnf.clauses"] = (cnfm.get("clauses"), len(clauses))
    report("M1", not mm, {"computed": want, "mismatches": mm})

    all_ok = all(v["pass"] for v in results.values())

    mut_ok = True
    if args.mutate:
        res = mutation_tests(pts, cx, cy, r, edges, listed_set, col, nv, nc, clauses, tri_m, xs, ys)
        for name, caught in res:
            print("MUT  %s  %s" % ("as expected" if caught else "UNEXPECTED", name))
        mut_ok = all(c for _, c in res)
        results["MUT"] = {"pass": mut_ok, "info": {name: c for name, c in res}}

    print("total seconds: %.1f" % (time.time() - T0))
    print("RESULT: %s" % ("ALL CHECKS PASS" if all_ok and mut_ok else "SOME CHECK FAILED"))
    print("(not checked here: unsatisfiability of graph4col.cnf; if it is unsatisfiable, the checks "
          "above make the graph a 5-chromatic unit-distance graph strictly inside the stated disk)")
    if args.json:
        print(json.dumps(results, default=str))
    return 0 if (all_ok and mut_ok) else 1


if __name__ == "__main__":
    sys.exit(main())
