"""clash_closed_form_parallel.py : clash_closed_form.py split over several cores. The module clash_closed_form.py of this
folder is imported unchanged; only its loop over tile pairs is run in chunks.

  python clash_closed_form_parallel.py work file.six k n out.txt   pairs k, k+n, k+2n, ... (the same order and kernels as --both)
  python clash_closed_form_parallel.py sum file.six out1.txt ...   checks every pair is there once, sums, symmetry check, p, 1/p, M

A pair's integral is written with arb's own str (a decimal ball that contains the computed ball) and read back
with arb(), which encloses the decimal ball, so the sum stays rigorous.
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import clash_closed_form as C
from flint import arb, ctx

PREC = 256


def work(path, k, n, out):
    ctx.prec = PREC
    D, U, W, perm, polys = C.load(path)
    pairs, R = C.tile_pairs(D, U, W, perm, polys)
    t0 = time.time()
    with open(out, 'w') as f:
        f.write('file %s prec %d shift range %s candidate tile pairs %d chunk %d of %d\n' % (path, PREC, R, len(pairs), k, n))
        for q, (a, b, i, j) in enumerate(pairs):
            if q % n != k:
                continue
            P = polys[a][1]
            sx = i * U[0] + j * W[0]
            sy = i * U[1] + j * W[1]
            Q = [(x + sx, y + sy) for (x, y) in polys[b][1]]
            selfp = b == a and i == 0 and j == 0
            res = {}
            modes = ['out'] if selfp else ['in', 'out']
            for mode in modes:
                try:
                    res[mode] = C.pair_integral(P, Q, D, mode)
                except C.OriginInside:
                    if 'out' not in modes:
                        res['out'] = C.pair_integral(P, Q, D, 'out')
            use = 'in' if 'in' in res else 'out'
            val = res[use][0]
            ov = 'none'
            if len(res) == 2:
                ov = str(res['out'][0].overlaps(res['in'][0]))
            f.write('PAIR %d %d %d %d %s | %s | cand %d nonzero %d parallel %d | both-overlap %s\n' % (
                a, b, i, j, use, val.str(60, radius=True), res[use][1], res[use][2], res[use][3], ov))
            f.flush()
        f.write('DONE %.1f s\n' % (time.time() - t0))


def total(path, outs):
    ctx.prec = PREC
    D, U, W, perm, polys = C.load(path)
    pairs, R = C.tile_pairs(D, U, W, perm, polys)
    rows, bad_overlap, done = {}, 0, 0
    for o in outs:
        for l in open(o):
            if l.startswith('DONE'):
                done += 1
            if not l.startswith('PAIR'):
                continue
            t = l.split()
            key = (int(t[1]), int(t[2]), int(t[3]), int(t[4]))
            s = l.split('|')[1].strip()
            if key in rows:
                print('pair twice:', key); return
            rows[key] = arb(s)
            if l.strip().endswith('both-overlap False'):
                bad_overlap += 1
    want = set(tuple(p) for p in pairs)
    print('file', path, ' chunks', len(outs), 'finished', done, ' pairs', len(rows), 'of', len(want),
          ' missing', len(want - set(rows)), ' extra', len(set(rows) - want), ' in/out kernels disagree:', bad_overlap)
    if set(rows) != want or done != len(outs):
        print('INCOMPLETE'); return
    tot = arb(0)
    for p in pairs:
        tot += rows[tuple(p)]
    bad = 0
    for (k, k2, i, j), v in rows.items():
        o = rows.get((k2, k, -i, -j))
        if o is None or not v.overlaps(o):
            bad += 1
    det = U[0] * W[1] - U[1] * W[0]
    cell = C.A(abs(det)) / (D * D)
    p = tot / (2 * arb.pi() * cell)
    print('symmetry check I(P,Q+s) vs I(Q,P-s): mismatches =', bad, 'of', len(rows))
    print('p =', p.str(30))
    print('enclosure lower end >=', p.lower().str(25), '  upper end <=', p.upper().str(25))
    inv = 1 / p
    M = inv.lower().floor().unique_fmpz()
    print('1/p =', inv.str(25), '  largest M with M*hi < 1 (hi = upper end):', M)
    if M is not None:
        M = int(M)
        print('   check M*p < 1:', bool(p * M < 1), '  (M+1)*p > 1 certain?', bool(p * (M + 1) > 1))


if __name__ == '__main__':
    if sys.argv[1] == 'work':
        work(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
    else:
        total(sys.argv[2], sys.argv[3:])
