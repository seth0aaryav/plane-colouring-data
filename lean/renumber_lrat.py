"""Renumber an LRAT proof so that added clauses get consecutive ids m+1, m+2, ... (m = clauses in the CNF), as
Lean's Std LRAT checker expects (it appends each new clause at the end). Hints and deletions are mapped too.
Usage: python renumber_lrat.py formula.cnf in.lrat out.lrat"""
import sys
cnf, src, dst = sys.argv[1:4]
m = next(int(l.split()[3]) for l in open(cnf) if l.startswith('p '))
ids = {i: i for i in range(1, m + 1)}; nxt = m + 1; out = []
for line in open(src):
    t = line.split()
    if not t:
        continue
    if t[1] == 'd':
        dl = [ids[int(x)] for x in t[2:-1] if int(x) in ids]
        if dl:
            out.append(f"{nxt - 1} d {' '.join(map(str, dl))} 0")
        continue
    old = int(t[0]); z = t.index('0', 1)
    lits = t[1:z]; hints = t[z + 1:-1]
    mh = []
    for h in hints:
        h = int(h)
        mh.append(str(ids[h]) if h > 0 else str(-ids[-h]))
    ids[old] = nxt
    out.append(f"{nxt} {' '.join(lits)} {'0 ' if lits else '0 '}{' '.join(mh)} 0".replace('  ', ' '))
    nxt += 1
open(dst, 'w').write('\n'.join(out) + '\n')
print(f"{len(out)} lines; clause ids {m + 1}..{nxt - 1}")
