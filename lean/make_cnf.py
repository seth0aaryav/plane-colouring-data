"""Write the 4-colouring formula of a point file (one triangle fixed with "fix"), its edge list, and CaDiCaL 1.9.5's
DRAT proof. Run from the repository root:
    python -I lean/make_cnf.py lean/g773/points.txt lean/g773/g773_fix fix"""
import sys, time, os; sys.path.insert(0, 'tools')
import udg
from pysat.formula import CNF
from pysat.solvers import Cadical195
pts, out, fix = sys.argv[1], sys.argv[2], sys.argv[3] == 'fix'
A = udg.load_points(pts); E = udg.unit_edges(A); n = len(A); K = 4
var = lambda v, c: K * v + c + 1
cl = [[var(v, c) for c in range(K)] for v in range(n)] + [[-var(i, c), -var(j, c)] for i, j in E for c in range(K)]
if fix:
    tri = udg.best_triangle(udg.adjacency(n, E)); cl += [[var(v, c)] for c, v in enumerate(tri)]; print('triangle', tri)
CNF(from_clauses=cl).to_file(out + '.cnf')
open(out + '.edges', 'w').write('\n'.join(f'{i} {j}' for i, j in E) + '\n')
t = time.time(); s = Cadical195(bootstrap_with=cl, with_proof=True); sat = s.solve()
prf = s.get_proof(); s.delete()
open(out + '.drat', 'w').write('\n'.join(prf) + '\n')
print(n, 'points', len(E), 'edges', len(cl), 'clauses; sat =', sat, f'({time.time()-t:.0f}s); proof lines', len(prf), 'bytes', os.path.getsize(out + '.drat'))
