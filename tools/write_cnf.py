"""
Write the 4-colouring formula of a point file exactly as tools/certify.py builds it (same functions of tools/udg.py:
exact unit-distance edges, the same fixed triangle), without solving. Used to produce checked DRAT proofs with
tools/drat_check.py.
Usage: python -I tools/write_cnf.py graph_points.txt out.cnf
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import udg


def main():
    A = udg.load_points(sys.argv[1]); n = len(A)
    E = udg.unit_edges(A); adj = udg.adjacency(n, E)
    tri = udg.best_triangle(adj); cnf4 = udg.colouring_cnf(n, E, 4, tri)
    with open(sys.argv[2], "w") as f:
        f.write(f"p cnf {n * 4} {len(cnf4)}\n")
        for c in cnf4:
            f.write(" ".join(map(str, c)) + " 0\n")
    print(f"wrote {sys.argv[2]}: {n} points, {len(E)} edges, {n * 4} variables, {len(cnf4)} clauses; triangle {tri} fixed")


if __name__ == "__main__":
    main()
