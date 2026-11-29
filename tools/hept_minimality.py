"""
Vertex-criticality certificate (tools/minimality.py) for points in the heptagon field Q(e^{i pi/21}) (12 integers / 49):
tools/hept_shrink.py replaces udg's loader and exact edge finder with the heptagon-field versions, then
minimality.main() looks, for every vertex v, for an explicit 4-colouring of G - v (checked edge by edge and saved).
All found -> G is vertex-critical; a vertex with no 4-colouring of G - v would be removable.
Usage: python -I tools/hept_minimality.py POINTS.txt OUTDIR
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import hept_shrink   # noqa: F401  (patches udg.load_points / udg.unit_edges / udg.save_points for the heptagon field)
import minimality

if __name__ == "__main__":
    minimality.main()
