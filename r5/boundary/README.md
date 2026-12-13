# Finite precolouring certificates

From the repository root run

    python3 -I r5/boundary/verify.py

This uses only the Python standard library. It checks the exact edges of a
112-point forest and enumerates all choices of the four free labels in the
14-point template under the specified precolouring. The grid replay checks
the recorded forced steps and conflicts in five cases. The inputs are
[forest.json](forest.json) and [grids.jsonl.gz](grids.jsonl.gz).

These checks concern specific partial assignments. They do not rule out
unrestricted four-colourings.
