# Lean-checked: the plane is not 4-colourable (via Shukla's G773)

`G773.lean` proves `plane_not_4_colourable`: for every map `col` from points (exact coordinates) to 4 colours,
some edge of Shukla's 773-point unit-distance graph has both ends the same colour and length exactly 1.

- `Colouring.lean`: the colouring formula and the bridge "unsatisfiable => no proper 4-colouring", including the
  colour-relabelling argument for a fixed triangle; exact arithmetic in Q(sqrt3, sqrt5, sqrt11) (`sqNum`).
- `G773Data.lean`: points and edges, read from `g773/points.txt` and `g773/edges.txt`.
- The unsatisfiability proof is CaDiCaL 1.9.5's DRAT proof, converted to LRAT by drat-trim and renumbered by
  `renumber_lrat.py`; Lean re-checks it with the verified checker `Std.Tactic.BVDecide.LRAT.check_sound`.
- `TestK5.lean` / `TestK5bad.lean`: the pipeline on K5; a proof with its last step removed is rejected.

Check (Lean 4.36): `lean -o Colouring.olean Colouring.lean; lean -o G773Data.olean $PWD/G773Data.lean;`
`LEAN_PATH="$(lean --print-prefix)/lib/lean:$PWD" lean $PWD/G773.lean` (about 15 s, 1.2 GB).
Axioms: propext, Classical.choice, Quot.sound and the native_decide evaluations (as for `bv_decide`).

The 136 MB proof file `g773/g773_r.lrat` is not in git (too large); rebuild it from the repository root with

    python -I lean/make_cnf.py lean/g773/points.txt lean/g773/g773_fix fix
    third_party/bin/drat-trim lean/g773/g773_fix.cnf lean/g773/g773_fix.drat -L lean/g773/g773_fix.lrat
    python -I lean/renumber_lrat.py lean/g773/g773_fix.cnf lean/g773/g773_fix.lrat lean/g773/g773_r.lrat

(`make_cnf.py` also writes `g773_fix.edges`, which should equal `g773/edges.txt`.)

`g773/points.txt` is Shukla's 773-point graph G773 (ancillary files of arXiv:2611.06269), included here because
the proof needs it; it is his data, not covered by this repository's licence.
