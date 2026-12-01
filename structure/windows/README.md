# Windows of circle points: the flip half (Theorem 8 of the paper)

Notation as in `structure/README.md` and `r5/README.md`. O is the open gadget (the 31,585 points of 4H4 strictly inside
the unit circle), p0 = (0,0), p1 = (8/9,0). The ring of a circle point is its set of 16 neighbours in O. A colouring of O is
flip on a set Q if, for one prime w in {P1, P2}, one c in F4* and one permutation s of the colours, on Q n C it agrees with
v -> s(v mod w) or with v -> s(v mod w + c), for every component C of the residue-c subgraph of O.

Each formula below says: "the points of Q, the circle points of the window and the centre are properly 4-coloured (all
unit-distance edges among them), the colouring is flip on Q, and p0 and p1 get different colours". Every formula is a
subset of the clauses of the same statement for the whole graph O + window, so its unsatisfiability proves the statement.

| File | Window | Q |
|---|---|---|
| `A_small_W10.cnf.gz` | the 10 circle points from -33.6 to 26.4 degrees | their rings + p1 (161 points) |
| `A_small_W10b.cnf.gz` | the 10 circle points from 7.1 to 67.1 degrees | their rings + p1 |
| `A_small_WA_allrings.cnf.gz` | the 27 circle points from -52.9 to 120.0 degrees | the rings of all 54 circle points + p1 |
| `A_small_WA_srings.cnf.gz` | the same 27 circle points | their own rings + p1 |

Each is unsatisfiable according to CaDiCaL 1.9.5 and Kissat 4.0.4, and drat-trim verified CaDiCaL's DRAT proof
(`*_drat.txt`, each ending in `s VERIFIED`). To re-check one:

    gunzip -k A_small_W10.cnf.gz && python -I ../../tools/drat_check.py A_small_W10.cnf
