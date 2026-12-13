# How to audit a result

Run these commands in the root of a clean checkout. Use CPython 3.12 on
macOS or Linux. Each target can be run on its own. The two verification
paths for G773 are separate from the headline graphs.

| Task | Command | Requirements | What success means |
|---|---|---|---|
| Arithmetic and verifier regression tests | `make test` | `requirements-check.txt` | Known examples, rejection cases and solver handling behave as expected |
| Check the table | `make quick` | `requirements-check.txt` | File integrity, exact edges, strict open disk bounds and proper five-colourings |
| Check the Lean proof of G773 | `make lean` | Python and Lean 4.36.0 | The listed unit edges admit no four-colouring |
| Try both solvers on G773 | `make example` | `requirements-sat.txt` | Both solvers report UNSAT for four colours and a five-colouring is checked |
| Certify a specific row | `make sat GRAPH=1` | `requirements-sat.txt` | The table checks and both solver runs for the specified row pass |
| Recompute all lower bounds | `make all-sat` | `requirements-sat.txt` | Every row checked, both solvers for each of 19 point files |

## Environment

    python3.12 -m venv .venv
    . .venv/bin/activate
    python -m pip install -r requirements-check.txt
    make check

Use `make PYTHON=.venv/bin/python check` to choose an interpreter explicitly.
For SAT, install `python -m pip install -r requirements-sat.txt` in that environment.
The solver build is pinned to reproduce the recorded engines. The default checks
have no dependency on PySAT. For optional plotting and search tools install
`requirements.txt`. GitHub Actions runs tests, quick checks and the TabuCol
build on pushes and pull requests. A manual dispatch with a row number can run
both solvers on that row. The job limit is six hours. A timeout is inconclusive.

## Trust and runtime

The [manifest](results/HEADLINE.tsv) has one row per placement. Rows 14–16 share
a point file. They have distinct radius tests and exactly the same SAT instance.
`make quick` checks SHA-256 for listed files, then recomputes all 21 placements.
A digest guards against accidental changes. It does not authenticate the author
or validate a mathematical claim.

[udg.py](tools/udg.py) uses a floating-point shortlist and decides candidate
distances in the integer basis. [check_edges.py](tools/check_edges.py) separately
scans every pair on an integer grid with outward error bounds. Both call the
same exact squared-distance routine. The integer scan fails closed if the
grid or its error bound cannot accommodate the coordinates. Strict disk
containment uses rational enclosures. The stored labels establish an upper
bound of five. This path can run in seconds on a modern laptop.

The lower bound needs an additional check. CaDiCaL and Kissat use the same CNF
generator. Each vertex receives at least one colour, adjacent vertices cannot
share a colour, and a triangle is fixed by colour permutation when available.
If a satisfying assignment selected multiple colours at a vertex, keeping one
would still give a proper colouring. The plain formula and a checked DRAT
derivation for row 1 can be generated with

    make drat-trim
    python -I tools/write_cnf.py results/walk_1872_step_003_r1.1700_1770_points_core_of_1774.txt row1.cnf
    python -I tools/drat_check.py row1.cnf --proof-dir third_party/proofs

Check the final verifier output for success. DRAT checking tests the formula,
so the geometry and encoding still need review. Full proofs for all headline
graphs are not bundled. The recorded logs give hardware-dependent timings.
A fresh pair of solves can take about 30 minutes for row 1, and individual
larger jobs can take hours. For a short end-to-end example run `make example`
on G773 or [replay its Lean certificate](lean/README.md).

## Search inputs

    make seeds
    make native

These optional targets use curl over HTTPS. Native builds also require a C
compiler. [fetch_inputs.py](tools/fetch_inputs.py) checks the SHA-256 digests,
reuses verified files in `third_party/downloads/`, and refuses to replace
differing data. To work offline, populate that directory with the three named
files from the URLs below before running the targets.

| Cache file | Input and destination |
|---|---|
| [shukla.tar.gz](https://arxiv.org/src/2611.06269v1) | G773, G5713, G8168 and their colourings under `data/shukla_2611.06269/anc/` |
| [G449.k21](https://raw.githubusercontent.com/bprzybocki/G449/125bfda97ed1d336f84694de04dedcfb349c5164/G449.k21) | Heule–Przybocki graph and converted `g449_exact_points.txt` under `data/heule_przybocki_2611.28518/` |
| [drat-trim.c](https://raw.githubusercontent.com/marijnheule/drat-trim/2e3b2dc0ecf938addbd779d42877b6ed69d9a985/drat-trim.c) | `make drat-trim` builds `third_party/bin/drat-trim` |

The G449 conversion preserves upstream row order. This order can differ from
older runs on the same set of points. Historical growth trajectories depend
on vertex order, random seeds, solver versions and time budgets. Retrieving
the seed graphs alone does not guarantee identical intermediate graphs.
`make tabucol` compiles the local C source to `tools/tabucol` without a download.
The two builds together are `make native`.

## Reporting an independent check

Record the commit hash, OS and CPU, Python and dependency versions, row
number, command, exit status and final output. For a discrepancy include the
first failing file, edge or solver result. A rerun by the project maintainer
is distinct from an external audit. No external review is claimed here.
