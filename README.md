# Smaller 5-chromatic unit-distance graphs in small disks

Certified point files and code by Aaryav Seth (2026).

This repository contains **19 distinct graphs in 21 open disks**. The smallest graph has
1,770 vertices. The smallest listed radius is 1.05, with 8,450 vertices.
The [table](#results) lists the open disk tested for each graph. It makes no claim
that a listed radius or vertex count is optimal.

| Evidence | Scope | How to check |
|---|---|---|
| Point files and stored 5-colourings | Exact geometry and an upper bound of five for every row | [Fast checks](#verify-it-yourself) |
| Recorded CaDiCaL and Kissat runs | Both solvers reported that four colours are impossible for the listed graphs | [Repeat the SAT runs](#repeat-the-sat-runs) |
| Lean proof with bundled LRAT data | Shukla's separate 773-vertex example only | [Lean replay](lean/README.md) |

The solver logs record past computations. A fresh solve or independent proof replay is
needed to check a lower bound. The two solvers share the same formula generator.
No external audit or peer review is claimed. [Audit guide](REPRODUCIBILITY.md).

Research drafts and unresolved experiments are [indexed separately](r5/RESEARCH.md).
**No graph in this table establishes a radius below one.**

![Vertex counts by disk radius for the listed results and earlier constructions](results/frontier.png)

## Results

Each [manifest row](results/HEADLINE.tsv) gives the exact centre, radius, point file and
stored colouring. These graphs have reported two-solver lower bounds and directly
checkable five-colour upper bounds.

| Open disk radius | Centre | Vertices | Edges | Point file |
|---|---|---|---|---|
| 117/100 = 1.17 | (0, 0) | **1,770** | 8,975 | `results/walk_1872_step_003_r1.1700_1770_points_core_of_1774.txt` |
| 23/20 = 1.15 | (0, 0) | **2,098** | 10,850 | `results/disk115_2098_points_core_of_2103.txt` |
| 23/20 = 1.15 (Shukla's own disk; induced subgraph of his G8168) | (7/16, -1693/5000) | **3,904** | 19,673 | `results/g8168_3904_points_core_of_3945.txt` |
| 114/100 = 1.14 | (0, 0) | **2,202** | 11,465 | `results/walk_2172_step_001_r1.1400_2202_points_core_of_2209.txt` |
| 1125/1000 = 1.125 | (0, 0) | **2,202** | 11,419 | `results/walk_1872_scout_step_003_r1.1250_2202_points_core_of_2208.txt` |
| 11125/10000 = 1.1125 | (0, 0) | **2,236** | 11,552 | `results/walk_1872_step_012_r1.1125_2236_points_core_of_2242.txt` |
| 111/100 = 1.11 | (-4/1000, 1/100) | **2,538** | 13,383 | `results/disk111shift_2538_points_core_of_2547.txt` |
| 11075/10000 = 1.1075 | (-0.009, 0.014) | **2,589** | 13,680 | `results/walkshift_step_002_r1.1075_c-0.0090_0.0140_2589_points_core_of_2607.txt` |
| 1105/1000 = 1.105 | (-0.012, 0.019) | **2,716** | 14,459 | `results/walkshift_step_003_r1.1050_c-0.0120_0.0190_2716_points_core_of_2724.txt` |
| 110/100 = 1.10 | (-12/1000, 15/1000) | **2,858** | 15,296 | `results/disk110shift_2858_points_core_of_2865.txt` |
| 10938/10000 = 1.0938 | (-0.017, 0.018) | **3,010** | 16,102 | `results/walkshift_step_009_r1.0938_c-0.0170_0.0180_3010_points_core_of_3052.txt` |
| 10926/10000 = 1.0926 | (-0.015, 0.016) | **3,095** | 16,566 | `results/walkshift3302_step_001_r1.0926_c-0.0150_0.0160_3095_points_core_of_3105.txt` |
| 109/100 = 1.09 | (-0.015, 0.016) | **3,900** | 21,893 | `results/disk109_3900_points_core_of_3960.txt` |
| 108/100 = 1.08 | (-0.017, 0.0155) | **4,789** | 27,211 | `results/leanwalk_r1.0725_4789_points.txt` |
| 1075/1000 = 1.075 | (-0.017, 0.0155) | **4,789** | 27,211 | `results/leanwalk_r1.0725_4789_points.txt` |
| 10725/10000 = 1.0725 | (-0.017, 0.0155) | **4,789** | 27,211 | `results/leanwalk_r1.0725_4789_points.txt` |
| 107/100 = 1.07 | (-0.0165, 0.013) | **5,431** | 31,309 | `results/leanwalk_r1.07_5431_points.txt` |
| 1065/1000 = 1.065 | (-0.0165, 0.013) | **7,533** | 44,714 | `results/leanwalk_r1.065_7533_points.txt` |
| 106/100 = 1.06 | (-0.0185, 0.01725) | **7,829** | 46,786 | `results/leanwalk_r1.06_7829_points.txt` |
| 1055/1000 = 1.055 | (-0.02475, 0.018) | **8,102** | 48,779 | `results/leanwalk_r1.055_8102_points.txt` |
| 105/100 = 1.05 | (-0.0315, 0.015) | **8,450** | 51,128 | `results/leanwalk_r1.05_8450_points.txt` |

The rows with radius 1.08, 1.075 and 1.0725 are the same graph: it lies strictly inside each of these open disks about its centre.

For comparison: Shukla (arXiv:2611.06269) gave 773, 5,713 and 8,168 vertices in open disks of radius 3/2, 5/4 and
23/20; for every radius between 1 and 1.15 the smallest earlier example we know of is the 31,171-vertex Polymath16
graph in a closed disk of radius 1. A graph in a disk also lies in every larger disk with the same centre.

Every row whose point file is named `*_core_of_*` comes from repeatedly keeping only the vertices used by a DRAT proof
checked by drat-trim (later steps use Kissat proofs of the formula with its vertices renumbered):

- 1.17: 1,851 -> 1,811 -> 1,799 -> 1,788 -> 1,778 -> 1,776 -> 1,774 -> 1,770
- 1.15: 2,172 -> 2,138 -> 2,136 (two vertices of degree 3 removed) -> 2,129 -> 2,106 -> 2,103 -> 2,098
- 1.14: 2,278 -> 2,250 -> 2,239 -> 2,220 -> 2,209 -> 2,202
- 1.105: 2,996 -> 2,951 -> 2,800 -> 2,758 -> 2,738 -> 2,730 -> 2,724 -> 2,716
- 1.10: 3,226 -> 3,131 -> 3,085 -> 2,969 -> 2,921 -> 2,895 -> 2,874 -> 2,865 -> 2,858
- 1.0938: 3,482 -> 3,302 -> 3,240 -> 3,111 -> 3,052 -> 3,010
- 1.0926: 3,550 -> 3,417 -> 3,354 -> 3,342 -> 3,215 -> 3,180 -> 3,147 -> 3,120 -> 3,105 -> 3,095

The final graph of each chain was checked separately. See the solver logs in
[results](results/) and the larger [frontier list](results/FRONTIER.tsv).

## Verify it yourself

Use CPython 3.12 in a virtual environment. From the repository root on macOS or Linux run

    python3.12 -m venv .venv
    . .venv/bin/activate
    python -m pip install -r requirements-check.txt
    make check

This runs the arithmetic and verifier tests, checks the files listed in
`CHECKSUMS.sha256`, compares the edge list with an exhaustive integer scan,
tests strict containment and checks every stored 5-colouring. It uses stable packages
and does not solve SAT. With no Make installed, run
`python -I -m unittest discover -s tests -v` and `python -I tools/verify_all.py --quick`.

For a short proof replay, [make lean](lean/README.md) checks the separate G773 example
with Lean 4.36.0. The compressed proof is included. This step needs no SAT solver. With the SAT packages installed, `make example` runs both solvers on G773.

## Repeat the SAT runs

    python -m pip install -r requirements-sat.txt
    make sat GRAPH=1
    make all-sat

The first target adds both solvers on one manifest row, numbered 1 through 21.
Budget about 30 minutes for the first row. The second checks all 21 placements and
solves once per distinct point file, which can take many hours. Results depend on
hardware. The SAT environment pins the original PySAT development build, which
bundles CaDiCaL 1.9.5 and Kissat 4.0.4. No global prerelease flag is needed.

See the [reproduction guide](REPRODUCIBILITY.md) for the trust assumptions,
third-party inputs, independent proof checking and build targets.

## The arithmetic structure of Parts' gadget

Parts' gadget 4H4 lives in the field Q(√−3, √33), where 2 splits into two primes with residue field F₄. Reduction
modulo either prime is an exact 4-colouring, and shifting it by a constant on cosets of a sublattice (index 8) gives a
finite family of "flip colourings". The [structure notes](structure/README.md) describe the solver checks and hypotheses for these separate results.

- **All 4-colourings of Parts' lattice.** The lattice M spanned by the 54 unit vectors of H4 has exactly **9120**
  4-colourings, namely the flip colourings; every one is invariant under translation by 8M, and the 54 vectors are all
  the unit vectors in M. Two points of M share a colour in every 4-colouring exactly when their difference lies in 8M.
  The same 9120 colourings are all the 4-colourings of every larger span M_m (m ≥ 2) and of the Polymath16 ring
  Z[ω, ω₃]; this gives a checked proof of a count found by computer by T. Hubai (Polymath16, 2018).
- **Rigidity threshold.** The Moser lattice (span of 1, ω, ω₃, ωω₃) has uncountably many 4-colourings, while the Moser
  lattice together with its mirror image (30 unit vectors) has exactly the 9120; the certificate is a ball of 3,451 points.
- **Local rigidity.** In every 4-colouring of 3H4 (23,083 points) the whole of 2H4 is coloured by a flip colouring.
- **A 13-point hypothesis for r5 < 1.** For a window of ten consecutive circle points (from −33.6° to 26.4°), no
  4-colouring that is flip on 16 explicit points separates Parts' pair, and no proper subset of these 16 points
  suffices; for the ten circle points from 187.1° to 247.1°, 14 points suffice (`structure/flip14/`), and for the
  sixteen circle points from 129.7° to 232.9° (an arc of 103.2°), 13 points suffice (`structure/flip13/`; CaDiCaL,
  Kissat, drat-trim, minimal with checked models; a scan of all windows of 10 to 16 points found nothing smaller). So
  r5 < 1 would follow from one finite statement: every 4-colouring of the open gadget is flip on these 13 points. Only 12 points of the open gadget (the points of 8M at distance at least 1/2 from the centre) can ever be
  forced to share the centre's colour.

Scripts, formulas, solver logs and proof checks: `structure/README.md`, `structure/classify/`, `structure/flip16/`,
`structure/windows/`.

## Other research

[Research status and limitations](r5/RESEARCH.md) covers the theoretical draft,
mirror experiments and negative findings for Parts' gadget. They are outside the
headline verification path.

## Point files

One point per line, 16 integers `a_0 ... a_15`, with coordinates in Q(√3, √5, √11):

    x = (a_0 + a_1 √3 + a_2 √5 + a_3 √15 + a_4 √11 + a_5 √33 + a_6 √55 + a_7 √165) / 96
    y = (a_8 + a_9 √3 + ... + a_15 √165) / 96

(the format of Shukla's graphs; see `tools/udg.py`).

## Checking a graph

    python -I tools/certify.py results/disk115_2098_points_core_of_2103.txt 0 0 23/20 --solvers cadical195 kissat404

`tools/certify.py` starts from the point file only: it checks that the points are distinct and strictly inside the
open disk, finds all pairs at distance exactly 1, runs a fresh SAT solve per solver (each must report
unsatisfiable), and finds and checks a 5-colouring. The centre and radius arguments are exact rationals, as in the
table. On a laptop each solver took 11 to 48 minutes for the graphs with about 2,000 vertices, about an hour for the
5,287-vertex graph and up to about five hours for the 7,097-vertex graph `results/disk108_7097_points.txt` (the times are in the logs).
`--cnf out.cnf` also writes the 4-colouring formula, to re-check with any other solver and proof checker.

## Optional search tools

Install `requirements.txt` for the solver and plotting environment.
`make native` builds TabuCol and a checksum-pinned drat-trim with a C compiler.
`make seeds` retrieves the third-party inputs. Both download steps use curl.
See [reproducibility](REPRODUCIBILITY.md) for paths and caveats.

## Main tools

- `tools/udg.py` - exact arithmetic in Q(√3, √5, √11) (unit vectors, edges, disk membership).
- `tools/certify.py` - the independent two-solver certifier used for every result.
- `tools/verify_all.py` - re-checks everything in the results table (checksums, exact structure, 5-colourings,
  and optionally both solvers); `tools/write_cnf.py` writes a graph's 4-colouring formula exactly as certify.py
  builds it; `tools/plot_frontier.py` draws `results/frontier.png`.
- `tools/radius_walk.py`, `tools/radius_walk_shift.py` - the radius walk: shrink the disk in small steps and
  regrow from the previous graph (the second re-chooses the centre at each step).
- `tools/cegar_disk.py` - grows a point set in a disk along given unit vectors, adding points that block the
  solver's current 4-colouring, until no 4-colouring exists.
- `tools/shrink.py`, `tools/radius_shrink.py` - shrink a graph by unsatisfiable cores and vertex deletion, or by
  deleting points on the enclosing circle; `tools/drat_check.py` - proof cores from checked DRAT proofs.
- `tools/fastcrit.py`, `tools/crit_verify.py` - vertex-criticality certificates and their independent check.
- `tools/cyclo.py`, `tools/hept_*.py`, `tools/compfield.py` - the heptagon field Q(e^{iπ/21}) of Heule and
  Przybocki and the compositum with Shukla's field.
- `tools/check_mono_colouring.py` - checks a colouring of a gadget on its complete unit-distance graph (edges found
  from scratch and proved complete); `tools/full_open_gadget.py` - builds nHm inside the open unit disk;
  `tools/verify_k21.py` - exact check of a graph in deNeve's .k21 format against his edge list and CNF.

## Third-party data

Run `make seeds` to obtain Shukla's G773, G5713 and G8168 with their colourings
from [arXiv:2611.06269v1](https://arxiv.org/abs/2611.06269v1), and Heule and
Przybocki's [G449](https://github.com/bprzybocki/G449) from a pinned revision.
The fetched data retain their original terms. They are optional for the headline checks.

For Lean, `lean/g773/points.txt` is Shukla's 773-point graph G773 (from arXiv:2611.06269), used by the Lean proof.
It is his data and is not covered by this repository's licence.

## Licence

Code (the Python tools, `tools/tabucol.c` and the Lean files): MIT, see `LICENSE`. Data (`results/`,
`lean/g773/edges.txt`): CC BY 4.0, see `LICENSE-DATA`. Shukla's G773 points are excluded, as above. Many graphs in
`results/` were grown from points of Shukla's graphs, so please also cite arXiv:2611.06269 when you use them.

## Citing

Please cite this repository (metadata in `CITATION.cff`; GitHub's *Cite this repository* button gives APA and BibTeX):

    @misc{seth2026smalldisks,
      author       = {Aaryav Seth},
      title        = {Smaller 5-chromatic unit-distance graphs in small disks: certified point files and tools},
      year         = {2026},
      howpublished = {\url{https://github.com/seth0aaryav/plane-colouring-data}}
    }

and, for graphs grown from his, C. Shukla, arXiv:2611.06269.
