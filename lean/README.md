# Lean replay for Shukla's G773

The Lean files concern one graph with 773 vertices and 3,817 listed unit edges.
This proof is separate from the [headline table](../results/HEADLINE.tsv),
the proposed radius bound and all mirror experiments.

## Replay from a clean checkout

Install [Lean with elan](https://lean-lang.org/install/) and Python 3.12.
The included `lean-toolchain` selects Lean 4.36.0. From the repository root run

    make lean

The equivalent command is `python3 -I lean/check.py`. The checker expands the
bundled [compressed LRAT file](g773/g773_r.lrat.gz) into a temporary directory,
checks its uncompressed SHA-256, compiles both supporting modules, checks a
positive K5 example, requires rejection of a truncated proof, and runs
[G773.lean](G773.lean). It never needs PySAT or drat-trim. Allow a few hundred
megabytes of temporary disk space and approximately 1.2 GB of memory.
The first elan run may need to download the pinned toolchain.

## Scope and trust

`Colouring.lean` relates the four-colour CNF to proper colouring, including
fixing a triangle by permuting labels. `G773Data.lean` reads the points and
edges. `G773.lean` checks listed edges at unit distance in the integer basis
and checks unsatisfiability via the Lean standard library LRAT checker.
The theorem quantifies over colourings of the encoded coordinates. Interpreting
the integer basis in the real plane is an external mathematical step.
The proof trusts Lean and the native evaluations used by `native_decide`.
The command prints the axioms for inspection. The solver and DRAT converter
are outside the replay's trust assumptions.

## Optional regeneration

To reproduce the proof generation separately, install `requirements-sat.txt`
and run the following commands from the repository root.

    make drat-trim
    python -I lean/make_cnf.py lean/g773/points.txt lean/g773/g773_fix fix
    cmp lean/g773/g773_fix.edges lean/g773/edges.txt
    third_party/bin/drat-trim lean/g773/g773_fix.cnf lean/g773/g773_fix.drat -L lean/g773/g773_fix.lrat
    python -I lean/renumber_lrat.py lean/g773/g773_fix.cnf lean/g773/g773_fix.lrat lean/g773/g773_r.lrat
    gzip -dc lean/g773/g773_r.lrat.gz | cmp - lean/g773/g773_r.lrat

A different solver trace may still be valid but will differ byte for byte.
`make lean` always uses the committed gzip file. The points are Shukla's
[G773](https://arxiv.org/abs/2611.06269) and are excluded from the project licence.
