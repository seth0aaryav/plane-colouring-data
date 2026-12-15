# Interval certificates for r5 ≤ sqrt(1 - R* + R*²)

These certificates cover every R in (R_T, 0.9416468] at once, where R_T = sqrt(1 - R* + R*²). They check:
- the numerical facts N1, N2 (with the two cluster bounds for nested families) and N3 of [../README.md](../README.md);
- a local lemma at the centred unit triangle.

All certified quantities use `fxiv.py`: exact integer fixed-point intervals with outward rounding, arctangent and
arccosine with proven remainder bounds, and no floating point. Floating point is used only to re-validate the
certified witnesses.

| Script | Certifies |
|---|---|
| `n1_cert.py` | N1 |
| `n2_cert.py` | N2: nested rim pairs are less than atan(0.049) = 2.805° apart; also the cluster bounds |
| `n3c_cert.py` | N3 for any three points with radii in [r+, R] |
| `n3ab_cert.py` | N3 for unit triangles with centre g, \|g\|∞ > 1/16, using test circles of radius below R* |
| `local_cert.py` | The local lemma for \|g\|∞ ≤ 1/16 and ρ in [R*, R* + 2⁻¹⁰]: a lower bound on the directional derivative of the largest free arc, the ordering of the cuts, and the exact identity V(0, R*) = c(R*) in Q(sqrt3) |
| `geom.py`, `fxiv.py` | Shared geometry and the interval library |
| `test_fxiv.py` | Validates the library against 60-digit mpmath |

`run_all.sh` runs everything, then five negative controls, each of which must fail; that takes about 6 minutes.
`output.txt` is its output: every certifier reports `FAILED = 0` and every control fails.

    PYTHON=python3.12 ./run_all.sh
