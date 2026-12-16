#!/bin/bash
# Certification of (dagger) / R8's (dagger*) -- run every certifier, the validations, then the negative controls.
# Each certifier prints a FAILED count (0 = certified).  Total runtime: well under a minute.
cd "$(dirname "$0")"
PY="${PYTHON:-python3} -I"
{
echo "=== DAGGER run $(date)"
echo "=== fxiv library self-test against 60-digit mpmath (validation only)"; $PY test_fxiv.py | tail -1
echo "=== derivative formulas vs 50-digit finite differences (validation only)"; $PY validate_derivs.py | tail -1
echo "=== [MAIN] (dagger*) on (R*, R*+1e-3]: exact values at R*, corner lemmas, boxes elsewhere"
$PY cert_local.py --validate
echo "=== [ROBUSTNESS] same on (R*, R*+1e-2] with N1 width 0.05 (independent parameters)"
$PY cert_local.py --delta 1/100 --nsub 16 --eta1 1/20 | grep -E "smallest|CONCLUSION|FAILED ="
echo "=== [EXTRA, not needed by monotonicity] (dagger*) on [R*+1e-3, R_T] by direct boxes"
$PY cert_bulk.py --validate | tail -5
echo "=== [EXTRA] W2 and separation bounds, numerical confirmation of R8 Lemmas W2', N, X"
$PY cert_w2sep.py
echo "=== brute force in the original pair space (validation of the reduction, not part of the proof)"
$PY validate_reduction.py | tail -10
echo "=== NEGATIVE CONTROLS (each must report FAILED > 0)"
echo "--- bulk on R in [R*-2e-4, R*-1e-4], below R*";     $PY cert_bulk.py --Rrange -2/10000 -1/10000 | grep "FAILED ="
echo "--- bulk with Lemma W dropped (visible arc only)";   $PY cert_bulk.py --no-window | grep "FAILED ="
echo "--- bulk demanding Hhat > F2(R_lo) + 1 deg";         $PY cert_bulk.py --demand 1 | grep "FAILED ="
echo "--- local demanding f+_x > 1.2 (true min ~1.0)";     $PY cert_local.py --bound-fx 6/5 | grep "FAILED ="
echo "--- local demanding g2' < -4 (true max ~-3.0)";      $PY cert_local.py --bound-g2 -4 | grep "FAILED ="
echo "--- local demanding K' < -1.5 (true max ~-1.1)";     $PY cert_local.py --bound-K -3/2 | grep "FAILED ="
echo "--- local with N1 of width 0.2 (K' changes sign)";   $PY cert_local.py --eta1 1/5 | grep "FAILED ="
echo "--- local without the corner lemmas";                $PY cert_local.py --no-corners | grep "FAILED ="
echo "--- W2 demanding Q < r_-^2 - 1e-3 (false: = r_-^2)"; $PY cert_w2sep.py --w2-bound | grep "FAILED ="
echo "--- separation demanding theta <= 35 deg (sup 35.104)"; $PY cert_w2sep.py --theta 35 | grep "FAILED ="
echo "=== done $(date)"
} 2>&1 | tee output.txt
