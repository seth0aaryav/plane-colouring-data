#!/bin/bash
# N4 certification: every certifier, the float cross-validation, then the negative controls.
# Each certifier prints a FAILED count.  Total runtime well under a minute; no job exceeds 15 s.
cd "$(dirname "$0")"
PY="${PYTHON:-python3} -I"
{
echo "=== N4 run $(date)"
echo "=== library self-test against 60-digit mpmath (validation only)"; $PY test_fxiv.py | tail -1
echo
echo "=== [A] Route A: sharp N4, kappa*, beta = 1/10, all |g| < 1/sqrt3 (analytic reduction + interval constants)"
$PY n4_analytic.py
echo
echo "=== [B] Route B: Taylor local lemma (|g| <= 0.03) + interval boxes (0.03 <= |g| <= 0.52), K = 2/5, no symmetry"
$PY n4_boxes.py
echo "=== [B'] Route B boxes on 0.005 <= |g| <= 0.52 for Route A's sharp claim (kappa*, beta = 1/10)"
$PY n4_boxes.py --kappa kstar --beta 1/10 --no-local --s0 1/200 --hmin-log2 20 | tail -5
echo
echo "=== [R8] referee R8's form: all vertices in D_R1, R1 = R* + 1e-3 (monotonicity), explicit witness margin"
$PY n4_boxes.py --R1-offset 1/1000 --bmax 9/20
$PY n4_boxes.py --R1-offset 1/1000 --bmax 9/20 --kappa kstar --beta 1/10 --no-local --s0 1/200 --hmin-log2 20 | tail -4
echo
echo "=== [C] equality case: certified R_II(centred) >= R* - 1e-9 (all colour-matched valid pairs, rhombus lemma)"
$PY n4_lower.py
echo "=== [C'] the closed form is the exact R_II: certified R_II(T) >= W(T) - 1e-9 at four non-centred T"
for G in 0,1/10 3/10,-1/10 -21/50,1/25 1/5,1/5; do echo "--- g = ($G)"; $PY n4_lower.py --g=$G --witness-gap 1/1000000000 | grep -E "closed-form|certified:|FAILED"; done
echo
echo
echo "=== NEGATIVE CONTROLS: each certifier run on a FALSE claim must report FAILED > 0"
echo "--- Route A, slope 0.5";                      $PY n4_analytic.py --kappa 1/2 | grep "FAIL"
echo "--- Route A, slope 0.4091 (> kappa*)";        $PY n4_analytic.py --kappa 4091/10000 --beta 0 | grep "FAIL"
echo "--- Route A, beta = 0.2";                     $PY n4_analytic.py --beta 1/5 | grep "FAIL"
echo "--- Route B, slope 0.5";                      $PY n4_boxes.py --kappa 1/2 | grep -E "need|refuted-at|FAILED"
echo "--- Route B, slope 0.41 (local lemma)";       $PY n4_boxes.py --kappa 41/100 | grep -E "need|FAILED"
echo "--- Route B, smax 0.62 > 1/sqrt3 (validity)"; $PY n4_boxes.py --smax 62/100 | grep -E "refuted-at|FAILED"
echo "--- Route B, R8 domain, slope 0.5";         $PY n4_boxes.py --R1-offset 1/1000 --kappa 1/2 | grep -E "refuted-at|FAILED"
echo "--- Route B, R8 domain, witness margin |b| < 0.1 (unattainable)"; $PY n4_boxes.py --R1-offset 1/1000 --bmax 1/10 | grep -E "refuted-at|FAILED"
echo "--- lower bound demanding R_II(centred) > R* + 1e-9"; $PY n4_lower.py --eps=-1/1000000000 --maxdepth 20 | grep -E "certified:|FAILED"
echo "=== FALSIFICATION (rigorous): the false claims are refuted by certified lower bounds on R_II itself"
echo "--- R_II <= R* - 0.5|g| at g = (0, 1/10)";     $PY n4_lower.py --g 0,1/10 --kappa 1/2 | grep -E "certified:|negative control|FAILED"
echo "--- R_II <= R* - 0.41|g| at g = (0, 1/1000)";  $PY n4_lower.py --g 0,1/1000 --kappa 41/100 | grep -E "certified:|negative control|FAILED"
echo "=== done $(date)"
} 2>&1 | tee output.txt
