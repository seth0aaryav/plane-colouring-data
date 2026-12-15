#!/bin/bash
# Run every certifier for r5 <= sqrt(1 - R* + R*^2) (each prints a FAILED count; witnesses are re-validated in
# floating point), then the negative controls, each of which must report FAILED > 0. Total runtime: a few minutes.
# Usage: PYTHON=python3.12 ./run_all.sh
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
echo "=== library self-test against 60-digit mpmath (validation only)"; $PY -I test_fxiv.py | tail -3
echo "=== local lemma at the centred triangle";      $PY -I local_cert.py --validate
echo "=== N3(a,b) away from the centre";             $PY -I n3ab_cert.py --validate
echo "=== N3(c) rim triples";                        $PY -I n3c_cert.py --validate
echo "=== N2 and cluster bounds";                    $PY -I n2_cert.py --validate
echo "=== N1";                                       $PY -I n1_cert.py --validate
echo "=== NEGATIVE CONTROLS (each must report FAILED > 0)"
echo "--- local lemma demanding derivative > 2.05";  $PY -I local_cert.py --bound 2.05 | tail -1
echo "--- N3(a,b) without the local square";         $PY -I n3ab_cert.py --no-skip | grep -v "failed box" | tail -2
echo "--- N2 with d0 = atan(0.047) = 2.69 deg";      $PY -I n2_cert.py --tau 47/1000 | grep "FAILED\|NEGATIVE" | head -2
echo "--- N1 demanding the crossing inside D_0.45";  $PY -I n1_cert.py --rad 0.45 | grep -v "^  failed" | tail -2
echo "--- N3(c) at R = 0.93 (superset known false)"; $PY -I n3c_cert.py --R 0.93 | grep -v "^  failed" | tail -2
echo "=== done"
