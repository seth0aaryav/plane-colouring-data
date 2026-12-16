#!/bin/bash
# C3 second check of (dagger*) on (R*, R*+1e-3].  Each step < 2 min; prints FAILED counts.
cd "$(dirname "$0")"
P="${PYTHON:-python3} -I"
{
echo "== c3_cert.py (own certificate) =="; $P c3_cert.py; echo "exit=$?"
echo "== c3_symbolic.py (sympy check of the first certificate's formulas) =="; $P c3_symbolic.py
echo "== c3_neg.py (negative controls, calibration, float cross-checks) =="; $P c3_neg.py | grep -v "^\[C[0-4]\|^R\* in\|^beta ranges\|^   =>\|^\[info\]\|^SUMMARY\|^TOTAL\|^(dagger"
} 2>&1 | tee output.txt
