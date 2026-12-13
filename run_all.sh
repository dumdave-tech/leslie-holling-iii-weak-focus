#!/bin/sh
# Reproduces Theorems A, B, C (Leslie-Holling III, case B). Needs python3 with sympy, mpmath, python-flint (0.9).
set -e
PY=${PY:-python3}
for s in s1_genL2 s2_taylor s3_exactV s4_project_x2 s5_project_x3; do echo "== $s"; $PY $s.py; done
echo "== s6 low (Theorem A)"; $PY s6_cells_AB.py low
echo "== s6 high (Theorem B)"; $PY s6_cells_AB.py high
for s in s7_crit s8_crit_golden s9_resNM s10_project_C s11_cells_C s12_lagrange s13_lagrange_curve s14_lagrange_deg16 s15_checks s16_lc_check; do echo "== $s"; $PY $s.py; done
