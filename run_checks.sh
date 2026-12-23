#!/bin/bash
# The checks that take minutes, not CPU-months. They recompute the final chain of inequalities from the printed bounds;
# they do not recompute the bounds. Needs build_n3.sh to have been run. Stops at the first failure.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
echo "== formulas of the paper, as printed (sympy)";                  $PY preprint/confere_formulas.py
echo "== equations against the Ricci tensor, n symbolic";             $PY rt_dim_geral_n.py
echo "== constants of the n = 3 tables, read from the C macros";      $PY rt_n/constante_gamma2.py
echo "== condition 2Dpre with delta = 2^-20 (integers only)";         $PY rt_n/confere_2dpre_rigoroso.py rt_n/n3/RefA.dat
echo "== chain of inequalities of the fixed point (exact fractions)"; $PY rt_n/gothicA_n3/cadeia_passo2.py
echo "ALL CHECKS PASSED"
