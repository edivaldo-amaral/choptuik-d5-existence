#!/bin/bash
# Checks the data deposit against this repository, without computing any column with the C program:
#   1. SHA-256 of the files of the deposit;
#   2. every printed line of the approximate inverse (654 375 columns): format, limits and coverage; the largest norm M is
#      the one used by the chain of inequalities, and the hash of the 1000 files is the stored one;
#   3. columns, largest values and where they occur, for all the printed bounds (Tables 2 and 3 of the paper);
#   4. the sample: 30 columns of the inverse and 3 of the exterior estimate, in ball arithmetic, without the C program.
# Needs build_n3.sh to have been run (for refA). About 5 minutes with 3 processes and 2 GB of memory.
# Usage: PYTHON=.venv/bin/python bash check_deposit.sh FOLDER_OF_THE_DEPOSIT [PROCESSES]
set -euo pipefail
DEP=$(cd "${1:?folder of the deposit}" && pwd); N=${2:-3}
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
echo "== SHA-256 of the deposit"; (cd "$DEP" && sha256sum -c --quiet SHA256SUMS) && echo "OK"
W=$(mktemp -d "$PWD/deposit_check.XXXXXX"); trap 'rm -rf "$W"' EXIT
ln -s "$DEP/inv.tar.xz" "$W/inv.tar.xz"; tar xJf "$DEP/sample.tar.xz" -C "$W"
echo "== all the printed lines: the two readings run at the same time (about 2 minutes)"
$PY preprint/estatisticas.py --confere "$DEP" > "$W/estatisticas.log" 2>&1 & e=$!
$PY rt_n/gothicA_n3/maior_norma.py "$W" > "$W/M.json"
$PY - "$W/M.json" rt_n/gothicA_n3/final_22dez/M.json <<'P'
import json, sys
a, b = (json.load(open(f)) for f in sys.argv[1:])
print("largest norm of the inverse:", a, "OK" if a == b else "DIFFERENT FROM M.json"); sys.exit(a != b)
P
r=0; wait $e || r=$?
cat "$W/estatisticas.log"; [ $r = 0 ] || { echo "extreme values: FAILED"; exit 1; }
echo "== sample, without the C program"
export DEPOSITO=$W; ps=()
for ((i = 0; i < N; i++)); do $PY rt_n/amostra_indep/confere_amostra.py $i $N & ps+=($!); done
for p in "${ps[@]}"; do wait "$p"; done
$PY rt_n/amostra_indep/confere_amostra.py ext
echo "DEPOSIT CHECKED"
