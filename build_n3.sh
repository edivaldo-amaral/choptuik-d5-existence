#!/bin/bash
# Rebuilds, from RT's C code, the three source trees used in n = 3 (D = 5) and checks the SHA-256 of every file against
# the trees that ran in production:
#   rt_n/n3                    EXTERIOR and SHARP_EXTERIOR
#   rt_n/n3_v2                 INV and SHARP_INV (one more line, in the approximate iteration only)
#   rt_n/gothicA_n3/n3_ga672   INV and EXTERIOR (principal system only) with the weight 672 for m < 3, n < 75
# proof/ed/<tree>/<file>.ed are ed scripts: line numbers of RT's file and our own lines, nothing of RT's text.
# Usage: bash build_n3.sh [--no-compile]
set -euo pipefail
cd "$(dirname "$0")"
command -v ed > /dev/null || { echo "the POSIX editor 'ed' is needed"; exit 1; }
[ -d rt_n/orig ] || bash fetch_rt.sh
for t in n3 n3_v2 n3_ga672; do
  d=rt_n/$t; [ $t = n3_ga672 ] && d=rt_n/gothicA_n3/n3_ga672
  mkdir -p "$d"; cp rt_n/orig/*.c rt_n/orig/*.h rt_n/orig/Makefile "$d"/
  for e in proof/ed/$t/*.ed; do ed -s "$d/$(basename "$e" .ed)" < "$e" > /dev/null; done
  cp proof/RefA_n3.dat "$d/RefA.dat"
done
sha256sum -c --quiet proof/SOURCES.sha256 && echo "sources: identical to the production trees"
[ "${1:-}" = --no-compile ] && exit 0
for d in rt_n/n3 rt_n/n3_v2 rt_n/gothicA_n3/n3_ga672; do
  (cd $d && gcc -O3 -fcommon -std=c99 -fopenmp choptuik.c DyadicQ.c Sector.c GI.c Field.c MultiField.c Matrix.c IndexDOF.c \
    Field_approximate.c MultiField_approximate.c -o choptuik -lgmp -lm && echo "compiled $d/choptuik") &
done
wait
for d in rt_n/n3 rt_n/n3_v2 rt_n/gothicA_n3/n3_ga672; do [ -x $d/choptuik ] || { echo "FAILED: $d"; exit 1; }; done
