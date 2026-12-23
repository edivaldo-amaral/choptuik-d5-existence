#!/bin/bash
# Tabela de Delta e gamma do preprint: tres caixas por dimensao, 3 processos de 1 thread, nice 10.
# Um caso so comeca com >= 1,3 GB de memoria disponivel. Casos prontos (json com 3 caixas) sao pulados.
cd "$(dirname "$0")/.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
um() {
  D=$1; J=d_caixas/res/D$D.json
  [ -f "$J" ] && [ "$(grep -c '"caixa"' "$J")" = 3 ] && exit 0
  while :; do
    livre=$(awk '/MemAvailable/ {print int($2/1024)}' /proc/meminfo)
    [ "$livre" -ge 1300 ] && break; sleep 5
  done
  nice -n 10 .venv/bin/python continua_caixas.py "$D" 20x76,20x88,28x88 --saida "$J" --fundos d_caixas/fundos > d_caixas/log/D$D.log 2>&1 \
    && echo "$(date +%T) D=$D ok" || echo "$(date +%T) D=$D FALHOU"
}
export -f um
# 4.7, 4.81 e 5.379 sao pontos da grade de Ecker et al. (os dois ultimos, nas bordas da janela 4,81-5,38)
Ds=${*:-"5 12 3.5 8 4 5.5 10 6 4.5 9 7 11 4.8 5.2 5.4 4.9 5.1 5.3 3.8 4.2 8.75 3.6 3.7 4.4 4.6 4.7 4.81 5.379"}
printf '%s\n' $Ds | xargs -P 3 -I{} bash -c 'sleep $((RANDOM % 5)); um {}'
