#!/bin/bash
# Fase 2, INV + SHARP_INV (12/12/2026): calcula a inversa auxiliar do setor interno 25x75 com o choptuik_n3
# INALTERADO (sha256 716d1990...), em ~/dimensao-geral-run/fase2_inv de um lab.
#   auxinv.sh AUXINV_INNER        -> AUXINV_INNER_25_75.dat        (usada pelo INV)
#   auxinv.sh SHARP_AUXINV_INNER  -> SHARP_AUXINV_INNER_25_75.dat  (usada pelo SHARP_INV)
# A inversa e aproximada (Gauss-Jordan arredondado a 2^-75, como em RT): so acelera a iteracao do INV; as cotas
# que a prova usa sao as verificacoes exatas que o INV imprime para cada coluna.
set -eu
MODO=$1; TETO=${2:-10000}; THREADS=${3:-4}
R=$HOME/dimensao-geral-run
mkdir -p $R/fase2_inv && cd $R/fase2_inv
[ -e RefA.dat ] || cp $R/fase2/RefA.dat .
echo "79098945006ac45a730f535b1c9753c816a8a04ae892d391bf4ebc6a8dc48647  RefA.dat" | sha256sum -c --quiet
echo "716d199023254bee9bd2efc0e179563c3f20bdb5f7c28582096a8cd62678164f  $R/bin/choptuik_n3" | sha256sum -c --quiet
export OMP_NUM_THREADS=$THREADS
nohup nice -n 10 python3 $R/executa_rss.py --teto-mb $TETO --registro registro_$MODO.jsonl -- \
  $R/bin/choptuik_n3 $MODO > $MODO.out 2> $MODO.err < /dev/null &
echo "lancado $MODO pid $! em $(hostname) $(date -Is)"
