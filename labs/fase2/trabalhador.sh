#!/bin/bash
# Fase 2 (10/12/2026): trabalhador da fila do EXTERIOR exato de RT em n = 3 (binario choptuik_n3 inalterado).
# Roda em ~/dimensao-geral-run/fase2 de cada lab; lancado por inicia.sh. Cada linha de fila.txt e "COMANDO SETOR"
# (COMANDO = EXTERIOR_ESTIMATE ou SHARP_EXTERIOR_ESTIMATE). Um item so vira feito/ com codigo de saida 0 e
# todas as linhas no formato de RT ('d_k_m_n N*2^(-10) TRUE '); qualquer outra linha cria FALSE_ENCONTRADO e PARAR.
# 22/12/2026 (auditoria final, P5): quem decide e o CONTEUDO das linhas, lido por valida_item.py, nao o codigo de saida do C
# (que e 0 mesmo com FALSE). Item reprovado NAO ganha marcador em feitos/.
set -u
cd "$(dirname "$0")"
R=$HOME/dimensao-geral-run
ID=$1
export OMP_NUM_THREADS=1
mkdir -p feitos andamento falhas EXTERIOR_ESTIMATE SHARP_EXTERIOR_ESTIMATE
while true; do
  [ -e PARAR ] && exit 0
  item=$(flock fila.lock bash -c 'l=$(head -n1 fila.txt 2>/dev/null); [ -n "$l" ] && sed -i 1d fila.txt; echo "$l"')
  [ -z "$item" ] && exit 0
  set -- $item; cmd=$1; sec=$2; nome=${cmd}_${sec}; f=$cmd/$nome.dat
  [ -e feitos/$nome ] && continue
  echo "$ID $(date -Is)" > andamento/$nome
  rm -f "$f"
  nice -n 10 python3 $R/executa_rss.py --teto-mb 1500 --registro registro_$ID.jsonl -- \
    $R/bin/choptuik_n3 $cmd $sec > /dev/null 2>> err_$ID.txt
  rc=$?
  motivo=$(python3 $R/valida_item.py $cmd $sec "$f" 2>&1); v=$?
  if [ $v -ne 0 ] || [ $rc -ne 0 ]; then
    echo "$nome rc=$rc validador=$v $motivo $(date -Is)" >> falhas/lista.txt
    # conteudo reprovado, ou saida incompleta com codigo 0: para a fila. So codigo != 0 (queda, teto): fica em falhas/.
    if [ $v -eq 1 ] || { [ $v -ne 0 ] && [ $rc -eq 0 ]; }; then
      echo "$nome rc=$rc validador=$v $motivo $(date -Is)" >> FALSE_ENCONTRADO; touch PARAR
    fi
    rm -f andamento/$nome; continue
  fi
  nl=$(wc -l < "$f")
  echo "$nl $(sha256sum < "$f" | cut -c1-16) $ID $(date -Is)" > feitos/$nome
  rm -f andamento/$nome
done
