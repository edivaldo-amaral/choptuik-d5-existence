#!/bin/bash
# Fase 2, INV + SHARP_INV (13/12/2026): trabalhador da fila do lab (UM por lab; o choptuik_n3_v2 paraleliza
# com OpenMP nos pontos do setor, OMP_NUM_THREADS = nproc). Roda em ~/dimensao-geral-run/fase2_inv, onde estao
# RefA.dat, AUXINV_INNER_25_75.dat e SHARP_AUXINV_INNER_25_75.dat (sha256 conferidos).
# choptuik_n3_v2 = choptuik_n3 do EXTERIOR com UMA linha a mais (MultiField_approximate.c: fator n - 1 na gemea NoENL
# de XiDiv_GAMMA1_SHARP, so usada pela iteracao do SHARP_INV; ver LEIAME, 13/12). As rotinas exatas sao as mesmas.
# Cada linha de fila.txt e "COMANDO SETOR ESPERADAS" (COMANDO = INV ou SHARP_INV; ESPERADAS = numero de enderecos
# validos do setor). Um item so vira feitos/ com codigo 0; qualquer linha fora do formato TRUE de RT
# ('d_k_m_n A*2^(-32) TRUE B*2^(-13) TRUE '), qualquer FALSE ou numero de linhas diferente do esperado cria
# FALSE_ENCONTRADO e PARAR. Antes de cada item: se o disco tiver < 2 GB livres, cria PARAR_DISCO e PARAR.
# 22/12/2026 (auditoria final, P5): quem decide e o CONTEUDO das linhas, lido por valida_item.py, nao o codigo de saida do C
# (que e 0 mesmo com FALSE). Item reprovado NAO ganha marcador em feitos/.
set -u
cd "$(dirname "$0")"
R=$HOME/dimensao-geral-run
ID=$1
export OMP_NUM_THREADS=$(nproc)
mkdir -p feitos andamento falhas INV SHARP_INV
B=$R/bin/choptuik_n3_v2
printf '%s  %s\n' f18a6cb29bb2b689da62ac9cd559836bd3915a29f9caa31be6d8a9cfbf0ff98b $B \
  8f4bdac19d249f55f56d7912b400c296bbae30e656c1d13d230e42acafe0dd46 AUXINV_INNER_25_75.dat \
  61a8e642944cc12a2a4d4f16c397fc0fe496d193354203fa45f0e2bd404ba49b SHARP_AUXINV_INNER_25_75.dat \
  79098945006ac45a730f535b1c9753c816a8a04ae892d391bf4ebc6a8dc48647 RefA.dat | sha256sum -c --quiet \
  || { echo "sha256 diferente $(date -Is)" >> falhas/lista.txt; exit 1; }
while true; do
  [ -e PARAR ] && exit 0
  livre=$(df -Pk . | awk 'NR==2 {print $4}')
  if [ "$livre" -lt 2097152 ]; then echo "$(hostname) $(date -Is) livre=${livre} kB" >> PARAR_DISCO; touch PARAR; exit 0; fi
  item=$(flock fila.lock bash -c 'l=$(head -n1 fila.txt 2>/dev/null); [ -n "$l" ] && sed -i 1d fila.txt; echo "$l"')
  [ -z "$item" ] && exit 0
  set -- $item; cmd=$1; sec=$2; esp=$3; nome=${cmd}_${sec}; f=$cmd/$nome.dat
  [ -e feitos/$nome ] && continue
  printf '%s\n%s %s\n' "$item" "$ID" "$(date -Is)" > andamento/$nome
  rm -f "$f"
  nice -n 10 python3 $R/executa_rss.py --teto-mb 9000 --registro registro_$ID.jsonl -- \
    $B $cmd $sec > /dev/null 2>> err_$ID.txt
  rc=$?
  motivo=$(python3 $R/valida_item.py $cmd $sec "$f" --tabela rt 2>&1); v=$?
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
