#!/bin/bash
# Fase 2, 𝔄 de n = 3 (19/12/2026): trabalhador do EXTERIOR principal refeito com o binario do 𝔄 novo
# (choptuik_n3_ga672). Copia do labs/fase2/trabalhador.sh com: o binario novo (sha256 conferido), o numero esperado
# de linhas e a cota de L4 = 9/16: um item so e aceito se TODAS as linhas estiverem no formato de RT
# ('d_k_m_n N*2^(-10) TRUE ') e com N <= 576. Qualquer outra coisa cria FALSE_ENCONTRADO e PARAR.
# 22/12/2026 (auditoria final, P5): quem decide e o CONTEUDO das linhas, lido por valida_item.py, nao o codigo de saida do C
# (que e 0 mesmo com FALSE). Item reprovado NAO ganha marcador em feitos/.
set -u
cd "$(dirname "$0")"
R=$HOME/dimensao-geral-run
ID=$1
export OMP_NUM_THREADS=1
mkdir -p feitos andamento falhas EXTERIOR_ESTIMATE
B=$R/bin/choptuik_n3_ga672
printf '%s  %s\n' e6e427f38a532afd3e1c2a3ad6b9b9d78526c34b6c09a58a414d35b45148c0bc $B \
  79098945006ac45a730f535b1c9753c816a8a04ae892d391bf4ebc6a8dc48647 RefA.dat | sha256sum -c --quiet \
  || { echo "sha256 diferente $(date -Is)" >> falhas/lista.txt; exit 1; }
while true; do
  [ -e PARAR ] && exit 0
  item=$(flock fila.lock bash -c 'l=$(head -n1 fila.txt 2>/dev/null); [ -n "$l" ] && sed -i 1d fila.txt; echo "$l"')
  [ -z "$item" ] && exit 0
  set -- $item; cmd=$1; sec=$2; esp=$3; nome=${cmd}_${sec}; f=$cmd/$nome.dat
  [ -e feitos/$nome ] && continue
  printf '%s\n%s %s\n' "$item" "$ID" "$(date -Is)" > andamento/$nome
  rm -f "$f"
  nice -n 10 python3 $R/executa_rss.py --teto-mb 1500 --registro registro_$ID.jsonl -- \
    $B $cmd $sec > /dev/null 2>> err_$ID.txt
  rc=$?
  motivo=$(python3 $R/valida_item.py $cmd $sec "$f" --n-max 576 2>&1); v=$?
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
