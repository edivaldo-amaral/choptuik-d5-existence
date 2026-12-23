#!/bin/bash
# Fase 2, 𝔄 de n = 3 (19/12/2026, proposta (A) aprovada): roda UM item do INV da regiao alterada (m < 3, n < 75)
# com o binario do 𝔄 novo (choptuik_n3_ga672 = n3_v2 + setor (0,0,3,75) com fator 672 em GothicA_init; gerado por
# rt_n/gothicA_n3/gera_ga.py 672 3 75). O calculo do INV nao depende de 𝔄: so o TRUE/FALSE da norma muda.
# Mesmas conferencias do trabalhador_inv.sh: sha256 do binario, das AUXINV e do RefA; codigo 0; numero esperado de
# linhas; todas no formato 'd_k_m_n A*2^(-32) TRUE B*2^(-13) TRUE '. Qualquer outra coisa: FALSE_ENCONTRADO e PARAR.
# Uso: bash item_ga672.sh SETOR ESPERADAS
# 22/12/2026 (auditoria final, P5): quem decide e o CONTEUDO das linhas, lido por valida_item.py, nao o codigo de saida do C
# (que e 0 mesmo com FALSE). Item reprovado NAO ganha marcador em feitos/.
set -u
cd "$(dirname "$0")"
R=$HOME/dimensao-geral-run
sec=$1; esp=$2; nome=INV_$sec; f=INV/$nome.dat; ID=$(hostname)_ga672_$(date +%s)
export OMP_NUM_THREADS=$(nproc)
mkdir -p feitos falhas INV andamento_ga672
B=$R/bin/choptuik_n3_ga672
printf '%s  %s\n' e6e427f38a532afd3e1c2a3ad6b9b9d78526c34b6c09a58a414d35b45148c0bc $B \
  8f4bdac19d249f55f56d7912b400c296bbae30e656c1d13d230e42acafe0dd46 AUXINV_INNER_25_75.dat \
  79098945006ac45a730f535b1c9753c816a8a04ae892d391bf4ebc6a8dc48647 RefA.dat | sha256sum -c --quiet \
  || { echo "sha256 diferente $nome $(date -Is)" >> falhas/lista.txt; exit 1; }
[ -e feitos/$nome ] && { echo "feitos/$nome ja existe"; exit 1; }
[ -e "$f" ] && { echo "$f ja existe"; exit 1; }
echo "$ID $(date -Is)" > andamento_ga672/$nome
nice -n 10 python3 $R/executa_rss.py --teto-mb 9000 --registro registro_$ID.jsonl -- $B INV $sec > /dev/null 2>> err_$ID.txt
rc=$?
motivo=$(python3 $R/valida_item.py INV $sec "$f" --tabela ga672 2>&1); v=$?
if [ $v -ne 0 ] || [ $rc -ne 0 ]; then
  echo "$nome rc=$rc validador=$v $motivo $(date -Is)" >> falhas/lista.txt
  # conteudo reprovado, ou saida incompleta com codigo 0: para a fila. So codigo != 0 (queda, teto): fica em falhas/.
  if [ $v -eq 1 ] || { [ $v -ne 0 ] && [ $rc -eq 0 ]; }; then
    echo "$nome rc=$rc validador=$v $motivo $(date -Is) (binario ga672)" >> FALSE_ENCONTRADO; touch PARAR
  fi
  rm -f andamento_ga672/$nome; exit 1
fi
nl=$(wc -l < "$f")
echo "$nl $(sha256sum < "$f" | cut -c1-16) $ID $(date -Is)" > feitos/$nome
rm -f andamento_ga672/$nome
