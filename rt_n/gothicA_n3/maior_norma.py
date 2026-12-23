"""M = maior |f|/|e| do INV principal, para L6 = M (1 - 2^-16)^-1. Versao de 22/12/2026 (auditoria final, P4).

Le TODOS os resultados guardados (labs/fase2_inv/resultados/*.tar.xz) e so devolve M se:
  - cada item passar em labs/valida_item.py (formato, nenhum FALSE, limites em inteiros com o 𝔄 novo, enderecos do setor);
  - os setores cobrirem os 654 375 graus de liberdade de 250 x 750, cada um exatamente uma vez.
Qualquer falta, repeticao ou reprovacao encerra com erro e sem JSON. (A versao de 19/12, que rodava nos labs, aceitava uma
cobertura parcial: em 19/12 foram 631 764 colunas. O M nao mudou.) O arquivo do FALSE de 18/12 (arquivo_false_18dez/)
fica fora: foi substituido pelo item refeito com o 𝔄 novo.
sha256_dos_itens: hash das linhas 'nome sha256' dos 1000 itens em ordem de nome, igual para qualquer divisao em pacotes. (Ate
23/12/2026 seguia a ordem dos 6 pacotes originais, e era 3fbf1fd4...; esse valor aparece nos relatorios das auditorias.)
Uso: python3 maior_norma.py [PASTA_DOS_TAR]      grava final_22dez/M.json"""
import glob, hashlib, io, json, os, sys, tarfile
AQUI = os.path.dirname(os.path.abspath(__file__)); RAIZ = os.path.dirname(os.path.dirname(AQUI))
sys.path.insert(0, os.path.join(RAIZ, 'labs'))
import valida_item as vi
EXTERNO = (0, 0, 250, 750); TOTAL = 654375


def mede(pasta):
    assert vi.quantos(EXTERNO, False) == TOTAL
    vistos, itens, melhor, pior_def = set(), [], None, None
    tars = sorted(glob.glob(os.path.join(pasta, '*.tar.xz')))
    for t in tars:
        with tarfile.open(t) as tf:
            for m in sorted((m for m in tf if m.isfile() and m.name.startswith('INV/') and m.name.endswith('.dat')), key=lambda m: m.name):
                sec = tuple(int(x) for x in os.path.basename(m.name)[4:-4].split('_'))
                txt = tf.extractfile(m).read()
                cod, motivo, dados = vi.valida('INV', sec, io.StringIO(txt.decode(), newline=''), 'ga672')
                if cod != 0:
                    raise SystemExit('REPROVADO %s (%s): %s' % (m.name, os.path.basename(t), motivo))
                for d, k, mm, n, a, b in dados:
                    e = (d, k, mm, n)
                    if e in vistos:
                        raise SystemExit('ENDERECO REPETIDO entre itens: %d_%d_%d_%d' % e)
                    vistos.add(e)
                    if melhor is None or b > melhor[0]: melhor = (b, e)
                    if pior_def is None or a > pior_def[0]: pior_def = (a, e)
                itens.append('%s %s\n' % (os.path.basename(m.name), hashlib.sha256(txt).hexdigest()))
    if len(vistos) != TOTAL or not all(vi.endereco_valido(*e, False) and e[2] < 250 and e[3] < 750 for e in vistos):
        raise SystemExit('COBERTURA INCOMPLETA: %d de %d colunas; M nao e valido' % (len(vistos), TOTAL))
    nome = lambda e: '%d_%d_%d_%d' % e
    return dict(colunas=len(vistos), itens=len(itens), maior_B=melhor[0], onde=nome(melhor[1]), maior_defeito=pior_def[0],
                onde_defeito=nome(pior_def[1]), sha256_dos_itens=hashlib.sha256(''.join(sorted(itens)).encode()).hexdigest())


if __name__ == '__main__':
    pasta = sys.argv[1] if len(sys.argv) > 1 else os.path.join(RAIZ, 'labs', 'fase2_inv', 'resultados')
    r = mede(pasta)
    print(json.dumps(r))
    if len(sys.argv) == 1:
        json.dump(r, open(os.path.join(AQUI, 'final_22dez', 'M.json'), 'w'), indent=1)
