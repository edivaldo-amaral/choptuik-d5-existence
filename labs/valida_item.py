#!/usr/bin/env python3
"""Validador do CONTEUDO de um item do C de RT (22/12/2026; auditoria final, P5). So biblioteca padrao (roda nos labs).

O codigo de saida do C nao diz nada sobre o resultado: ele sai com 0 mesmo quando imprime FALSE ou recebe um modo
inexistente. Quem decide se um item vale e este programa, lendo todas as linhas:
  - formato exato de RT, com expoentes fixos;
  - qualquer FALSE reprova, e os numeros sao comparados de novo com os limites, em inteiros (o TRUE impresso nao basta);
  - os enderecos sao exatamente os graus de liberdade do setor, cada um uma vez (nada falta, sobra ou se repete).

Uso: valida_item.py MODO OFFM_OFFN_NUMM_NUMN ARQUIVO [--tabela rt|ga672] [--n-max N]
     MODO = INV | SHARP_INV | EXTERIOR_ESTIMATE | SHARP_EXTERIOR_ESTIMATE
Saida: 0 = valido; 1 = conteudo reprovado (FALSE, limite, formato, endereco errado ou repetido); 3 = ausente ou incompleto;
2 = uso errado. Imprime uma linha com o motivo.
"""
import hashlib
import re
import sys

TABELA_RT = [(50, 150, 256 * 8192), (100, 300, 16 * 8192), (150, 450, 4 * 8192), (200, 600, 2 * 8192), (250, 750, 25 * 512)]
TABELAS = {'rt': TABELA_RT, 'ga672': [(3, 75, 672 * 8192)] + TABELA_RT}      # 𝔄 em unidades de 2^-13
P_INV = re.compile(r'([0-3])_([01])_(\d+)_(\d+) (\d+)\*2\^\(-32\) (TRUE|FALSE) (\d+)\*2\^\(-13\) (TRUE|FALSE) \n')
P_EXT = re.compile(r'([0-3])_([01])_(\d+)_(\d+) (\d+)\*2\^\(-10\) (TRUE|FALSE) \n')
MODOS = {'INV': (P_INV, False), 'SHARP_INV': (P_INV, True), 'EXTERIOR_ESTIMATE': (P_EXT, False),
         'SHARP_EXTERIOR_ESTIMATE': (P_EXT, True)}


def limite_norma(m, n, tabela='rt'):
    for M, N, f in TABELAS[tabela]:
        if m < M and n < N:
            return f
    return 8192


def endereco_valido(d, k, m, n, sharp):
    """Graus de liberdade de VBold (sharp = False) ou VBold_SHARP: paridade em m e em n (d = 0 so n impar); k = 1 so m > 0."""
    if d >= (2 if sharp else 4) or (k == 1 and m == 0):
        return False
    if m % 2 != (1 if d == 3 else 0):
        return False
    return d != 0 or n % 2 == 1


def quantos(setor, sharp):
    om, on, nm, nn = setor
    return sum(endereco_valido(d, k, m, n, sharp) for d in range(4) for k in range(2) for m in range(om, om + nm)
               for n in range(on, on + nn))


def valida(modo, setor, linhas, tabela='rt', n_max=640):
    """linhas: iteravel de str. Devolve (codigo, motivo, dados); dados = lista de (d, k, m, n, A ou N, B ou None)."""
    pad, sharp = MODOS[modo]
    om, on, nm, nn = setor
    vistos, dados = set(), []
    for i, l in enumerate(linhas):
        x = pad.fullmatch(l)
        if not x:
            return (1 if l.endswith('\n') else 3), 'linha %d fora do formato: %r' % (i + 1, l[:80]), dados
        g = x.groups()
        d, k, m, n = map(int, g[:4])
        if 'FALSE' in g:
            return 1, 'FALSE na linha %d: %s' % (i + 1, l.strip()), dados
        if not (endereco_valido(d, k, m, n, sharp) and om <= m < om + nm and on <= n < on + nn):
            return 1, 'endereco fora do setor ou invalido na linha %d: %s' % (i + 1, l.strip()), dados
        if (d, k, m, n) in vistos:
            return 1, 'endereco repetido na linha %d: %s' % (i + 1, l.strip()), dados
        vistos.add((d, k, m, n))
        if pad is P_INV:
            a, b = int(g[4]), int(g[6])
            if a > 65536 or b > limite_norma(m, n, 'rt' if sharp else tabela):
                return 1, 'acima do limite na linha %d: %s' % (i + 1, l.strip()), dados
        else:
            a, b = int(g[4]), None
            if a > n_max:
                return 1, 'N > %d na linha %d: %s' % (n_max, i + 1, l.strip()), dados
        dados.append((d, k, m, n, a, b))
    esp = quantos(setor, sharp)
    if len(dados) != esp:
        return 3, 'incompleto: %d de %d enderecos' % (len(dados), esp), dados
    return 0, 'valido: %d enderecos' % esp, dados


def main():
    a = sys.argv[1:]
    tabela, n_max = 'rt', 640
    try:
        while len(a) > 3:
            op, val = a[-2], a[-1]
            if op == '--tabela' and val in TABELAS:
                tabela = val
            elif op == '--n-max':
                n_max = int(val)
            else:
                raise ValueError(op)
            a = a[:-2]
        modo, sec, arq = a
        setor = tuple(int(x) for x in sec.split('_'))
        assert modo in MODOS and len(setor) == 4
    except (ValueError, AssertionError):
        print(__doc__)
        return 2
    try:
        with open(arq, newline='') as f:
            cod, motivo, dados = valida(modo, setor, f, tabela, n_max)
        sha = hashlib.sha256(open(arq, 'rb').read()).hexdigest()[:16]
    except OSError as e:
        print('ausente: %s' % e)
        return 3
    print('%s; linhas=%d sha=%s' % (motivo, len(dados), sha))
    return cod


if __name__ == '__main__':
    sys.exit(main())
