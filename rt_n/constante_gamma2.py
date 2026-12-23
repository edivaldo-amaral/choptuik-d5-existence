"""Constantes c e c# das cotas
    ||S Xi Gamma_2(v, w)||_S <= c ||v||_S ||w||_S          (choptuik.tex:1645, eq. dkhfdkdhk3iuzi3i; RT: c = 3)
    ||Gamma_2#(v, .)||_{S# <- S#} <= c# ||v||_S              (choptuik.tex:1863; RT: c# = 3)
para o codigo de RT em qualquer n, lidas dos macros _sp_GAMMA2_AUX_A_ e _sp_GAMMA2_SHARP_AUX_A_ do choptuik.c.

Achado da auditoria DeepSeek de 10/12/2026 (auditoria/2026-12-10-deepseek-cadeia-s5/RELATORIO.md, §2.2): as
constantes "3" de RT sao das tabelas de n = 2 e nao tinham sido refeitas para n = 3. Esta e a conta independente.

Metodo (o de RT: "use (skdfh...) e ||v||_S = ||v1|| + (1/2)||v2 + P v2|| + (1/2)||v2 - P v2|| + ..."):
  - cada caso k dos macros e uma coluna da cota de norma de operador (eqs. dkhfkjhffjjjsjs e fdkhfjhfkdhslsdlss);
    A(y, v, c) soma c v em y; P(y) aplica a paridade a y; MultiField_mult_2exp(&y, -1) divide tudo por 2;
  - cada componente da coluna e escrita nos atomos v1, a_i^+- = (v_i +- P v_i)/2 (i = 2, 3, 4), com P v1 = -v1;
  - a norma da coluna e <= sum_atomos (soma dos |coeficientes| do atomo nas componentes) ||atomo||, e
    ||v||_S = ||v1|| + sum ||a_i^+-||; logo a constante da coluna e o maior desses coeficientes, e c = maximo nas
    colunas. (Vale tanto na norma de S, que separa paridades, quanto na de S#.)
  - o macro do caso nao-sharp calcula 2 S Xi Gamma_2 (comentario "operator x |-> 2*SBold(Xi(GAMMA2(refA,x)))";
    em n = 2 sai 2 L1 = 21), entao divide-se por 2; o sharp calcula Gamma_2# (em n = 2 sai L1# = 8).
Regressao: em rt_n/orig (n = 2) deve dar c = 3 e c# = 3, os numeros do TeX.

Uso: .venv/bin/python rt_n/constante_gamma2.py [rt_n/orig/choptuik.c rt_n/n3/choptuik.c ...]
"""
import re
import sys
from fractions import Fraction as Q

ATOMOS = ['v1', 'a2+', 'a2-', 'a3+', 'a3-', 'a4+', 'a4-']


def le_macro(txt, nome):
    i = txt.index('#define %s(' % nome)
    j = txt.index('default: assert(0);', i)
    corpo = txt[i:j]
    casos = {}
    for m in re.finditer(r'case (\d+):(.*?)(?=case \d+:|$)', corpo, re.S):
        casos[int(m.group(1))] = m.group(2)
    return casos


def coluna(corpo):
    """Executa o caso: devolve {componente: {base: coef}} e o fator global."""
    y = {}
    fator = Q(1)
    for tok in re.finditer(r'A\((y\d),(v\d),(-?\d+)\)|P\((y\d)\)|MultiField_mult_2exp\(&y,(-?\d+)\)', corpo.replace(' ', '')):
        if tok.group(1):
            comp, v, c = tok.group(1), tok.group(2), int(tok.group(3))
            d = y.setdefault(comp, {})
            d[v] = d.get(v, 0) + c
        elif tok.group(4):
            d = y.setdefault(tok.group(4), {})
            novo = {}
            for b, c in d.items():
                if b == 'v1':
                    novo['v1'] = novo.get('v1', 0) - c          # P v1 = -v1
                elif b.startswith('P'):
                    novo[b[1:]] = novo.get(b[1:], 0) + c
                else:
                    novo['P' + b] = novo.get('P' + b, 0) + c
            y[tok.group(4)] = novo
        else:
            fator *= Q(2) ** int(tok.group(5))
    return y, fator


def em_atomos(d):
    """{v_i, P v_i} -> atomos: v_i = a+ + a-, P v_i = a+ - a-."""
    r = {a: Q(0) for a in ATOMOS}
    for b, c in d.items():
        if b == 'v1':
            r['v1'] += c
        else:
            i = b[-1]
            sinal = -1 if b.startswith('P') else 1
            r['a%s+' % i] += c
            r['a%s-' % i] += sinal * c
    return r


def constante(txt, nome, divisor):
    casos = le_macro(txt, nome)
    linhas = []
    cmax = Q(0)
    for k in sorted(casos):
        y, fator = coluna(casos[k])
        tot = {a: Q(0) for a in ATOMOS}
        for comp, d in y.items():
            for a, c in em_atomos(d).items():
                tot[a] += abs(c)
        tot = {a: c * fator / divisor for a, c in tot.items()}
        ck = max(tot.values())
        cmax = max(cmax, ck)
        linhas.append('   caso %d: %s  -> %s' % (k, ', '.join('%s %s' % (a, c) for a, c in tot.items() if c), ck))
    return cmax, linhas


def main():
    arqs = sys.argv[1:] or ['rt_n/orig/choptuik.c', 'rt_n/n3/choptuik.c']
    for fn in arqs:
        txt = open(fn).read()
        c, l = constante(txt, '_sp_GAMMA2_AUX_A_', 2)
        cs, ls = constante(txt, '_sp_GAMMA2_SHARP_AUX_A_', 1)
        print('%s:\n  ||S Xi Gamma_2(v, .)|| <= c ||v||, c = %s' % (fn, c))
        print('\n'.join(l))
        print('  ||Gamma_2#(v, .)|| <= c# ||v||, c# = %s' % cs)
        print('\n'.join(ls))


if __name__ == '__main__':
    main()


# ----------------------------------------------------------------------------------------------------------------
# Gamma_1 e Gamma_1# (acrescentado em 11/12/2026): K1 = ||S Gamma_1|| e K1# = ||R_xi Gamma_1#|| em unidades de
# ||R_xi||_{Space <- Space} <= 2 kappa_2^-1 (1 - kappa_2^-2)^-1 = 40/9 (R_xi = 2 Band_{1,1} BandI_{2,1}, TeX:1030).

def coluna_gamma1(corpo, meio):
    """Caso k de __GAMMA1_aux__: A(t,v,c) soma c v em t, P(t) aplica a paridade (P v1 = -v1). Devolve atomos."""
    d = {}
    for tok in re.finditer(r'A\(t,(v\d),(-?\d+)\)|P\(t\)', corpo.replace(' ', '')):
        if tok.group(1):
            d[tok.group(1)] = d.get(tok.group(1), 0) + int(tok.group(2))
        else:
            novo = {}
            for b, c in d.items():
                if b == 'v1':
                    novo['v1'] = novo.get('v1', 0) - c
                elif b.startswith('P'):
                    novo[b[1:]] = novo.get(b[1:], 0) + c
                else:
                    novo['P' + b] = novo.get('P' + b, 0) + c
            d = novo
    return {a: c * meio for a, c in em_atomos(d).items()}


def fator_gamma1(pasta):
    """max sobre atomos da soma dos |coeficientes| de S Gamma_1 v, sem o fator R_xi.
    S = diag(1/2 (1 - P), 1, 1, 1) o R_xi aplicado as componentes (1, 2, 4, 5) de Gamma_1 v (TeX:1156); a
    componente 3 some. Na 1a componente, 1/2 (1 - P) R_xi mata R_xi de toda parte impar (R_xi leva impar em par);
    sobra so a parte par (atomos a_i^+)."""
    mac = open('%s/GAMMA1_macro.c' % pasta).read()
    i = mac.index('#define __GAMMA1_aux__(')
    corpo = mac[i:mac.index('default: assert(0);', i)]
    casos = {int(m.group(1)): m.group(2) for m in re.finditer(r'case (\d+):(.*?)(?=case \d+:|$)', corpo, re.S)}
    j = mac.index('#define __GAMMA1_add_aux__(')
    meio = Q(1, 2) if 'Field_mult_2exp(&temp,-1)' in mac[j:j + 400] else Q(1)
    mf = open('%s/MultiField.c' % pasta).read()
    k = mf.index('void MultiField_c_SBold_GAMMA1_add_to')
    usos = [(int(a), int(b)) for a, b in re.findall(r'__XiDiv_GAMMA1_add__\((\d+),(\d+)\)', mf[k:k + 900])]
    assert '1_minus_XiParity_all_over_2((r->comp)+0)' in mf[k:k + 900]
    tot = {a: Q(0) for a in ATOMOS}
    linhas = {}
    for caso, comp in usos:
        col = coluna_gamma1(casos[caso], meio)
        if comp == 0:
            col = {a: (c if a.endswith('+') else Q(0)) for a, c in col.items()}
        linhas[(caso, comp)] = {a: c for a, c in col.items() if c}
        for a, c in col.items():
            tot[a] += abs(c)
    return max(tot.values()), tot, linhas, meio


def fator_gamma1_sharp(pasta):
    """R_xi Gamma_1# w = (0, f R_xi w1) (TeX:1354, com o fator (n-1) de n geral): devolve f."""
    mf = open('%s/MultiField.c' % pasta).read()
    k = mf.index('void MultiField_c_XiDiv_GAMMA1_SHARP_add_to')
    corpo = mf[k:mf.index('\n}', k)]
    m = re.search(r'Field_mult_c\(&temp,(-?\d+)\)', corpo)
    return abs(int(m.group(1))) if m else 1
