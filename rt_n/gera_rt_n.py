"""Gera uma copia do codigo C de Reiterer-Trubowitz parametrizada pela dimensao D = n + 2.

  python3 gera_rt_n.py N [PASTA]    -> rt_n/nN/ ou rt_n/PASTA/ (fontes + choptuik compilado; APAGA a pasta antes)

Muda somente o que depende de n (ver LEIAME, item 4):
  GAMMA1_macro.c, GAMMA2_macro.c, GAMMA2_SHARP_macro.c   (tabelas de coeficientes);
  choptuik.c: _sp_GAMMA2_AUX_A_, _sp_GAMMA2_AUX_B_, _sp_GAMMA2_SHARP_AUX_A_, _sp_GAMMA2_SHARP_AUX_B_;
  MultiField.c: MultiField_c_XiDiv_GAMMA1_SHARP_add_to (fator n-1) e os termos em mu de
                MultiField_SharpIdentities_complete_alloc;
  MultiField_approximate.c (13/12/2026): a gemea NoENL MultiField_NoENL_c_XiDiv_GAMMA1_SHARP_add_to (fator n-1).
Para n != 2 usa omega_4 = sqrt(n/2) w4 (Ric = n dphi x dphi), que torna todos os coeficientes
diadicos em n = 3. Coeficientes com denominador 2^d viram inteiros com um 2^-d compensado.
As tabelas vem de constantes_rt_n.py (Gamma_1, Gamma_2, de rt_num.quad) e de
restricoes_dim_geral.py (identidades sharp completas); em n = 2 o gerador confere que reproduz
exatamente as tabelas do C original.
"""
import re
import shutil
import subprocess
import sys
from functools import reduce
from pathlib import Path

import sympy as sp

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parent
sys.path.insert(0, str(RAIZ))
import constantes_rt_n as ct                         # noqa: E402

V = ct.V
v1, v2, Pv2, v3, Pv3, v4, Pv4 = V
NOMES = {v1: 'v1', v2: 'v2', v3: 'v3', v4: 'v4'}
PAR = {Pv2: v2, Pv3: v3, Pv4: v4}
ORIG = AQUI / 'orig'


# ----------------------------------------------------------------------------- utilidades

def bits(e):
    """menor d com 2^d e inteiro."""
    e = sp.nsimplify(sp.expand(e), rational=True)
    if e == 0:
        return 0
    d = 0
    for c in sp.Poly(e, *V).coeffs():
        q = sp.Rational(c).q
        assert q & (q - 1) == 0, 'coeficiente nao diadico: %s' % e
        d = max(d, q.bit_length() - 1)
    return d


def ops(e, t, campos=NOMES, A='A', P='P'):
    """Texto C 'A(t,va,c)...; P(t); A(t,vb,c)...' para a expressao inteira e (em v, Pv)."""
    e = sp.expand(e)
    if e == 0:
        return ''
    pol = sp.Poly(e, *V)
    comP, semP = [], []
    for mon, c in zip(pol.monoms(), pol.coeffs()):
        s = V[mon.index(1)]
        assert sp.Rational(c).q == 1, e
        if s in PAR:
            comP.append((PAR[s], int(c)))
        else:
            semP.append((s, int(c)))
    out = ''
    if comP:
        out += ' '.join('%s(%s,%s,%d);' % (A, t, campos[s], c) for s, c in sorted(comP, key=str)) + ' %s(%s);' % (P, t)
    out += ''.join(' %s(%s,%s,%d);' % (A, t, campos[s], c) for s, c in sorted(semP, key=str))
    return out.strip()


def par_parte(e, sinal):
    """(1 + sinal P)/2 aplicado ao coeficiente e (P v1 = -v1)."""
    Pe = e.subs({v1: -v1, v2: Pv2, Pv2: v2, v3: Pv3, Pv3: v3, v4: Pv4, Pv4: v4}, simultaneous=True)
    return sp.expand((e + sinal * Pe) / 2)


# ----------------------------------------------------------------------------- tabelas

def tabelas(nn):
    resc = nn != 2
    g1 = ct.tabela_gamma1(sp.Integer(nn))
    L = ct.tabela_gamma2(sp.Integer(nn), resc)
    sharp, mu_sharp = tabela_sharp_completa(nn, resc)
    return g1, L, sharp, mu_sharp


def tabela_sharp_completa(nn, resc):
    """L#[(linha, k)], k = 0..9 sobre (Omega_i +- P Omega_i), a partir de (A)/2 e (B)."""
    import io
    import contextlib
    import restricoes_dim_geral as rd
    with contextlib.redirect_stdout(io.StringIO()):
        outA = rd.solve_identity(rd.leadA, sp.Integer(nn), 'A')
        outB = rd.solve_identity(rd.leadB, sp.Integer(nn), 'B')
    W = {sp.Symbol('w1'): v1, sp.Symbol('w2m'): v2, sp.Symbol('w2p'): -Pv2, sp.Symbol('w3m'): v3,
         sp.Symbol('w3p'): -Pv3, sp.Symbol('w4m'): v4, sp.Symbol('w4p'): -Pv4}
    ordem = ['1', '2', '2s', '3', '4']
    tab, mus = {}, {}
    for lin, out, fator in ((0, outA, sp.Rational(1, 2)), (1, outB, 1)):
        mus[lin] = {}
        for i, k in enumerate(ordem):
            Am = sp.expand(sp.sympify(out.get((k, -1), (0, 0))[0]).subs(W))
            Ap = sp.expand(sp.sympify(out.get((k, 1), (0, 0))[0]).subs(W))
            if resc and k == '4':
                Am, Ap = Am * sp.Rational(nn, 2), Ap * sp.Rational(nn, 2)
            # (A^- O + A^+ O^+) com O^+ = -P O:  (A^- - A^+) R_+/2 + (A^- + A^+) R_-/2;  L = 4*fator*(...)/2
            tab[(lin, 2 * i)] = sp.expand(2 * fator * (Am - Ap))
            tab[(lin, 2 * i + 1)] = sp.expand(2 * fator * (Am + Ap))
            bm = sp.sympify(out.get((k, -1), (0, 0))[1])
            bp = sp.sympify(out.get((k, 1), (0, 0))[1])
            mus[lin][k] = (fator * bm, -fator * bp)       # coef de Omega_k e de P Omega_k
    return tab, mus


C_SHARP_FULL_N2 = None   # lido do C original em confere_n2


def le_tabela_C(texto, rotulo, nlin, nk):
    """Extrai L(linha,k) dos 'case _ROTULO_(i,k): ...' do C original como expressoes sympy."""
    tab = {}
    for i, k, corpo in re.findall(r'case %s\((\d+),(\d+)\):(.*?)break;' % rotulo, texto):
        t, pend = 0, 0
        for op in re.findall(r'(A\(t,(v\d),(-?\d+)\)|P\(t\))', corpo):
            if op[0].startswith('P'):
                t = t.subs({v1: -v1, v2: Pv2, v3: Pv3, v4: Pv4}, simultaneous=True) if t != 0 else 0
            else:
                t = t + int(op[2]) * sp.Symbol(op[1])
        tab[(int(i), int(k))] = sp.expand(t)
    return tab


def confere_n2():
    g1, L, sharp, mus = tabelas(2)
    txt2 = (ORIG / 'GAMMA2_macro.c').read_text()
    txt2s = (ORIG / 'GAMMA2_SHARP_macro.c').read_text()
    c2 = le_tabela_C(txt2, '_G2PAIR_', 5, 7)
    c2s = le_tabela_C(txt2s, '_G2SHARPPAIR_', 2, 10)
    lin = ['1', '2', '2s', '3', '4']
    ok2 = all(sp.expand(L[lin[i]][k] - c2.get((i, k), 0)) == 0 for i in range(5) for k in range(7))
    ok2s = all(sp.expand(sharp[(i, k)] - c2s[(i, k)]) == 0 for i in range(2) for k in range(10))
    okmu = (mus[0]['1'] == (sp.Rational(1, 2), sp.Rational(1, 2)) and mus[1]['1'] == (1, 0)
            and mus[1]['2'] == (1, 1) and mus[1]['3'] == (0, -2))
    return ok2, ok2s, okmu


# ----------------------------------------------------------------------------- escrita

def escreve(nn, nome=None):
    g1, L, sharp, mus = tabelas(nn)
    lin = ['1', '2', '2s', '3', '4']
    dst = AQUI / (nome or ('n%d' % nn))
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(ORIG, dst, ignore=shutil.ignore_patterns('choptuik', 'saida_*', '*.o'))

    # --- GAMMA1
    s1 = max(bits(g1[l]) for l in lin)
    t = (dst / 'GAMMA1_macro.c').read_text()
    for i, l in enumerate(lin):
        t = re.sub(r'(\tcase %d:).*?break;' % i, lambda m: m.group(1) + ' ' + ops(g1[l] * 2 ** s1, 't') + ' break;', t,
                   count=1, flags=re.S)
    if s1:
        t = t.replace('__GAMMA1__(n,&temp,a->comp);', '__GAMMA1__(n,&temp,a->comp);\t\t\t\t\\\nField_mult_2exp(&temp,-%d);' % s1)
    (dst / 'GAMMA1_macro.c').write_text(t)

    # --- GAMMA2
    s2 = max(bits(L[l][k]) for l in lin for k in range(7))
    t = (dst / 'GAMMA2_macro.c').read_text()
    for i, l in enumerate(lin):
        for k in range(7):
            e = L[l][k] * 2 ** s2
            pat = r'case _G2PAIR_\(%d,%d\):[^\n]*?break; \\' % (i, k)
            if re.search(pat, t):
                t = re.sub(pat, lambda m: 'case _G2PAIR_(%d,%d): %s break; \\' % (i, k, ops(e, 't')), t, count=1)
            else:
                assert e == 0, (i, k, e)
    t = t.replace('Field_mult_2exp(&temp1,-2);', 'Field_mult_2exp(&temp1,-%d);' % (2 + s2))
    (dst / 'GAMMA2_macro.c').write_text(t)

    # --- GAMMA2_SHARP
    s3 = max(bits(sharp[(i, k)]) for i in range(2) for k in range(10))
    t = (dst / 'GAMMA2_SHARP_macro.c').read_text()
    for i in range(2):
        for k in range(10):
            e = sharp[(i, k)] * 2 ** s3
            pat = r'case _G2SHARPPAIR_\(%d,%d\):[^\n]*?break; \\' % (i, k)
            assert re.search(pat, t), (i, k)
            t = re.sub(pat, lambda m: 'case _G2SHARPPAIR_(%d,%d): %s break; \\' % (i, k, ops(e, 't')), t, count=1)
    t = t.replace('Field_mult_2exp(&temp1,-2);', 'Field_mult_2exp(&temp1,-%d);' % (2 + s3))
    (dst / 'GAMMA2_SHARP_macro.c').write_text(t)

    # --- choptuik.c: copias dedicadas (AUX_A) e compensacao do deslocamento (AUX_B)
    c = (dst / 'choptuik.c').read_text()
    corpo = []
    sel = [('1', 'y1'), ('2', 'y2'), ('3', 'y3'), ('4', 'y4')]
    for k in range(7):
        ys = []
        for l, y in sel:
            e = L[l][k] * (sp.Rational(1, 2) if k == 0 else 1)
            if l == '1':
                e = par_parte(e, +1 if k % 2 == 0 else -1)
            ys.append((y, sp.expand(e)))
        d = max(bits(e) for _, e in ys)
        txt = ''.join('%s\t\t\\\n' % ops(e * 2 ** d, y) for y, e in ys if e != 0)
        corpo.append('case %d:\t\t\t\t\t\t\t\\\n%s%sbreak;\t\t\t\t\t\t\\\n' % (
            k, txt, ('MultiField_mult_2exp(&y,-%d); ' % d) if d else ''))
    novo = ('#define _sp_GAMMA2_AUX_A_(y,k,y1,y2,y3,y4,v1,v2,v3,v4,A,P)\\\nMultiField_set_zero_and_TwoExp_zero(&y);\t\t\\\n'
            'switch(k)\t\t\t\t\t\t\\\n{\t\t\t\t\t\t\t\\\n' + ''.join(corpo) +
            'default: assert(0);\t\t\t\t\t\\\n} \n')
    c = re.sub(r'#define _sp_GAMMA2_AUX_A_\(.*?\n\} \n', lambda m: novo, c, count=1, flags=re.S)
    if s2:
        c = c.replace('if(k==0) MultiField_mult_2exp(&y,-1);',
                      'if(k==0) MultiField_mult_2exp(&y,-1);\t\t\\\nMultiField_mult_2exp(&y,-%d);' % s2)
    corpo = []
    for k, kx in enumerate((1, 4, 5)):
        ys = [(y, sp.expand(sharp[(i, kx)] / 2)) for i, y in ((0, 'y1'), (1, 'y2'))]
        d = max(bits(e) for _, e in ys)
        txt = ''.join('%s\t\t\\\n' % ops(e * 2 ** d, y) for y, e in ys if e != 0)
        corpo.append('case %d:\t\t\t\t\t\t\t\\\n%s%sbreak;\t\t\t\\\n' % (
            k, txt, ('MultiField_mult_2exp(&y,-%d); ' % d) if d else ''))
    novo = ('#define _sp_GAMMA2_SHARP_AUX_A_(y,k,y1,y2,v1,v2,v3,v4,A,P)\\\nMultiField_set_zero_and_TwoExp_zero(&y);\t\t\\\n'
            'switch(k)\t\t\t\t\t\t\\\n{\t\t\t\t\t\t\t\\\n' + ''.join(corpo) +
            'default: assert(0);\t\t\t\t\t\\\n} \n')
    c = re.sub(r'#define _sp_GAMMA2_SHARP_AUX_A_\(.*?\n\} \n', lambda m: novo, c, count=1, flags=re.S)
    c, nsub = re.subn(r'(#define _sp_GAMMA2_SHARP_AUX_B_.*?MultiField_mult_2exp\(&y,)-1(\);)',
                      lambda mm: mm.group(1) + '-%d' % (1 + s3) + mm.group(2), c, count=1, flags=re.S)
    assert nsub == 1
    c = c.replace('int main(int argc, char *argv[])\n{',
                  'int main(int argc, char *argv[])\n{\n\tprintf("RT parametrizado: n = %d (D = %d)%s\\n\\n");' % (
                      nn, nn + 2, ', omega_4 = sqrt(n/2) w4' if nn != 2 else ''), 1)
    (dst / 'choptuik.c').write_text(c)

    # --- MultiField.c
    m = (dst / 'MultiField.c').read_text()
    if nn != 2:
        m = m.replace('\tField_DivideByXiRegularized(&temp);\n\tField_mult_DQ_then_add_to((r->comp)+1,&temp,c);',
                      '\tField_DivideByXiRegularized(&temp);\n\tField_mult_c(&temp,%d); // (n-1)\n'
                      '\tField_mult_DQ_then_add_to((r->comp)+1,&temp,c);' % (nn - 1))
        a0, b0 = mus[0]['1']
        assert a0 == b0 == sp.Rational(nn - 1, 2)
        m = m.replace('\tField_mult_2exp(&x,-1);\n\tField_mult_DQ_then_add_to(r->comp+0,&x,&(w->mu));',
                      '\tField_mult_2exp(&x,-1);\n\tField_mult_c(&x,%d); // (n-1)\n'
                      '\tField_mult_DQ_then_add_to(r->comp+0,&x,&(w->mu));' % (nn - 1))
        assert mus[1]['1'] == (nn - 1, 0) and mus[1]['2'] == (1, 1) and mus[1]['3'] == (0, -2)
        m = m.replace('\tField_add_to(&x,OmegaMinus->comp+0);\n\tField_add_to(&x,OmegaMinus->comp+1);',
                      '\tField_mult_c_then_add_to(&x,OmegaMinus->comp+0,%d); // (n-1)\n'
                      '\tField_add_to(&x,OmegaMinus->comp+1);' % (nn - 1))
        assert m.count('// (n-1)') == 3
    (dst / 'MultiField.c').write_text(m)

    # --- MultiField_approximate.c (13/12/2026): a gemea aproximada (NoENL) de MultiField_c_XiDiv_GAMMA1_SHARP_add_to
    # tambem leva o fator n - 1. Sem isso (versao de 17/11, binario choptuik_n3 716d1990...) a iteracao do SHARP_INV
    # converge para a inversa de outro operador, a verificacao exata recusa e o SHARP_INV nao termina. So o SHARP_INV
    # chama essa rotina (SHARP_J_UU_NoENL_alloc e a inversa aproximada); EXTERIOR, SHARP_EXTERIOR, INV e as AUXINV nao.
    ma = (dst / 'MultiField_approximate.c').read_text()
    if nn != 2:
        velho = '\tField_NoENL_DivideByXiRegularized(&temp);\n\tField_mult_DQ_then_add_to((r->comp)+1,&temp,c);'
        assert ma.count(velho) == 1
        ma = ma.replace(velho, '\tField_NoENL_DivideByXiRegularized(&temp);\n\tField_mult_c(&temp,%d); // (n-1)\n'
                        '\tField_mult_DQ_then_add_to((r->comp)+1,&temp,c);' % (nn - 1))
    (dst / 'MultiField_approximate.c').write_text(ma)

    fontes = 'choptuik.c DyadicQ.c Sector.c GI.c Field.c MultiField.c Matrix.c IndexDOF.c Field_approximate.c MultiField_approximate.c'
    cmd = 'gcc -O3 -fcommon -std=c99 -fopenmp %s -lgmp -o choptuik' % fontes
    r = subprocess.run(cmd, shell=True, cwd=dst, capture_output=True, text=True)
    print(r.stderr[-2000:] if r.returncode else 'compilado: %s/choptuik  (deslocamentos 2^-%d, 2^-%d, 2^-%d)' % (dst, s1, s2, s3))
    return r.returncode


if __name__ == '__main__':
    nn = int(sys.argv[1])
    ok2, ok2s, okmu = confere_n2()
    print('tabelas geradas em n = 2 == C original:  GAMMA2 %s   GAMMA2_SHARP completa %s   termos em mu %s' % (ok2, ok2s, okmu))
    if not (ok2 and ok2s and okmu):
        sys.exit(1)
    sys.exit(escreve(nn, sys.argv[2] if len(sys.argv) > 2 else None))
