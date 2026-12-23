"""Cadeia de constantes da secao 5 de RT (choptuik.tex, "Approximate solution yields true solution" e
"Parameter values and Computer assisted results"), em aritmetica racional exata, para n = 2 (regressao: as
condicoes ZZ do comentario Mathematica do TeX) e n = 3 (D = 5) com um refB qualquer.

Entradas que dependem do refB (as marcadas (**) no TeX): L2 >= ||refB||, mub >= |mu_refB|, L3 >= ||S Omega+(refA+refB)||.
Com elas o script escolhe S1, S2, S3 (os menores valores diadicos validos), o menor R = 2^-k que satisfaz
  S1 + S23 R + S45 R^2 / 2 <= R,  S23 + S45 R < 1,  R < kappa_* (mu_refA + mu_refB),
e confere a condicao do sistema sharp
  (mub + R) L5# K2# (1 + K1#) + c# L5# K2# L2# + L4# L3# < 1,  com L2# = L2 + R (desigualdade triangular, como RT).
Tambem confere (l4EXTRA2) e (l3sharpEXTRA2), que usam M1, M2, M3.

Correcao de 10/12/2026 (achado da auditoria DeepSeek, conferido em rt_n/constante_gamma2.py): as constantes "3" de
||S Xi Gamma_2(v, w)|| <= 3 ||v|| ||w|| (choptuik.tex:1645) e ||Gamma_2#(v, .)|| <= 3 ||v|| (choptuik.tex:1863) valem
para as tabelas de n = 2; em n = 3 sao c = 6 e c# = 5. Elas entram em S3 (termo 2 c L2; RT: 6 L2), em S5 >= c L6 K2
(RT: 3 L6 K2) e na condicao sharp (c# L5# K2# L2#; RT: 3 ...). Aqui c e c# sao lidas dos macros do C de cada n.

Correcao de 11/12/2026 (revisao dos literais de n = 2): a cota de M1 (choptuik.tex:2041) usa
||KQ S Gamma_1 KTbar|| <= 4 ||kq Band_{1,1} BandI_{2,1} ktbar||, e esse 4 e o mesmo de K1 = 4 kappa_2^-1 (...)^-1:
2 (de R_xi = 2 Band_{1,1} BandI_{2,1}) vezes o fator 2 de Gamma_1 em n = 2. Em n = 3 o fator de Gamma_1 e 5, logo
M1 = 10 mu_A kappa_2^-(n(kt)-n(kq)+1) (1 - kappa_2^-2)^-1 (o lado sharp, TeX:2124, pede 2 (n - 1) = 4 <= 10).
K1, K1# e o fator de M1 agora saem dos macros (constante_gamma2.fator_gamma1, fator_gamma1_sharp).

Correcao de 22/12/2026 (auditoria final, P1 e P2): M1 e M2 em fracoes exatas (antes, logaritmos em double); a terceira
condicao de R usa mu_refA + mu_refB (TeX:1789), aqui pelo limite inferior mu_refA - mub ou, se dado, pelo valor exato;
o R inicial da busca sai de R >= S1, sem raiz em double; e `janela` so devolve ok = True se TODAS as condicoes, inclusive
as fixas (l4EXTRA2, l3sharpEXTRA2, S4, S5, K2), forem verdadeiras. Nenhuma comparacao passa por ponto flutuante.

ATENCAO: a parte n = 3 deste script usa os L4, L5, L6 e 𝔄 do TeX, que NAO valem em n = 3 (o INV tem |f|/|e| = 439 > 256).
A cadeia final de n = 3 e gothicA_n3/cadeia_passo2.py.

Uso: python3 rt_n/cadeia_s5.py                      (regressao n = 2 e a janela de n = 3)
     python3 rt_n/cadeia_s5.py avalia_B2.txt        (n = 3 com L2, mub, L3 lidos da saida de AvaliaRef)
"""
import math
import os
import re
import sys
from fractions import Fraction as Q

import constante_gamma2 as cg2

AQUI = os.path.dirname(os.path.abspath(__file__))

K1W, K2W = Q(65, 64), Q(5, 4)          # kappa_1, kappa_2
KAST = Q(1)                            # kappa_*
MS, NS_, MT, NT, MQ, NQ = 250, 750, 1600, 4800, 1350, 4050
NORMA_GA = 256                         # ||gothic A|| = ||gothic A#|| no TeX (n = 3: c['nGA'], c['nGAs'])


def potencia_acima(x):
    """Menor 2^k (k inteiro) >= x > 0."""
    x = Q(x)
    k = x.numerator.bit_length() - x.denominator.bit_length()        # chute inteiro; os lacos abaixo sao exatos
    while Q(2) ** k < x:
        k += 1
    while Q(2) ** (k - 1) >= x:
        k -= 1
    return k


def constantes_gamma2(fonte_c):
    """c e c# das cotas de Gamma_2 e Gamma_2#, lidas dos macros do choptuik.c (ver constante_gamma2.py)."""
    txt = open(fonte_c).read()
    return cg2.constante(txt, '_sp_GAMMA2_AUX_A_', 2)[0], cg2.constante(txt, '_sp_GAMMA2_SHARP_AUX_A_', 1)[0]


def fatores_gamma1(fonte_c):
    """Fatores de K1 = f ||R_xi|| e K1# = f# ||R_xi||, lidos do C da mesma pasta de fonte_c."""
    pasta = os.path.dirname(fonte_c)
    return cg2.fator_gamma1(pasta)[0], Q(cg2.fator_gamma1_sharp(pasta))


def constantes_fixas(n, mu_a, K2b, L1, L1s, S4, S5, cG2, cG2s, fK1, fK1s):
    """As constantes que nao dependem do refB. K2b, K2#b: cotas de ||O_mu^-1 D_O|| (impressas pelo codigo).
    cG2, cG2s: constantes das cotas de Gamma_2 e Gamma_2# (RT, n = 2: 3 e 3).
    fK1, fK1s: fatores de Gamma_1 e Gamma_1# lidos do C (n = 2: 2 e 1)."""
    R_ = 4 / K2W / (1 - (1 / K2W) ** 2) / 2          # ||R_xi|| <= 2 kappa_2^-1 (1 - kappa_2^-2)^-1 = 40/9
    assert fK1 == max(Q(n - 1) + Q(n * (n - 1), 2), Q(2), Q(n)) and fK1s == n - 1   # formula de n geral
    K1 = fK1 * R_
    K1s = fK1s * R_
    K2 = 2 / mu_a * (1 + 1 / K2W) / (1 - 1 / K2W)
    c = dict(n=n, mu_a=mu_a, K1=K1, K1s=K1s, K2=K2, K2b=K2b, K2s=K2, K2sb=K2b, L1=L1, L1s=L1s,
             L4=Q(625, 1000), L5=Q(1004, 1000), L6=Q(258),
             L3s=Q(625, 1000), L4s=Q(1004, 1000), L5s=Q(258), S4=S4, S5=S5, cG2=cG2, cG2s=cG2s,
             fM1=2 * max(fK1, fK1s), nGA=Q(NORMA_GA), nGAs=Q(NORMA_GA))
    c['K3'] = mu_a * K1 + 2 * L1
    c['K3s'] = mu_a * K1s + L1s
    c['S45'] = max(S4, 2 * S5)
    # M1, M2, M3 (TeX:2003-2007), em fracoes exatas
    c['M1'] = c['fM1'] * mu_a * (1 / K2W) ** (NT - NQ + 1) / (1 - (1 / K2W) ** 2)
    c['M2'] = 4 / mu_a * (1 / K2W) ** (NQ - NS_ + 1) / (1 - 1 / K2W)
    c['M3'] = 2 / (1 - 1 / K2W) * max(Q(2, MQ), 1 / mu_a * Q(1, NQ - 1)) * (1 + 1 / K2W)
    return c


def confere_fixas(c):
    ok = {}
    ok['K2 <= K2bound'] = c['K2'] <= c['K2b']
    ok['L6 K2 (1+K1)/kappa* <= S4'] = c['L6'] * c['K2b'] * (1 + c['K1']) / KAST <= c['S4']
    ok['c L6 K2 <= S5 (c = %s)' % c['cG2']] = c['cG2'] * c['L6'] * c['K2b'] <= c['S5']
    c['cauda'] = c['nGA'] * (c['K2b'] * c['M1'] + c['M2'] * c['K3']) + c['M3'] * c['K3']
    c['caudas'] = c['nGAs'] * (c['K2sb'] * c['M1'] + c['M2'] * c['K3s']) + c['M3'] * c['K3s']
    ok['l4EXTRA2: ||A||(K2 M1 + M2 K3) + M3 K3 <= L4'] = c['cauda'] <= c['L4']
    ok['l3sharpEXTRA2: ||A#||(K2# M1 + M2 K3#) + M3 K3# <= L3#'] = c['caudas'] <= c['L3s']
    return ok


def janela(c, L2, mub, L3, S2=None, S3=None, mu_ref=None):
    """Escolhe S1, S2, S3 e R; devolve (ok, detalhes). ok = True so com TODAS as condicoes verdadeiras, inclusive as de
    confere_fixas (em detalhes['fixas']). mu_ref: valor exato de mu_refA + mu_refB; sem ele usa mu_refA - mub."""
    fixas = confere_fixas(c)
    mu_inf = c['mu_a'] - mub if mu_ref is None else Q(mu_ref)
    assert abs(mu_inf - c['mu_a']) <= mub
    K2b, L6 = c['K2b'], c['L6']
    S1 = Q(2) ** potencia_acima(L6 * K2b * L3) if L3 > 0 else Q(0)
    S2min = L6 * K2b * (1 + c['K1']) * L2 / KAST
    S3min = L6 * K2b * (mub + mub * c['K1'] + 2 * c['cG2'] * L2) + c['L5'] * c['L4']
    S2 = S2 if S2 is not None else S2min
    S3 = S3 if S3 is not None else S3min
    S23, S45 = max(S2, S3), c['S45']
    det = dict(S1=S1, S2min=S2min, S3min=S3min, S23=S23, S45=S45, fixas=fixas, mu_inf=mu_inf)
    disc = (1 - S23) ** 2 - 2 * S45 * S1
    det['L3_max'] = (1 - S23) ** 2 / (2 * S45) / (L6 * K2b)        # maior L3 que ainda admite algum R
    if disc < 0:
        return False, det
    k = potencia_acima(S1) if S1 > 0 else -1000                    # a primeira condicao exige R >= S1
    while True:
        R = Q(2) ** k
        if S1 + S23 * R + S45 * R * R / 2 <= R and S23 + S45 * R < 1 and R < KAST * mu_inf:
            break
        k += 1
        if k > 0:
            return False, det
    det['R'] = R
    det['R_log2'] = k
    L2s = L2 + R
    sharp = (mub + R) * c['L5s'] * c['K2sb'] * (1 + c['K1s']) + c['cG2s'] * c['L5s'] * c['K2sb'] * L2s + c['L4s'] * c['L3s']
    det['sharp_lhs'] = sharp
    det['dist_omega_refA'] = L2 + R                     # ||omega - refA|| <= L2 + R (entra no espectral)
    det['condicoes'] = {'(r1) S1 + S23 R + S45 R^2/2 <= R': S1 + S23 * R + S45 * R * R / 2 <= R,
                        '(r2) S23 + S45 R < 1': S23 + S45 * R < 1,
                        '(r3) R < kappa* (mu_A + mu_B)': R < KAST * mu_inf,
                        'condicao sharp < 1': sharp < 1, 'S2, S3 >= minimos': S2min <= S2 and S3min <= S3}
    ok = all(fixas.values()) and all(det['condicoes'].values())
    return ok, det


def le_avalia(fn):
    t = open(fn).read()
    t = t[t.index('Loading difference field'):]      # so a parte do refB = (refA+refB) - refA
    def num(pad):
        m = re.search(pad + r'\s*<=\s*(-?\d+)\*2\^\((-?\d+)\)', t)
        return Q(int(m.group(1))) * Q(2) ** int(m.group(2))
    L2 = num(r'\(l1 norm of omega\)')
    mub = num(r'\(abs value of mu\)')
    L3 = num(r'\(l1 norm of SBold\(OmegaPlus\(refAplusB\)\)\)')
    return L2, mub, L3


def mu_do_arquivo(fn):
    """mu exato de um arquivo mu_MultiField (RefA.dat, B2.dat)."""
    m = re.match(r'\s*mu_MultiField\s+DyadicQ\s+TwoExp\s+(-?\d+)\s+coeff\s+(-?\d+)\s', open(fn).read(400))
    return Q(int(m.group(2))) * Q(2) ** int(m.group(1))


def fmt(x):
    return '%.3e' % float(x)


def main():
    # ---- regressao: n = 2, valores do TeX de RT ----
    mu2 = Q(722873400, 2 ** 32)
    g2, g2s = constantes_gamma2(os.path.join(AQUI, 'orig', 'choptuik.c'))
    assert g2 == 3 and g2s == 3, (g2, g2s)               # os "3" do TeX de RT
    f2, f2s = fatores_gamma1(os.path.join(AQUI, 'orig', 'choptuik.c'))
    c2 = constantes_fixas(2, mu2, Q(107), Q(21, 2), Q(8), Q(2) ** 19, Q(2) ** 17, g2, g2s, f2, f2s)
    assert c2['fM1'] == 4                                 # o "4" de M1 no TeX
    print('n = 2 (RT): K1 = %s, K1# = %s, K2 = %.4f <= 107, K3 = %.4f, K3# = %.4f, M3 = %.5f, c = %s, c# = %s' % (
        c2['K1'], c2['K1s'], float(c2['K2']), float(c2['K3']), float(c2['K3s']), float(c2['M3']), g2, g2s))
    for k, v in confere_fixas(c2).items():
        print('   %-55s %s' % (k, v))
    ok, d = janela(c2, Q(2) ** -25, Q(43) * Q(2) ** -40, Q(2) ** -294, S2=Q(1, 100), S3=Q(64, 100))
    print('   refB de RT (L2 = 2^-25, |mu_B| <= 43*2^-40, L3 = 2^-294, S2 = 0,01, S3 = 0,64): ok = %s, R = 2^%d '
          '(TeX: 2^-277), lado esquerdo sharp = %s' % (ok, d.get('R_log2', 0), fmt(d['sharp_lhs'])))

    # ---- n = 3 ----
    mu3 = Q(173614367557, 2 ** 40)                      # coeff do RefA.dat de n = 3 (TwoExp -40)
    g3, g3s = constantes_gamma2(os.path.join(AQUI, 'n3', 'choptuik.c'))
    S5_3 = Q(2) ** potencia_acima(g3 * 258 * Q(114))   # menor 2^k >= c L6 K2
    f3, f3s = fatores_gamma1(os.path.join(AQUI, 'n3', 'choptuik.c'))
    c3 = constantes_fixas(3, mu3, Q(114), Q(15, 2), Q(5), Q(2) ** 20, S5_3, g3, g3s, f3, f3s)
    print('\nn = 3, com os L4, L5, L6 e 𝔄 do TeX (NAO certificados em n = 3; a cadeia final e gothicA_n3/cadeia_passo2.py):')
    print('   K1 = %s, K1# = %s, K2 = %.4f <= 114, K3 = %.4f, K3# = %.4f, M3 = %.5f, c = %s, c# = %s, S5 = 2^%d' % (
        c3['K1'], c3['K1s'], float(c3['K2']), float(c3['K3']), float(c3['K3s']), float(c3['M3']), g3, g3s,
        potencia_acima(S5_3)))
    for k, v in confere_fixas(c3).items():
        print('   %-55s %s' % (k, v))
    if len(sys.argv) > 1:
        L2, mub, L3 = le_avalia(sys.argv[1])
        print('   refB de %s: L2 = %s, |mu_B| = %s, L3 = %s' % (sys.argv[1], fmt(L2), fmt(mub), fmt(L3)))
        ok, d = janela(c3, L2, mub, L3)
        print('   S1 = 2^%d, S2 = %s, S3 = %s, S45 = 2^20; L3 maximo admissivel = %s' % (
            potencia_acima(d['S1']) if d['S1'] else 0, fmt(d['S2min']), fmt(d['S3min']), fmt(d['L3_max'])))
        if 'R' in d:
            print('   R = 2^%d = %s; lado esquerdo sharp = %s (< 1); ||omega - refA|| <= L2 + R = %s' % (
                d['R_log2'], fmt(d['R']), fmt(d['sharp_lhs']), fmt(d['dist_omega_refA'])))
        print('   desigualdades com os valores do TeX: %s (NAO e a cadeia final: em n = 3 L6 = 258 e falso)' % (
            'fecham' if ok else 'nao fecham'))
    else:
        # janela: maior L3 admissivel para refB pequeno (L2 = 2^-25, |mu_B| = 2^-34)
        ok, d = janela(c3, Q(2) ** -25, Q(2) ** -34, Q(10) ** -14)
        print('   com L2 = 2^-25, |mu_B| = 2^-34: L3 maximo = %s; com L3 = 1e-14: R = 2^%d, sharp = %s, ok = %s' % (
            fmt(d['L3_max']), d.get('R_log2', 0), fmt(d['sharp_lhs']), ok))


if __name__ == '__main__':
    main()
