"""Onde a dimensao entra na prova de RT, e estimativas (ponto flutuante) das constantes em n = 2, 3.

1. Tabelas no formato dos macros C de RT (ext/rt-src/anc/sourcecode):
     GAMMA1_macro.c        Gamma_1 v, linhas (Omega_1, Omega_2, Omega_2#, Omega_3, Omega_4);
     GAMMA2_macro.c        L(linha, k): Gamma_2(v, w) = sum_k 2^-2 L(linha,k)(v) * R_k(w),
                           R_0 = w1, R_{1,2} = w2 +- Pw2, R_{3,4} = w3 +- Pw3, R_{5,6} = w4 +- Pw4;
     GAMMA2_SHARP (restrito, usado por K e SHARP_INV):  k = 1: 2 w1, k = 4, 5: w2# +- Pw2#.
   Derivadas de rt_num.quad (n geral) e do K(s) do LEIAME; em n = 2 conferidas contra o C.
   Para n = 3 o coeficiente 2/n = 2/3 nao e diadico; com omega_4 = sqrt(n/2) w4 (isto e,
   Ric = n dphi x dphi) todos os coeficientes ficam diadicos.
2. Constantes da secao 5 de RT, em ponto flutuante: K1 = ||S Gamma_1||, K2 = 18/mu,
   L1 = ||S Xi Gamma_2(ref, .)|| ("DedicatedGAMMA2"), K3 = mu K1 + 2 L1 e as versoes sharp.
   Em n = 2 devem reproduzir RT: K1 = 80/9, K2 <= 107, L1 <= 10.5, K3 <= 22.5,
   K1# = 40/9, L1# <= 8, K3# <= 8.75.
Uso: python3 constantes_rt_n.py
"""
import numpy as np
import sympy as sp

import rt_num as rn

V = sp.symbols('v1 v2 Pv2 v3 Pv3 v4 Pv4')
v1, v2, Pv2, v3, Pv3, v4, Pv4 = V
nS = sp.Symbol('n', positive=True)
LINHAS = ['1', '2', '2s', '3', '4']
K1W, K2W = sp.Rational(65, 64), sp.Rational(5, 4)


def tabela_gamma2(nn, reescala):
    """L[linha][k] como expressoes lineares nos campos de fundo."""
    eps = sp.Symbol('eps')
    w1, e2, o2, e3, o3, e4, o4 = sp.symbols('w1 e2 o2 e3 o3 e4 o4')
    s = sp.sqrt(nn / 2) if reescala else 1
    args = (v1 + eps * w1, v2 + eps * (e2 + o2), Pv2 + eps * (e2 - o2), v3 + eps * (e3 + o3),
            Pv3 + eps * (e3 - o3), s * (v4 + eps * (e4 + o4)), s * (Pv4 + eps * (e4 - o4)))
    Q = rn.quad(nn, *args)
    Q['4'] = Q['4'] / s
    partes = [w1, e2, o2, e3, o3, e4, o4]
    L = {}
    for lin in LINHAS:
        g2 = sp.expand(sp.diff(Q[lin], eps).subs(eps, 0) / 2)          # Gamma_2(v, w)
        # coef da parte k;  L_0 = 4 coef(w1),  L_k = 2 coef(parte) (R_k = 2 parte)
        L[lin] = [sp.nsimplify(sp.expand((4 if k == 0 else 2) * sp.diff(g2, p)), rational=True)
                  for k, p in enumerate(partes)]
    return L


def tabela_gamma1(nn):
    return {'1': nn * v1, '2': (nn - 1) * v1 + v2 - Pv2, '2s': 2 * Pv3 - 2 * Pv2,
            '3': -nn * (nn - 1) / 2 * v1, '4': nn / 2 * (v4 - Pv4)}


def tabela_sharp_restrita(nn):
    """K(s) do LEIAME: L#[linha][k], k = 1 (R = 2 c1), 4, 5 (R = c2 +- P c2 = 2 e, 2 o)."""
    c1, e, o = sp.symbols('c1 e o')
    w2m, w2p, w3m, w3p = v2, -Pv2, v3, -Pv3
    c2, Pc2 = e + o, e - o
    k1 = (sp.Rational(1, 2) * (w2m - w2p + w3p - w3m) * c1
          - sp.Rational(1, 4) * ((nn - 1) * (v1 + w2m - w2p) + 2 * w3m) * Pc2
          - sp.Rational(1, 4) * ((nn - 1) * (v1 - w2m + w2p) + 2 * w3p) * c2)
    k2 = (sp.Rational(1, 2) * (nn - 1) * (v1 - w2m - w2p) * c1
          - sp.Rational(1, 2) * ((nn - 1) * (v1 - w2m) + (nn + 1) * w2p) * c2)
    return {lin: [sp.expand(2 * sp.diff(sp.expand(k), p)) for p in (c1, e, o)] for lin, k in (('1', k1), ('2', k2))}


# tabelas do C de RT (n = 2), transcritas de GAMMA2_macro.c / GAMMA2_SHARP_macro.c
C_GAMMA2_N2 = {
    ('1', 0): 3 * Pv2 - 2 * Pv3 + v1 - v2, ('1', 1): Pv2 + 2 * Pv3 + v1 + v2, ('1', 2): -2 * v1,
    ('1', 3): Pv2 - v1 + v2, ('1', 4): -Pv2 + v1 - v2, ('1', 5): -2 * Pv4, ('1', 6): 2 * Pv4,
    ('2', 0): Pv2 + v1 - v2, ('2', 1): 2 * Pv2 + 2 * v2, ('2', 2): Pv2 - v1 - v2,
    ('2s', 1): -2 * Pv2 + 2 * Pv3, ('2s', 2): 2 * Pv2 - 2 * Pv3, ('2s', 3): 2 * Pv2, ('2s', 4): -2 * Pv2,
    ('2s', 5): -2 * Pv4, ('2s', 6): 2 * Pv4,
    ('3', 0): -Pv2 - v1 + v2, ('3', 1): -Pv2 - v2, ('3', 2): v1, ('3', 5): Pv4 + v4, ('3', 6): Pv4 - v4,
    ('4', 1): Pv4 + v4, ('4', 2): Pv4 - v4, ('4', 5): Pv2 + v2, ('4', 6): Pv2 - v2,
}
C_SHARP_N2 = {('1', 0): Pv2 - Pv3 + v2 - v3, ('2', 0): Pv2 + v1 - v2,
              ('1', 1): Pv3 - v1 - v3, ('2', 1): 3 * Pv2 - v1 + v2,
              ('1', 2): Pv2 + Pv3 + v2 + v3, ('2', 2): 3 * Pv2 - v1 + v2}


def confere_n2():
    L = tabela_gamma2(2, False)
    ok = all(sp.expand(L[lin][k] - C_GAMMA2_N2.get((lin, k), 0)) == 0 for lin in LINHAS for k in range(7))
    Ls = tabela_sharp_restrita(2)
    ok_s = all(sp.expand(Ls[lin][k] - C_SHARP_N2[(lin, k)]) == 0 for lin in ('1', '2') for k in range(3))
    return ok, ok_s


def diadico(e):
    return all(sp.Rational(c).q & (sp.Rational(c).q - 1) == 0 for c in sp.Poly(e, *V).coeffs()) if e != 0 else True


# ----------------------------------------------------------------------------- normas (ponto flutuante)

def norma(C):
    Mb, Nb = C.shape[-2:]
    m, n = np.arange(Mb)[:, None], np.arange(Nb)[None, :]
    w = (2 - (m == 0)) * (2 - (n == 0)) * float(K1W) ** m * float(K2W) ** n
    return float((w * (np.abs(C.real) + np.abs(C.imag))).sum())


def campos(C):
    return {v1: C[0], v2: C[1], Pv2: rn.par(C[1]), v3: C[2], Pv3: rn.par(C[2]), v4: C[3], Pv4: rn.par(C[3])}


def avalia(expr, F):
    out = 0
    for s_, c in sp.Poly(expr, *V).terms() if expr != 0 else []:
        sym = V[s_.index(1)]
        out = out + float(c) * F[sym]
    return out if not isinstance(out, int) else 0 * F[v1]


def constantes(nn, mu, C, reescala=False):
    F = campos(C)
    if reescala:                                   # w4 = omega_4 / sqrt(n/2)
        s = np.sqrt(nn / 2)
        F[v4], F[Pv4] = F[v4] / s, F[Pv4] / s
    L = tabela_gamma2(nn, reescala)
    sel = ['1', '2', '3', '4']
    L1 = 0.0
    for k in range(7):
        tot = 0.0
        for lin in sel:
            y = avalia(L[lin][k], F) * (0.5 if k == 0 else 1.0)
            if lin == '1':                         # S: parte impar da linha 1 -> projeta o coeficiente
                y = (y + rn.par(y)) / 2 if k % 2 == 0 else (y - rn.par(y)) / 2
            tot += norma(y)
        L1 = max(L1, tot / 2)                       # tot = ||2 S Xi Gamma_2||; L1 limita S Xi Gamma_2
    Ls = tabela_sharp_restrita(nn)
    L1s = max(sum(norma(0.5 * avalia(Ls[lin][k], F)) for lin in ('1', '2')) for k in range(3))
    R = 2 * float(K2W) / (float(K2W) ** 2 - 1)     # ||R_xi|| = 40/9
    K1 = max((nn - 1) + nn * (nn - 1) / 2, 2.0, nn) * R
    K1s = (nn - 1) * R
    K2 = 2 * (1 + float(K2W)) / ((float(K2W) - 1) * mu)
    return dict(n=nn, mu=mu, K1=K1, K2=K2, L1=L1, K3=mu * K1 + 2 * L1, K1s=K1s, L1s=L1s, K3s=mu * K1s + L1s)


def main():
    ok, ok_s = confere_n2()
    print('Tabelas em n = 2 iguais ao C de RT:  GAMMA2: %s   GAMMA2_SHARP (restrita): %s' % (ok, ok_s))
    print()
    print('GAMMA1 (linhas Omega_1, Omega_2, Omega_2#, Omega_3, Omega_4):')
    for nn in (2, 3, nS):
        g = tabela_gamma1(sp.Integer(nn) if nn != nS else nS)
        print('   n = %s: ' % nn + ' | '.join('%s' % sp.factor(g[l]) for l in LINHAS))
    print()
    for nn, resc in ((sp.Integer(3), False), (sp.Integer(3), True)):
        L = tabela_gamma2(nn, resc)
        nd = [(l, k) for l in LINHAS for k in range(7) if not diadico(L[l][k])]
        print('GAMMA2 L(linha,k), n = 3%s:  entradas nao diadicas: %s' % (
            ' com omega_4 = sqrt(3/2) w4' if resc else '', nd if nd else 'nenhuma'))
        if resc:
            for l in LINHAS:
                for k in range(7):
                    e = L[l][k]
                    old = C_GAMMA2_N2.get((l, k), 0)
                    if e != 0 or old != 0:
                        print('   (%s,%d): n=3: %-34s  n=2: %s' % (l, k, e, old))
    Ls = tabela_sharp_restrita(nS)
    print('\nGAMMA2_SHARP restrita (K), n geral:')
    for l in ('1', '2'):
        for k, kk in enumerate((1, 4, 5)):
            print('   (%s,%d): %s' % (l, kk, sp.factor(Ls[l][k])))
    print()

    mu2, C2 = rn.le_refa()
    z = np.load('fundos_20x48.npz')
    cx = rn.Caixa(20, 48, 'A')
    linhas = [constantes(2, mu2, C2), constantes(2, z['n_2'][0], cx.unpack(z['n_2'][1:]))]
    for nn in (2.5, 3, 3.5):
        y = z['n_%g' % nn]
        linhas.append(constantes(nn, y[0], cx.unpack(y[1:]), reescala=True))
    print('Constantes de RT (ponto flutuante). Primeira linha: RefA; demais: fundo 20x48.')
    print('   n     mu        K1      K2      L1      K3      K1#     L1#     K3#    K3/mu (rel. n=2)')
    base = linhas[0]['K3'] / linhas[0]['mu']
    for r in linhas:
        print('  %.1f  %.6f  %6.3f  %6.1f  %6.3f  %6.3f  %6.3f  %6.3f  %6.3f   %.2f' % (
            r['n'], r['mu'], r['K1'], r['K2'], r['L1'], r['K3'], r['K1s'], r['L1s'], r['K3s'], r['K3'] / r['mu'] / base))
    print('   RT (n=2): K1 = 8.889, K2 <= 107, L1 = 10.5, K3 <= 22.5, K1# = 4.444, L1# = 8, K3# <= 8.75')


if __name__ == '__main__':
    main()
