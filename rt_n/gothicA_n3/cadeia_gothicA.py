"""19/12/2026: cadeia da §5 (rt_n/cadeia_s5.py, aritmetica racional exata) com o 𝔄 novo de n = 3.

O que muda em relacao a RT (TeX ~2311-2335):
  L5 >= ||U^-1 𝔄^-1|| <= (1 - ||𝔄|| 2^-16)^-1            (como RT; ||𝔄|| = maior fator de 𝔄)
  L6 >= ||U^-1||:
    (RT)  L6 = ||𝔄|| (1 - ||𝔄|| 2^-16)^-1                 [usa so ||V 𝔄^-1|| <= 1]
    (Mx)  L6 = M (1 - 2^-16)^-1, M = max_e |Ve|/|e|       [primeira serie de Neumann do TeX: U^-1 = V (1 - (1 - UV))^-1]
  L4: >= o maior valor do EXTERIOR com o 𝔄 novo e >= l4EXTRA2.
  𝔄# (sistema sharp) pode ficar o de RT (SHARP_INV em m <= 2: <= 27; ver LEIAME) ou o mesmo 𝔄 novo.
Entradas do refB: avalia_B2.txt (L2 = 2744*2^-32, |mu_B| <= 87*2^-40, L3 = 1,39e-15).
Correcao de 22/12/2026 (auditoria final, P1): `avalia` devolve ok (e imprime FECHA) so com todas as condicoes verdadeiras,
inclusive as fixas; R e testado contra mu_A + mu_B exato, lido de RefA.dat e B2.dat.
Uso: python3 cadeia_gothicA.py
"""
import os, sys
from fractions import Fraction as Q
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(AQUI))
import cadeia_s5 as cs

RT_N = os.path.dirname(AQUI)
mu3 = cs.mu_do_arquivo(os.path.join(RT_N, 'n3', 'RefA.dat'))
assert mu3 == Q(173614367557, 2 ** 40)
mu_ref = cs.mu_do_arquivo(os.path.join(RT_N, 'refb_n3', 'B2.dat'))     # mu_A + mu_B, exato
g3, g3s = cs.constantes_gamma2(os.path.join(RT_N, 'n3', 'choptuik.c'))
f3, f3s = cs.fatores_gamma1(os.path.join(RT_N, 'n3', 'choptuik.c'))
L2, mub, L3 = cs.le_avalia(os.path.join(RT_N, 'refb_n3', 'avalia_B2.txt'))
T16 = Q(1, 2 ** 16)


def avalia(A0, L4, M=None, A0s=256, Ms=None, rotulo='', mostra=True):
    """A0 = ||𝔄||, A0s = ||𝔄#||; M (Ms): maior |Ve|/|e| medido (se dado, L6 (L5#) pela serie de Neumann direta)."""
    L5 = 1 / (1 - Q(A0) * T16)
    L6 = Q(M) / (1 - T16) if M is not None else Q(A0) * L5
    L4s_ = 1 / (1 - Q(A0s) * T16)                         # L4# (sharp) = ||U#^-1 𝔄#^-1||
    L5s_ = Q(Ms) / (1 - T16) if Ms is not None else Q(A0s) * L4s_
    S4 = Q(2) ** cs.potencia_acima(L6 * 114 * (1 + Q(200, 9)))
    S5 = Q(2) ** cs.potencia_acima(g3 * L6 * 114)
    c = cs.constantes_fixas(3, mu3, Q(114), Q(15, 2), Q(5), S4, S5, g3, g3s, f3, f3s)
    c.update(L4=Q(L4), L5=L5, L6=L6, L4s=L4s_, L5s=L5s_)
    c.update(nGA=Q(A0), nGAs=Q(A0s))                      # ||𝔄|| e ||𝔄#|| nas caudas
    ok, d = cs.janela(c, L2, mub, L3, mu_ref=mu_ref)      # ok: todas as condicoes, inclusive as fixas
    fix = d['fixas']
    margem = None
    if 'R' in d:
        margem = 1 - (d['S23'] + c['S45'] * d['R'])
    if mostra:
      print('%-34s A0=%5s L4=%-7s L5=%.5f L6=%8.3f | S2=%.4f S3=%.4f S45=2^%d R=%s  1-(S23+S45 R)=%s  sharp=%s  fixas=%s  FECHA=%s' % (
        rotulo, A0, '%.5f' % float(L4), float(L5), float(L6), float(d['S2min']), float(d['S3min']),
        cs.potencia_acima(c['S45']), ('2^%d' % d['R_log2']) if 'R' in d else '-',
        ('%.4f' % float(margem)) if margem is not None else '-',
        ('%.3f' % float(d['sharp_lhs'])) if 'sharp_lhs' in d else '-', all(fix.values()), ok))
    return ok, d, c


if __name__ == '__main__':
    print('teste de M: m = 0 e 1, n < 40 (teste_m01/); m = 2: INV_2_0_1_75 (false_18dez/)')
    print('refB (B2): L2 = %s = %.4e, |mu_B| <= %.3e, L3 = %.3e' % (L2, float(L2), float(mub), float(L3)))
    M1 = Q(3598395, 8192)        # 3_1_1_13: 439,26 (maior |f|/|e| medido em m = 1, n < 40; ver LEIAME)
    print('\nRegressao: 𝔄 de RT (A0 = 256), L6 = 258 como no TeX:')
    avalia(256, Q(5, 8), rotulo='RT, L6 pela 𝔄')
    print('\n(1) So aumentar 𝔄 (L6 pela 𝔄, como RT):')
    for A0 in (448, 512, 672):
        for L4 in (Q(5, 8), Q(9, 16)):
            avalia(A0, L4, rotulo='so 𝔄')
    print('\n(2) 𝔄 novo e L6 pela norma medida M = %.2f (serie de Neumann direta):' % float(M1))
    for A0 in (512, 672, 704):
        for L4 in (Q(5, 8), Q(19, 32), Q(9, 16)):
            avalia(A0, L4, M=M1, rotulo='𝔄 + L6 = M/(1-2^-16)')
    print('\n(3) maior M (L6 = M/(1-2^-16)) com que a cadeia ainda fecha:')
    for A0 in (512, 672):
        for L4 in (Q(5, 8), Q(19, 32), Q(9, 16)):
            lo, hi = 100, 2000
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if avalia(A0, L4, M=mid, mostra=False)[0]: lo = mid
                else: hi = mid
            print('   A0 = %d, L4 = %.5f: M <= %d' % (A0, float(L4), lo))

    print('\n(4) proposta: 𝔄 = 672 em m < 3, n < 75; L6 = M/(1 - 2^-16); L4 = 9/16; 𝔄# = o de RT:')
    ok, d, c = avalia(672, Q(9, 16), M=M1, rotulo='proposta')
    print('   S1 = %s, S2 = %s, S3 = %s (exatos, truncados): S23 + S45 R = %.6f' % (d['S1'], float(d['S2min']), float(d['S3min']),
          float(d['S23'] + c['S45'] * d['R'])))
    print('   ||omega - refA|| <= L2 + R = %.4e; R = 2^%d = %.3e' % (float(L2 + d['R']), d['R_log2'], float(d['R'])))
    print('   l4EXTRA2: ||𝔄||(K2 M1 + M2 K3) + M3 K3 = %.10f <= L4 = 0.5625' % float(c['cauda']))
    ruim, _, cr = avalia(672, Q(1, 10), M=M1, rotulo='controle: L4 = 1/10')
    assert ok and not ruim and not all(cs.confere_fixas(cr).values())
    print('   controle: com L4 = 1/10 a cauda falha e a resposta e FECHA=False (antes de 22/12 era True)')
