"""Cadeia FINAL da §5 em n = 3, em fracoes exatas (19/12/2026; revista em 22/12/2026, auditoria final P1, P2 e P4).
M = maior |f|/|e| do INV, lido de final_22dez/M.json, que maior_norma.py so grava com as 654 375 colunas validadas, uma vez
cada. 𝔄 = 672 em m < 3, n < 75; L4 = 9/16; 𝔄# = o de RT. Imprime as fracoes exatas e a margem final. FECHA so com todas as
condicoes verdadeiras; R e comparado com mu_A + mu_B exato."""
import json, os, sys
from fractions import Fraction as Q
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import cadeia_gothicA as cg
D = json.load(open(os.path.join(AQUI, 'final_22dez', 'M.json')))
assert D['colunas'] == 654375, 'M sem cobertura completa'
B = D['maior_B']
M = Q(B, 8192)
print('colunas verificadas: %d (todas); M = %d*2^-13 = %s em %s' % (D['colunas'], B, float(M), D['onde']))
ok, d, c = cg.avalia(672, Q(9, 16), M=M, rotulo='final')
S23, S45, R = d['S23'], c['S45'], d['R']
print('L5 = %s = %.10f' % (c['L5'], float(c['L5'])))
print('L6 = %s = %.10f' % (c['L6'], float(c['L6'])))
print('S1 = %s;  S2 = %.10f;  S3 = %.10f;  S45 = %s;  R = %s' % (d['S1'], float(d['S2min']), float(d['S3min']), S45, R))
lhs1 = d['S1'] + S23 * R + S45 * R * R / 2
print('(r1) S1 + S23 R + S45 R^2/2 = %.6e <= R = %.6e: %s (folga relativa %.4f)' % (float(lhs1), float(R), lhs1 <= R, float(1 - lhs1 / R)))
m2 = 1 - (S23 + S45 * R)
print('(r2) S23 + S45 R = %.10f < 1: %s;  margem 1 - (S23 + S45 R) = %.6f' % (float(S23 + S45 * R), m2 > 0, float(m2)))
print('(r3) R < kappa* (mu_A + mu_B) = %.10f: %s' % (float(d['mu_inf']), R < d['mu_inf']))
print('condicao sharp: %.6f < 1' % float(d['sharp_lhs']))
for nome, v in list(d['fixas'].items()) + list(d['condicoes'].items()):
    print('   %-58s %s' % (nome, v))
print('caudas: principal %.10f <= %s; sharp %.10f <= 5/8' % (float(c['cauda']), c['L4'], float(c['caudas'])))
lim = 100; hi = 2000
while hi - lim > 1:
    mid = (lim + hi) // 2
    if cg.avalia(672, Q(9, 16), M=mid, mostra=False)[0]: lim = mid
    else: hi = mid
print('maior M (inteiro) com que ainda fecha: %d;  CADEIA FECHA: %s' % (lim, 'SIM' if ok else 'NAO'))
sys.exit(0 if ok else 1)
