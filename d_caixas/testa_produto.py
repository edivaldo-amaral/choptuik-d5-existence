"""Confere F, L0 e K0 por convolucao direta (SistemaN) contra os de rt_num.py (FFT em dupla)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import continua_caixas as cc, numpy as np, rt_num as rn
pior, g = 0, np.random.default_rng(3)
for D in (3.5, 5.0, 8.0):
    mu, C, _, _ = cc.semente(D - 2)
    M, N = 12, 20
    C = rn.trunca(C, M, N)
    A, B = cc.SistemaN(D - 2, M, N, True), rn.Sistema(D - 2, M, N)
    H = cc.CaixaP(M, N, 'A').unpack(g.standard_normal(cc.CaixaP(M, N, 'A').dim))
    c = cc.CaixaP(M, N, 'B', 2).unpack(g.standard_normal(cc.CaixaP(M, N, 'B', 2).dim))
    E = lambda X: X.astype(cc.CLD)
    for nome, a, b in (('F', A.F(cc.LD(mu), E(C)), B.F(mu, C)), ('L0', A.L0(cc.LD(mu), E(C), E(H)), B.L0(mu, C, H)),
                       ('K0', A.K0(cc.LD(mu), E(C), E(c)), B.K0(mu, C, c))):
        d = float(np.abs(a - b).max() / np.abs(b).max()) if nome != 'F' else float(np.abs(a - b).max())
        pior = max(pior, d)
        print('D = %g %s dif %.1e' % (D, nome, d))
print('OK' if pior < 1e-14 else 'FALHA')
sys.exit(int(pior >= 1e-14))
