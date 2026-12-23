"""Confere a montagem direta de continua_caixas.py contra a de rt_num.py (operador aplicado coluna a coluna)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import continua_caixas as cc, numpy as np, rt_num as rn
pior = 0
for D in (3.5, 5.0, 8.0):
    mu, C, _, _ = cc.semente(D - 2)
    M, N = 9, 16
    C = rn.trunca(C, M, N)
    S, V = cc.SistemaP(D - 2, M, N, False), rn.Sistema(D - 2, M, N)
    for nome, cx, A, B in (('L_A', cc.CaixaP(M, N, 'A'), lambda c: cc.matriz_L(S, mu, C, c), lambda: V.matriz_L(mu, C, 'A')[1]),
                           ('K_A', cc.CaixaP(M, N, 'A', 2), lambda c: cc.matriz_K(S, mu, C, c), lambda: V.matriz_K(mu, C, 'A')[1]),
                           ('K_B', cc.CaixaP(M, N, 'B', 2), lambda c: cc.matriz_K(S, mu, C, c), lambda: V.matriz_K(mu, C, 'B')[1])):
        a, b = A(cx), B()
        d = np.abs(a - b).max() / np.abs(b).max()
        pior = max(pior, d)
        print('D = %g %s dim %d dif relativa %.1e' % (D, nome, cx.dim, d))
print('OK' if pior < 1e-14 else 'FALHA')
sys.exit(pior >= 1e-14)
