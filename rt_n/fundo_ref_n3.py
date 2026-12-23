"""Fundo de referencia (RefA) em n = 3 (D = 5) no formato de RT, para rt_n/n3/choptuik.

1. parte do fundo 20x48 de fundos_20x48.npz (n = 3) e faz Newton (rt_num) na caixa 32x64;
2. reescala omega_4 = sqrt(n/2) w4 (convencao do codigo gerado por gera_rt_n.py para n != 2);
3. estende com zeros para 41x101 (a caixa do RefA de RT) e arredonda: campos inteiros*2^-70,
   mu inteiro*2^-40, impondo exatamente as paridades de SSPACE e Re(w4)_{10} = 0.
Uso: python3 fundo_ref_n3.py [Mb Nb]      (padrao 32 64)
"""
import sys
import time
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parent))
import rt_num as rn                                    # noqa: E402
import continua_n as cn                                # noqa: E402

rn.WORKERS = 3
NN = 3


def escreve_refa(fn, mu, C, e_mu=-40, e_c=-70, M=41, N=101):
    C = rn.trunca(C, M, N)
    m, n = np.arange(M)[:, None], np.arange(N)[None, :]
    par_m = (0, 0, 0, 1)
    linhas = ['mu_MultiField', 'DyadicQ', 'TwoExp %d' % e_mu, 'coeff %d' % round(mu * 2.0 ** -e_mu),
              'MultiField', 'num_comp 4']
    for i in range(4):
        X = C[i].copy()
        X[np.broadcast_to((m % 2) != par_m[i], X.shape)] = 0
        if i == 0:
            X[:, 0::2] = 0
        X[0, :] = X[0, :].real
        if i == 3:
            X[1, 0] = 1j * X[1, 0].imag
        re = [[int(round(x * 2.0 ** -e_c)) for x in row] for row in X.real]
        im = [[int(round(x * 2.0 ** -e_c)) for x in row] for row in X.imag]
        corpo = '(' + ','.join('(' + ','.join('(%d,%d)' % (a, b) for a, b in zip(ra, rb)) + ')'
                               for ra, rb in zip(re, im)) + ')'
        linhas += ['Field', 'TwoExp %d' % e_c, 'off_m 0', 'off_n 0', 'num_m %d' % M, 'num_n %d' % N, corpo]
    Path(fn).write_text('\n'.join(linhas) + '\n')


def main():
    Mb, Nb = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (32, 64)
    z = np.load(AQUI.parent / 'fundos_20x48.npz')
    y = z['n_3']
    mu, C = y[0], rn.Caixa(20, 48, 'A').unpack(y[1:])
    C = rn.trunca(C, Mb, Nb)
    cx = rn.Caixa(Mb, Nb, 'A')
    S = rn.Sistema(NN, Mb, Nb)
    t = time.time()
    print('Newton n = 3, caixa %dx%d (dim %d)' % (Mb, Nb, cx.dim), flush=True)
    orig_matriz = S.matriz
    S.matriz = lambda op, cx_, lote=32: orig_matriz(op, cx_, lote)       # lotes menores: menos RAM
    mu, C, res = cn.newton(S, mu, C, cx, tol=5e-14)
    c1, c2 = cn.restricoes(S, mu, C)
    K = rn.K_rt(mu, C)
    print('mu = %.13f  K = %.12f  Delta = %.12f  |F| = %.1e  restricoes %.1e %.1e  (%.0f s)' % (
        mu, K, 2 * K, res, c1, c2, time.time() - t))
    a = np.abs(C)
    print('cauda: max|c| em m = %d: %.1e;  em n = %d: %.1e' % (Mb - 1, a[:, -1, :].max(), Nb - 1, a[:, :, -1].max()))
    np.savez_compressed(AQUI / ('fundo_n3_%dx%d.npz' % (Mb, Nb)), mu=mu, C=C)
    Cw = C.copy()
    Cw[3] = Cw[3] / np.sqrt(NN / 2)
    fn = AQUI / 'n3' / 'RefA.dat'
    if fn.exists() and not (AQUI / 'n3' / 'RefA_n2.dat').exists():
        fn.rename(AQUI / 'n3' / 'RefA_n2.dat')
    escreve_refa(fn, mu, Cw)
    print('escrito', fn)


if __name__ == '__main__':
    main()
