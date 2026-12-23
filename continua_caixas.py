"""Fundo de RT e gamma em D = n + 2 com criterio de convergencia por comparacao entre caixas (preprint, 22/12/2026).

Por que: em D >= 5,75 a caixa 20x48 de continua_d_grande.py passava no criterio de cauda (<= 6e-8) e mesmo assim errava
Delta em 1e-5 (D = 6) a 3e-3 (D = 12). O operador linearizado amplifica o que se perde no truncamento radial (e o
arredondamento) por muitas ordens de grandeza, e a cauda nao ve isso. Aqui:
  - o residuo F(mu, v) e avaliado em precisao estendida (80 bits, eps 1,1e-19); a matriz e o LU ficam em dupla. O Newton
    vira refinamento iterativo: o ponto fixo e a solucao da caixa ate ~ (amplificacao) x 1e-19, nao x 1e-16;
  - s*, s_K, s_B sao autopares refinados do mesmo jeito, na MESMA caixa do fundo (nao numa caixa espectral menor);
  - o mesmo D e resolvido em caixas diferentes, variando M e N; o erro atribuido e a diferenca entre elas.
Nao e rigoroso: e continuacao numerica.

Uso: python continua_caixas.py D MxN[,MxN...] [--saida d_caixas/res.json] [--sem_raizes] [--dupla]
A semente e o fundo 20x48 guardado mais proximo (ou --semente arq.npz); cada caixa parte da solucao da anterior.
"""
import argparse
import json
import os
import time

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '3')

import numpy as np
import scipy.fft as sfft
import scipy.linalg as sla

import rt_num as rn

rn.WORKERS = int(os.environ['OMP_NUM_THREADS'])
LD, CLD = np.longdouble, np.clongdouble
RHO = 1.5


class GradeP(rn.Grade):
    """Grade de rt_num que preserva a precisao da entrada (complex128 ou clongdouble)."""

    def to_grid(self, C):
        Mb, Nb = C.shape[-2:]
        F = np.zeros(C.shape[:-2] + (self.Gt, self.Gth), dtype=C.dtype)
        F[..., :Mb, :Nb] = C
        F[..., :Mb, self.Gth - np.arange(1, Nb)] = C[..., :, 1:]
        cc = np.conj(C[..., 1:, :])
        mi = self.Gt - np.arange(1, Mb)
        F[..., mi, :Nb] = cc
        F[..., mi[:, None], (self.Gth - np.arange(1, Nb))[None, :]] = cc[..., :, 1:]
        return (sfft.ifft2(F, workers=rn.WORKERS) * (self.Gt * self.Gth)).real


class CaixaP(rn.Caixa):
    def unpack(self, x):
        t = CLD if x.dtype == LD else complex
        C = np.zeros(x.shape[:-1] + (self.nc, self.Mb, self.Nb), dtype=t)
        re, im = self.Pt == 0, self.Pt == 1
        C[..., self.I[re], self.M[re], self.N[re]] = x[..., re]
        C[..., self.I[im], self.M[im], self.N[im]] += t(1j) * x[..., im]
        return C


class SistemaP(rn.Sistema):
    """nn em precisao estendida: (nn - 1)/4, 2/nn etc. tem de ser os mesmos em todos os termos ate 1e-19."""

    def __init__(self, nn, M, N, ld):
        super().__init__(nn, M, N)
        self.nn = LD(nn) if ld else float(nn)
        self.g.__class__ = GradeP
        self.gF.__class__ = GradeP


class Sn:
    """Funcao real f(tau_j, theta) = sum_n f_n(tau_j) e^{i n theta}, f_{-n} = f_n, guardada por (j, n >= 0).
    O produto em n e convolucao direta: o erro em cada coeficiente e relativo ao tamanho dele, nao ao maximo (a FFT
    deixaria ruido absoluto ~ eps nos n altos, que o operador inverso amplifica)."""
    __slots__ = ('f',)
    __array_ufunc__ = None

    def __init__(self, f):
        self.f = f

    def __add__(self, o):
        return Sn(self.f + o.f) if isinstance(o, Sn) else NotImplemented

    def __neg__(self):
        return Sn(-self.f)

    def __sub__(self, o):
        return Sn(self.f - o.f) if isinstance(o, Sn) else NotImplemented

    def __mul__(self, o):
        if not isinstance(o, Sn):
            return Sn(self.f * o)
        N = self.f.shape[-1]
        n, k = np.arange(N)[:, None], np.arange(N)[None, :]
        z = np.concatenate([self.f, np.zeros_like(self.f)], axis=-1)
        T = z[:, np.abs(n - k)] + np.where(k > 0, z[:, n + k], 0)
        return Sn(np.einsum('jnk,jk->jn', T, o.f))

    __rmul__ = __mul__

    def P(self):
        return Sn(self.f * (1 - 2 * (np.arange(self.f.shape[-1]) % 2)))


rn.Du.__array_ufunc__ = None
PI = 4 * np.arctan(LD(1))


class SistemaN(SistemaP):
    """Mesmo sistema, com os produtos em n por convolucao direta (Sn). So para vetores isolados (residuos)."""

    def __init__(self, nn, M, N, ld):
        super().__init__(nn, M, N, ld)
        self.T = LD if ld else float
        G = 3 * (M - 1) + 1
        j, m = np.arange(G)[:, None], np.arange(M)[None, :]
        w = 2 * PI * ((j * m) % G) / G
        self.c, self.s, self.G = np.cos(w).astype(self.T), np.sin(w).astype(self.T), G
        self.peso = np.where(np.arange(M) == 0, 1, 2)[None, :]

    def ida(self, X):
        return Sn((self.c * self.peso) @ X.real - (self.s * self.peso) @ X.imag)

    def volta(self, F):
        return (self.c.T @ F.f + (CLD if self.T is LD else complex)(-1j) * (self.s.T @ F.f)) / self.G

    def argsn(self, C):
        v = [self.ida(X) for X in C]
        return (v[0], v[1], v[1].P(), v[2], v[2].P(), v[3], v[3].P())

    def _soma(self, Q):
        q = [self.volta(Q[k]) for k in ('1', '2', '3', '4')]
        return np.stack([rn.odd_n(q[0])] + q[1:])

    def F(self, mu, C):
        return self.lin(mu, C) + self._soma(rn.quad(self.nn, *self.argsn(C)))

    def L0(self, mu, Cbar, H):
        Q = rn.quad(self.nn, *[rn.Du(x, y) for x, y in zip(self.argsn(Cbar), self.argsn(H))])
        return self.lin(mu, H) + self._soma({k: v.b for k, v in Q.items()})

    def K0(self, mu, Cbar, Cc):
        nn, um = self.nn, self.T(1)
        w1, w2m, Pw2, w3m, Pw3 = self.argsn(Cbar)[:5]
        w2p, w3p = -Pw2, -Pw3
        c1, c2 = self.ida(Cc[0]), self.ida(Cc[1])
        k1 = (w2m - w2p + w3p - w3m) * c1 * (um / 2) - ((nn - 1) * (w1 + w2m - w2p) + 2 * w3m) * c2.P() * (um / 4) \
            - ((nn - 1) * (w1 - w2m + w2p) + 2 * w3p) * c2 * (um / 4)
        k2 = (w1 - w2m - w2p) * c1 * ((nn - 1) / 2) - ((nn - 1) * (w1 - w2m) + (nn + 1) * w2p) * c2 * (um / 2)
        return np.stack([rn.dtau(Cc[0]) + mu * rn.D_B(Cc[0]) + rn.odd_n(self.volta(k1)),
                         rn.dtau(Cc[1]) + mu * rn.D_A(Cc[1]) + (nn - 1) * mu * rn.R_xi(Cc[0]) + self.volta(k2)])


def _bloco(lin, gs, gr, cx):
    """Matriz real, em dupla, de H -> lin(H) + sel(sum_k g[i][k] h_k + gP[i][k] P h_k) nos DOFs de cx, montada pelos
    coeficientes de Fourier das g (Toeplitz + Hankel em n, Toeplitz + conjugado em m), sem FFT por coluna.
    gs[i][k] = (g, gP) na grade (ou None). So define o passo do Newton: o residuo e calculado a parte."""
    M, N, pm = cx.Mb, cx.Nb, rn.SETOR_M[cx.setor]
    A = np.zeros((cx.dim, cx.dim), order='F')
    pos = -np.ones((cx.nc, M, N, 2), int)
    pos[cx.I, cx.M, cx.N, cx.Pt] = np.arange(cx.dim)
    ms = [np.arange(pm[i], M, 2) for i in range(cx.nc)]
    ns = [np.arange(1, N, 2) if i == 0 else np.arange(N) for i in range(cx.nc)]
    sinal = lambda n: 1 - 2 * (n % 2)
    for k in range(cx.nc):
        for i in range(cx.nc):
            if gs[i][k] is None:
                continue
            m, n, mc, nc = ms[i][:, None, None, None], ns[i][None, :, None, None], ms[k][None, None, :, None], \
                ns[k][None, None, None, :]
            tot = [0, 0]                                       # G(m - m'), G(m + m')
            for q, g in enumerate(gs[i][k]):
                if g is None:
                    continue
                c = sfft.fft2(g, workers=rn.WORKERS) / g.size
                for l, dm in enumerate((m - mc, m + mc)):
                    G = c[dm % gr.Gt, (n - nc) % gr.Gth] + (nc > 0) * c[dm % gr.Gt, (n + nc) % gr.Gth]
                    tot[l] = tot[l] + (G * sinal(nc) if q else G)
            forma = (len(ms[i]) * len(ns[i]), len(ms[k]) * len(ns[k]))
            menos, mais = tot[0].reshape(forma), (tot[1] * (mc > 0)).reshape(forma)
            lr = pos[i][np.ix_(ms[i], ns[i])].reshape(-1, 2)
            lc = pos[k][np.ix_(ms[k], ns[k])].reshape(-1, 2)
            for pc, val in ((0, menos + mais), (1, 1j * (menos - mais))):
                c_ok = lc[:, pc] >= 0
                for pr, v in ((0, val.real), (1, val.imag)):
                    r_ok = lr[:, pr] >= 0
                    A[np.ix_(lr[r_ok, pr], lc[c_ok, pc])] = v[np.ix_(r_ok, c_ok)]
    # parte linear: diagonal em m
    for k in range(cx.nc):
        for pc in (0, 1):
            H = np.zeros((len(ns[k]), cx.nc, M, N), complex)
            H[np.arange(len(ns[k])), k, :, ns[k]] = 1j if pc else 1.0
            out = cx.pack(lin(H))                              # (n', dof)
            col = pos[k][cx.M, :, pc][:, ns[k]].T              # coluna (k, m da linha, n', pc)
            ok = (col >= 0) & (out != 0)
            nl, dof = np.nonzero(ok)
            A[dof, col[nl, dof]] += out[nl, dof]
    return A


def matriz_L(S, mu, C, cx):
    """L_A(0) do fundo: mesmos coeficientes de rn.Sistema.L0, lidos de quad() por numeros duais."""
    gr = S.g
    b = S._args(gr.to_grid(C), gr)
    um, ze = np.ones_like(b[0]), np.zeros_like(b[0])
    col = []
    for q in range(7):
        Q = rn.quad(S.nn, *[rn.Du(x, um if p == q else ze) for p, x in enumerate(b)])
        col.append([Q[c].b for c in ('1', '2', '3', '4')])
    gs = [[(col[0][i], None), (col[1][i], col[2][i]), (col[3][i], col[4][i]), (col[5][i], col[6][i])] for i in range(4)]
    return _bloco(lambda H: S.lin(mu, H), gs, gr, cx)


def matriz_K(S, mu, C, cx):
    """K(0) das restricoes: mesmos coeficientes de rn.Sistema.K0."""
    gr, nn = S.g, S.nn
    w1, w2m, Pw2, w3m, Pw3 = S._args(gr.to_grid(C), gr)[:5]
    w2p, w3p = -Pw2, -Pw3
    gs = [[(0.5 * (w2m - w2p + w3p - w3m), None),
           (-0.25 * ((nn - 1) * (w1 - w2m + w2p) + 2 * w3p), -0.25 * ((nn - 1) * (w1 + w2m - w2p) + 2 * w3m))],
          [(0.5 * (nn - 1) * (w1 - w2m - w2p), None), (-0.5 * ((nn - 1) * (w1 - w2m) + (nn + 1) * w2p), None)]]

    def lin(H):
        return np.stack([rn.dtau(H[:, 0]) + mu * rn.D_B(H[:, 0]),
                         rn.dtau(H[:, 1]) + mu * rn.D_A(H[:, 1]) + (nn - 1) * mu * rn.R_xi(H[:, 0])], axis=1)
    return _bloco(lin, gs, gr, cx)


class LU:
    """LU de W A W^-1, W = diag(rho^n): fatora nas variaveis com peso, em que o operador e bem mais condicionado."""

    def __init__(self, A, cx, rho=RHO):
        self.w = rho ** cx.N.astype(float)
        A *= self.w[:, None]
        A /= self.w[None, :]
        self.f = sla.lu_factor(A, overwrite_a=True, check_finite=False)

    def __call__(self, r):
        return sla.lu_solve(self.f, r.astype(float) * self.w, check_finite=False) / self.w


def fundo(nn, M, N, mu, C, ld=True, tol=None, verbose=True):
    """Newton de acorde com residuo em precisao estendida. Devolve mu, C e o historico de |dy|."""
    T = LD if ld else float
    tol = tol or (3e-17 if ld else 1e-14)
    cx = CaixaP(M, N, 'A')
    Sd, S = SistemaP(nn, M, N, False), SistemaN(nn, M, N, ld)
    jg = cx.pos(3, 1, 0, 0)
    x = cx.pack(rn.trunca(np.asarray(C, dtype=complex), M, N)).astype(T)
    if np.asarray(C).dtype == CLD:                    # trunca() passa por complex128: refaz em estendida
        G = np.zeros((4, M, N), CLD)
        m, n = min(M, C.shape[1]), min(N, C.shape[2])
        G[:, :m, :n] = C[:, :m, :n]
        x = cx.pack(G).astype(T)
    x[jg], mu = 0, T(mu)
    hist, F, ant = [], None, np.inf
    for it in range(40):
        r = cx.pack(S.F(mu, cx.unpack(x))).astype(T)
        if F is None:
            Cd = cx.unpack(x.astype(float))
            A = matriz_L(Sd, float(mu), Cd, cx)
            A[:, jg] = cx.pack(Sd.dlin_dmu(Cd))
            F = LU(A, cx)
            del A
            novo = True
        dy = F(-r)
        nd, nr = float(np.abs(dy).max()), float(np.abs(r).max())
        hist.append((nr, nd))
        if verbose:
            print('      it %2d  |F| = %.1e  |dy| = %.1e%s' % (it, nr, nd, '  (LU novo)' if novo else ''), flush=True)
        mu = mu + T(dy[jg])
        dy[jg] = 0
        x = x + dy.astype(T)
        if nd < tol:
            break
        if not novo and nd > 0.2 * ant:
            if nd < 1e-9:                             # chao de arredondamento
                break
            F = None                                  # acorde lento: refaz o LU
        ant, novo = nd, False
    return mu, cx.unpack(x), hist


def raiz(A, op_x, cx, s0, T, verbose=True, nome=''):
    """Autopar (s, x) de op x = -s x perto de s0: iteracao inversa em dupla, depois refinamento com residuo em T."""
    des = 1e-3
    A[np.arange(cx.dim), np.arange(cx.dim)] += s0 + des
    F = LU(A, cx)
    del A
    v = np.random.default_rng(1).standard_normal(cx.dim)
    for _ in range(5):
        w = F(v)
        j = int(np.argmax(np.abs(w)))
        s = (s0 + des) - v[j] / w[j]
        v = w / w[j]
    x, s, hist = v.astype(T), T(s), []
    for it in range(40):
        r = cx.pack(op_x(cx.unpack(x))).astype(T) + s * x
        a = F(r)
        b = F(x)
        ds = -a[j] / b[j]
        dx = -a - ds * b
        dx[j] = 0
        s, x = s + T(ds), x + dx.astype(T)
        nd = max(abs(ds), float(np.abs(dx).max()))
        hist.append(nd)
        if nd < 1e-16 or (it > 2 and nd > 0.5 * hist[-2] and nd < 1e-8):
            break
    if verbose:
        print('      %s = %.12f  (%d it, |d| final %.0e)' % (nome, float(s), len(hist), hist[-1]), flush=True)
    return s, hist[-1]


def resolve(nn, M, N, mu, C, ant, ld=True, raizes=('s*', 'sK', 'sB'), verbose=True):
    t0 = time.time()
    T = LD if ld else float
    mu, C, hist = fundo(nn, M, N, mu, C, ld, verbose=verbose)
    S, Sd = SistemaN(nn, M, N, ld), SistemaP(nn, M, N, False)
    K = 2 * PI * (mu - rn.valor_xi0(C[2])[0].real)
    a = np.abs(C)
    lin = {'D': nn + 2, 'n': nn, 'caixa': [M, N], 'precisao': 'estendida' if ld else 'dupla', 'mu': float(mu),
           'K': float(K), 'Delta': float(2 * K), 'residuo': hist[-1][0], 'ultimo_passo': hist[-1][1],
           'cauda_m': float(a[:, -2:].max() / a.max()), 'cauda_n': float(a[:, :, -4:].max() / a.max())}
    o1, o2 = S.omega_completo(mu, C, '1'), S.omega_completo(mu, C, '2s')
    lin['restricao_Omega1'] = float(np.abs(rn.odd_n(o1)[:, :-2]).max())
    lin['restricao_Omega2s'] = float(np.abs(o2[:, :-2]).max())
    Cd, md, sl = C.astype(complex), float(mu), {}
    for q in raizes:
        if q == 's*':
            cx = CaixaP(M, N, 'A')
            s, e = raiz(matriz_L(Sd, md, Cd, cx), lambda H: S.L0(mu, C, H), cx, ant[q], T, verbose, q)
        else:
            cx = CaixaP(M, N, 'A' if q == 'sK' else 'B', ncampos=2)
            s, e = raiz(matriz_K(Sd, md, Cd, cx), lambda H: S.K0(mu, C, H), cx, ant[q], T, verbose, q)
        lin[q], lin['passo_' + q], sl[q] = float(s), e, s
    if 's*' in lin:
        lin['gamma'] = float(K / (2 * PI * sl['s*']))
    lin['segundos'] = round(time.time() - t0, 1)
    return mu, C, lin


def semente(nn, arq=None):
    """Fundo guardado mais proximo em n (as duas pastas da continuacao 20x48)."""
    aqui = rn.AQUI
    op = []
    for f, j in (('fundos_20x48.npz', 'continuacao_20x48.json'),
                 ('d_grande/fundos_d_grande_20x48.npz', 'd_grande/d_grande_20x48.json')):
        z = np.load(aqui / f)
        tab = {round(l['n'], 6): l for l in json.load(open(aqui / j))['linhas']}
        for k in z.files:
            op.append((abs(float(k[2:]) - nn), f, k, tab[round(float(k[2:]), 6)]))
    d, f, k, l = min(op, key=lambda t: t[0])
    v = np.load(aqui / f)[k]
    return float(v[0]), rn.Caixa(20, 48, 'A').unpack(v[1:]), {q: l[q] for q in ('s*', 'sK', 'sB')}, d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('D', type=float)
    ap.add_argument('caixas')
    ap.add_argument('--saida', default=None)
    ap.add_argument('--fundos', default=None, help='pasta para guardar o fundo da ultima caixa')
    ap.add_argument('--raizes', default='s*,sK,sB')
    ap.add_argument('--dupla', action='store_true')
    a = ap.parse_args()
    nn = round(a.D - 2, 10)
    mu, C, ant, dist = semente(nn)
    print('D = %g, semente 20x48 a |dn| = %g' % (a.D, dist), flush=True)
    linhas = []
    for cxs in a.caixas.split(','):
        M, N = (int(t) for t in cxs.split('x'))
        print('   caixa %dx%d' % (M, N), flush=True)
        mu, C, lin = resolve(nn, M, N, mu, C, ant, not a.dupla, [q for q in a.raizes.split(',') if q])
        ant.update({q: lin[q] for q in ('s*', 'sK', 'sB') if q in lin})
        linhas.append(lin)
        print('   Delta = %.12f  gamma = %s  restr %.0e %.0e  cauda m %.0e n %.0e  %.0f s' % (
            lin['Delta'], '%.12f' % lin['gamma'] if 'gamma' in lin else '-', lin['restricao_Omega1'],
            lin['restricao_Omega2s'], lin['cauda_m'], lin['cauda_n'], lin['segundos']), flush=True)
        if a.saida:
            json.dump(linhas, open(a.saida, 'w'), indent=1)
        if a.fundos:
            x = np.concatenate([[LD(mu)], CaixaP(M, N, 'A').pack(C).astype(LD)])
            np.savez_compressed(os.path.join(a.fundos, 'D%g_%dx%d.npz' % (a.D, M, N)), alto=x.astype(float),
                                baixo=(x - x.astype(float).astype(LD)).astype(float))


if __name__ == '__main__':
    main()
