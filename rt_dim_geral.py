"""Sistema tipo Reiterer-Trubowitz em dimensao geral D = n + 2.

Verifica, por calculo direto do tensor de Ricci em D = 4, 5, 6 (n = 2, 3, 4),
que as equacoes de Einstein-campo escalar (Ric = 2 dphi x dphi, Box phi = 0)
para a metrica

  g = e^{-2 zeta} ( -4 du_- du_+ / (mu^2 (u_+ + u_-)^2)
                    + xi^2 / (mu + Q xi^2)^2  g_{S^n} )

sao equivalentes ao sistema quadratico Omega_i^sigma(n) = 0 nas variaveis omega
de RT, e que em n = 2 esse sistema coincide com o de RT (transcricao em
scripts/independent_rt_symbolic.py do repositorio choptuik-espectro).

Uso:  python3 rt_dim_geral.py [nmax]      (padrao nmax = 4)
"""
import sys
import sympy as sp

tau, xi, mu = sp.symbols('tau xi mu', real=True)
n = sp.Symbol('n', positive=True)
zeta = sp.Function('zeta')(tau, xi)
Q = sp.Function('Q')(tau, xi)
phi = sp.Function('phi')(tau, xi)

W = mu + xi**2 * Q
R = zeta + sp.log(W)


def D(sig, f):
    return sig * sp.diff(f, tau) + mu * (1 + sig * xi) * sp.diff(f, xi)


# variaveis de RT, definidas a partir dos potenciais (zeta, Q, phi)
w2 = {s: D(s, R) - s * mu for s in (1, -1)}
w3 = {s: D(s, zeta) - s * mu for s in (1, -1)}
w4 = {s: D(s, phi) for s in (1, -1)}
w1 = 2 * xi * Q + D(1, R) + D(-1, R)


def Omega(nn, sig, o1, o2, o3, o4, Dop):
    """Sistema em dimensao geral. o2,o3,o4: dicts {+1,-1}; Dop(sig, f) = (D^sig + sig mu) f."""
    q = o1 - o2[1] - o2[-1]
    s, m = sig, -sig
    O2 = (xi * Dop(s, o2[m]) + mu * (o2[1] + o2[-1]) + (nn - 1) * mu * o1
          + xi * ((nn - 1) * q**2 / 4 - nn * o2[1] * o2[-1]))
    O2s = (xi * Dop(s, o2[s]) + 2 * mu * (o2[s] - o3[s])
           + xi * (2 * o3[s] * o2[s] - o2[s]**2 - sp.Rational(2) / nn * o4[s]**2))
    O1 = (xi * Dop(s, o1) + nn * mu * o1
          + xi * ((nn - 1) * q**2 / 4 - nn * o2[1] * o2[-1] - o2[s]**2 + 2 * o3[s] * o2[s]
                  - (o2[s] - o3[s]) * q - sp.Rational(2) / nn * o4[s]**2))
    O3 = (xi * Dop(s, o3[m]) - nn * (nn - 1) / 2 * mu * o1
          - xi * (nn * (nn - 1) / 2 * (q**2 / 4 - o2[1] * o2[-1]) + o4[1] * o4[-1]))
    O4 = (xi * Dop(s, o4[m]) + nn / 2 * (mu * (o4[1] + o4[-1])
                                         - xi * (o2[-1] * o4[1] + o2[1] * o4[-1])))
    return {'1': O1, '2': O2, '2s': O2s, '3': O3, '4': O4}


def Dplus(sig, f):
    return D(sig, f) + sig * mu * f


def zero(e):
    return sp.simplify(sp.together(sp.expand(e))) == 0


def ricci(g, X):
    """Tensor de Ricci de g (matriz) nas coordenadas X."""
    N = len(X)
    gi = g.inv()
    G = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
               for d in range(N)) / 2 for c in range(N)] for b in range(N)] for a in range(N)]
    G = [[[sp.simplify(G[a][b][c]) for c in range(N)] for b in range(N)] for a in range(N)]

    def ric(b, c):
        e = 0
        for a in range(N):
            e += sp.diff(G[a][b][c], X[a]) - sp.diff(G[a][b][a], X[c])
            for d in range(N):
                e += G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a]
        return e
    return ric, G, gi


def check_dimension(nn):
    th = sp.symbols('theta1:%d' % (nn + 1), real=True)
    X = [tau, xi] + list(th)
    N = nn + 2
    conf = sp.exp(-2 * zeta)
    g = sp.zeros(N, N)
    # -4 du_- du_+/(mu^2 (u_+ + u_-)^2) = -(mu(1-xi)dtau + dxi)(mu(1+xi)dtau - dxi)/mu^2
    g[0, 0] = -conf * (1 - xi**2)
    g[0, 1] = g[1, 0] = -conf * (-(1 - xi) + (1 + xi)) / (2 * mu)
    g[1, 1] = conf / mu**2
    rad2 = conf * xi**2 / W**2
    f = 1
    for k in range(nn):
        g[2 + k, 2 + k] = rad2 * f
        f = f * sp.sin(th[k])**2
    ric, G, gi = ricci(g, X)
    dphi = [sp.diff(phi, x) for x in X]
    E = lambda b, c: ric(b, c) - 2 * dphi[b] * dphi[c]
    vec = {s: [s, mu * (1 + s * xi)] for s in (1, -1)}   # componentes de D^sigma em (tau, xi)
    Evv = lambda s, t: sum(vec[s][a] * vec[t][b] * E(a, b) for a in range(2) for b in range(2))
    sqrtg = sp.sqrt(-g.det())
    box = sum(gi[a, b] * (sp.diff(phi, X[a], X[b]) - sum(G[c][a][b] * dphi[c] for c in range(N)))
              for a in range(N) for b in range(N))
    Om = {s: Omega(nn, s, w1, w2, w3, w4, Dplus) for s in (1, -1)}
    res = {}
    for s in (1, -1):
        res['E(D%+d,D%+d) = (n/xi) Omega_2sharp' % (s, s)] = zero(Evv(s, s) - nn / xi * Om[s]['2s'])
        res['Box phi = e^{2 zeta} Omega_4^%+d / xi' % s] = zero(box - sp.exp(2 * zeta) * Om[s]['4'] / xi)
        res['Ric_theta1theta1 = xi Omega_2^%+d / W^2' % s] = zero(ric(2, 2) - xi * Om[s]['2'] / W**2)
        res['E(D+,D-) = (2/xi)(Omega_3^%+d + (n/2) Omega_2^%+d)' % (s, s)] = zero(
            Evv(1, -1) - 2 / xi * (Om[s]['3'] + sp.Rational(nn, 2) * Om[s]['2']))
        res['Omega_1^%+d = Omega_2 + Omega_2sharp (identidade)' % s] = zero(
            Om[s]['1'] - Om[s]['2'] - Om[s]['2s'])
    # componentes fora do bloco: mistas e esfera proporcional
    res['Ric misto (tau,theta1), (xi,theta1) = 0'] = zero(ric(0, 2)) and zero(ric(1, 2))
    if nn >= 2:
        res['Ric_theta2theta2 = sin^2 Ric_theta1theta1'] = zero(ric(3, 3) - sp.sin(th[0])**2 * ric(2, 2))
    return res


def check_rt_n2():
    """Em n = 2 o sistema coincide, como polinomio, com o de RT (transcricao do repositorio)."""
    a1 = sp.Symbol('w1')
    a2 = {1: sp.Symbol('w2p'), -1: sp.Symbol('w2m')}
    a3 = {1: sp.Symbol('w3p'), -1: sp.Symbol('w3m')}
    a4 = {1: sp.Symbol('w4p'), -1: sp.Symbol('w4m')}
    Dsym = lambda sig, f: sp.Function('DD')(sig, f)     # derivada mantida formal
    ok = True
    q = sp.Rational(1, 4)
    for sg in (1, -1):
        ms = -sg
        mine = Omega(2, sg, a1, a2, a3, a4, Dsym)
        a2s, a2ms, a3s, a4s = a2[sg], a2[ms], a3[sg], a4[sg]
        a2m, a2p, a4m, a4p = a2[-1], a2[1], a4[-1], a4[1]
        rt = {
            '1': xi * Dsym(sg, a1) + 2 * mu * a1 + xi * q * (
                a1 * a1 - 2 * a2ms * a1 - 6 * a2s * a1 + 4 * a3s * a1 + a2ms * a2ms
                - 2 * a2s * a2ms - 4 * a3s * a2ms + a2s * a2s + 4 * a3s * a2s - 4 * a4s * a4s),
            '2': xi * Dsym(sg, a2ms) + mu * (a1 + a2ms + a2s) + xi * q * (
                a1 * a1 - 2 * a2m * a1 - 2 * a2p * a1 + a2m * a2m - 6 * a2p * a2m + a2p * a2p),
            '2s': xi * Dsym(sg, a2s) + mu * (2 * a2s - 2 * a3s) + xi * q * (
                -4 * a2s * a2s + 8 * a3s * a2s - 4 * a4s * a4s),
            '3': xi * Dsym(sg, a3[ms]) + mu * (-a1) + xi * q * (
                -a1 * a1 + 2 * a2m * a1 + 2 * a2p * a1 - a2m * a2m + 2 * a2p * a2m
                - a2p * a2p - 4 * a4p * a4m),
            '4': xi * Dsym(sg, a4[ms]) + mu * (a4[ms] + a4[sg]) + xi * q * (
                -4 * a4p * a2m - 4 * a4m * a2p),
        }
        for k in rt:
            good = sp.expand(mine[k] - rt[k]) == 0
            print('  n=2, sigma=%+d, Omega_%s == RT: %s' % (sg, k, good))
            ok = ok and good
    return ok


if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    allok = check_rt_n2()
    for nn in range(2, nmax + 1):
        print('D = %d (n = %d):' % (nn + 2, nn))
        for k, v in check_dimension(nn).items():
            print('  %-58s %s' % (k, v))
            allok = allok and v
    print('TUDO OK' if allok else 'FALHOU')
    sys.exit(0 if allok else 1)
