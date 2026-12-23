"""Equivalencia entre Ric = 2 dphi x dphi, Box phi = 0 e o sistema Omega_i^sigma(n) = 0 com n SIMBOLICO.

rt_dim_geral.py calcula o tensor de Ricci em coordenadas, para um n de cada vez. Aqui se usam as formulas do produto
torcido g = h + r^2 g_{S^n} (h metrica 2D, r raio da area), validas para todo n:
  Ric(X, Y)  = (S_h/2) h(X, Y) - (n/r) Hess_h r(X, Y)            (X, Y no bloco 2D; S_h = curvatura escalar de h)
  Ric(esfera) = ((n - 1)(1 - |dr|_h^2) - r Box_h r) g_{S^n}
  Box_g phi  = Box_h phi + (n/r) h(dr, dphi)
e se confere, para zeta, Q, phi arbitrarias e n simbolico, as identidades da Proposicao do texto.
Uso: python3 rt_dim_geral_n.py
"""
import sys
import sympy as sp
from rt_dim_geral import tau, xi, mu, zeta, Q, phi, W, w1, w2, w3, w4, Omega, Dplus, zero

n = sp.Symbol('n', positive=True)
X = (tau, xi)
c = sp.exp(-2 * zeta)
h = sp.Matrix([[-c * (1 - xi**2), -c * xi / mu], [-c * xi / mu, c / mu**2]])
hi = sp.simplify(h.inv())
r = sp.exp(-zeta) * xi / W
G = [[[sp.simplify(sum(hi[a, d] * (sp.diff(h[d, b], X[e]) + sp.diff(h[d, e], X[b]) - sp.diff(h[b, e], X[d]))
       for d in range(2)) / 2) for e in range(2)] for b in range(2)] for a in range(2)]
hess = lambda f: [[sp.diff(f, X[a], X[b]) - sum(G[e][a][b] * sp.diff(f, X[e]) for e in range(2)) for b in range(2)] for a in range(2)]
tr = lambda M: sum(hi[a, b] * M[a][b] for a in range(2) for b in range(2))
ip = lambda f, g: sum(hi[a, b] * sp.diff(f, X[a]) * sp.diff(g, X[b]) for a in range(2) for b in range(2))


def ric2(b, e):
    s = 0
    for a in range(2):
        s += sp.diff(G[a][b][e], X[a]) - sp.diff(G[a][b][a], X[e])
        s += sum(G[a][a][d] * G[d][b][e] - G[a][e][d] * G[d][b][a] for d in range(2))
    return s


Hr = hess(r)
E = [[ric2(a, b) - n / r * Hr[a][b] - 2 * sp.diff(phi, X[a]) * sp.diff(phi, X[b]) for b in range(2)] for a in range(2)]
esf = (n - 1) * (1 - ip(r, r)) - r * tr(Hr)
box = tr(hess(phi)) + n / r * ip(r, phi)
vec = {s: (s, mu * (1 + s * xi)) for s in (1, -1)}
Ev = lambda s, t: sum(vec[s][a] * vec[t][b] * E[a][b] for a in range(2) for b in range(2))
Om = {s: Omega(n, s, w1, w2, w3, w4, Dplus) for s in (1, -1)}
ok = True
for s in (1, -1):
    for nome, e in (('E(D%+d, D%+d) = (n/xi) Omega_2sharp' % (s, s), Ev(s, s) - n / xi * Om[s]['2s']),
                    ('E(D+, D-) = (2/xi)(Omega_3 + (n/2) Omega_2)^%+d' % s, Ev(1, -1) - 2 / xi * (Om[s]['3'] + n / 2 * Om[s]['2'])),
                    ('esfera = (xi/W^2) Omega_2^%+d' % s, esf - xi / W**2 * Om[s]['2']),
                    ('Box phi = e^{2 zeta} Omega_4^%+d / xi' % s, box - sp.exp(2 * zeta) * Om[s]['4'] / xi),
                    ('Omega_1 = Omega_2 + Omega_2sharp, sigma = %+d' % s, Om[s]['1'] - Om[s]['2'] - Om[s]['2s'])):
        v = zero(e)
        ok &= v
        print('  n simbolico: %-52s %s' % (nome, v))
print('TUDO OK' if ok else 'FALHOU')
sys.exit(0 if ok else 1)
