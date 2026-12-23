"""Propagacao das restricoes do sistema tipo RT em dimensao geral D = n + 2.

Procura, com coeficientes indeterminados, as identidades diferenciais off-shell

  (A)  xi[(D^+ + mu) Omega_1^-  - (D^- - mu) Omega_1^+] + xi sum a_jk w_j Omega_k + mu sum b_k Omega_k = 0
  (B)  xi[(D^+ + mu) Omega_2#^- - (D^- - mu) Omega_2^+] + xi sum a_jk w_j Omega_k + mu sum b_k Omega_k = 0

para sete funcoes arbitrarias (w1, w2^+-, w3^+-, w4^+-) e as dez Omega_i^sigma(n)
de rt_dim_geral.py. Em n = 2 estas sao as duas identidades homogeneas de RT
(secao 2.3 de arXiv:1203.3766v1), na forma nao dobrada.

Uso: python3 restricoes_dim_geral.py
"""
import sys
import sympy as sp
from rt_dim_geral import Omega, tau, xi, mu

n = sp.Symbol('n', positive=True)
names = ['w1', 'w2p', 'w2m', 'w3p', 'w3m', 'w4p', 'w4m']
F = {k: sp.Function(k)(tau, xi) for k in names}
w1 = F['w1']
w2 = {1: F['w2p'], -1: F['w2m']}
w3 = {1: F['w3p'], -1: F['w3m']}
w4 = {1: F['w4p'], -1: F['w4m']}


def D(sig, f):
    return sig * sp.diff(f, tau) + mu * (1 + sig * xi) * sp.diff(f, xi)


def Dplus(sig, f):
    return D(sig, f) + sig * mu * f


def omegas(nn):
    Om = {}
    for s in (1, -1):
        o = Omega(nn, s, w1, w2, w3, w4, Dplus)
        for k, v in o.items():
            Om[(k, s)] = sp.expand(v)
    return Om


KEYS = [(k, s) for k in ('1', '2', '2s', '3', '4') for s in (1, -1)]


def jets_to_symbols(e):
    """Troca funcoes e derivadas por simbolos independentes."""
    rep = {}
    for d in e.atoms(sp.Derivative):
        f = d.expr.func.__name__
        order = ''.join(('t' if v == tau else 'x') * c for v, c in d.variable_count)
        rep[d] = sp.Symbol('%s_%s' % (f, order))
    e = e.xreplace(rep)
    e = e.xreplace({F[k]: sp.Symbol(k + '_0') for k in names})
    return e


def solve_identity(lead, nn, label):
    Om = omegas(nn)
    a = {(j, k): sp.Symbol('a_%s_%s%s' % (j, k[0], 'p' if k[1] > 0 else 'm')) for j in names for k in KEYS}
    b = {k: sp.Symbol('b_%s%s' % (k[0], 'p' if k[1] > 0 else 'm')) for k in KEYS}
    unknowns = list(a.values()) + list(b.values())
    expr = xi * lead(Om)
    for k in KEYS:
        expr += mu * b[k] * Om[k] + xi * sum(a[(j, k)] * F[j] for j in names) * Om[k]
    expr = jets_to_symbols(sp.expand(expr))
    jetsyms = sorted([s for s in expr.free_symbols if s not in unknowns and s not in (n,)], key=str)
    poly = sp.Poly(expr, *jetsyms)
    eqs = [c for c in poly.coeffs()]
    sol = sp.solve(eqs, unknowns, dict=True)
    if not sol:
        print(label, ': SEM SOLUCAO com este ansatz')
        return None
    sol = sol[0]
    free = [u for u in unknowns if u not in sol]
    res = {u: sp.factor(sol.get(u, u)) for u in unknowns}
    print(label, ': solucao encontrada; parametros livres:', free)
    # verificacao independente: substitui e expande
    chk = xi * lead(Om)
    for k in KEYS:
        chk += mu * res[b[k]] * Om[k] + xi * sum(res[a[(j, k)]] * F[j] for j in names) * Om[k]
    print('   verificacao (deve ser 0):', sp.simplify(sp.expand(chk)))
    out = {}
    for k in KEYS:
        lin = sum(res[a[(j, k)]] * sp.Symbol(j) for j in names)
        if lin != 0 or res[b[k]] != 0:
            out[k] = (sp.factor(lin) if lin != 0 else 0, res[b[k]])
    return out


def show(out):
    for k, (lin, bb) in out.items():
        print('   Omega_%s^%s :  xi*(%s)   +   mu*(%s)' % (k[0], '+' if k[1] > 0 else '-', lin, bb))


leadA = lambda Om: Dplus(1, Om[('1', -1)]) - Dplus(-1, Om[('1', 1)])
leadB = lambda Om: Dplus(1, Om[('2s', -1)]) - Dplus(-1, Om[('2', 1)])

if __name__ == '__main__':
    nn = n if len(sys.argv) < 2 else sp.Integer(sys.argv[1])
    for lab, lead in (('(A)', leadA), ('(B)', leadB)):
        out = solve_identity(lead, nn, 'identidade %s, n = %s' % (lab, nn))
        if out:
            show(out)


def check_fold_n2():
    """Em n = 2 a forma dobrada de K coincide com Gamma_2^sharp do repositorio (gamma2_sharp_tex)."""
    o1, o2p, o2m, o3p, o3m = sp.symbols('w1 w2p w2m w3p w3m')
    c1, c2, Pc2 = sp.symbols('c1 c2 Pc2')
    nn = 2
    k1 = (sp.Rational(1, 2) * (o2m - o2p + o3p - o3m) * c1
          - sp.Rational(1, 4) * ((nn - 1) * (o1 + o2m - o2p) + 2 * o3m) * Pc2
          - sp.Rational(1, 4) * ((nn - 1) * (o1 - o2m + o2p) + 2 * o3p) * c2)
    k2 = (sp.Rational(1, 2) * (nn - 1) * (o1 - o2m - o2p) * c1
          - sp.Rational(1, 2) * ((nn - 1) * (o1 - o2m) + (nn + 1) * o2p) * c2)
    # transcricao de gamma2_sharp_tex com v_i = w_i^-, P v_i = -w_i^+ (i = 2, 3)
    v1, v2, v3, Pv2, Pv3 = o1, o2m, o3m, -o2p, -o3p
    h = sp.Rational(1, 2)
    ev, od = h * (c2 + Pc2), h * (c2 - Pc2)
    r1 = h * (v2 + Pv2 - Pv3 - v3) * c1 + h * (-v1 + Pv3 - v3) * ev + h * (v2 + Pv2 + Pv3 + v3) * od
    r2 = h * (v1 - v2 + Pv2) * c1 + h * (-v1 + v2 + 3 * Pv2) * ev + h * (-v1 + v2 + 3 * Pv2) * od
    return sp.expand(k1 - r1) == 0 and sp.expand(k2 - r2) == 0


if __name__ == '__main__':
    print('forma dobrada de K em n = 2 == Gamma_2^sharp do repositorio:', check_fold_n2())
