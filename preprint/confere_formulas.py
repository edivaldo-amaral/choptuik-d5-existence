"""Confere as formulas como estao IMPRESSAS no texto do preprint contra rt_dim_geral.py e restricoes_dim_geral.py.
Aqui cada formula e transcrita do LaTeX (preprint/texto/sec); nada vem do C.  Uso: python3 preprint/confere_formulas.py"""
import sys
from pathlib import Path
import sympy as sp
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import rt_dim_geral as rg
import restricoes_dim_geral as rd
from rt_dim_geral import tau, xi, mu

n = sp.Symbol('n', positive=True)
H, F4 = sp.Rational(1, 2), sp.Rational(1, 4)
res = []


def ok(nome, e):
    v = sp.expand(e) == 0
    res.append(v)
    print('  %-66s %s' % (nome, v))


# ---- sistema Omega como impresso (eq. do sistema): q = w1 - w2+ - w2-
o1, o2, o3, o4 = rd.w1, rd.w2, rd.w3, rd.w4
Dp = rd.Dplus
q = o1 - o2[1] - o2[-1]
for s in (1, -1):
    m = -s
    imp = {'2': xi*Dp(s, o2[m]) + mu*((n-1)*o1 + o2[1] + o2[-1]) + xi*((n-1)*F4*q**2 - n*o2[1]*o2[-1]),
           '2s': xi*Dp(s, o2[s]) + 2*mu*(o2[s] - o3[s]) + xi*(2*o2[s]*o3[s] - o2[s]**2 - 2/n*o4[s]**2),
           '1': xi*Dp(s, o1) + n*mu*o1 + xi*((n-1)*F4*q**2 - n*o2[1]*o2[-1] - (o2[s]-o3[s])*q + 2*o2[s]*o3[s] - o2[s]**2 - 2/n*o4[s]**2),
           '3': xi*Dp(s, o3[m]) - n*(n-1)*H*mu*o1 - xi*(n*(n-1)*H*(F4*q**2 - o2[1]*o2[-1]) + o4[1]*o4[-1]),
           '4': xi*Dp(s, o4[m]) + n*H*mu*(o4[1]+o4[-1]) - n*H*xi*(o2[-1]*o4[1] + o2[1]*o4[-1])}
    ref = rg.Omega(n, s, o1, o2, o3, o4, Dp)
    for k in imp:
        ok('Omega_%s^%+d impresso' % (k, s), imp[k] - ref[k])

# ---- Omega_1 - Omega_2 - Omega_2# = 2 (D^s W - W (w2^s - w3^s)), W = mu + xi q/2 (prova da reconstrucao)
W_ = mu + xi*q/2
for s in (1, -1):
    ref = rg.Omega(n, s, o1, o2, o3, o4, Dp)
    ok('Omega_1 - Omega_2 - Omega_2#, sigma = %+d' % s, ref['1'] - ref['2'] - ref['2s'] - 2*(Dp(s, W_) - s*mu*W_ - W_*(o2[s] - o3[s])))

# ---- o sistema de Ecker, Ecker, Grumiller (arXiv:2611.07007v1, eq. (5)), transcrito de la, com D = n + 2 e w4 = omega_4/sqrt(n/2)
DD = n + 2
b4 = {s: o4[s]*sp.sqrt(2/n) for s in (1, -1)}
for s in (1, -1):
    m = -s
    ee = {'1': xi*Dp(s, o1) + mu*(DD-2)*o1 + xi/4*((DD-3)*(o1**2 + o2[1]**2 + o2[-1]**2 - 2*o2[m]*(o2[s]+o1)) - 2*(DD-1)*o1*o2[s]
               + 4*o3[s]*(o1 + o2[s] - o2[m]) - 4*b4[s]**2),
          '2': xi*Dp(s, o2[m]) + mu*((DD-3)*o1 + o2[1] + o2[-1]) + xi/4*((DD-3)*(o1**2 + o2[1]**2 + o2[-1]**2 - 2*o1*(o2[1]+o2[-1])) - 2*(DD-1)*o2[1]*o2[-1]),
          '3': xi*Dp(s, o3[m]) - mu/2*(DD-3)*(DD-2)*o1 + xi/4*(DD-2)*((DD-3)*((o2[1]+o2[-1])*o1 - H*o1**2 - H*(o2[1]-o2[-1])**2) - 2*b4[1]*b4[-1]),
          '4': xi*Dp(s, o4[m]) + mu/2*(DD-2)*(o4[1]+o4[-1]) - xi/2*(DD-2)*(o4[1]*o2[-1] + o4[-1]*o2[1]),
          '2s': xi*Dp(s, o2[s]) + 2*mu*(o2[s]-o3[s]) + xi*(2*o3[s]*o2[s] - o2[s]**2 - b4[s]**2)}
    ref = rg.Omega(n, s, o1, o2, o3, o4, Dp)
    for k in ee:
        ok('arXiv:2611.07007 eq. (5), Omega_%s^%+d' % (k, s), ee[k] - ref[k])

# ---- identidades (A) e (B) como impressas, para w arbitrarias e n simbolico
Om = {(k, s): v for s in (1, -1) for k, v in rg.Omega(n, s, o1, o2, o3, o4, Dp).items()}
A = xi*(Dp(1, Om[('1', -1)]) - Dp(-1, Om[('1', 1)])) + (n-1)*mu*(Om[('1', -1)] - Om[('1', 1)])
for s in (1, -1):
    m = -s
    A += xi*(-s*H*((n-1)*q - 2*(o2[m]-o3[m]))*Om[('1', s)] + s*H*((n+1)*o1 + (n-1)*(o2[s]-o2[m]) - 2*o3[m])*Om[('2', s)]
             + s*H*((n-1)*(o1 + o2[m] - o2[s]) + 2*o3[m])*Om[('2s', s)] + (o2[1]-o2[-1] - s*o1)*Om[('3', s)] + s*4/n*o4[m]*Om[('4', s)])
ok('identidade (A) impressa', A)
B = xi*(Dp(1, Om[('2s', -1)]) - Dp(-1, Om[('2', 1)])) + mu*((n-1)*Om[('1', -1)] + Om[('2', -1)] - Om[('2', 1)] + 2*Om[('3', 1)])
B += xi*((n-1)*H*q*Om[('1', -1)] + 2*(o2[-1]-o3[-1])*Om[('2', 1)] - H*((n-1)*(o1 - o2[1]) + (n+1)*o2[-1])*Om[('2', -1)]
         - H*((n-1)*(o1 - o2[-1]) + (n+1)*o2[1])*Om[('2s', -1)] - 2*o2[-1]*Om[('3', 1)] + 4/n*o4[-1]*Om[('4', 1)])
ok('identidade (B) impressa', B)

# ---- Gamma_1, S Xi Gamma_2, Gamma_1#, Gamma_2# como impressos; v_i e P v_i sao simbolos independentes
v = sp.symbols('v1:5'); Pv = (-v[0],) + sp.symbols('Pv2:5')
P = dict(zip(v, Pv)); P.update({b: a for a, b in zip(v[1:], Pv[1:])}); P[v[0]] = -v[0]
par = lambda e: sp.sympify(e).xreplace(P) if False else sp.sympify(e).subs(P, simultaneous=True)
v1, v2, v3, v4 = v; _, P2, P3, P4 = Pv
a = sp.sqrt(n/2)
w2, w3, w4 = {-1: v2, 1: -P2}, {-1: v3, 1: -P3}, {-1: a*v4, 1: -a*P4}
sem = lambda s, f: 0
tot = rg.Omega(n, 1, v1, w2, w3, w4, sem)
lin = {k: sp.expand(e).coeff(mu, 1) for k, e in tot.items()}
quad = {k: sp.expand(sp.expand(e).coeff(xi, 1)) for k, e in tot.items()}
G1 = {'1': n*v1, '2': (n-1)*v1 + v2 - P2, '2s': 2*P3 - 2*P2, '3': -n*(n-1)*H*v1, '4': n*H*(v4 - P4)}
for k in G1:
    ok('Gamma_1, componente %s' % k, lin[k]/(a if k == '4' else 1) - G1[k])
qq = v1 - v2 + P2
S2 = (H*(lambda e: e - par(e))(P2*P3 + (P2-P3)*(v1-v2) - P4**2), (n-1)*F4*qq**2 + n*v2*P2,
      -n*(n-1)*H*(F4*qq**2 + v2*P2) + n*H*v4*P4, n*H*(v2*P4 + P2*v4))
q1 = quad['1']
ok('S Xi Gamma_2, componente 1 (independe de n)', H*(q1 - par(q1)) - S2[0])
for i, k in ((1, '2'), (2, '3'), (3, '4')):
    ok('S Xi Gamma_2, componente %s' % k, quad[k]/(a if k == '4' else 1) - S2[i])

# colunas de S Xi Gamma_2(v, .) em n = 3 (tabela do apendice): coluna * (w1, w_i^+-), w_i^+- = (w_i +- P w_i)/2
w = sp.symbols('w1:5'); Pw = (-w[0],) + sp.symbols('Pw2:5')
R = sp.Rational
at = [w[0]] + [H*(w[i] + s*Pw[i]) for i in (1, 2, 3) for s in (1, -1)]
col = [[F4*x for x in (v2+P2-v3-P3, 2*v1-2*v2+2*P2, -3*v1+3*v2-3*P2, 0)],
       [H*x for x in (v1-v3+P3, 3*v2+3*P2, -3*v2-3*P2, R(3, 2)*(v4+P4))],
       [H*x for x in (0, -2*v1-v2+P2, 3*v1, -R(3, 2)*(v4-P4))],
       [H*x for x in (-v1, 0, 0, 0)], [H*x for x in (-v2-P2, 0, 0, 0)],
       [H*x for x in (v4-P4, 0, R(3, 2)*(v4+P4), R(3, 2)*(v2+P2))],
       [H*x for x in (v4+P4, 0, -R(3, 2)*(v4-P4), -R(3, 2)*(v2-P2))]]
sv, sw = dict(zip(v, w)), dict(zip(Pv[1:], Pw[1:]))
for i in range(4):
    f = S2[i].subs(n, 3)
    soma = f.subs({**{x: x + sv[x] for x in v}, **{x: x + sw[x] for x in Pv[1:]}}, simultaneous=True)
    pol = H*(soma - f - f.subs({**sv, **sw}, simultaneous=True))
    ok('colunas de n = 3, componente %d' % (i+1), pol - sum(c[i]*t for c, t in zip(col, at)))

# constantes c, c#: maior soma dos modulos dos coeficientes por atomo (v1, a_i^+, a_i^-)
at_v = {}
for i in (1, 2, 3):
    p_, m_ = sp.symbols('a%dp a%dm' % (i+1, i+1)); at_v[v[i]] = p_ + m_; at_v[Pv[i]] = p_ - m_
def cons(cols):
    out = []
    for c in cols:
        t = {}
        for x in c:                              # norma da componente em termos dos atomos
            e = sp.expand(sp.sympify(x).subs(at_v))
            for s_ in e.free_symbols:
                t[s_] = t.get(s_, 0) + abs(e.coeff(s_))
        out.append(max(t.values()))
    return out
c_ = cons(col); res.append(max(c_) == 6)
print('  constantes por coluna, n = 3:', c_, '-> c =', max(c_))

# ---- Gamma_2# como impresso
c1, c2, Pc2 = sp.symbols('c1 c2 Pc2')
k1 = H*(o2[-1]-o2[1]+o3[1]-o3[-1])*c1 - F4*((n-1)*(o1+o2[-1]-o2[1])+2*o3[-1])*Pc2 - F4*((n-1)*(o1-o2[-1]+o2[1])+2*o3[1])*c2
k2 = H*(n-1)*q*c1 - H*((n-1)*(o1-o2[-1])+(n+1)*o2[1])*c2
sub = {o1: v1, o2[-1]: v2, o2[1]: -P2, o3[-1]: v3, o3[1]: -P3}
g1 = H*(v2+P2-v3-P3)*c1 - F4*((n-1)*(v1+v2+P2)+2*v3)*Pc2 - F4*((n-1)*(v1-v2-P2)-2*P3)*c2
g2 = H*(n-1)*(v1-v2+P2)*c1 - H*((n-1)*(v1-v2)-(n+1)*P2)*c2
ok('Gamma_2#, componente 1', k1.subs(sub) - g1); ok('Gamma_2#, componente 2', k2.subs(sub) - g2)
# de (A)/2 e (B) com Omega_2 = Omega_3 = Omega_4 = 0, Omega_1^+- = c1, Omega_2#^- = c2, Omega_2#^+ = -P c2
SA = H*(-H*((n-1)*q-2*(o2[-1]-o3[-1])) + H*((n-1)*q-2*(o2[1]-o3[1])))*c1 + H*(H*((n-1)*(o1+o2[-1]-o2[1])+2*o3[-1])*(-Pc2)
     - H*((n-1)*(o1+o2[1]-o2[-1])+2*o3[1])*c2)
ok('dobra de (A)/2', SA - k1)
cs = [[H*(v2+P2-v3-P3), H*(2*v1-2*v2+2*P2)], [H*(-2*v1-v3+P3), H*(-2*v1+2*v2+4*P2)], [H*(2*v2+2*P2+v3+P3), H*(-2*v1+2*v2+4*P2)]]
ap, am = H*(c2+Pc2), H*(c2-Pc2)
for i, g in enumerate((g1, g2)):
    ok('colunas do sharp, n = 3, componente %d' % (i+1), g.subs(n, 3) - (cs[0][i]*c1 + cs[1][i]*ap + cs[2][i]*am))
cs_ = cons(cs); res.append(max(cs_) == 5)
print('  constantes por coluna do sharp, n = 3:', cs_, '-> c# =', max(cs_))
print('TUDO OK (%d conferencias)' % len(res) if all(res) else 'FALHOU')
sys.exit(0 if all(res) else 1)
