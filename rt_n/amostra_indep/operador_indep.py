"""Operador linearizado de RT em dimensao D = n + 2, montado SEM o C, a partir de rt_dim_geral.Omega (22/12/2026).

Do texto de RT usa so definicoes: a serie TF(v) = sum_{m,n em Z} v_mn e^{i m tau/2 + i n theta}, xi = cos(theta), com
v_{m,-n} = v_mn e v_{-m,-n} = conj(v_mn); P: xi -> -xi, (Pv)_mn = (-1)^n v_mn; D_xi^{-1}: v -> (v - v(xi=0))/xi; a selecao S
(divide por xi e, na 1a componente, projeta na parte impar em xi); a norma l1 com pesos 65/64 e 5/4.
Dobra: w_1 = v_1 (P v_1 = -v_1), w_i^- = v_i, w_i^+ = -P v_i (i = 2, 3, 4). Escala: w_4 = sqrt(n/2) v_4.
Com isso  Omega^+_i / xi = d_tau v_i + mu ((1+xi) d_xi + 1) v_i + mu xi^{-1} G1_i(v) + Q_i(v, v),  i = 1, 2, 3, 4,
e os coeficientes de G1 e Q sao EXTRAIDOS por sympy da expressao de rt_dim_geral (nada e copiado das tabelas do C).

  J v = d_tau v + mu_A ((1+xi) d_xi + 1) v           (S na 1a componente)
  A v = mu_A S G1(v) + 2 Q(refA, v)                  a = ((1+xi) d_xi + 1) refA + S G1(refA)
  J_UU(mu, v) = corte(J v + A v + mu a),  corte = 250 x 750;   U = J^{-1} J_UU
O sistema sharp vem das identidades de restricoes_dim_geral.py (tambem por sympy).

Produtos: inteiros exatos (fmpz_poly do flint, por substituicao de Kronecker). J^{-1}: substituicao de tras para a frente
em bolas do Arb. Normas: bolas do Arb."""
import os, re, sys
from fractions import Fraction as Q
import flint
import sympy as sp
from flint import acb, arb, ctx, fmpq, fmpz, fmpz_poly
RAIZ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, RAIZ); sys.dont_write_bytecode = True
import rt_dim_geral as rdg
ctx.prec = 6000        # a substituicao amplifica as bolas em ate ~2^2000 para n ~ 750 e m pequeno
MC, NC = 250, 750
ATOMOS = ['v1', 'v2', 'Pv2', 'v3', 'Pv3', 'v4', 'Pv4']


def coeficientes(nn):
    """G1[i][atomo] e Qs[i][(a, b)] (a <= b na ordem de ATOMOS), i = 1..4, de Omega^+ em n = nn, por sympy."""
    s = {a: sp.Symbol(a) for a in ATOMOS}
    der = sp.Symbol('der'); r = sp.sqrt(sp.Rational(nn, 2))
    par = lambda i, e: {-1: e * s['v%d' % i], 1: -e * s['Pv%d' % i]}
    marca = {}
    def Dop(sig, f):
        assert sig == 1; marca['f'] = f; return der
    o = rdg.Omega(sp.Integer(nn), 1, s['v1'], par(2, 1), par(3, 1), par(4, r), Dop)
    G1, Qs = {}, {}
    for i, esc, alvo in ((1, 1, s['v1']), (2, 1, s['v2']), (3, 1, s['v3']), (4, r, r * s['v4'])):
        # a derivada de Omega_i^+ atua em v_i com coeficiente xi (conferido): repetir a chamada para ver o argumento
        visto = []
        def D2(sig, f, visto=visto):
            visto.append(f); return sp.Symbol('d%d' % len(visto))
        oo = rdg.Omega(sp.Integer(nn), 1, s['v1'], par(2, 1), par(3, 1), par(4, r), D2)
        e = sp.expand(sp.nsimplify(oo[str(i)]))
        ds = [x for x in e.free_symbols if re.fullmatch(r'd\d+', x.name)]
        assert len(ds) == 1 and sp.expand(visto[int(ds[0].name[1:]) - 1] - alvo) == 0 and e.coeff(ds[0]) == rdg.xi
        e = sp.expand(sp.simplify((e - rdg.xi * ds[0]) / esc))
        po = sp.Poly(e, *[s[a] for a in ATOMOS])
        G1[i], Qs[i] = {}, {}
        for mon, c in po.terms():
            idx = [a for a, k in zip(ATOMOS, mon) for _ in range(k)]
            if len(idx) == 1:
                G1[i][idx[0]] = Q(str(sp.simplify(c / rdg.mu)))
            else:
                assert len(idx) == 2; Qs[i][tuple(idx)] = Q(str(sp.simplify(c / rdg.xi)))
    return G1, Qs


def coeficientes_sharp(nn):
    """De restricoes_dim_geral: (D^+ + mu) c_i + mu xi^{-1} g_i(c) + K_i(v, c) = 0 com c = (Omega_1^-, Omega_2#^-), quando
    (1+P)Omega_1 = Omega_2 = Omega_3 = Omega_4 = 0. Devolve g[i][atomo c] e K[i][(atomo v, atomo c)]."""
    import restricoes_dim_geral as rr
    s = {a: sp.Symbol(a) for a in ATOMOS}
    troca = {'w1': s['v1'], 'w2m': s['v2'], 'w2p': -s['Pv2'], 'w3m': s['v3'], 'w3p': -s['Pv3'], 'w4m': 0, 'w4p': 0}
    c1, c2, Pc2 = sp.symbols('c1 c2 Pc2')
    #  Omega_1^- = c1, Omega_1^+ = -P Omega_1^- = c1;  Omega_2#^- = c2, Omega_2#^+ = -P c2;  as outras sao zero
    val = {('1', -1): c1, ('1', 1): c1, ('2s', -1): c2, ('2s', 1): -Pc2}
    g, K = {}, {}
    # (A): lead = (D^+ + mu)c1 - (D^- - mu)c1 = 2 x parte impar de (D^+ + mu) c1;  (B): lead = (D^+ + mu) c2
    for i, lead, fator in ((1, rr.leadA, 2), (2, rr.leadB, 1)):
        sol = rr.solve_identity(lead, sp.Integer(nn), 'sharp %d, n = %d' % (i, nn))
        e = 0; w4 = 0
        for k, (lin, b) in sol.items():
            if k in val:
                e += (rdg.xi * sp.sympify(lin).subs({sp.Symbol(x): y for x, y in troca.items()}) + rdg.mu * b) * val[k]
                w4 += sp.sympify(lin).subs({sp.Symbol(x): 0 for x in troca if not x.startswith('w4')})
        assert w4 == 0, 'coeficiente com w4 em Omega_1 ou Omega_2#'
        po = sp.Poly(sp.expand(e / fator), *([s[a] for a in ATOMOS] + [c1, c2, Pc2]))
        nomes = ATOMOS + ['c1', 'c2', 'Pc2']; g[i], K[i] = {}, {}
        for mon, c in po.terms():
            idx = tuple(a for a, kk in zip(nomes, mon) if kk)
            if len(idx) == 1: g[i][idx[0]] = Q(str(sp.simplify(c / rdg.mu)))
            else: K[i][idx] = Q(str(sp.simplify(c / rdg.xi)))
    return g, K


# ------------------------------------------------------------------ campos: {m: {n: (re, im)}}, m, n >= 0, na escala 2^e
class Campo:
    def __init__(self, e=0, d=None): self.e, self.d = e, d if d is not None else {}
    def pon(self, m, n, re_, im):
        if re_ or im: self.d.setdefault(m, {})[n] = (re_, im)


def soma(parc):
    """sum c_i * campo_i, c_i racional diadico (Fraction) -> Campo exato."""
    parc = [(Q(c), f) for c, f in parc if c and f.d]
    if not parc: return Campo()
    def p2(c):
        k = c.denominator.bit_length() - 1; assert c.denominator == 1 << k; return k
    e = min(f.e - p2(c) for c, f in parc); out = {}
    for c, f in parc:
        k = c.numerator << (f.e - p2(c) - e)
        for m, l in f.d.items():
            o = out.setdefault(m, {})
            for n, (a, b) in l.items():
                x = o.get(n); o[n] = (a * k, b * k) if x is None else (x[0] + a * k, x[1] + b * k)
    return Campo(e, out)


def P(f): return Campo(f.e, {m: {n: ((a, b) if n % 2 == 0 else (-a, -b)) for n, (a, b) in l.items()} for m, l in f.d.items()})
def impar(f): return Campo(f.e, {m: {n: x for n, x in l.items() if n % 2} for m, l in f.d.items()})
def filtra(f, cond): return Campo(f.e, {m: {n: x for n, x in l.items() if cond(m, n)} for m, l in f.d.items()})


def div_xi(f):
    """w = (v - v(0))/xi: xi w tem coeficientes (w_{j-1} + w_{j+1})/2, logo w_{j-1} = 2 v_j - w_{j+1}, de cima para baixo."""
    out = {}
    for m, l in f.d.items():
        if not l: continue
        N = max(l); w = {N: (0, 0), N + 1: (0, 0)}
        for j in range(N, 0, -1):
            a, b = l.get(j, (0, 0)); u, v = w[j + 1]; w[j - 1] = (2 * a - u, 2 * b - v)
        out[m] = {n: x for n, x in w.items() if x[0] or x[1]}
    return Campo(f.e, out)


def E(f):
    """((1+xi) d_xi + 1) f. T_k' (1+xi): (1+xi) k U_{k-1} = k (T_k + 2 T_{k-1} + ... + 2 T_1 + 1); na convencao de TF:
    saida_j = (j + 1) v_j + 2 sum_{k > j} k v_k."""
    out = {}
    for m, l in f.d.items():
        if not l: continue
        N = max(l); sa = sb = 0; o = {}
        for j in range(N, -1, -1):
            a, b = l.get(j, (0, 0)); o[j] = ((j + 1) * a + 2 * sa, (j + 1) * b + 2 * sb); sa += j * a; sb += j * b
        out[m] = o
    return Campo(f.e, out)


def dtau2(f): return Campo(f.e - 1, {m: {n: (-m * b, m * a) for n, (a, b) in l.items()} for m, l in f.d.items()})    # i m/2 v


def _poly(f, mlo, passo, linhas, N, W, reflete=False):
    """Linhas mlo + passo*u (u < linhas), n = -N..N, empacotadas com largura W. reflete: usa conj para m < 0."""
    a = [0] * (linhas * W); b = [0] * (linhas * W)
    for u in range(linhas):
        m = mlo + passo * u
        if m < 0 and not reflete: continue
        l = f.d.get(abs(m)); s = -1 if m < 0 else 1
        if not l: continue
        base = u * W + N
        for n, (x, y) in l.items():
            x, y = int(x), s * int(y)
            a[base + n] = x; b[base + n] = y
            a[base - n] = x; b[base - n] = y
    return fmpz_poly(a), fmpz_poly(b)


def produto(pares):
    """sum g_i * f_i com g_i reais (m = -M..M por conjugacao). Todos os f_i com a mesma paridade em m, idem g_i."""
    pares = [(g, f) for g, f in pares if any(g.d.values()) and any(f.d.values())]
    if not pares: return Campo()
    eg = min(g.e for g, _ in pares); ef = min(f.e for _, f in pares)
    pares = [(soma([(Q(1), g), (Q(0), g)]) if g.e == eg else Campo(eg, {m: {n: (x << (g.e - eg), y << (g.e - eg)) for n, (x, y) in l.items()} for m, l in g.d.items()}),
              f if f.e == ef else Campo(ef, {m: {n: (int(x) << (f.e - ef), int(y) << (f.e - ef)) for n, (x, y) in l.items()} for m, l in f.d.items()})) for g, f in pares]
    Mg = max(m for g, _ in pares for m, l in g.d.items() if l); Ng = max(n for g, _ in pares for l in g.d.values() for n in l)
    ms = [m for _, f in pares for m, l in f.d.items() if l]; m0, m1 = min(ms), max(ms); Nf = max(n for _, f in pares for l in f.d.values() for n in l)
    pg = {m % 2 for g, _ in pares for m, l in g.d.items() if l}; pf = {m % 2 for m in ms}
    assert len(pg) == 1 and len(pf) == 1, 'paridade em m misturada'
    W = 2 * (Ng + Nf) + 1
    if m0 <= Mg: m0 = -m1                                   # perto de m = 0: usa tambem as linhas m < 0
    Lg, Lf = Mg + 1, (m1 - m0) // 2 + 1
    R = I = None
    for g, f in pares:
        ga, gb = _poly(g, -Mg, 2, Lg, Ng, W, True); fa, fb = _poly(f, m0, 2, Lf, Nf, W, True)
        x, y = ga * fa, gb * fb; z = (ga + gb) * (fa + fb) - x - y; x = x - y
        R, I = (x, z) if R is None else (R + x, I + z)
    R, I = [int(c) for c in R.coeffs()], [int(c) for c in I.coeffs()]
    out = Campo(eg + ef); c0 = Ng + Nf
    for u in range(Lg + Lf - 1):
        m = -Mg + m0 + 2 * u
        if m < 0: continue
        for n in range(Ng + Nf + 1):
            i = u * W + c0 + n; a = R[i] if i < len(R) else 0; b = I[i] if i < len(I) else 0
            out.pon(m, n, a, b)
    return out


def le(fn):
    """Le mu_MultiField ou MultiField (texto do C): (mu ou None, [Campo])."""
    t = open(fn).read(); mu = None
    if t.lstrip().startswith('mu_MultiField'):
        x = re.match(r'\s*mu_MultiField\s+DyadicQ\s+TwoExp\s+(-?\d+)\s+coeff\s+(-?\d+)', t); mu = Q(int(x.group(2))) * Q(2) ** int(x.group(1))
    cs = []
    for bl in re.split(r'\bField\b', t.replace('mu_MultiField', '#').replace('MultiField', '#'))[1:]:
        h = re.match(r'\s*TwoExp\s+(-?\d+)\s+off_m\s+(\d+)\s+off_n\s+(\d+)\s+num_m\s+(\d+)\s+num_n\s+(\d+)', bl)
        e, om, on, nm, nn = map(int, h.groups()); v = [int(x) for x in re.findall(r'-?\d+', bl[h.end():])]
        assert len(v) == 2 * nm * nn, (fn, len(v), nm, nn); f = Campo(e)
        for u in range(nm):
            for w in range(nn): f.pon(om + u, on + w, v[2 * (u * nn + w)], v[2 * (u * nn + w) + 1])
        cs.append(f)
    return mu, cs


def pesos(m, n): return Q(65, 64) ** m * Q(5, 4) ** n * (2 if m else 1) * (2 if n else 1)
_P1 = [arb(fmpq(65, 64)) ** m for m in range(2000)]; _P2 = [arb(fmpq(5, 4)) ** n for n in range(6000)]
def norma(cs, fator=None):
    """Norma l1 em bolas do Arb. cs: lista de Campo (exatos) ou de {m: {n: acb}}. fator(m, n): multiplicador (𝔄)."""
    t = arb(0)
    for f in cs:
        for m, l in (f.d if isinstance(f, Campo) else f).items():
            s = arb(0)
            for n, x in l.items():
                a = (abs(x.real) + abs(x.imag)) if isinstance(x, acb) else arb(fmpz(abs(x[0]) + abs(x[1])))
                s += a * _P2[n] * ((2 if n else 1) * (fator(m, n) if fator else 1))
            t += s * _P1[m] * (2 if m else 1) * (arb(2) ** f.e if isinstance(f, Campo) else 1)
    return t


def inv_J(f, mu, so_impar):
    """w com J w = f: (i m/2 + mu (j+1)) w_j + 2 mu sum_{k>j} k w_k = f_j, de n maximo para baixo, em bolas.
    so_impar (1a componente): w e f so com n impar e a equacao so nas linhas impares."""
    out = {}; M = arb(fmpq(mu.numerator, mu.denominator)); esc = arb(2) ** f.e
    for m, l in f.d.items():
        l = {n: x for n, x in l.items() if x[0] or x[1]}
        if not l: continue
        S = acb(0); o = {}
        for j in range(max(l), -1, -1):
            if so_impar and j % 2 == 0: assert j not in l; continue
            a, b = l.get(j, (0, 0))
            o[j] = (acb(arb(fmpz(a)) * esc, arb(fmpz(b)) * esc) - 2 * M * S) / acb(M * (j + 1), arb(fmpq(m, 2))); S += j * o[j]
        out[m] = o
    return out


class Sistema:
    def __init__(self, nn, refA):
        self.nn = nn; self.mu, self.w = le(refA); self.G1, self.Q = coeficientes(nn)
        w = self.w; self.at = {'v1': w[0], 'v2': w[1], 'Pv2': P(w[1]), 'v3': w[2], 'Pv3': P(w[2]), 'v4': w[3], 'Pv4': P(w[3])}
        # 2 Q_i(refA, v) = sum_a v_a L_{ia},  L_{ia} = sum_b (coef de v_a v_b, 2x se a = b) refA_b
        self.L = {i: {} for i in self.Q}
        for i, q in self.Q.items():
            par = {}
            for (a, b), c in q.items():
                par.setdefault(a, []).append((c, self.at[b])); par.setdefault(b, []).append((c, self.at[a]))
            self.L[i] = {a: soma(p) for a, p in par.items()}
        self.a = self.L_mu(w)
    def atomos(self, v): return {'v1': v[0], 'v2': v[1], 'Pv2': P(v[1]), 'v3': v[2], 'Pv3': P(v[2]), 'v4': v[3], 'Pv4': P(v[3])}
    def SG1(self, v):
        at = self.atomos(v); r = [div_xi(soma([(c, at[a]) for a, c in self.G1[i].items()])) for i in (1, 2, 3, 4)]; r[0] = impar(r[0]); return r
    def E_(self, v): r = [E(f) for f in v]; r[0] = impar(r[0]); return r
    def L_mu(self, v): return [soma([(1, x), (1, y)]) for x, y in zip(self.E_(v), self.SG1(v))]
    def J(self, v): return [soma([(1, dtau2(f)), (self.mu, x)]) for f, x in zip(v, self.E_(v))]
    def A(self, v):
        at = self.atomos(v); r = []
        for i, g in zip((1, 2, 3, 4), self.SG1(v)):
            # separa por paridade em m do atomo (v4 e antiperiodico)
            q1 = produto([(self.L[i][a], at[a]) for a in self.L[i] if a not in ('v4', 'Pv4')])
            q2 = produto([(self.L[i][a], at[a]) for a in self.L[i] if a in ('v4', 'Pv4')])
            r.append(soma([(self.mu, g), (1, q1), (1, q2)]))
        r[0] = impar(r[0]); return r
    def residuo(self):
        """S Omega^+(mu_A, refA) = J w + mu S G1 w + Q(w, w) = J w + A w - Q(w, w); Q(w, w) = (A w - mu S G1 w)/2."""
        w = self.w; Aw = self.A(w); g = self.SG1(w)
        return [soma([(1, j), (Q(1, 2), x), (self.mu / 2, y)]) for j, x, y in zip(self.J(w), Aw, g)]
    def J_UU(self, mu, v):
        r = [soma([(1, j), (1, x), (Q(mu), a)]) for j, x, a in zip(self.J(v), self.A(v), self.a)]
        return [filtra(f, lambda m, n: m < MC and n < NC) for f in r]
    def invJ(self, r): return [inv_J(f, self.mu, i == 0) for i, f in enumerate(r)]
    # ---- sharp
    def prepara_sharp(self):
        self.g, self.K = coeficientes_sharp(self.nn); self.Ls = {1: {}, 2: {}}
        for i in (1, 2):
            par = {}
            for (a, c), k in self.K[i].items(): par.setdefault(c, []).append((k, self.at[a]))
            self.Ls[i] = {c: soma(p) for c, p in par.items()}
    def J_s(self, c): r = [soma([(1, dtau2(f)), (self.mu, E(f))]) for f in c]; r[0] = impar(r[0]); return r
    def A_s(self, c):
        at = {'c1': c[0], 'c2': c[1], 'Pc2': P(c[1])}; r = []
        for i in (1, 2):
            l = div_xi(soma([(k, at[a]) for a, k in self.g[i].items()])); q = produto([(self.Ls[i][a], at[a]) for a in self.Ls[i]])
            r.append(soma([(self.mu, l), (1, q)]))
        r[0] = impar(r[0]); return r
    def J_UU_s(self, c): return [filtra(soma([(1, j), (1, x)]), lambda m, n: m < MC and n < NC) for j, x in zip(self.J_s(c), self.A_s(c))]


def unitario(d, k, m, n, comps=4):
    v = [Campo() for _ in range(comps)]; v[d] = Campo(0, {m: {n: (1, 0) if k == 0 else (0, 1)}}); return v


if __name__ == '__main__':
    import time
    t = time.time(); nn = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    G1, Qs = coeficientes(nn)
    for i in G1: print('G1_%d:' % i, {a: str(c) for a, c in G1[i].items()}, ' Q_%d:' % i, {'*'.join(a): str(c) for a, c in Qs[i].items()})
    g, K = coeficientes_sharp(nn)
    for i in g: print('g#_%d:' % i, {a: str(c) for a, c in g[i].items()}, ' K#_%d:' % i, {'*'.join(a): str(c) for a, c in K[i].items()})
    S = Sistema(nn, os.path.join(RAIZ, 'rt_n', 'n3', 'RefA.dat'))
    print('||S Omega^+(refA)|| em n = %d: %s   (%.1f s)' % (nn, norma(S.residuo()).str(8), time.time() - t))
