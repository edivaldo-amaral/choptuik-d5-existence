"""2Dpre (b) e (d) de RT em n = 3, sobre o RefA.dat de n = 3, SO COM INTEIROS E FRACOES (22/12/2026; auditoria final, P3).

RT (choptuik.tex, fim da §5): se |mu - mu_A| + sum_i sup_Z |TF(omega_i - omega_A,i)| <= delta, entao (b) e (d)
"seguem de analisar RefA.dat". RT usa delta = 2^-24. Em n = 3, delta >= L2 + |mu_B| + R = 2744*2^-32 + 87*2^-40 + 2^-28
= 6,427e-7, com o R final da cadeia (2^-28, gothicA_n3/cadeia_passo2.py); aqui delta = 2^-20 = 9,537e-7.
A versao de 10/12 avaliava a malha em double e usava seno e cosseno do mpmath; esta nao usa ponto flutuante em nenhuma
comparacao (so para imprimir).

Convencoes (TeX, eq. de ToSeries): TF(v)(tau, xi) = sum_{m,n in Z} v_mn e^{i m tau/2} T_|n|(xi), com
v_{m,-n} = v_mn e v_{-m,-n} = conj(v_mn); guardados m, n >= 0. Logo TF(v) = 2 Re sum_{m>=0} H_m(xi) e^{i m tau/2} - H_0,
H_m(xi) = v_m0 + 2 sum_{n>=1} v_mn T_n(xi). P: (Pv)_mn = (-1)^n v_mn. Cilindro Z: tau em R/4piZ, |xi| <= xi* = 41/40.

(b) Se o coeficiente de Fourier m = 1 de omega_4(., 0) do fundo verdadeiro nao se anula, todo periodo T de omega_4
satisfaz T/2 em 2piZ, isto e, T em 4piZ. Ele difere do de refA por no maximo delta. Basta |c_1(refA)|^2 > delta^2.

(d) f = 2 mu + xi (omega_1 - omega_2 + P omega_2) = 2 mu + xi TF(h), h_mn = v1_mn - v2_mn + (-1)^n v2_mn.
A diferenca entre f verdadeiro e f de refA e <= (2 + 3 xi*) delta. Cota inferior de f_A no cilindro fechado:
  - nos: xi = j/Q, |j| <= J = 41 Q/40 (Q multiplo de 40, para o extremo ser um no), com T_n por recorrencia inteira;
    e^{i tau/2} = i^q (1 - t^2 + 2 i t)/(1 + t^2), t = l/L, l = 0..L-1, q = 0..3: pontos RACIONAIS do circulo, sem seno
    nem cosseno. O angulo e 2 arctan t, de derivada <= 2;
  - distancia ao no mais proximo: em t <= 1/(2L), logo em tau/2 <= 1/L e em tau <= 2/L; em xi <= 1/(2Q);
  - |d_tau f| <= L_tau e |d_xi f| <= L_xi pelos coeficientes, com |T_n| <= kappa2^n e |T_n'| <= n^2 kappa2^(n-1) em
    |xi| <= xi* = (kappa2 + 1/kappa2)/2, kappa2 = 5/4;
  - min f_A >= min_nos f_A - L_tau (2/L) - L_xi/(2Q).

Uso: python3 rt_n/confere_2dpre_rigoroso.py [RefA.dat] [L] [Q]      codigo 0 so se (b) e (d) valem
"""
import re
import sys
import time
from fractions import Fraction as Fr

KAPPA2 = Fr(5, 4)
XI_AST = Fr(41, 40)
DELTA = Fr(1, 2 ** 20)
DELTA_MIN = Fr(2744, 2 ** 32) + Fr(87, 2 ** 40) + Fr(1, 2 ** 28)       # L2 + |mu_B| + R


def le_refa(fn):
    txt = open(fn).read()
    m = re.match(r'\s*mu_MultiField\s+DyadicQ\s+TwoExp\s+(-?\d+)\s+coeff\s+(-?\d+)\s+MultiField\s+num_comp\s+(\d+)', txt)
    mu = Fr(int(m.group(2))) * Fr(2) ** int(m.group(1))
    ncomp = int(m.group(3))
    partes = txt.split('Field\nTwoExp')[1:]
    assert len(partes) == ncomp, (len(partes), ncomp)
    comps = []
    for p in partes:
        h = re.match(r'\s*(-?\d+)\s+off_m\s+(\d+)\s+off_n\s+(\d+)\s+num_m\s+(\d+)\s+num_n\s+(\d+)', p)
        te, om, on, nm, nn = (int(x) for x in h.groups())
        assert om == 0 and on == 0
        pares = re.findall(r'\((-?\d+),(-?\d+)\)', p[h.end():])
        assert len(pares) == nm * nn, (len(pares), nm, nn)
        re_ = [[int(pares[i * nn + j][0]) for j in range(nn)] for i in range(nm)]
        im_ = [[int(pares[i * nn + j][1]) for j in range(nn)] for i in range(nm)]
        comps.append((te, re_, im_))
    return mu, comps


def main():
    fn = sys.argv[1] if len(sys.argv) > 1 else 'rt_n/n3/RefA.dat'
    L = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    Q = int(sys.argv[3]) if len(sys.argv) > 3 else 160
    assert Q % 40 == 0 and DELTA_MIN <= DELTA
    t0 = time.time()
    mu, comps = le_refa(fn)
    print('RefA: %s; mu = %.12f; campos: %s' % (fn, float(mu), ', '.join('%dx%d (2^%d)' % (len(c[1]), len(c[1][0]), c[0]) for c in comps)))
    print('delta = 2^-20 = %.4e >= L2 + |mu_B| + R = %.4e (R = 2^-28)' % (float(DELTA), float(DELTA_MIN)))

    # ---------------- (b)
    te4, r4, i4 = comps[3]
    c1r = r4[1][0] + 2 * sum(r4[1][n] * (-1) ** (n // 2) for n in range(2, len(r4[1]), 2))
    c1i = i4[1][0] + 2 * sum(i4[1][n] * (-1) ** (n // 2) for n in range(2, len(i4[1]), 2))
    mod2 = (Fr(c1r) ** 2 + Fr(c1i) ** 2) * Fr(2) ** (2 * te4)
    ok_b = mod2 > DELTA ** 2
    print('(b) |c_1(omega_4(., 0))|^2 = %.10f > delta^2 = 2^-40: %s' % (float(mod2), ok_b))
    ok_b &= all(r4[m][n] == 0 and i4[m][n] == 0 for m in range(0, len(r4), 2) for n in range(len(r4[0])))
    print('    omega_4 so tem modos m impares em RefA, e (b) vale: %s' % ok_b)

    # ---------------- (d): coeficientes inteiros de h na escala 2^e
    (te1, r1, i1), (te2, r2, i2) = comps[0], comps[1]
    e = min(te1, te2)
    s1, s2 = 2 ** (te1 - e), 2 ** (te2 - e)
    nm = max(len(r1), len(r2)); nn = max(len(r1[0]), len(r2[0]))

    def g(a, i, j):
        return a[i][j] if i < len(a) and j < len(a[0]) else 0
    hr = [[s1 * g(r1, m, n) - s2 * g(r2, m, n) + (-1) ** n * s2 * g(r2, m, n) for n in range(nn)] for m in range(nm)]
    hi = [[s1 * g(i1, m, n) - s2 * g(i2, m, n) + (-1) ** n * s2 * g(i2, m, n) for n in range(nn)] for m in range(nm)]
    escala = Fr(2) ** e
    c_ok = all(r1[m][n] == 0 and i1[m][n] == 0 for m in range(len(r1)) for n in range(0, len(r1[0]), 2))
    print('    P omega_1 = -omega_1 em RefA (so n impar): %s' % c_ok)

    absh = [[abs(hr[m][n]) + abs(hi[m][n]) for n in range(nn)] for m in range(nm)]
    k2p = [KAPPA2 ** n for n in range(nn + 1)]
    B = [escala * (absh[m][0] + 2 * sum(absh[m][n] * k2p[n] for n in range(1, nn))) for m in range(nm)]
    Bd = [escala * 2 * sum(absh[m][n] * n * n * k2p[n - 1] for n in range(1, nn)) for m in range(nm)]
    L_tau = XI_AST * sum(m * B[m] for m in range(1, nm))
    L_xi = B[0] + 2 * sum(B[1:]) + XI_AST * (Bd[0] + 2 * sum(Bd[1:]))
    print('(d) L_tau <= %.6f, L_xi <= %.6f' % (float(L_tau), float(L_xi)))

    # H_m(j/Q) = escala * (inteiro) / Q^(nn-1); T_n(j/Q) = A_n/Q^n, A_{n+1} = 2 j A_n - Q^2 A_{n-1}
    J = 41 * Q // 40
    qp = [Q ** i for i in range(nn)]
    H = {}
    for j in range(-J, J + 1):
        A = [1, j]
        for n in range(1, nn - 1):
            A.append(2 * j * A[n] - Q * Q * A[n - 1])
        w = [qp[nn - 1]] + [2 * A[n] * qp[nn - 1 - n] for n in range(1, nn)]
        H[j] = [(sum(hr[m][n] * w[n] for n in range(nn) if hr[m][n]), sum(hi[m][n] * w[n] for n in range(nn) if hi[m][n]))
                for m in range(nm)]
    menor = None
    for l in range(L):
        x0, y0, den = L * L - l * l, 2 * l * L, L * L + l * l
        for q in range(4):
            x, y = x0, y0
            for _ in range(q):
                x, y = -y, x
            pot = [(1, 0)]
            for m in range(1, nm):
                u, v = pot[-1]
                pot.append((u * x - v * y, u * y + v * x))
            pes = [((2 if m else 1) * pot[m][0] * den ** (nm - 1 - m), (2 if m else 1) * pot[m][1] * den ** (nm - 1 - m)) for m in range(nm)]
            div = qp[nn - 1] * den ** (nm - 1) * Q
            for j in range(-J, J + 1):
                s = sum(a * c - b * d for (a, b), (c, d) in zip(H[j], pes))
                f = 2 * mu + escala * Fr(j * s, div)
                if menor is None or f < menor[0]:
                    menor = (f, l, q, j)
    cobertura = L_tau * Fr(2, L) + L_xi * Fr(1, 2 * Q)
    LB, lim = menor[0] - cobertura, (2 + 3 * XI_AST) * DELTA
    ok_d = c_ok and LB > lim
    print('    min nos %d nos = %.10f (l = %d, q = %d, xi = %d/%d); cobertura = %.6f' % (
        4 * L * (2 * J + 1), float(menor[0]), menor[1], menor[2], menor[3], Q, float(cobertura)))
    print('(d) min f_A no cilindro >= %.6f > (2 + 3 xi*) delta = %.3e: %s' % (float(LB), float(lim), ok_d))
    print('RESULTADO: (b) %s, (d) %s com delta = 2^-20, so com inteiros e fracoes (%.0f s)' % (
        'OK' if ok_b else 'FALHA', 'OK' if ok_d else 'FALHA', time.time() - t0))
    return 0 if ok_b and ok_d else 1


if __name__ == '__main__':
    sys.exit(main())
