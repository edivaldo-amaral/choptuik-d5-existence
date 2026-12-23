"""Confere colunas da fase 2 com operador_indep.py (sem o C, sem as tabelas dele). 22/12/2026.
Para cada coluna: (1) a linha regenerada e a arquivada sao iguais; (2) f esta no espaco certo (paridades, corte 250 x 750,
calibre Re v4_{1,0} = 0, real em m = 0); (3) defeito verdadeiro ||J^{-1}(J_UU f - J e)|| / ||e||, em bolas, <= o que o C
imprimiu e <= 2^-16; (4) norma ||f||/||e|| arredondada para cima em 2^-13 = o que o C imprimiu.
EXTERIOR: valor verdadeiro de ||𝔄 J^{-1}(A - corte A corte) e|| / ||e|| <= a cota do C.
Uso: confere_amostra.py PARTE DE N        (paralelo por partes)      ou   confere_amostra.py ext | controle | rt2
Com a variavel DEPOSITO, le as testemunhas de DEPOSITO/sample/witnesses e as linhas de producao de DEPOSITO/inv.tar.xz (o deposito
de dados do Zenodo, sample.tar.xz aberto; e o que faz check_deposit.sh). Sem ela, le as pastas de trabalho."""
import glob, io, json, os, sys, tarfile, time
import operador_indep as op
from operador_indep import Q, arb, fmpq
AQUI = os.path.dirname(os.path.abspath(__file__)); RT_N = os.path.dirname(AQUI); RAIZ = os.path.dirname(RT_N)
REFA = os.path.join(RT_N, 'n3', 'RefA.dat')
DEP = os.environ.get('DEPOSITO')
TESTEMUNHAS = os.path.join(DEP, 'sample', 'witnesses') if DEP else os.path.join(AQUI, 'dados')
PRODUCAO = os.path.join(DEP, 'inv.tar.xz') if DEP else os.path.join(RAIZ, 'labs', 'fase2_inv', 'resultados', '*.tar.xz')
TAB_RT = [(50, 150, 256), (100, 300, 16), (150, 450, 4), (200, 600, 2), (250, 750, Q(25, 16))]
def goth(tab):
    def f(m, n):
        for M, N, x in tab:
            if m < M and n < N: return x if isinstance(x, int) else arb(fmpq(x.numerator, x.denominator))
        return 1
    return f
G_RT = goth(TAB_RT); G_NOVO = goth([(3, 75, 672)] + TAB_RT)


def regeneradas():
    r = {}
    for fn in sorted(glob.glob(os.path.join(TESTEMUNHAS, '*', 'linhas.txt'))):
        for l in open(fn):
            modo, resto = l.split(' ', 1); r[modo, resto.split()[0]] = (resto, os.path.dirname(fn))
    return r


def arquivadas(quais):
    r = {}
    for t in glob.glob(PRODUCAO):
        with tarfile.open(t) as tf:
            for m in tf:
                p = m.name.split('/')
                if len(p) == 2 and p[0] in ('INV', 'SHARP_INV') and p[1].endswith('.dat'):
                    om, on, nm, nn = map(int, p[1][:-4].split('_')[-4:])
                    qs = [c for md, c in quais if md == p[0] and om <= int(c.split('_')[2]) < om + nm and on <= int(c.split('_')[3]) < on + nn]
                    if qs:
                        for l in io.TextIOWrapper(tf.extractfile(m), newline=''):
                            if l.split(' ', 1)[0] in qs: r[p[0], l.split(' ', 1)[0]] = l
    return r


def no_espaco(v, sharp):
    for i, f in enumerate(v):
        for m, l in f.d.items():
            for n, (a, b) in l.items():
                if m >= op.MC or n >= op.NC or m % 2 != (1 if i == 3 else 0) or (i == 0 and n % 2 == 0) or (m == 0 and b): return False
                if not sharp and i == 3 and (m, n) == (1, 0) and a: return False
    return True


def teto(x, k):
    """Menor inteiro N com x <= N 2^-k, para uma bola x: devolve (N do limite inferior, N do limite superior)."""
    y = x * arb(2) ** k; return int(y.lower().ceil().unique_fmpz()), int(y.upper().ceil().unique_fmpz())


def coluna(S, modo, end, linha, pasta):
    d, k, m, n = map(int, end.split('_')); sharp = modo == 'SHARP_INV'
    mu, f = op.le(os.path.join(pasta, 'f_%s_%s.dat' % (modo, end))); e = op.unitario(d, k, m, n, 2 if sharp else 4)
    esp = no_espaco(f, sharp)
    if sharp: r = [op.soma([(1, x), (-1, y)]) for x, y in zip(S.J_UU_s(f), S.J_s(e))]
    else: r = [op.soma([(1, x), (-1, y)]) for x, y in zip(S.J_UU(mu, f), S.J(e))]
    ne = op.norma(e); defeito = op.norma(S.invJ(r)) / ne; nf = op.norma(f)
    assert defeito.is_finite() and defeito.rad() < arb(2) ** -60, 'precisao insuficiente'
    if not sharp: nf += abs(arb(fmpq(mu.numerator, mu.denominator)))
    p = linha.split(); Ac, Bc = int(p[1].split('*')[0]), int(p[3].split('*')[0]); t = teto(nf / ne, 13)
    ok = esp and p[2] == p[4] == 'TRUE' and bool(defeito <= arb(Ac) / 2 ** 32) and bool(defeito <= arb(1) / 2 ** 16) and t == (Bc, Bc)
    return dict(modo=modo, coluna=end, defeito=float((defeito * 2 ** 32).mid()), raio=float(defeito.rad()), defeito_C=Ac,
                norma=float((nf / ne).mid()), teto13=t, norma_C=Bc, espaco=esp, ok=ok)


def exterior(S, d, k, m, n, g):
    """||g J^{-1} (A - corte A corte) e|| / ||e||."""
    e = op.unitario(d, k, m, n); x = S.A(e)
    if m < op.MC and n < op.NC: x = [op.filtra(f, lambda a, b: not (a < op.MC and b < op.NC)) for f in x]
    w = S.invJ(x); return [op.norma(w, h) / op.norma(e) for h in g]


if __name__ == '__main__':
    t0 = time.time(); a = sys.argv[1]
    if a == 'rt2':       # regressao: n = 2 com o RefA original de RT; o C de RT imprime <= 2209*2^-32
        S = op.Sistema(2, os.path.join(RT_N, 'orig', 'RefA.dat')); r = op.norma(S.residuo()); print('n = 2, RefA de RT: ||S Omega^+(refA)|| = %s*2^-32 (C de RT: 2209)' % (r * 2 ** 32).str(10)); sys.exit(0)
    S = op.Sistema(3, REFA)
    if a == 'ext':
        for (c, Nold, Nnew, nota) in (((1, 0, 194, 750), 570, 571, 'pior refeita'), ((1, 0, 384, 896), 219, None, 'pior reescalada'), ((1, 0, 192, 750), None, 570, 'segunda pior refeita')):
            vr, vn, um = exterior(S, *c, (G_RT, G_NOVO, lambda m, n: 1)); assert all(z.is_finite() and z.rad() < arb(2) ** -60 for z in (vr, vn, um)), 'precisao insuficiente'; lim = arb(Nnew) if Nnew else arb(Nold) * 672 / 256
            ok = bool(vn * 1024 <= lim) and bool(vn <= arb(9) / 16) and (Nold is None or bool(vr * 1024 <= Nold))
            print('EXTERIOR %d_%d_%d_%d (%s): verdadeiro com 𝔄 novo = %.4f*2^-10 <= cota %s; com 𝔄 de RT = %.4f (C: %s); sem 𝔄 = %.4f; <= 9/16: %s  %s' % (
                *c, nota, float((vn * 1024).mid()), lim.str(7), float((vr * 1024).mid()), Nold, float((um * 1024).mid()), bool(vn <= arb(9) / 16), 'OK' if ok else 'FALHA'), flush=True)
            if not ok: sys.exit(1)
        print('%.0f s' % (time.time() - t0)); sys.exit(0)
    R = regeneradas()
    if a == 'controle':  # equacoes de n = 2 e f com um coeficiente trocado: tem de falhar
        S2 = op.Sistema(2, REFA); lin, pasta = R['INV', '3_1_1_13']
        x = coluna(S2, 'INV', '3_1_1_13', lin, pasta); print('controle, equacoes de n = 2:', x['defeito'] / 2 ** 32, 'ok =', x['ok'])
        S.L[4]['v4'] = op.soma([(Q(1025, 1024), S.L[4]['v4'])]); x = coluna(S, 'INV', '3_1_1_13', lin, pasta)
        print('controle, um coeficiente de Gamma_2 errado em 0,1%%: defeito %.3e, ok = %s' % (x['defeito'] / 2 ** 32, x['ok'])); sys.exit(0)
    parte, N = int(a), int(sys.argv[2]); S.prepara_sharp()
    quais = [tuple((l.split()[0], '_'.join(l.split()[1:]))) for l in open(os.path.join(AQUI, 'colunas.txt'))][parte::N]
    ARQ = arquivadas(quais); saida = []
    for q in quais:
        if q not in R: raise SystemExit('FALTA a testemunha de %s %s' % q)
        x = coluna(S, *q, *R[q]); x['igual_ao_arquivo'] = ARQ.get(q) == R[q][0]; x['ok'] = x['ok'] and x['igual_ao_arquivo']; saida.append(x)
        print('%-9s %-10s defeito %.4f <= C %d (*2^-32)  norma %.6f, teto %s = C %d (*2^-13)  espaco %s  = arquivo %s  %s' % (
            x['modo'], x['coluna'], x['defeito'], x['defeito_C'], x['norma'], x['teto13'], x['norma_C'], x['espaco'], x['igual_ao_arquivo'], 'OK' if x['ok'] else 'FALHA'), flush=True)
    json.dump(saida, open(os.path.join(AQUI, 'saida_parte%d.json' % parte), 'w'), indent=1); print('%.0f s' % (time.time() - t0))
    sys.exit(not (len(saida) == len(quais) and all(x['ok'] for x in saida)))
