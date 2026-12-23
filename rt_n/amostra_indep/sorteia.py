"""Colunas da amostra independente (22/12/2026). Semente fixada antes de qualquer calculo; sorteio estratificado.
INV: 3_1_1_13 (define M) e 1_0_4_129 (maior defeito) + 20 sorteadas (uma em cada uma das 12 regioes m x n e mais 8).
SHARP_INV: 8 sorteadas (6 regioes e mais 2). Escreve colunas.txt e lista_<lab>.txt."""
import os, random, sys
AQUI = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(AQUI, '..', '..', 'labs'))
from valida_item import endereco_valido
rnd = random.Random(20261222)
def um(M, N, sharp, ja):
    while True:
        e = (rnd.randrange(2 if sharp else 4), rnd.randrange(2), rnd.randrange(*M), rnd.randrange(*N))
        if endereco_valido(*e, sharp) and e not in ja: return e
def sorteia(Ms, Ns, extra, sharp, ja):
    regs = [(M, N) for M in Ms for N in Ns]; out = []
    for M, N in regs + [rnd.choice(regs) for _ in range(extra)]: out.append(um(M, N, sharp, ja + out))
    return out
fixas = [(3, 1, 1, 13), (1, 0, 4, 129)]
inv = fixas + sorteia([(0, 3), (3, 50), (50, 150), (150, 250)], [(0, 75), (75, 300), (300, 750)], 8, False, fixas)
sh = sorteia([(0, 50), (50, 250)], [(0, 75), (75, 300), (300, 750)], 2, True, [])
assert len(inv) == 22 and len(sh) == 8
open(os.path.join(AQUI, 'colunas.txt'), 'w').writelines(['INV %d %d %d %d\n' % e for e in inv] + ['SHARP_INV %d %d %d %d\n' % e for e in sh])
L = {k: [] for k in range(2, 8)}
for i, e in enumerate(inv): L[2 + i % 5].append('INV %d %d %d %d\n' % e)
L[7] = ['SHARP_INV %d %d %d %d\n' % e for e in sh]
for k, v in L.items(): open(os.path.join(AQUI, 'lista_lab%d.txt' % k), 'w').writelines(v)
