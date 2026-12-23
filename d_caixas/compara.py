"""Tabela de Delta e gamma do preprint a partir de d_caixas/res/D*.json: valor da maior caixa, erro = maior diferenca
entre as tres caixas, e as diferencas para Ecker et al. (pontos deles, sem interpolar) e para a continuacao 20x48.

Uso: .venv/bin/python d_caixas/compara.py [all_values.csv de nmoinvaz/choptuik-large-d]   (grava d_caixas/tabela.json)
"""
import csv
import glob
import json
import sys
from pathlib import Path

R = Path(__file__).resolve().parent.parent
CX = [[20, 76], [20, 88], [28, 88]]


def main():
    eD, eg = {}, {}                                     # dados de Ecker et al.: so se ext/csc existir (nao vao no repositorio)
    if (R / 'ext/csc').exists():
        fe = json.load(open(R / 'ext/csc/complete_data/FortranData/data_Fortran.json'))
        eD = {round(float(v['Dim']), 6): float(v['Initial_Conditions']['Delta']) for v in fe.values()}
        for l in open(R / 'ext/csc/complete_data/GammaList.dat'):
            try:
                x, y = map(float, l.split()[:2])
                eg[round(x, 6)] = y
            except ValueError:
                pass
    else:
        print('ext/csc ausente: sem as colunas de Ecker et al. (git clone https://github.com/EckerChristian/CriticalSpacetimeCrystal ext/csc)')
    ant = {}
    for f in ('continuacao_20x48.json', 'd_grande/d_grande_20x48.json'):
        for l in json.load(open(R / f))['linhas']:
            ant[round(l['n'] + 2, 6)] = (l['Delta'], 1 / l['lambda*'])
    ind = {}
    if len(sys.argv) > 1:
        for r in csv.DictReader(open(sys.argv[1])):
            if r['model'] == 'l0 scalar field' and r['D'] and r['quantity'] in ('Delta', 'gamma'):
                d = ind.setdefault(round(float(r['D']), 6), {})
                v = float(r['value'])
                if r['quantity'] == 'Delta':
                    d.setdefault('Delta', v)
                elif r['params'][:2] == 'M=' and r['params'][2:].isdigit():  # ha varias resolucoes de gamma: vale a maior, nao a mais proxima
                    d['gamma'] = max(d.get('gamma', (0, 0)), (int(r['params'][2:]), v))
    tab = []
    for f in glob.glob(str(R / 'd_caixas/res/D*.json')):
        L = json.load(open(f))
        if [l['caixa'] for l in L] != CX:
            print('incompleto:', f)
            continue
        D = round(L[-1]['D'], 6)
        e = {q: max(abs(a[q] - b[q]) for a in L for b in L) for q in ('Delta', 'gamma', 'sK', 'sB', 's*')}
        tab.append(dict(D=D, **{q: L[-1][q] for q in ('mu', 'Delta', 'gamma', 's*', 'sK', 'sB')}, erro=e,
                        passo=max(l['ultimo_passo'] for l in L),
                        restr=max(L[-1]['restricao_Omega1'], L[-1]['restricao_Omega2s'])))
    tab.sort(key=lambda t: t['D'])
    json.dump({'caixas': CX, 'erro': 'maior diferenca entre as tres caixas', 'linhas': tab},
              open(R / 'd_caixas/tabela.json', 'w'), indent=1)
    print('%6s %14s %7s %14s %7s | %9s %9s | %9s %9s | %9s %9s | %8s %7s' % (
        'D', 'Delta', 'erro', 'gamma', 'erro', 'Ecker dD', 'Ecker dg', '20x48 dD', '20x48 dg', 'indep dD', 'indep dg',
        'restr', 'passo'))
    x = lambda v: '%+.1e' % v if v is not None else '-'
    for t in tab:
        D, i = t['D'], ind.get(t['D'], {})
        a = ant.get(D)
        g = i['gamma'][1] - t['gamma'] if 'gamma' in i else None
        print('%6g %14.10f %7.0e %14.10f %7.0e | %9s %9s | %9s %9s | %9s %9s | %8.0e %7.0e' % (
            D, t['Delta'], t['erro']['Delta'], t['gamma'], t['erro']['gamma'],
            x(eD[D] - t['Delta'] if D in eD else None), x(eg[D] - t['gamma'] if D in eg else None),
            x(a[0] - t['Delta'] if a else None), x(a[1] - t['gamma'] if a else None),
            x(i['Delta'] - t['Delta'] if 'Delta' in i else None), x(g), t['restr'], t['passo']))
    print('pior erro entre caixas: Delta %.1e, gamma %.1e, s_K %.1e, s_B %.1e' % tuple(
        max(t['erro'][q] for t in tab) for q in ('Delta', 'gamma', 'sK', 'sB')))


if __name__ == '__main__':
    main()
