"""Extremos e contagens das saidas do C, lidos de publico/dados-d5, para o texto do preprint. Grava preprint/estatisticas.json.
Le os .tar.xz inteiros (40 milhoes de linhas; ~1 min com 3 processos).  Uso: python3 preprint/estatisticas.py
Com --confere PASTA_DO_DEPOSITO, nao grava: compara com o estatisticas.json guardado."""
import json
import subprocess
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
CONFERE = len(sys.argv) == 3 and sys.argv[1] == '--confere'
D = Path(sys.argv[2]).resolve() if CONFERE else AQUI.parent / 'publico' / 'dados-d5'
# exterior: linhas "d_r_m_n N*2^(-10) TRUE"
EXT = r'''{split($2,a,"*"); v=a[1]+0; n++; if($3!="TRUE"||a[2]!="2^(-10)")ruim++; if(v>mx||n==1){mx=v;on=$1}
 if(v>=220)g++; else if(v>m2){m2=v;o2=$1}} END{printf "{\"colunas\":%d,\"ruins\":%d,\"max\":%d,\"onde\":\"%s\",\"n_220\":%d,\"max_abaixo_220\":%d,\"onde_abaixo_220\":\"%s\"}\n",n,ruim,mx,on,g,m2,o2}'''
# INV: "d_r_m_n a*2^(-32) TRUE b*2^(-13) TRUE"; peso de RT em (m, n) para contar as colunas que passam dele
INV = r'''{split($2,a,"*"); split($4,b,"*"); split($1,e,"_"); v=a[1]+0; w=b[1]+0; n++; if($3!="TRUE"||a[2]!="2^(-32)"||b[2]!="2^(-13)")ruim++;
 if(v>md){md=v;od=$1} if(w>mb){mb=w;ob=$1} m=e[3];j=e[4]; p=(m<50&&j<150)?256:(m<100&&j<300)?16:(m<150&&j<450)?4:(m<200&&j<600)?2:1.5625;
 if(w>p*8192){ac++; if(m>mm)mm=m; if(j>mj)mj=j}} END{printf "{\"colunas\":%d,\"ruins\":%d,\"max_defeito\":%d,\"onde_defeito\":\"%s\",\"max_norma\":%d,\"onde_norma\":\"%s\",\"acima_RT\":%d,\"m_max_acima\":%d,\"n_max_acima\":%d}\n",n,ruim,md,od,mb,ob,ac,mm,mj}'''


def main():
    # setores do EXTERIOR que nao foram refeitos com o peso 672: os nomes que nao estao em ga672
    com_csv = lambda c: {l.split(',')[0] for l in (D / (c + '_manifest.csv')).read_text().split('\n')[1:] if l.startswith('EXTERIOR')}
    refeitos = com_csv('ga672')
    assert refeitos <= com_csv('exterior')
    fora = AQUI / 'refeitos.tmp'
    fora.write_text('\n'.join(sorted(refeitos)) + '\n')
    ps = {}
    for arq, pasta, prog in (('exterior', 'EXTERIOR_ESTIMATE', EXT), ('exterior', 'SHARP_EXTERIOR_ESTIMATE', EXT),
                             ('ga672', 'EXTERIOR_ESTIMATE', EXT), ('inv', 'INV', INV), ('inv', 'SHARP_INV', INV)):
        cmd = "nice -n 10 tar -xJf '%s' -O --wildcards '%s/*' | LC_ALL=C nice -n 10 awk '%s'" % (D / (arq + '.tar.xz'), pasta, prog)
        ps[arq + ':' + pasta] = subprocess.Popen(['bash', '-o', 'pipefail', '-c', cmd], stdout=subprocess.PIPE, text=True)
    cmd = "nice -n 10 tar -xJf '%s' -O --exclude-from='%s' --wildcards 'EXTERIOR_ESTIMATE/*' | LC_ALL=C nice -n 10 awk '%s'" % (D / 'exterior.tar.xz', fora, EXT)
    ps['exterior sem os refeitos:EXTERIOR_ESTIMATE'] = subprocess.Popen(['bash', '-o', 'pipefail', '-c', cmd], stdout=subprocess.PIPE, text=True)
    out = {}
    for k, p in ps.items():
        t = p.communicate()[0]
        assert p.returncode == 0, k
        out[k] = json.loads(t)
        assert out[k]['ruins'] == 0, k
        print(k, out[k])
    fora.unlink()
    if CONFERE:
        igual = out == json.loads((AQUI / 'estatisticas.json').read_text())
        print('igual ao estatisticas.json guardado:', igual)
        sys.exit(not igual)
    json.dump(out, open(AQUI / 'estatisticas.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
