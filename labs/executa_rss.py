#!/usr/bin/env python3
"""Executor com teto de memoria real (RSS), so com a biblioteca padrao (roda nos labs, sem numpy).

Roda o comando numa sessao propria, soma a RSS (VmRSS) de todos os processos da sessao a cada --intervalo s,
guarda o pico e, se a soma passar de --teto-mb, manda SIGTERM ao grupo (SIGKILL 10 s depois).
Diferente de `ulimit -v`, nao conta memoria virtual reservada e nunca usada (que mata o scipy esparso a toa).

Ao terminar, imprime em stderr (e acrescenta em --registro, se dado) uma linha JSON:
  {"cmd", "codigo", "morto_pelo_teto", "pico_rss_mb", "wall_s", "cpu_s", "maxrss_filho_mb", "inicio"}

Uso: executa_rss.py --teto-mb 4000 [--intervalo 0.5] [--registro arq.jsonl] -- comando arg1 arg2 ...
"""
import argparse
import json
import os
import signal
import subprocess
import sys
import time


def pids_da_sessao(sid):
    out = []
    for d in os.listdir('/proc'):
        if not d.isdigit():
            continue
        try:
            with open('/proc/%s/stat' % d) as f:
                campos = f.read().rsplit(')', 1)[1].split()
            # campos[0] = estado, [1] = ppid, [2] = pgrp, [3] = sessao
            if int(campos[3]) == sid:
                out.append(int(d))
        except (OSError, IndexError, ValueError):
            pass
    return out


def rss_kb(pid):
    try:
        with open('/proc/%d/status' % pid) as f:
            for linha in f:
                if linha.startswith('VmRSS:'):
                    return int(linha.split()[1])
    except OSError:
        pass
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--teto-mb', type=float, required=True)
    ap.add_argument('--intervalo', type=float, default=0.5)
    ap.add_argument('--registro', default=None)
    ap.add_argument('cmd', nargs=argparse.REMAINDER)
    a = ap.parse_args()
    cmd = a.cmd[1:] if a.cmd and a.cmd[0] == '--' else a.cmd
    if not cmd:
        ap.error('falta o comando')

    inicio = time.strftime('%Y-%m-%dT%H:%M:%S')
    t0 = time.time()
    p = subprocess.Popen(cmd, start_new_session=True)
    sid = p.pid
    pico = 0
    morto = False
    status = None
    ru = None
    while True:
        r = os.wait4(p.pid, os.WNOHANG)
        if r[0] == p.pid:
            status, ru = r[1], r[2]
            break
        tot = sum(rss_kb(q) for q in pids_da_sessao(sid))
        pico = max(pico, tot)
        if tot > a.teto_mb * 1024 and not morto:
            morto = True
            sys.stderr.write('executa_rss: RSS %.0f MB > teto %.0f MB; encerrando o grupo\n' % (tot / 1024, a.teto_mb))
            try:
                os.killpg(sid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            limite = time.time() + 10
            while time.time() < limite:
                r = os.wait4(p.pid, os.WNOHANG)
                if r[0] == p.pid:
                    status, ru = r[1], r[2]
                    break
                time.sleep(0.2)
            else:
                try:
                    os.killpg(sid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            if status is not None:
                break
        time.sleep(a.intervalo)
    p.returncode = os.waitstatus_to_exitcode(status)
    reg = {'cmd': ' '.join(cmd), 'codigo': p.returncode, 'morto_pelo_teto': morto,
           'pico_rss_mb': round(pico / 1024, 1), 'wall_s': round(time.time() - t0, 2),
           'cpu_s': round(ru.ru_utime + ru.ru_stime, 2), 'maxrss_filho_mb': round(ru.ru_maxrss / 1024, 1),
           'inicio': inicio}
    linha = json.dumps(reg, ensure_ascii=False)
    sys.stderr.write(linha + '\n')
    if a.registro:
        with open(a.registro, 'a') as f:
            f.write(linha + '\n')
    sys.exit(p.returncode if p.returncode >= 0 else 128 - p.returncode)


if __name__ == '__main__':
    main()
