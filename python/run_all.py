"""run_all.py -- run every Python script of the article in order and record the output, the run time and the hardware.

Writes output/python/run_all_output.txt (all printed numbers, then a timing table) and the figures in
output/python/figures/. Each script runs in its own process; wall-clock time and CPU time (user + system of the child
process) are recorded per script. Core-hours = total CPU time / 3600.
Usage: python run_all.py        (from the python folder or from anywhere)
MATLAB twin: matlab/run_all.m"""
import os
import sys
import time
import platform
import subprocess
import resource
import datetime

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), 'output', 'python')
os.makedirs(os.path.join(OUT, 'figures'), exist_ok=True)

MAIN = ['tab_rate_constants', 'tab_detailed_balance', 'fig_triangle', 'tab_pgi_haldane', 'tab_erythrocyte_dG',
        'tab_bibi', 'fig_bibi', 'haldane_aco2_data', 'aco2_mechanism', 'fig_aco2']
SI = ['problems', 'tab_loops_rank', 'loop_examples', 'fig_king_altman', 'cycle_flux_check', 'tab_rapid_equilibrium',
      'tab_atp_loops_standard', 'tab_substrate_cycle', 'fig_substrate_cycle', 'fig_pgi', 'fig_atp_targets', 'tab_ck',
      'fig_ck']


def hardware():
    lines = [f'platform: {platform.platform()}', f'machine: {platform.machine()}']
    cpu = platform.processor() or ''
    try:
        if sys.platform.startswith('linux'):
            with open('/proc/cpuinfo') as fh:
                names = [l.split(':', 1)[1].strip() for l in fh if l.startswith('model name')]
            cpu = names[0] if names else cpu
            with open('/proc/meminfo') as fh:
                mem = int(fh.readline().split()[1]) / 1024**2
            lines.append(f'memory: {mem:.0f} GB')
        elif sys.platform == 'darwin':
            cpu = subprocess.run(['sysctl', '-n', 'machdep.cpu.brand_string'], capture_output=True, text=True).stdout.strip()
            mem = int(subprocess.run(['sysctl', '-n', 'hw.memsize'], capture_output=True, text=True).stdout) / 1024**3
            lines.append(f'memory: {mem:.0f} GB')
    except Exception:
        pass
    lines.insert(1, f'cpu: {cpu}  (logical cores: {os.cpu_count()})')
    return lines


def versions():
    out = [f'python {platform.python_version()}']
    for mod in ('numpy', 'scipy', 'matplotlib', 'sympy'):
        try:
            out.append(f'{mod} {__import__(mod).__version__}')
        except ImportError:
            out.append(f'{mod} (not installed)')
    return ', '.join(out)


log = []
def emit(s=''):
    print(s); log.append(s)


emit(f'run_all.py  {datetime.datetime.now().isoformat(timespec="seconds")}')
for l in hardware():
    emit(l)
emit(versions())
rows = []
for group, names in (('MAIN TEXT', MAIN), ('SUPPORTING INFORMATION', SI)):
    emit(f'\n######## {group} ########')
    for name in names:
        emit(f'\n==================== {name} ====================')
        r0 = resource.getrusage(resource.RUSAGE_CHILDREN); t0 = time.perf_counter()
        p = subprocess.run([sys.executable, os.path.join(HERE, name + '.py')], cwd=HERE, capture_output=True, text=True,
                           env=dict(os.environ, MPLBACKEND='Agg'))
        wall = time.perf_counter() - t0; r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu = (r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime)
        for l in p.stdout.rstrip('\n').split('\n'):
            emit(l)
        if p.returncode != 0:
            emit(f'*** ERROR (exit code {p.returncode}) ***')
            emit(p.stderr.rstrip())
        rows.append((name, wall, cpu, p.returncode))
emit('\n######## RUN TIME ########')
emit(f'{"script":<24s} {"wall (s)":>9s} {"CPU (s)":>9s}  status')
for name, wall, cpu, rc in rows:
    emit(f'{name:<24s} {wall:9.2f} {cpu:9.2f}  {"ok" if rc == 0 else "ERROR"}')
W = sum(r[1] for r in rows); C = sum(r[2] for r in rows)
emit(f'{"total":<24s} {W:9.2f} {C:9.2f}')
emit(f'wall-clock hours = {W/3600:.4f}; core-hours (CPU time / 3600) = {C/3600:.4f}; '
     f'scripts with errors: {sum(r[3] != 0 for r in rows)}')
with open(os.path.join(OUT, 'run_all_output.txt'), 'w') as fh:
    fh.write('\n'.join(log) + '\n')
print(f'\nwrote output/python/run_all_output.txt')
