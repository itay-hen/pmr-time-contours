#!/usr/bin/env python3
"""contour against dense matrix exponentials: exact enumeration of closed walks
(with the trace opened at one node; averaging over the origin must give the same sum at equal cutoff), then Monte Carlo with both weights.
Usage: python3 tests/run_tests.py [sweeps] [workers]"""
import os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); os.environ.setdefault('OMP_NUM_THREADS', '1')
SW = sys.argv[1] if len(sys.argv) > 1 else '20000'; NW = int(sys.argv[2]) if len(sys.argv) > 2 else 4
P = 'tests/models/'; C = ['--contour', 'examples/all_kinds.con', '--set', 'W=1.3']
two = ['--pauli', P+'two.txt', '--pobs', 'A='+P+'A2.txt', '--pobs', 'B='+P+'B2.txt', '--beta', '0.5', '--set', 't=0.2'] + C
tf3 = ['--pauli', P+'tfim3.txt', '--pobs', 'A='+P+'A3.txt', '--pobs', 'B='+P+'B3.txt', '--beta', '0.8', '--set', 't=0.3'] + C
mix = ['--spec', P+'mixed.spec', '--beta', '0.7', '--set', 't=0.3'] + C
def run(cmd): return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
def read(out, tag): return {l.split()[1]: l.split()[2:] for l in out.splitlines() if l.startswith(tag)}
jobs = {'ed two': [sys.executable, 'tests/contour_ed.py'] + two, 'ed tf3': [sys.executable, 'tests/contour_ed.py'] + tf3, 'ed mix': [sys.executable, 'tests/contour_ed.py'] + mix,
        'ed enum': [sys.executable, 'tests/contour_ed.py'] + two + ['--set', 't=0.1'],
        'enum two one': ['./contour'] + two + ['--set', 't=0.1', '--enumerate', '16'], 'enum two cut': ['./contour'] + two + ['--set', 't=0.1', '--enumerate', '10'], 'enum two sum': ['./contour'] + two + ['--set', 't=0.1', '--enumerate', '10', '--origin', 'sum']}
for n, a in (('two', two), ('tf3', tf3), ('mix', mix)):
    for g, o, i, s in (('contour', 'one', '1', 11), ('contour', 'one', '3', 12), ('contour', 'sum', '1', 13), ('thermal', 'one', '1', 14)):
        jobs['mc %s %s %s inner=%s' % (n, g, o, i)] = ['./contour'] + a + ['--sweeps', str(int(SW) // (10 if o == 'sum' else 1)), '--guide', g, '--origin', o, '--inner', i, '--seed', str(s)]
for n, a in (('two', two), ('tf3', tf3)):   # spin-flip cluster draws mixed into the proposals
    for g, f, s in (('contour', '0.3', 15), ('contour', '0.7', 16)):
        jobs['mc %s %s one flip=%s' % (n, g, f)] = ['./contour'] + a + ['--sweeps', SW, '--guide', g, '--flip', f, '--seed', str(s)]
with ThreadPoolExecutor(NW) as ex: res = dict(zip(jobs, ex.map(run, jobs.values())))
# Thermal walks sample real-time contours with rare large terms, so the error of a single run is far too small there (by a factor of
# about 16 for 'otoc' in the model 'mix', from 64 independent seeds, whose mean agrees with the exact value). These comparisons are
# printed but not judged; the same contours are judged with --guide contour.
REAL = ('two_time', 'regularized', 'otoc', 'driven', 'keldysh')
bad = 0; pulls = []
for k, out in res.items():
    if k.startswith('ed') or k == 'enum two cut': continue
    E = read(res['enum two cut'], 'EXACT') if k == 'enum two sum' else read(res['ed enum' if k.startswith('enum') else 'ed ' + k.split()[1]], 'ED'); print(k)
    for name, v in read(out, 'EXACT' if k.startswith('enum') else 'RESULT').items():
        if name == 'Z': continue
        e = [float(x) for x in E[name][:2]]
        if k.startswith('enum'):
            d = max(abs(float(v[0]) - e[0]), abs(float(v[1]) - e[1])); tol = 2e-8 if 'one' in k else 1e-10; ok = d < tol; print('   %-16s max deviation %.1e %s' % (name, d, '' if ok else 'FAIL'))
        else:
            z = [(float(v[2*i]) - e[i]) / float(v[2*i+1]) for i in (0, 1) if float(v[2*i+1]) > 1e-12]; judge = not (k.split()[2] == 'thermal' and name in REAL); pulls += z if judge else []; ok = not judge or max(map(abs, z)) < 5
            print('   %-16s %10.6f(%s) %10.6f(%s)  exact %10.6f %10.6f  z %s %s' % (name, float(v[0]), v[1], float(v[2]), v[3], e[0], e[1], ' '.join('%5.2f' % x for x in z), ('' if judge else '(not judged)') if ok else 'FAIL'))
        bad += not ok
print('%d comparisons, rms z %.2f, max |z| %.2f, %d failures' % (len(pulls), (sum(z*z for z in pulls) / len(pulls)) ** .5, max(map(abs, pulls)), bad)); sys.exit(bad > 0)
