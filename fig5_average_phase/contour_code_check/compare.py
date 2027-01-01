#!/usr/bin/env python3
"""Average phases for ten spins from the contour code (MODULI lines of run.sh) against ../results.json. Run from this folder."""
import json, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
g = {}; exec(open('../exact.py').read().split("if __name__")[0], g)
W = {(x['N'], x['t'], x['c']): x for x in json.load(open('../results.json'))}; ts = [0.25, 0.5, 0.75, 1.0]; ex = g['exact'](10, ts)
for ci, c in enumerate(('two', 'otoc')):
    for t in ts:
        w = W[(10, t, ci)]; T = abs(ex[t]['sig'][ci] / ex[t]['Z']); s = '%-4s t=%.2f  reference: walk %.3e cuts %.3e | contour code, two seeds:' % (c, t, w['walk'][0], w['cuts'][0])
        for seed in (1, 2):
            for l in open('t_%s_N10_%d.txt' % (c, seed)):
                f = l.split()
                if f[0] == 'MODULI' and abs(float(f[1].split('=')[1]) - t) < 1e-9:
                    s += ' walk %.3e(%.0f%%) cuts %.3e(%.0f%%);' % (T / float(f[2]), 100 * float(f[3]) / float(f[2]), T / float(f[4]), 100 * float(f[5]) / float(f[4]))
        print(s)
