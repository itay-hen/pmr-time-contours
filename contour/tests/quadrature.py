#!/usr/bin/env python3
"""Checks the definition of integrated legs (README) by Gauss-Legendre quadrature, independently of block exponentials."""
import os, sys, tempfile
import numpy as np, scipy.linalg as sla
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); sys.path.insert(0, 'tests')
import ed, contour_ed
sp = ed.load_pauli('tests/models/two.txt', [('A', 'tests/models/A2.txt'), ('B', 'tests/models/B2.txt')]); D, string = ed.build(sp)
H = sum(string(c, o) for _, c, o in sp.H).toarray(); A, B = (sum(string(c, o) for c, o in sp.obs[k]).toarray() for k in 'AB')
beta, t, W = 0.5, 0.7, 1.3; U = lambda z: sla.expm(z * H); C = -1j * t; v, w = 1.3 - 0.4j, -0.6 + 0.2j
x, g = np.polynomial.legendre.leggauss(24); x = (x + 1) / 2; g = g / 2
# int_0^C dz2 int_0^z2 dz1 e^{v z1 + w z2} e^{(C-z2)H} B e^{(z2-z1)H} A e^{z1 H}
M = sum(g2 * g1 * C * (C * x2) * np.exp(v * C * x2 * x1 + w * C * x2) * U(C * (1 - x2)) @ B @ U(C * x2 * (1 - x1)) @ A @ U(C * x2 * x1) for x2, g2 in zip(x, g) for x1, g1 in zip(x, g))
ref = np.trace(U(-beta) @ B @ M) / np.trace(U(-beta))
with tempfile.NamedTemporaryFile('w', suffix='.con', delete=False) as f: f.write('contour c\nleg -i*t int A:1.3-0.4*i B:-0.6+0.2*i\nop B\nleg -beta\n')
r = contour_ed.run(sp, beta, f.name, {'t': t})[0]['c']; os.unlink(f.name)
print('quadrature', ref, 'block exponential', r); sys.exit(int(abs(ref - r) > 1e-10))
