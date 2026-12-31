#!/usr/bin/env python3
"""Exact reference for contour.cpp: dense matrix exponentials, no walks and no divided differences.

Reads the same model and contour files. A leg with operators integrated along it is the corner block of the exponential of
a block-bidiagonal matrix. Model reading and operator construction are those of ed.py (upmr-qmc)."""
import argparse, os, re, sys
import numpy as np, scipy.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ed

def value(expr, var): return complex(eval(re.sub(r'\bi\b', '1j', expr), {'__builtins__': {}}, dict(var, pi=np.pi)))

def contours(fn, var):
    out = []
    for line in open(fn):
        t = line.split('#')[0].split()
        if not t: continue
        if t[0] == 'contour': out.append((t[1], []))
        else: out[-1][1].append(t)
    return out

def run(sp, beta, fn, var):
    D, string = ed.build(sp); H = sum(string(c, o) for _, c, o in sp.H).toarray()
    vals = np.indices(sp.dims()).reshape(len(sp.dims()), -1); sel = np.ones(D, bool); root = sp.root or [0] * len(sp.comps)
    ferm = [i for i, (k, _) in enumerate(sp.comps) if k == 'F']
    if sp.canonical: sel &= vals[ferm].sum(0) == sum(root[i] for i in ferm)
    ridx = int(np.ravel_multi_index(root, sp.dims()))
    for v in sp.cons.values():
        C = np.real(sum(string(c, o) for c, o in v).diagonal()); sel &= abs(C - C[ridx]) < 1e-9
    I = np.where(sel)[0]; cut = lambda M: M[np.ix_(I, I)]; H = cut(H); n = len(I); w, V = sla.eigh(H); w0 = w[0]
    O = {k: cut(sum(string(c, o) for c, o in v).toarray()) for k, v in sp.obs.items()}
    H = H - w0 * np.eye(n); var = dict(var, beta=beta); Z = np.exp(-beta * (w - w0)).sum(); out = {}
    for name, el in contours(fn, var):
        M = np.eye(n, dtype=complex); f = 1.0; tot = 0.0
        for t in el:
            if t[0] == 'factor': f *= value(t[1], var)
            elif t[0] == 'op': M = O[t[1]] @ M
            else:
                C = value(t[1], var); tot += C; ins = [(x.split(':') + ['0'])[:2] for x in t[3:]]; B = len(ins) + 1
                om = [value(x[1], var) for x in ins]; G = np.zeros((n * B, n * B), complex)
                for b in range(B):
                    G[b*n:(b+1)*n, b*n:(b+1)*n] = H + sum(om[b:]) * np.eye(n)
                    if b: G[b*n:(b+1)*n, (b-1)*n:b*n] = O[ins[b-1][0]]
                M = sla.expm(C * G)[(B-1)*n:, :n] @ M
        out[name] = f * np.trace(M) / Z * np.exp((tot + beta) * w0)
    return out, Z * np.exp(-beta * w0)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--spec'); ap.add_argument('--pauli'); ap.add_argument('--pobs', action='append', default=[])
    ap.add_argument('--beta', type=float, required=True); ap.add_argument('--contour', required=True); ap.add_argument('--set', action='append', default=[])
    a = ap.parse_args(); sp = ed.load_spec(a.spec) if a.spec else ed.load_pauli(a.pauli, [x.split('=') for x in a.pobs])
    r, Z = run(sp, a.beta, a.contour, {k: float(v) for k, v in (s.split('=') for s in a.set)})
    print('ED Z %.12g' % Z)
    for k, v in r.items(): print('ED %s %.12g %.12g' % (k, v.real, v.imag))
