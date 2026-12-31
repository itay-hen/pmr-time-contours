"""Independent enumeration, N=2-level check on N=4, t=0.25: sum over ALL closed walks with q<=qmax of cuts- and walk-moduli, by a different route (scipy expm per energy sequence)."""
import numpy as np,itertools;from scipy.linalg import expm;from functools import lru_cache
N=4;t=.25;E=lambda z:-sum(1 if (z>>i&1)==(z>>((i+1)%N)&1) else -1 for i in range(N))
@lru_cache(None)
def dd(T,xs): return expm(T*(np.diag(np.array(xs,float))+np.diag(np.ones(len(xs)-1),1)))[0,-1]
@lru_cache(None)
def key(T,xs): return dd(T,tuple(sorted(xs)))
tot=np.zeros((2,3))
for q in (0,2,4,6,8):
    for z0 in range(8):  # global flip: factor 2 below
        for h in itertools.product(range(N),repeat=q):
            z=[z0]
            for i in h: z.append(z[-1]^(1<<i))
            if z[-1]!=z0: continue
            x=tuple(E(k) for k in z);A=[1-2*(k&1) for k in z];B=[1-(k&2) for k in z]
            L1=np.array([key(-1j*t,x[:c+1]) for c in range(q+1)]);L4=np.array([key(-1+1j*t,x[c:]) for c in range(q+1)])
            tm=L1*L4;w=B[0]*np.sum(np.array(A)*tm);tot[0]+=2*np.array([np.abs(tm).sum(),abs(w),w.real])
    print('q<=%d  cuts %.3f walk %.3f signal %.3f'%(q,*tot[0]),flush=True)
