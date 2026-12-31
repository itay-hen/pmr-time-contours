"""Exact traces for N=10; for N=16 averages over random vectors (error from their scatter)."""
import numpy as np,json,sys;from scipy.linalg import eigh;from scipy.sparse.linalg import expm_multiply,LinearOperator
def parts(N):
    s=1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1);return -(s*np.roll(s,-1,1)).sum(1).astype(float),s[:,0].astype(float),s[:,1].astype(float)
def dense(N,ts):
    d,a,b=parts(N);D=len(d);H=np.diag(d);i=np.arange(D)
    for k in range(N): H[i,i^(1<<k)]-=1
    w,V=eigh(H);w-=w[0];R=(V*np.exp(-w))@V.T;Z=np.trace(R);o={}
    for t in ts:
        U=(V*np.exp(-1j*t*w))@V.T;At=U.conj().T@(a[:,None]*U);o[t]=[complex(np.einsum('ij,ji',R,At*b)/Z),complex(np.einsum('ij,ji',R@(At*b),At*b)/Z)]
    return o
def cheb(N,d,v,z,tol=1e-13):
    # Taylor steps of e^{z H}
    def H(v):
        w=d*v;T=v.reshape((2,)*N)
        for k in range(N): w=w-np.flip(T,k).reshape(-1)
        return w
    n=max(1,int(np.ceil(abs(z)*2*N/4)))
    for _ in range(n):
        x=v.copy();u=v
        for k in range(1,60):
            u=H(u)*(z/n/k);x=x+u
            if np.linalg.norm(u)<tol*np.linalg.norm(x): break
        v=x
    return v
def typ(N,ts,R,seed=1):
    d,a,b=parts(N);g=np.random.default_rng(seed);nm=[];o={t:[] for t in ts}
    for r in range(R):
        p=cheb(N,d,g.normal(size=len(d)).astype(complex),-.5);p/=2**(N/2);nm.append(np.vdot(p,p).real)
        for t in ts:
            At=lambda v:cheb(N,d,a*cheb(N,d,v,-1j*t),1j*t)
            q=At(p);f=At(b*p);o[t].append((np.vdot(q,b*p),np.vdot(b*q,f)))
    nm=np.array(nm);out={}
    for t in ts:
        x=np.array(o[t]);m=x.sum(0)/nm.sum();e=np.sqrt((abs(x-m*nm[:,None])**2).sum(0)/(R-1)*R)/nm.sum();out[t]=[complex(m[0]),complex(m[1]),float(e[0]),float(e[1])]
    return out
f=lambda d:{str(t):[[x.real,x.imag] if isinstance(x,complex) else x for x in v] for t,v in d.items()}
if __name__=='__main__':   # reference.py dense | check ; N=16: reference16.py
    m=sys.argv[1]
    if m=='dense': json.dump(f(dense(10,[round(.05*i,2) for i in range(17)])),open('ref_N10.json','w'))
    if m=='check':
        E=dense(8,[.2,.6]);T=typ(8,[.2,.6],200);print('random-vector method, N=8: deviations in standard errors',[[round(float(abs(T[t][i]-E[t][i])/T[t][2+i]),2) for i in(0,1)] for t in T])
