import numpy as np, json, sys
from scipy.special import gammaln
QS=[(0,0,0,0),(-1,-1,1,1),(-3,1,1,1),(-2,-2,2,2),(-1,0,0,1),(-2,0,0,2),(-2,-1,1,2),(-2,0,1,1),(-3,0,1,2),(-3,-3,3,3),(-3,0,0,3)]
def tel(x,seed,N=2_000_000,B=20):
    rng=np.random.default_rng(seed); lam=x/2; ns=np.arange(0,int(lam+12*np.sqrt(lam+1)+12),2)
    p=np.exp(ns*np.log(lam)-gammaln(ns+1)); p/=p.sum(); cnt=rng.multinomial(N,p); M=[[] for k in range(4)]
    for n,c in zip(ns,cnt):
        if c==0: continue
        if n==0:
            M[0].append(np.ones(c,complex)); [M[k].append(np.zeros(c,complex)) for k in (1,2,3)]; continue
        t=np.sort(rng.random((c,n)),1); sg=(-1.)**np.arange(n); M[0].append((2*(t*sg).sum(1)+1).astype(complex))
        for k in (1,2,3): w=2*np.pi*k; M[k].append((2/(1j*w))*(np.exp(1j*w*t)*sg).sum(1))
    M=[np.concatenate(m) for m in M]; perm=rng.permutation(len(M[0])); M=[m[perm] for m in M]
    g=lambda k,m: m[k] if k>=0 else np.conj(m[-k])
    def f(sel):
        m=[a[sel] for a in M]; P=[np.mean(abs(a)**2) for a in m]; out=[]
        for q in QS:
            v=np.mean(g(q[0],m)*g(q[1],m)*g(q[2],m)*g(q[3],m)).real
            for (i,j,k,l) in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
                if q[i]+q[j]==0: v-=P[abs(q[i])]*P[abs(q[k])]
            out.append(v/P[0]**2)
        return np.array(out+[P[1]/P[0]])
    idx=np.arange(len(M[0]))%B; full=f(slice(None)); jk=np.array([f(idx!=i) for i in range(B)])
    return full,np.sqrt((B-1)/B*((jk-jk.mean(0))**2).sum(0))
xs=[0.15,0.2,0.3,0.4,0.5,0.6,0.75,0.9,1.05,1.2,1.4,1.6,1.8,2,2.25,2.5,2.75,3,3.25,3.5,3.75,4,4.25,4.5,5,5.5,6,7,8,9,10,12,15,20]
out=[]
for i,x in enumerate(xs):
    v,e=tel(x,100+i); out.append(dict(x=x,v=v.tolist(),e=e.tolist())); print(x,' '.join('%+.3e'%a for a in v),flush=True)
json.dump(dict(Q=QS,rows=out),open('tel2.json','w'))
