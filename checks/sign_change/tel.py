import numpy as np, json
rng=np.random.default_rng(1)
def tel(x,N=3_000_000):   # x = beta*Delta; even number of kinks, weight (x/2)^n/n!, beta=1
    lam=x/2; nmax=int(lam+12*np.sqrt(lam+1)+12); ns=np.arange(0,nmax,2)
    from scipy.special import gammaln
    p=np.exp(ns*np.log(lam)-gammaln(ns+1)); p/=p.sum()
    cnt=rng.multinomial(N,p); M0=[];M1=[];M2=[]
    for n,c in zip(ns,cnt):
        if c==0: continue
        if n==0: M0.append(np.ones(c));M1.append(np.zeros(c,complex));M2.append(np.zeros(c,complex));continue
        t=np.sort(rng.random((c,n)),1); sg=(-1.)**np.arange(n)
        # s=+1 on [0,t1), flips at each kink
        m0=2*(t*sg).sum(1)*1+ (1 if n%2==0 else 0) - 0  # integral of s: t1-(t2-t1)+...; derive: sum_j (-1)^j*2 t_j sign -> computed below
        m0=1-2*((t*(-sg)).sum(1))*(-1)  # placeholder overwritten
        # exact: integral = t1 - (t2-t1) + (t3-t2) ... + (1-t_n) (n even) = 2*sum_j (-1)^(j+1) t_j + 1
        m0=2*(t*sg).sum(1)+1
        M0.append(m0)
        for k,Mk in ((1,M1),(2,M2)):
            w=2*np.pi*k; Mk.append((2/(1j*w))*(np.exp(1j*w*t)*sg).sum(1))
    M0=np.concatenate(M0);M1=np.concatenate(M1)
    a=np.mean(M0**2); b=np.mean(abs(M1)**2)
    B=40; idx=np.arange(len(M0))%B
    def f(m0,m1):
        a=np.mean(m0**2);b=np.mean(abs(m1)**2)
        return np.array([b/a,(np.mean(abs(m1)**4)-2*b*b)/a**2,np.mean(m0**4)/a**2-3])
    full=f(M0,M1); jk=np.array([f(M0[idx!=i],M1[idx!=i]) for i in range(B)])
    return full,np.sqrt((B-1)/B*((jk-jk.mean(0))**2).sum(0))
out=[]
for x in [0.25,0.5,1,1.5,2,2.5,3,3.5,4,5,6,7,8,10,12,15,20,30]:
    v,e=tel(x); w1=2*np.pi
    out.append([x,*v,*e]); print('x %5.2f r %.5f (exact %.5f) R11 %+.3e(%.0e) U %+.4f(%.0e)'%(x,v[0],x*x/(x*x+w1*w1),v[1],e[1],v[2],e[2]),flush=True)
json.dump(out,open('tel.json','w'))
