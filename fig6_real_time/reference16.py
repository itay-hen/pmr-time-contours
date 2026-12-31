"""N=16: two-time function as exact static value + change with time from random vectors (same vectors at t=0 and t). usage: SEED"""
import sys,json,numpy as np
from reference import cheb,parts,dense
def lnZ(N,J,G=1.,b=1.):
    k=lambda s:2*np.pi*(np.arange(N)+s)/N
    e=lambda q:2*np.sqrt(J*J+G*G-2*J*G*np.cos(q))
    a=e(k(.5));p=e(k(0));p[0]=2*(G-J)                      # signed energy at q=0; at q=pi it is 2(G+J)
    return np.log(.5*(np.prod(2*np.cosh(b*a/2))+np.prod(2*np.sinh(b*a/2))+np.prod(2*np.cosh(b*p/2))-np.prod(2*np.sinh(b*p/2))))
def static(N,h=1e-4): return (lnZ(N,1+h)-lnZ(N,1-h))/(2*h)/N
if __name__=='__main__':
    if sys.argv[1]=='check': print('static <Z1Z2>, N=8,10: dense vs free fermions',[(dense(N,[0.])[0.][0].real,static(N)) for N in(8,10)],'N=16',static(16));sys.exit()
    N=16;d,a,b=parts(N);g=np.random.default_rng(100+int(sys.argv[1]));o=[]
    for r in range(6):
        p=cheb(N,d,g.normal(size=len(d)).astype(complex),-.5);p/=2**(N/2);v=[np.vdot(p,p).real];
        for t in(0,.1,.2,.3,.4,.5):
            At=lambda x:cheb(N,d,a*cheb(N,d,x,-1j*t),1j*t) if t else a*x
            q=At(p);c=np.vdot(q,b*p);f=np.vdot(b*q,At(b*p));v+=[c.real,c.imag,f.real,f.imag]
        o.append(v)
    json.dump(o,open('ref16b_%s.json'%sys.argv[1],'w'))
