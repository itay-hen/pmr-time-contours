"""Average phase = |exact signal| / (sum over closed walks of the modulus), at four levels of analytic averaging, plus the effective phase of
thermal sampling, |signal|/sqrt(<|w/W|^2> Z^2). 1/phase^2 is the number of independent samples at unit relative error."""
import json,glob,numpy as np;from exact import exact
Ns=(4,6,8,10);ts=(.25,.5,.75,1.);X={N:exact(N,ts) for N in Ns};L=['path','cuts','walk','rot','therm','thermrot'];R=[]
for c in (0,1):
    for N in Ns:
        for t in ts:
            r=[json.load(open(f)) for f in sorted(glob.glob('data/p_N%d_t%g_c%d_*.json'%(N,t,c)))];e=X[N][t];s=abs(e['sig'][c]);o=dict(N=N,t=t,c=c,n=len(r))
            def comb(k): v=np.array([[q[k][0],q[k][1]] for q in r]);return v[:,0].mean(),np.hypot.reduce(v[:,1])/len(v),max(q[k][2] for q in r)/len(r)
            o['zZ']=(comb('Z')[0]-e['Z'])/comb('Z')[1];o['zpath']=(comb('path')[0]-e['path'][c])/comb('path')[1];o['zsig']=(comb('sig')[0]-e['sig'][c].real)/comb('sig')[1]
            o['path']=[s/e['path'][c],0,0]
            for k in ('cuts','walk','rot'): m,d,x=comb(k);o[k]=[s/m,s/m*d/m,x]
            for k,j in (('therm','m2'),('thermrot','m2r')): m,d,x=comb(j);p=s/np.sqrt(m*e['Z']);o[k]=[p,p*d/m/2,x]
            R.append(o)
json.dump(R,open('results.json','w'),indent=0)
f=lambda v:'%.1e(%2.0f%%%s)'%(v[0],100*v[1]/v[0],'!' if v[2]>.1 else '')
for c in (0,1):
    print('\n'+['two-time <Z0(t)Z1>','OTOC'][c]+'   phase(relative error; ! = one sample carries over 10% of the sum)');print('%3s %5s '%('N','t')+' '.join('%-15s'%k for k in L)+' check z: Z path signal')
    for o in R:
        if o['c']==c: print('%3d %5.2f '%(o['N'],o['t'])+' '.join('%-15s'%f(o[k]) for k in L)+' %+.1f %+.1f %+.1f'%(o['zZ'],o['zpath'],o['zsig']))
    print('decay rate per spin, -d ln(phase)/dN from N=4..10 (weighted with 5% floor):')
    for t in ts:
        l='  t=%.2f '%t
        for k in L[:4]:
            q=[o for o in R if o['c']==c and o['t']==t];y=np.array([-np.log(o[k][0]) for o in q]);d=np.array([np.hypot(.05,o[k][1]/o[k][0]) for o in q]);n=np.array([o['N'] for o in q]);p,C=np.polyfit(n,y,1,w=1/d,cov='unscaled');l+=' %s %.3f(%.3f)'%(k,p[0],C[0,0]**.5)
        print(l)
