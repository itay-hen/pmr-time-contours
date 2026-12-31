"""Finite-size scaling and figure from the upmr-qmc runs (beta=L/2, J=1)."""
import glob,json,re,sys,numpy as np;from collections import defaultdict
from scipy.optimize import least_squares
from grid import load as gload
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
def ms(x): return x.mean(0),x.std(0,ddof=1)/np.sqrt(len(x))
D=defaultdict(list);X=[]
# all runs, including the additional ones at L=32 (extra_L32)
for f in sorted(glob.glob('data/L*.txt')+glob.glob('extra_L32/u_*.txt')):
    L,G=re.match(r'data/L(\d+)_G([\d.]+)_|extra_L32/u_G([\d.]+)_',f).groups()[:2] if f[:4]=='data' else ('32',re.search(r'_G([\d.]+)_',f)[1]);t=open(f).read()
    if 'timed sweeps' not in t: print('unfinished',f);continue
    v=[re.search(r'RESULT '+re.escape(k)+r'\s+(\S+) (\S+)',t).groups() for k in ('chi[Z_flip,Z_flip]','chi_improved[Z_flip,Z_flip]')]
    n=int(re.search(r'timed sweeps (\d+)',t)[1]);D[int(L),float(G)].append([float(x) for y in v for x in y]+[n])
    if '--grid' in t: h,x=gload(f[:-4]+'.grid');X.append(x)
P=[];Pimp=[]
# binning errors of single runs against the scatter of independent runs at the same point: enlarge all errors by this factor
c=d=0
for v in D.values():
    v=np.array(v)
    if len(v)>1: k=v[:,4]/v[:,4].mean();m=(k*v[:,0]).mean();c+=((v[:,0]-m)**2*k).sum()/((v[:,1]**2*k).mean());d+=len(v)-1
SC=max(1,np.sqrt(c/d));print('error factor %.3f from %d degrees of freedom'%(SC,d))
for (L,G),r in sorted(D.items()):
    r=np.array(r);n=r[:,4];w=n/n.sum()
    # error of a point: bins of each run combined; with 16 or more runs, the scatter between runs
    def comb(i):
        m=(w*r[:,i]).sum();e=SC*np.sqrt((w*w*r[:,i+1]**2).sum())
        return m,(ms(r[:,i])[1] if len(r)>=16 else e)
    P.append((L,G)+comb(0)+(n.sum(),));Pimp.append((L,G)+comb(2)+(n.sum(),))
P=np.array(P);Pimp=np.array(Pimp);P[:,2:4]/=P[:,:1]**2;Pimp[:,2:4]/=Pimp[:,:1]**2;out={'chi00':[dict(L=int(p[0]),Gamma=p[1],chi=p[2],err=p[3],sweeps=int(p[4])) for p in P]}
NU,ETA,OM=0.629971,0.036298,0.82968   # 3D Ising exponents (conformal bootstrap)
def fit(Lmin,xmax,free,corr,deg=3):
    x0=(P[:,1]-3.0444)*P[:,0]**(1/NU);s=(P[:,0]>=Lmin)&(abs(x0)<xmax);L,G,y,e=P[s,:4].T
    def res(p):
        nu,eta=(p[1],p[2]) if free else (NU,ETA);x=(G-p[0])*L**(1/nu)/5
        c=p[3:4+deg];f=np.polyval(c,x);
        if corr: f=f+p[4+deg]*L**-OM
        return (np.exp(f)*L**(2-eta)-y)/e
    p0=[3.0444,NU,ETA]+[0]*deg+[0]+([0] if corr else []);use=[0]+([1,2] if free else [])+list(range(3,len(p0)))
    def R(v): p=np.array(p0,float);p[use]=v;return res(p)
    if s.sum()-len(use)<2: raise ValueError('too few points')
    r=least_squares(R,[p0[i] for i in use],x_scale='jac');cov=np.linalg.inv(r.jac.T@r.jac);dof=s.sum()-len(use)
    return dict(Lmin=Lmin,xmax=xmax,corr=corr,free=free,deg=deg,par=r.x[:3 if free else 1].tolist(),err=np.sqrt(np.diag(cov))[:3 if free else 1].tolist(),chi2=2*r.cost,dof=int(dof))
F=[]
for free in (0,1):
    for Lm in (8,16,24):
        for xm in (6,10):
            for co in (0,1):
                try:F.append(fit(Lm,xm,free,co))
                except Exception as ex:print('fit failed',free,Lm,xm,co,ex)
out['fits']=F
for f in F:print(f"free={f['free']} Lmin={f['Lmin']:2d} |x|<{f['xmax']} corr={f['corr']} chi2/dof={f['chi2']:.1f}/{f['dof']}  "+'  '.join('%.5f(%.5f)'%t for t in zip(f['par'],f['err'])))
# momentum- and frequency-resolved, largest lattice, at 3.045
Lb=max(p[0] for p in P);Lb=int(Lb);rs=D[Lb,3.045];X=np.concatenate(X);W=np.array(h['freqs']);b=h['beta'];per=h['per']
X=X.reshape(len(X),2,len(W),Lb,Lb);ix=(-np.arange(Lb))%Lb
X=(X+X[...,ix,:])/2;X=(X+X[...,:,ix])/2;X=(X+X.swapaxes(-1,-2))/2
h=Lb//2;path=[(k,0) for k in range(h)]+[(h,k) for k in range(h)]+[(k,k) for k in range(h,-1,-1)]
Y=np.stack([X[...,ky,kx] for kx,ky in path],-1);m,e=ms(Y)
out['path']=dict(L=Lb,Gamma=3.045,beta=b,n=W.tolist(),path=path,ZZ=m[0].tolist(),ZZerr=e[0].tolist(),XX=m[1].tolist(),XXerr=e[1].tolist(),sweeps=len(X)*per)
json.dump(out,open('results_2d.json','w'),default=lambda o:o.item())
with open('results_2d.txt','w') as t:
    print('L Gamma beta chi_ZZ(k=0,w=0) err sweeps',file=t)
    for p in P:print('%d %.3f %g %.4f %.4f %d'%(p[0],p[1],p[0]/2,p[2],p[3],p[4]),file=t)
print('improved vs plain estimator, rms relative difference',np.sqrt(((Pimp[:,2]/P[:,2]-1)**2).mean()).round(4),' error ratio',np.median(Pimp[:,3]/P[:,3]).round(3))
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#666666','xtick.color':'#444444','ytick.color':'#444444'})
fg,ax=plt.subplots(2,2,figsize=(7.2,5.6),constrained_layout=True)
Ls=sorted(set(P[:,0]));col=dict(zip(Ls,['#a9cbf5','#7fb1ee','#5596e6','#257de0','#1a5cab','#0e3568']));mk=dict(zip(Ls,'osD^vP'))
for L in Ls:
    p=P[P[:,0]==L];y=p[:,2]/L**(2-ETA);dy=p[:,3]/L**(2-ETA)
    ax[0,0].errorbar(p[:,1],y,dy,color=col[L],marker=mk[L],ms=4,lw=1.3,label='%d'%L)
    ax[0,1].errorbar((p[:,1]-3.04433)*L**(1/NU),y,dy,color=col[L],marker=mk[L],ms=4,ls='',lw=1.3)
ax[0,0].axvline(3.04433,color='#999999',lw=.8,ls=':');ax[0,0].legend(title='$L$',frameon=False,ncol=2);ax[0,0].set_yscale('log');ax[0,1].set_yscale('log')
ax[0,0].set(xlabel=r'transverse field $\Gamma/J$',ylabel=r'$\chi_{ZZ}(0,0)\,L^{-(2-\eta)}$')
ax[0,1].set(xlabel=r'$(\Gamma-\Gamma_c)\,L^{1/\nu}$',ylabel=r'$\chi_{ZZ}(0,0)\,L^{-(2-\eta)}$')
sq=['#0e3568','#1a5cab','#257de0','#7fb1ee','#a9cbf5']
for a,o,nm in ((ax[1,0],0,'ZZ'),(ax[1,1],1,'XX')):
    for c,n in zip(sq,(0,1,4,8,16)):
        w=list(W).index(n);y=m[o,w].copy();dy=e[o,w].copy()
        if o==1 and n==0:y[[0,-1]]=np.nan
        a.errorbar(range(len(path)),y,dy,color=c,lw=1.3,elinewidth=.8,label='%d'%n)
    a.set_xticks([0,h,2*h,3*h],['$(0,0)$',r'$(\pi,0)$',r'$(\pi,\pi)$','$(0,0)$']);a.set(xlabel=r'momentum $\mathbf{k}$',ylabel=r'$\chi_{%s}(\mathbf{k},i\omega_n)$'%nm);a.grid(axis='x',color='#e5e5e5',lw=.6)
    a.legend(title='$n$',frameon=False,ncol=2)
ax[1,0].set_yscale('log')
for a,l in zip(ax.flat,'abcd'):a.set_title('(%s)'%l,loc='left',fontsize=9)
fg.savefig('kubo_2d.pdf');fg.savefig('kubo_2d.png',dpi=200)
