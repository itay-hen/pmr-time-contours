"""Combine the 8 seeds per point (error = scatter between seeds), compare with the reference values, draw real_time.pdf."""
import glob,re,json,numpy as np;from collections import defaultdict
D=defaultdict(list)
for f in glob.glob('data/*.txt'):
    k,N,t,s=re.match(r'data/(\w+)_N(\d+)_t([\d.]+)_s(\d+)',f).groups();r=[l for l in open(f) if l.startswith('RESULT')][0].split()
    D[k,int(N),float(t)].append([float(r[2]),float(r[5]) if r[4]=='Im' else float(r[4]),float(r[r.index('phase')+1])])
E=json.load(open('ref_N10.json'));T=np.array(sum([json.load(open(f)) for f in sorted(glob.glob('ref16b_*.json'))],[]))   # [vector][norm, then per time Re,Im two-time, Re,Im OTOC]
from reference16 import static
W={(r['c'],r['N'],r['t']):r['walk'][:2] for r in json.load(open('../fig5_average_phase/results.json'))}
def ref(k,N,t):
    i=int(k=='otoc');u=str(t)
    if N==10: return complex(*E[u][i]),0.
    if N==16 and len(T):
        a=1+4*round(10*t)+2*i;n=T[:,0];y=T[:,a:a+2]-T[:,1+2*i:3+2*i];m=y.sum(0)/n.sum()   # change since t=0, where the values are static(16) and 1
        e=np.sqrt(((y-m*n[:,None])**2).sum(0)*len(n)/(len(n)-1))/n.sum();return complex(m[0]+(1 if i else static(16)),m[1]),float(e.max())
R={};z=[]
for key in sorted(D):
    x=np.array(D[key]);m=x.mean(0);e=x.std(0,ddof=1)/len(x)**.5;R[key]=(m,e);q=ref(*key);s=''
    if q and len(x)>4:
        a=(m[0]-q[0].real)/np.hypot(e[0],q[1]);b=(m[1]-q[0].imag)/np.hypot(e[1],q[1]);z+=[a,b];s='ref %.5f%+.5fi (%.0e) z %+.2f %+.2f'%(q[0].real,q[0].imag,q[1],a,b)
    w=W.get((int(key[0]=='otoc'),key[1],key[2]));print(*key,len(x),'Re %.4f(%.4f) Im %.4f(%.4f) phase %.4f(%.4f)'%(m[0],e[0],m[1],e[1],m[2],e[2]),s,'walk-sum phase %.4g(%.1g)'%tuple(w) if w else '')
if not z: raise SystemExit('no complete points yet')
z=np.array(z);print('comparisons',len(z),'rms %.2f max %.2f'%(np.sqrt((z*z).mean()),abs(z).max()),'(t-distribution, 7 dof: expected rms %.2f)'%np.sqrt(7/5))
json.dump({'%s_N%d_t%g'%k:[v[0].tolist(),v[1].tolist()] for k,v in R.items()},open('results.json','w'),indent=0)
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#666666','xtick.color':'#444444','ytick.color':'#444444'})
fg,ax=plt.subplots(3,2,figsize=(7.2,7.0),constrained_layout=True);C={10:'#7fb1ee',16:'#257de0',24:'#1a5cab',32:'#0e3568'};K=dict(zip(C,'os^D'))
for j,k in enumerate(('two','otoc')):
    ts=sorted(float(t) for t in E);tm=max(t for a,_,t in R if a==k)+.05;lab=r'\langle Z_1(t)Z_2\rangle$' if j==0 else r'\langle Z_1(t)Z_2Z_1(t)Z_2\rangle$'
    for c in (0,1): ax[c,j].plot([t for t in ts if t<=tm],[E[str(t)][j][c] for t in ts if t<=tm],color='#999999',lw=1.2,label='exact, $N=10$')
    for n,N in enumerate(C):
        t=sorted(t for a,b,t in R if (a,b)==(k,N))
        if not t: continue
        off=(n-1.5)*.006;v=[R[k,N,x] for x in t]
        for c in (0,1): ax[c,j].errorbar(np.array(t)+off,[a[0][c] for a in v],[a[1][c] for a in v],color=C[N],marker=K[N],ls='',ms=4,elinewidth=1,label=str(N))
        ax[2,j].errorbar(t,[a[0][2] for a in v],[a[1][2] for a in v],color=C[N],marker=K[N],ms=4,lw=1.2,label=str(N))
    ax[2,j].set_yscale('log');ax[2,j].set(xlabel='real time $tJ$',ylabel='average phase');ax[0,j].set(xlabel='real time $tJ$',ylabel='Re $'+lab);ax[1,j].set(xlabel='real time $tJ$',ylabel='Im $'+lab)
    for c in (0,1): ax[c,j].set_xlim(ax[2,j].get_xlim());ax[c,j].legend(*[v[:1] for v in ax[c,j].get_legend_handles_labels()],frameon=False,loc='lower left')
    ax[2,j].legend(title='$N$',frameon=False,loc='lower left')
ax[0,0].set_ylim(.25,.85);ax[0,1].set_ylim(.89,1.06);ax[1,0].set_ylim(-.13,.03);ax[1,1].set_ylim(-.12,.12)
for a,l in zip(ax.flat,'abcdef'): a.set_title('(%s)'%l,loc='left',fontsize=9)
fg.savefig('real_time.pdf');fg.savefig('real_time.png',dpi=160)
