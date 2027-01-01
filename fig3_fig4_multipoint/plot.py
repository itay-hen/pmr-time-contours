"""Figures nonlinear_2d.pdf and mixed_2d.pdf from results_nl.json and results_mix.json (analyze.py)."""
import json,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
R=json.load(open('results_nl.json'));M=json.load(open('results_mix.json'));NU=0.629971;GC=3.04433
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#666666','xtick.color':'#444444','ytick.color':'#444444'})
def ix(Q,q,nz=None):
    nz=len(q) if nz is None else nz;c=[sorted(q[:nz])+sorted(q[nz:]),sorted(-a for a in q[:nz])+sorted(-a for a in q[nz:])];return next(i for i,a in enumerate(Q) if list(a) in c)
Ls=[12,16,24,32,48,64];col=dict(zip(Ls,['#a9cbf5','#7fb1ee','#5596e6','#257de0','#1a5cab','#0e3568']));mk=dict(zip(Ls,'osD^vP'))
fg,ax=plt.subplots(2,2,figsize=(7.2,5.8),constrained_layout=True)
for a,q in ((ax[0,0],(0,0,0,0)),(ax[0,1],(1,1,1,-3)),(ax[1,0],(1,1,-1,-1))):
    for L in Ls:
        p=[r for r in R['cr'] if r['L']==L];i=ix(p[0]['Q'],q);x=[(r['G']-GC)*L**(1/NU) for r in p]
        a.errorbar(x,[r['R'][i] for r in p],[r['eR'][i] for r in p],color=col[L],marker=mk[L],ms=4,ls='',lw=1.2,label='%d'%L)
    a.axvline(0,color='#999999',lw=.8,ls=':');a.axhline(0,color='#dddddd',lw=.8,zorder=0);a.set_xlim(-14,14);a.set_xlabel(r'$(\Gamma-\Gamma_c)L^{1/\nu}$')
ax[0,0].set_ylabel(r'$R(0,0,0,0)$');ax[0,1].set_ylabel(r'$R(1,1,1,-3)$');ax[1,0].set_ylabel(r'$R(1,1,-1,-1)$')
ax[0,0].legend(title='$L$',frameon=False,ncol=2)
a=ax[1,1];gs=[4.0,3.5,3.3,3.2,3.1];cg=dict(zip(gs,['#a9cbf5','#7fb1ee','#5596e6','#257de0','#0e3568']));mg=dict(zip(gs,'osD^v'))
for r in R['dis']:
    n=np.arange(1,9);i=[ix(r['Q'],(0,0,int(k),-int(k))) for k in n];w=2*np.pi*n/r['b']*r['xi_t']
    a.errorbar(np.r_[0,w],np.r_[1,np.array(r['V'])[i]],np.r_[0,np.array(r['eV'])[i]],color=cg[r['G']],marker=mg[r['G']],ms=4,lw=1.2,label='%.1f'%r['G'])
a.set(xlabel=r'$\omega_n\xi_\tau$',ylabel=r'$V(0,0,n,-n)/V(0)$');a.legend(title=r'$\Gamma/J$',frameon=False,ncol=2);a.axhline(1,color='#dddddd',lw=.8,zorder=0)
for a,l in zip(ax.flat,'abcd'):a.set_title('(%s)'%l,loc='left',fontsize=9)
fg.savefig('nonlinear_2d.pdf');fg.savefig('nonlinear_2d.png',dpi=170)
C=[r for r in M if abs(r['G']-3.0443)<1e-6];LL=np.array([r['L'] for r in C])
al=[8,12,16,24,32,48,64];col=dict(zip(al,['#c6dcf8','#a9cbf5','#7fb1ee','#5596e6','#257de0','#1a5cab','#0e3568']));mk=dict(zip(al,'hosD^vP'))
fg,ax=plt.subplots(2,2,figsize=(7.2,5.8),constrained_layout=True)
for a,key,ek,lab,qs in ((ax[0,0],'R3','e3','T',[(0,0,0),(-1,0,1),(-1,-1,2)]),(ax[0,1],'R4','e4','Q',[(0,0,0,0),(-1,0,0,1),(-1,-1,1,1),(-1,1,-1,1),(-1,1,0,0)])):
    for q,cc,mm in zip(qs,['#0e3568','#257de0','#7fb1ee','#c2571a','#5b7f2b'],'osD^v'):
        i=[ix(r[lab],q,2) for r in C];y=np.array([r[key][j] for r,j in zip(C,i)]);a.errorbar(1/LL,abs(y),[r[ek][j] for r,j in zip(C,i)],marker=mm,ms=4,lw=1,color=cc,label=('$-$' if y[-3]<0 else '')+'$'+str(q).replace(' ','')+'$')
    a.set_yscale('log');a.set_xlabel('$1/L$');a.legend(frameon=False,fontsize=7);a.set_xlim(0)
ax[0,0].set_ylim(.007,1.2);ax[0,1].set_ylim(.0015,1.5);ax[0,0].set_ylabel(r'$|R_{ZZX}|$ at $\Gamma_c$');ax[0,1].set_ylabel(r'$|R_{ZZXX}|$ at $\Gamma_c$')
for a,key,ek,lab,q in ((ax[1,0],'R3','e3','T',(-1,0,1)),(ax[1,1],'R4','e4','Q',(-1,0,0,1))):
    for L in al:
        p=[r for r in M if r['L']==L];j=ix(p[0][lab],q,2);a.errorbar([(r['G']-GC)*L**(1/NU) for r in p],[r[key][j] for r in p],[r[ek][j] for r in p],color=col[L],marker=mk[L],ms=4,ls='',lw=1.2,label=str(L))
    a.axvline(0,color='#999999',lw=.8,ls=':');a.axhline(0,color='#dddddd',lw=.8,zorder=0);a.set_xlabel(r'$(\Gamma-\Gamma_c)L^{1/\nu}$')
ax[1,0].set_ylabel(r'$R_{ZZX}(-1,0,1)$');ax[1,1].set_ylabel(r'$R_{ZZXX}(-1,0,0,1)$');ax[1,0].legend(title='$L$',frameon=False,ncol=2)
for a,l in zip(ax.flat,'abcd'):a.set_title('(%s)'%l,loc='left',fontsize=9)
fg.savefig('mixed_2d.pdf');fg.savefig('mixed_2d.png',dpi=170)
