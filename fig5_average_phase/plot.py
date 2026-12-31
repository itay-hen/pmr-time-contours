"""Average phase at four levels of analytic averaging; data from results.json (analyze.py)"""
import json;import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
R=json.load(open('results.json'));plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#666666','xtick.color':'#444444','ytick.color':'#444444'})
S=[('path','event times','#0e3568','o'),('cuts','hop times integrated','#2a78d6','s'),('walk','and cuts summed','#c2571a','D'),('rot','and origin summed','#4a7a2c','^')]
fg,ax=plt.subplots(2,2,figsize=(6.6,4.9),constrained_layout=True)
for j,(c,n) in enumerate(((0,'two-time function'),(1,'out-of-time-order'))):
    for i,(sel,x,lab) in enumerate(((lambda r:r['N']==10,'t','real time $tJ$'),(lambda r:r['t']==.5,'N','number of spins $N$'))):
        a=ax[i,j]
        for k,l,col,m in S:
            o=[r for r in R if r['c']==c and sel(r)];a.errorbar([r[x] for r in o],[r[k][0] for r in o],[r[k][1] for r in o],color=col,marker=m,ms=4.5,lw=1.4,label=l)
        a.set_yscale('log');a.set_xlabel(lab);a.set_ylabel('average phase');a.set_xticks([.25,.5,.75,1] if i==0 else [4,6,8,10])
        a.set_title('(%s) %s, %s'%('abcd'[2*i+j],n,'$N=10$' if i==0 else '$tJ=0.5$'),loc='left',fontsize=9)
h,l=ax[0,0].get_legend_handles_labels();fg.legend(h,l,loc='outside upper center',ncol=4,frameon=False,fontsize=8.5)
fg.savefig('phase_levels.pdf');fg.savefig('phase_levels.png',dpi=150)
