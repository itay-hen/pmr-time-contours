"""Nonlinear and mixed response of the 2D transverse-field Ising model from the upmr --multi runs (run.py).
Writes results_nl.json, results_mix.json and prints tables. Usage: python3 analyze.py > results.txt"""
import sys,glob,json,os,numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,os.path.join('..','upmr','general','flip'));import multi,grid
NU=0.629971;GC='3.0443';Z='Z_flip';X='X_cut'
def runs(p):
    fs=sorted(glob.glob(p))
    if not fs: return None
    d=[multi.load(f) for f in fs];r=dict(d[0]);r['x']=np.concatenate([a['x'] for a in d]);r['n']=len(fs);return r
def jack(x,f): return multi.jackknife(x,f)
def four(keys,ops):
    """positions and frequency lists of the stored products with the given operators (first two, last two sorted)"""
    out=[]
    for i,k in enumerate(keys):
        if len(k)!=len(ops) or sorted(a for a,_ in k)!=sorted(ops): continue
        z=sorted(n for a,n in k if a==Z);xx=sorted(n for a,n in k if a==X);out.append((i,z+xx))
    return [i for i,_ in out],[q for _,q in out]
def idx(Q,q,nz=None):
    nz=len(q) if nz is None else nz;c=[sorted(q[:nz])+sorted(q[nz:]),sorted(-a for a in q[:nz])+sorted(-a for a in q[nz:])]
    return next(i for i,a in enumerate(Q) if list(a) in c)
nl={'dis':[],'cr':[]};mix=[]
print('# disordered side: g4=-chi4/(chi2^2 xi_x^2 xi_t), second-moment lengths; 3D Ising 23.6(2) (Kim 2000)')
for G,L in (('4.0000',12),('3.5000',16),('3.3000',24),('3.2000',32),('3.1000',64)):
    r=runs('prod/dis_L%d_G%s_r*.multi'%(L,G));b=r['beta'];V=b*L*L;K=r['keys'];C=multi.Cumulants(K);w1=2*np.pi/b
    S=[]
    for f in sorted(glob.glob('prod/dis_L%d_G%s_r*.grid'%(L,G))):
        h,x=grid.load(f);x=x[:,0,0];S.append(np.c_[x[:,0,0],(x[:,1,0]+x[:,0,1]+x[:,L-1,0]+x[:,0,L-1])/4])
    S=np.concatenate(S);k2=4*np.sin(np.pi/L)**2;xi2,exi2=jack(S,lambda s:(s[0]/s[1]-1)/k2)
    i4,Q=four(K,[Z]*4);Q=np.array(Q);i2=[C.find((Z,n),(Z,-n)) for n in range(9)];i0=idx(Q,(0,0,0,0))
    def fn(x,e=1):
        c=C(x[e]);c2=c[i2]/V;c4=c[i4]/V;xt=np.sqrt(c2[0]/c2[1]-1)/w1;g=-c4[i0]/(c2[0]**2*xt);Vx=c4/np.prod(c2[abs(Q)],axis=1)
        return np.concatenate([[c2[0],c4[i0],xt,g],c4/c4[i0],Vx/Vx[i0]])
    m,e=jack(r['x'],fn);xt=m[2];q=4+len(Q)
    # g4 from a joint jackknife over the bins of both files, which stem from the same sweeps
    nb=len(S);assert nb==len(r['x']);mx=r['x'].mean(0);ms=S.mean(0);gf=lambda x,s:fn(x)[3]/((s[0]/s[1]-1)/k2)
    jk=np.array([gf((nb*mx-r['x'][i])/(nb-1),(nb*ms-S[i])/(nb-1)) for i in range(nb)]);g=gf(mx,ms);eg=np.sqrt((nb-1)*((jk-jk.mean())**2).sum()/nb);eq=abs(g)*np.hypot(e[3]/m[3],exi2/xi2)
    pw,ew=jack(r['x'],lambda x:fn(x,0)[3])
    print('G %s L %d beta %g sweeps %d  chi2 %.5g(%.1g) chi4 %.5g(%.2g) xi_x %.4f(%.4f) xi_t %.4f(%.4f) L/xi_x %.1f beta/xi_t %.1f  g4 %.2f(%.2f)  [errors in quadrature %.2f; walk estimator g4 %.2f(%.2f)]'%(G,L,b,len(r['x'])*r['per'],m[0],e[0],m[1],e[1],xi2**.5,exi2/2/xi2**.5,xt,e[2],L/xi2**.5,b/xt,g,eg,eq,pw/xi2,ew/xi2))
    nl['dis'].append(dict(G=float(G),L=L,b=b,sweeps=len(r['x'])*r['per'],xi_x=xi2**.5,exi_x=exi2/2/xi2**.5,xi_t=xt,g4=g,eg4=eg,Q=Q.tolist(),R=m[4:q].tolist(),eR=e[4:q].tolist(),V=m[q:].tolist(),eV=e[q:].tolist()))
print('# critical region beta=L/2: R=<MMMM>_c/<M(0)^2>^2 (cluster estimator); mixed: average of walk and cluster estimators')
for L in (8,12,16,24,32,48,64):
    for G in ('3.0000','3.0200','3.0350','3.0443','3.0550','3.0700','3.0900'):
        r=runs('prod/cr_L%d_G%s_r*.multi'%(L,G))
        if r is None: continue
        b=r['beta'];V=b*L*L;K=r['keys'];C=multi.Cumulants(K);s=L**(1/NU)
        i4,Q=four(K,[Z]*4);Q=np.array(Q);i2=[C.find((Z,n),(Z,-n)) for n in range(9)];ix2=[C.find((X,n),(X,-n)) for n in range(9)];i0=idx(Q,(0,0,0,0));h=idx(Q,(1,1,1,-3));o=idx(Q,(1,1,-1,-1))
        i3,T=four(K,[Z,Z,X]);im,QM=four(K,[Z,Z,X,X])
        def fn(x,e=1):
            c=C(x[e]);c2=c[i2]/V;c4=c[i4]/V;return np.concatenate([[c2[0]],c2/c2[0],c4/(c2[0]**2*V)])
        m,e=jack(r['x'],fn);u=10;pl,epl=jack(r['x'],lambda x:fn(x,0)[[u+i0,u+h]])
        nl['cr'].append(dict(L=L,G=float(G),sweeps=len(r['x'])*r['per'],c2=m[0],ec2=e[0],U=m[u+i0],eU=e[u+i0],r2=m[1:u].tolist(),Q=Q.tolist(),R=m[u:].tolist(),eR=e[u:].tolist()))
        print('L %2d G %s sweeps %d chi2 %.6g(%.2g) U %.5f(%.5f) third-harm %.3e(%.1e) (1,1,-1,-1) %.3e(%.1e) | walk-cluster z %.1f %.1f, err ratio %.1f %.1f'%(L,G,len(r['x'])*r['per'],m[0],e[0],m[u+i0],e[u+i0],m[u+h],e[u+h],m[u+o],e[u+o],*((pl-m[[u+i0,u+h]])/np.hypot(epl,e[[u+i0,u+h]])),*(epl/e[[u+i0,u+h]])))
        def fm(x):
            a=C(x[0]);c=C(x[1]);M0=(a[i2[0]]+c[i2[0]])/2
            return np.concatenate([[M0/V],(a[ix2]+c[ix2])/2/V,(a[i3]+c[i3])/2/M0/s,(a[im]+c[im])/2/M0/s**2,(a[i3]-c[i3])/M0/s,(a[im]-c[im])/M0/s**2])
        m,e=jack(r['x'],fm);c=np.cumsum([0,1,9,len(T),len(QM),len(T),len(QM)]);p=lambda k:(m[c[k]:c[k+1]],e[c[k]:c[k+1]])
        z3=p(4)[0]/p(4)[1];z4=p(5)[0]/p(5)[1]
        mix.append(dict(L=L,G=float(G),sweeps=len(r['x'])*r['per'],chi=m[0],echi=e[0],XX=p(1)[0].tolist(),eXX=p(1)[1].tolist(),T=T,R3=p(2)[0].tolist(),e3=p(2)[1].tolist(),Q=QM,R4=p(3)[0].tolist(),e4=p(3)[1].tolist(),z3=float(np.sqrt((z3**2).mean())),z4=float(np.sqrt((z4**2).mean())),zmax=float(max(abs(z3).max(),abs(z4).max()))))
        A3=[(0,0,0),(-1,0,1),(-1,1,0),(-1,-1,2)];A4=[(0,0,0,0),(-1,0,0,1),(-1,-1,1,1),(-1,1,-1,1),(-1,1,0,0)]
        print('   mixed: walk-cluster rms z %.2f %.2f max %.1f\n   ZZX '%(mix[-1]['z3'],mix[-1]['z4'],mix[-1]['zmax'])+'  '.join('%s %.5f(%.5f)'%(q,p(2)[0][idx(T,q,2)],p(2)[1][idx(T,q,2)]) for q in A3)+'\n   ZZXX '+'  '.join('%s %.5f(%.5f)'%(q,p(3)[0][idx(QM,q,2)],p(3)[1][idx(QM,q,2)]) for q in A4))
json.dump(nl,open('results_nl.json','w'),default=lambda o:o.item());json.dump(mix,open('results_mix.json','w'),default=lambda o:o.item())
