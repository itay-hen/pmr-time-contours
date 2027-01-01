import subprocess,sys,numpy as np,time
from concurrent.futures import ThreadPoolExecutor as E
B=sys.argv[1];K=12
def run(c):
    t=time.time();o=subprocess.run(['nice','-n','19','./upmr']+c,capture_output=True,text=True)
    assert o.returncode==0,o.stderr
    return {l.split()[1]:float(l.split()[2]) for l in o.stdout.splitlines() if l.startswith('RESULT')},time.time()-t,[l for l in (o.stdout+o.stderr).splitlines() if 'arn' in l]
for L,beta,sw in ((3,1.5,60000),(4,2.0,40000)):
    sp=B+'/L%d.spec'%L;base=['--spec',sp,'--beta',str(beta),'--flip-hb','--therm','2000']
    J=[base+['--sweeps',str(sw),'--chi','M:M','--chi','X:X','--seed',str(100+s)] for s in range(K)]+[base+['--timed','--sweeps',str(sw),'--seed',str(200+s)] for s in range(K)]
    with E(3) as p:R=list(p.map(run,J))
    w,t=R[:K],R[K:]
    print('L',L,'beta',beta,'sweeps',sw,'seeds',K,'time per run: walk %.0fs timed %.0fs'%(np.mean([r[1] for r in w]),np.mean([r[1] for r in t])),w[0][2][:2])
    ed={}
    if L==3:
        o=subprocess.run([sys.executable,'tests/ed.py','--spec',sp,'--beta',str(beta),'--chi','M:M','--chi','X:X'],capture_output=True,text=True).stdout
        ed={l.split()[1]:float(l.split()[2]) for l in o.splitlines() if l.startswith('ED ')}
    for a,b in (('chi[M,M]','chi[Z_flip,Z_flip]'),('chi[X,X]','chi[X_cut,X_cut]'),('E','E')):
        x=np.array([r[0][a] for r in w]);y=np.array([r[0][b] for r in t]);ex,ey=x.std(ddof=1)/K**.5,y.std(ddof=1)/K**.5
        print('  %-9s walk %.4f(%.4f) timed %.4f(%.4f) difference %.2f sigma'%(a,x.mean(),ex,y.mean(),ey,(x.mean()-y.mean())/(ex**2+ey**2)**.5),('exact %.4f: walk %+.2f, timed %+.2f sigma'%(ed[a],(x.mean()-ed[a])/ex,(y.mean()-ed[a])/ey)) if a in ed else '',flush=True)
