import subprocess,sys,numpy as np
from concurrent.futures import ThreadPoolExecutor as E
B=sys.argv[1];K=96
def run(a):
    s,timed=a
    o=subprocess.run(['nice','-n','19','./upmr','--spec',B+'/L3.spec','--beta','1.5','--flip-hb','--therm','2000','--sweeps','60000','--seed',str(7000+s)]+(['--timed'] if timed else ['--chi','M:M','--chi','X:X']),capture_output=True,text=True)
    return {l.split()[1]:float(l.split()[2]) for l in o.stdout.splitlines() if l.startswith('RESULT')}
for timed in (1,0):
    with E(3) as p:R=list(p.map(run,[(s+500*timed,timed) for s in range(K)]))
    for a,b,e in (('chi[M,M]','chi[Z_flip,Z_flip]',32.7929),('chi[X,X]','chi[X_cut,X_cut]',88.4248),('E','E',-29.4125)):
        x=np.array([r[b if timed else a] for r in R]);print('timed' if timed else 'walk',a,'%.4f(%.4f) exact %.4f  %+.2f sigma'%(x.mean(),x.std(ddof=1)/K**.5,e,(x.mean()-e)/x.std(ddof=1)*K**.5),flush=True)
