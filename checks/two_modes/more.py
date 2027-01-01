import subprocess,sys,numpy as np
from concurrent.futures import ThreadPoolExecutor as E
B=sys.argv[1];K=36
def run(s):
    o=subprocess.run(['nice','-n','19','./upmr','--spec',B+'/L3.spec','--beta','1.5','--flip-hb','--therm','2000','--sweeps','60000','--chi','M:M','--chi','X:X','--seed',str(3000+s)],capture_output=True,text=True)
    return {l.split()[1]:float(l.split()[2]) for l in o.stdout.splitlines() if l.startswith('RESULT')}
with E(3) as p:R=list(p.map(run,range(K)))
for a,e in (('chi[M,M]',32.7929),('chi[X,X]',88.4248),('E',-29.4125)):
    x=np.array([r[a] for r in R]);print(a,'%.4f(%.4f) exact %.4f  %+.2f sigma'%(x.mean(),x.std(ddof=1)/K**.5,e,(x.mean()-e)/x.std(ddof=1)*K**.5))
