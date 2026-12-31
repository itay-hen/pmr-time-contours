"""Production runs with upmr-qmc: python3 run.py [workers]. Resumable: finished chunks are skipped."""
import os,re,subprocess,sys,threading,time
os.chdir(os.path.dirname(os.path.abspath(__file__)));W=int(sys.argv[1]) if len(sys.argv)>1 else 7
G0=['3.000','3.020','3.035','3.045','3.055','3.070','3.090'];G1=['3.040','3.050']
# L: (chunks per point, sweeps per chunk, extra fields, chunks at 3.045)
P={8:(1,20000,[],1),16:(1,20000,[],1),24:(2,10000,G1,2),32:(4,5000,G1,4),48:(4,2500,G1,4),64:(4,1600,[],20)}
THERM=300;J=[];os.makedirs('specs',exist_ok=True)
for L in P:
    n,sw,ex,nc=P[L]
    for g in G0+ex:
        for r in range(nc if g=='3.045' else n): J.append((L,g,r,sw))
J.sort(key=lambda j:(j[0]>24,j[2] if j[0]>24 else 0,-j[0]))
def seed(L,g,r): return 10**6*L+1000*int(round(float(g)*1000)-2990)+r+1
def power():
    try:
        t=subprocess.run(['pmset','-g','batt'],capture_output=True,text=True).stdout
        return 'AC Power' in t or int(re.search(r'(\d+)%',t)[1])>=30
    except Exception: return True
lock=threading.Lock();it=iter(J);bad=[]
def work():
    while True:
        with lock: j=next(it,None)
        if j is None: return
        L,g,r,sw=j;f=f'data/L{L}_G{g}_r{r:02d}'
        if os.path.exists(f+'.txt'): continue
        while not power(): time.sleep(60)
        sp=f'specs/L{L}_G{g}.spec'
        with lock:
            if not os.path.exists(sp):
                s=subprocess.run([sys.executable,'tfim.py',str(L),g],capture_output=True,text=True,check=True).stdout
                open(sp,'w').write(''.join(l+'\n' for l in s.splitlines() if l[:3]!='obs'))
        c=['nice','-n','19','../upmr/general/upmr','--spec',sp,'--beta',str(L/2),'--flip-hb','--timed','--therm',str(THERM),'--sweeps',str(sw),'--bins','20' if L<64 else '8','--seed',str(seed(L,g,r))]
        if L==64 and g=='3.045': c+=['--grid','64,64','--grid-freq','0,1,2,4,8,16','--grid-file',f+'.grid']
        p=subprocess.run(c,capture_output=True,text=True)
        if p.returncode: bad.append(f);print('FAILED',f,p.stderr[-300:],flush=True);continue
        open(f+'.tmp','w').write('# '+' '.join(c)+'\n'+p.stdout);os.rename(f+'.tmp',f+'.txt')
        print(time.strftime('%H:%M:%S'),f,re.search(r'cpu_ms_per_sweep \S+',p.stdout)[0],flush=True)
T=[threading.Thread(target=work) for _ in range(W)]
[t.start() for t in T];[t.join() for t in T];print('ALL_DONE failed:',bad,flush=True);sys.exit(bool(bad))
