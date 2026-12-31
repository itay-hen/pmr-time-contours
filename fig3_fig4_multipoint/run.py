"""Production runs with upmr-qmc --multi: python3 run.py [workers]. Resumable: finished chunks are skipped.
Pause cleanly: create a file named STOP here (running chunks finish, no new ones start); delete it and rerun to go on.
Add --list to print the plan only."""
import os,re,subprocess,sys,threading,time
os.chdir(os.path.dirname(os.path.abspath(__file__)))
A=[a for a in sys.argv[1:] if a!='--list'];W=int(A[0]) if A else 7
GC='3.0443';MIX=['3.0000','3.0200','3.0700','3.0900'];MID=['3.0350','3.0550']
CH={8:40000,12:40000,16:20000,24:20000,32:10000,48:2500,64:2500}            # sweeps per chunk
MS={8:1.05,12:3.5,16:9.3,24:33,32:77,48:360,64:864}                         # rough ms per sweep, for the estimate only
T={}                                                                         # (kind, L, Gamma): sweeps
for L in (8,12): T.update({('cr',L,g):40000 for g in MIX+MID});T['cr',L,GC]=400000
for L,a,b,c in ((16,200000,40000,400000),(24,100000,20000,200000),(32,100000,20000,200000)):
    T.update({('cr',L,g):a for g in MIX});T.update({('cr',L,g):b for g in MID});T['cr',L,GC]=c
T.update({('cr',48,g):10000 for g in MIX+MID});T['cr',48,GC]=200000
T.update({('cr',64,g):10000 for g in ('3.0200','3.0350','3.0550','3.0700')});T['cr',64,GC]=100000
for g,L,n in (('4.0000',12,120000),('3.5000',16,300000),('3.3000',24,240000),('3.2000',32,210000),('3.1000',64,12500)): T['dis',L,g]=n
J=[(k,L,g,r,CH[L]) for (k,L,g),n in T.items() for r in range(-(-n//CH[L]))]
J.sort(key=lambda j:(j[1]>24,j[3]/max(1,T[j[:3]]/CH[j[1]]) if j[1]>24 else j[1],j[3]))   # small sizes first, then all large points in step
print(len(J),'chunks, about %.0f CPU hours'%(sum(j[4]*MS[j[1]] for j in J)/3.6e6),flush=True)
def seed(L,g,r): return 2*10**7*L+1000*(int(round(float(g)*10000))-29000)+r+501
assert len({seed(*j[1:4])%2**32 for j in J})==len(J)
if '--list' in sys.argv: sys.exit()
def power():
    try:
        t=subprocess.run(['pmset','-g','batt'],capture_output=True,text=True).stdout
        return 'AC Power' in t or int(re.search(r'(\d+)%',t)[1])>=30
    except Exception: return True
[os.makedirs(d,exist_ok=True) for d in ('specs','prod')];lock=threading.Lock();it=iter(J);bad=[]
def work():
    while True:
        with lock: j=next(it,None)
        if j is None or os.path.exists('STOP'): return
        k,L,g,r,sw=j;f=f'prod/{k}_L{L}_G{g}_r{r:02d}'
        if os.path.exists(f+'.txt'): continue
        while not power(): time.sleep(60)
        sp=f'specs/L{L}_G{g}.spec'
        with lock:
            if not os.path.exists(sp):
                s=subprocess.run([sys.executable,'tfim.py',str(L),g],capture_output=True,text=True,check=True).stdout
                open(sp,'w').write(''.join(l+'\n' for l in s.splitlines() if l[:3]!='obs'))
        c=['nice','-n','19','../upmr/general/upmr','--spec',sp,'--beta',str(L//2),'--flip-hb','--timed','--therm','300','--sweeps',str(sw),'--bins','10' if L>32 else '20','--seed',str(seed(L,g,r)),
           '--multi','Z_flip:Z_flip:Z_flip:Z_flip','--multi-freq','8','--multi-file',f+'.multi']
        if k=='cr': c+=['--multi','Z_flip:Z_flip:X_cut:X_cut']
        else: c+=['--grid',f'{L},{L}','--grid-freq','0,1','--grid-file',f+'.grid']   # correlation lengths
        p=subprocess.run(c,capture_output=True,text=True)
        if p.returncode: bad.append(f);print('FAILED',f,p.stderr[-300:],flush=True);continue
        open(f+'.tmp','w').write('# '+' '.join(c)+'\n'+p.stdout);os.rename(f+'.tmp',f+'.txt')
        print(time.strftime('%H:%M:%S'),f,re.search(r'cpu_ms_per_sweep \S+',p.stdout)[0],flush=True)
th=[threading.Thread(target=work) for _ in range(W)]
[t.start() for t in th];[t.join() for t in th]
left=sum(not os.path.exists(f'prod/{j[0]}_L{j[1]}_G{j[2]}_r{j[3]:02d}.txt') for j in J)
print('PAUSED' if os.path.exists('STOP') else 'ALL_DONE','failed:',bad,'left:',left,flush=True);sys.exit(bool(bad))
