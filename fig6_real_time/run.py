import subprocess,os,sys
from concurrent.futures import ThreadPoolExecutor
os.chdir(os.path.dirname(os.path.abspath(__file__)))
SW={10:80000,16:40000,24:20000,32:12000}
os.makedirs('data',exist_ok=True)
P=[('two',10,[.1,.2,.3,.4,.5,.6,.7]),('two',16,[.1,.2,.3,.4,.5]),('two',24,[.1,.2,.3,.4]),('two',32,[.1,.2,.3]),('otoc',10,[.1,.2,.3,.4]),('otoc',16,[.1,.2,.3]),('otoc',24,[.1,.2])]
J=[(s,k,N,t) for s in range(8) for k,N,T in P for t in T]
def go(j):
    s,k,N,t=j;f=f'data/{k}_N{N}_t{t}_s{s}.txt'
    if os.path.exists(f): return
    seed=1+s+10*round(100*t)+10000*N+(10**6 if k=='otoc' else 0)
    c=['nice','-n','19','../contour/contour','--pauli',f'H{N}','--pobs','A=A','--pobs','B=B','--beta','1','--contour',k+'.con','--set',f't={t}','--flip','0.05','--sweeps',str(SW[N]),'--therm',str(SW[N]//10),'--seed',str(seed)]
    p=subprocess.run(c,capture_output=True,text=True)
    if p.returncode: print('FAILED',f,p.stderr[-200:],flush=True);return
    open(f,'w').write('# '+' '.join(c)+'\n'+p.stdout)
with ThreadPoolExecutor(int(sys.argv[1])) as e: list(e.map(go,J))
print('ALL_DONE')
