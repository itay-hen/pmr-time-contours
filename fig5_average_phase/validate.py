import json,subprocess as sp,sys;from exact import exact
from concurrent.futures import ThreadPoolExecutor as T
jobs=[(4,.25,0),(4,.25,1),(4,.5,0),(4,.5,1),(6,.25,0),(6,.25,1),(6,.5,0),(8,.1,1)]
def go(j): return json.loads(sp.run(['./wphase',str(j[0]),str(j[1]),str(j[2]),'400000','400',str(jobs.index(j)+1)],capture_output=True,text=True,check=True).stdout)
with T(4) as p: R=list(p.map(go,jobs))
for r in R:
    e=exact(r['N'],[r['t']])[r['t']];k=r['corr'];z=lambda n,x:(r[n][0]-x)/r[n][1]
    print('N %d t %.2f corr %d: Z %.4f/%.4f z %+.1f | path %.4g/%.4g z %+.1f | signal %.4g(%.1g)/%.4g z %+.1f'%(r['N'],r['t'],k,r['Z'][0],e['Z'],z('Z',e['Z']),r['path'][0],e['path'][k],z('path',e['path'][k]),r['sig'][0],r['sig'][1],e['sig'][k].real,z('sig',e['sig'][k].real)))
