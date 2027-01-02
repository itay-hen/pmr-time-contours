"""Numbers quoted in the text, from results_nl.json and results_mix.json (analyze.py)."""
import json,numpy as np
N=json.load(open('results_nl.json'));M=json.load(open('results_mix.json'));NU=0.629971;GC=3.0443
def ix(Q,q,nz=None):
    nz=len(q) if nz is None else nz;c=[sorted(q[:nz])+sorted(q[nz:]),sorted(-a for a in q[:nz])+sorted(-a for a in q[nz:])];return next(i for i,a in enumerate(Q) if list(a) in c)
C=[r for r in N['cr'] if r['G']==GC]
print('# critical field: R(0,0,0,0), third harmonic, R(1,1,-1,-1), chi(w1)/chi(0)')
for r in C:
    Q=r['Q'];print('  L %2d sweeps %d  U %.4f(%.4f)  R(1,1,1,-3) %.3e(%.1e)  R(1,1,-1,-1) %.3e(%.1e)  r1 %.4f'%(r['L'],r['sweeps'],r['U'],r['eU'],r['R'][ix(Q,(1,1,1,-3))],r['eR'][ix(Q,(1,1,1,-3))],r['R'][ix(Q,(1,1,-1,-1))],r['eR'][ix(Q,(1,1,-1,-1))],r['r2'][1]))
print('# R(1,1,-1,-1) on the ordered side (G=3.00, 3.02) by size')
for r in N['cr']:
    if r['G'] in (3.0,3.02): print('  L %2d G %.2f %.3e(%.1e)'%(r['L'],r['G'],r['R'][ix(r['Q'],(1,1,-1,-1))],r['eR'][ix(r['Q'],(1,1,-1,-1))]))
print('# sign of R(1,1,-1,-1) by field and size');
for r in N['cr']:
    i=ix(r['Q'],(1,1,-1,-1))
    if r['G']>GC: print('  L %2d G %.4f %.3e(%.1e) z %.1f'%(r['L'],r['G'],r['R'][i],r['eR'][i],r['R'][i]/r['eR'][i]))
print('# g4 and its extrapolation g4 = g* + a xi_x^-0.82968')
D=N['dis'];x=np.array([d['xi_x'] for d in D])**-0.82968;y=np.array([d['g4'] for d in D]);e=np.array([d['eg4'] for d in D])
for d in D: print('  G %.1f L %d sweeps %d xi_x %.3f(%.3f) xi_t %.4f g4 %.2f(%.2f)'%(d['G'],d['L'],d['sweeps'],d['xi_x'],d['exi_x'],d['xi_t'],d['g4'],d['eg4']))
for s,lab in ((slice(None),'all 5'),(slice(0,4),'without 3.1'),(slice(1,5),'without 4.0'),(slice(1,4),'3.5-3.2')):
    A=np.c_[np.ones(len(x[s])),x[s]]/e[s,None];V=np.linalg.inv(A.T@A);b=V@A.T@(y[s]/e[s]);print('  %-12s g* %.1f(%.1f) a %.1f(%.1f) chi2 %.1f dof %d'%(lab,b[0],V[0,0]**.5,b[1],V[1,1]**.5,((A@b-y[s]/e[s])**2).sum(),len(x[s])-2))
print('# vertex V(0,0,n,-n)/V(0) against w_n xi_t')
for d in D:
    print('  G %.1f '%d['G']+' '.join('%.2f:%.3f(%.3f)'%(2*np.pi*k/d['b']*d['xi_t'],d['V'][ix(d['Q'],(0,0,k,-k))],d['eV'][ix(d['Q'],(0,0,k,-k))]) for k in range(1,9)))
CM=[r for r in M if r['G']==GC];Ls=np.array([r['L'] for r in CM])
print('# mixed, critical field')
for r in CM:
    j=ix(r['T'],(0,0,0),2);s=r['L']**(1/NU);print('  L %2d sweeps %d R3(0,0;0) %.4f(%.4f)  kappa3/(beta N) %.4g  rel.err*sqrt(sweeps) %.2f  R3(-1,0;1) %.5f(%.5f) R4(0,0;0,0) %.4f(%.4f) R4(-1,0;0,1) %.5f(%.5f)'%(r['L'],r['sweeps'],r['R3'][j],r['e3'][j],r['R3'][j]*s*r['chi'],r['e3'][j]/abs(r['R3'][j])*r['sweeps']**.5,r['R3'][ix(r['T'],(-1,0,1),2)],r['e3'][ix(r['T'],(-1,0,1),2)],r['R4'][ix(r['Q'],(0,0,0,0),2)],r['e4'][ix(r['Q'],(0,0,0,0),2)],r['R4'][ix(r['Q'],(-1,0,0,1),2)],r['e4'][ix(r['Q'],(-1,0,0,1),2)]))
print('  kappa3(0,0;0) = R3 L^(1/nu) <M0^2>: ratio L=64 to L=8: %.3g'%((CM[-1]['R3'][ix(CM[-1]['T'],(0,0,0),2)]*64**(1/NU)*CM[-1]['chi']*32*64**2)/(CM[0]['R3'][ix(CM[0]['T'],(0,0,0),2)]*8**(1/NU)*CM[0]['chi']*4*8**2)))
print('# exponent 1/nu (known %.4f) from kappa3/<M0^2> ~ L^(1/nu), kappa4/<M0^2> ~ L^(2/nu)'%(1/NU))
for key,ek,lab,q,f in (('R3','e3','T',(0,0,0),1),('R3','e3','T',(-1,0,1),1),('R4','e4','Q',(0,0,0,0),2),('R4','e4','Q',(-1,0,0,1),2)):
    for Lm in (8,16,24):
        s=Ls>=Lm;i=[ix(r[lab],q,2) for r in CM];y=np.array([abs(r[key][j]) for r,j in zip(CM,i)]);d=np.array([r[ek][j] for r,j in zip(CM,i)])/y
        A=np.c_[np.ones(s.sum()),np.log(Ls[s])]/d[s,None];V=np.linalg.inv(A.T@A);b=V@A.T@(np.log(y[s])/d[s]);print('  ',q,'L>=%d 1/nu = %.4f(%.4f) chi2 %.1f/%d'%(Lm,1/NU+b[1]/f,V[1,1]**.5/f,((A@b-np.log(y[s])/d[s])**2).sum(),s.sum()-2))
print('# static check: kappa3(0,0;0)/<M0^2> at the critical field against d ln<M0^2>/dGamma from the runs at the other fields (cubic fit)')
for r in CM:
    p=[x for x in N['cr'] if x['L']==r['L'] and x['G']!=GC]
    if len(p)<5: continue
    g=np.array([x['G'] for x in p])-GC;y=np.log([x['c2'] for x in p]);e=np.array([x['ec2']/x['c2'] for x in p]);A=np.vander(g/.05,4,increasing=True)/e[:,None];V=np.linalg.inv(A.T@A);b=V@A.T@(y/e)
    s=r['L']**(1/NU);j=ix(r['T'],(0,0,0),2);print('   L %d correlator %.2f(%.2f)  derivative %.2f(%.2f)  z %.1f  chi2 %.1f/%d'%(r['L'],r['R3'][j]*s,r['e3'][j]*s,b[1]/.05,V[1,1]**.5/.05,(r['R3'][j]*s-b[1]/.05)/np.hypot(r['e3'][j]*s,V[1,1]**.5/.05),((A@b-y/e)**2).sum(),len(p)-4))
print('# the same check from the two neighboring fields only: [ln<M0^2>(3.055)-ln<M0^2>(3.035)]/0.02, midpoint 3.045')
for r in CM:
    p={x['G']:x for x in N['cr'] if x['L']==r['L'] and x['G'] in (3.035,3.055)}
    if len(p)<2: continue
    a,b=p[3.035],p[3.055];s=r['L']**(1/NU);j=ix(r['T'],(0,0,0),2);print('   L %d correlator %.2f(%.2f)  slope %.2f(%.2f)'%(r['L'],r['R3'][j]*s,r['e3'][j]*s,(np.log(b['c2'])-np.log(a['c2']))/.02,np.hypot(a['ec2']/a['c2'],b['ec2']/b['c2'])/.02))
z3=np.array([r['z3'] for r in M]);z4=np.array([r['z4'] for r in M]);print('# two estimators (walk, cluster) of the mixed correlators: %d data sets, rms z: three-point %.2f, four-point %.2f, both %.2f, largest single %.1f'%(len(M),(z3**2).mean()**.5,(z4**2).mean()**.5,((z3**2+z4**2)/2).mean()**.5,max(r['zmax'] for r in M)))
