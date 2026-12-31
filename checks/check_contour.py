"""Contour trace formula checked by summing over all closed walks (two-spin TFIM) against exact matrices.
Trace: Tr[ e^{T3 H} C  *  int_0^{T2} dz e^{nu z}  e^{(T2-z)H} B e^{zH}  *  D e^{T1 H} ... ], legs T_l arbitrary complex.
One leg carries an integrated insertion (its two node lists merge), the corner insertions C, D are at fixed positions."""
import numpy as np;from scipy.linalg import expm;from functools import lru_cache
J,G=0.7,0.4;Z=np.diag([1.,-1]);X=np.array([[0,1.],[1,0]]);I=np.eye(2);k=np.kron
H=-J*k(Z,Z)-G*(k(X,I)+k(I,X));E=[-J,J,J,-J];nb=lambda z,j:z^(2 if j==0 else 1);Z0=[1,1,-1,-1];Z1=[1,-1,1,-1]
@lru_cache(None)
def dd(x,nodes):   # e^{x[nodes]}: corner entry of the exponential of a bidiagonal matrix
    n=len(nodes);M=np.diag(np.array(nodes,complex))+np.diag(np.ones(n-1),1);return expm(x*M)[0,-1]
key=lambda l:tuple(sorted(l,key=lambda c:(c.real,c.imag)))
def segment(z,Q):   # all walks of length <=Q from z: end state, amplitude, energies
    out=[(z,1.,(E[z],))];lay=out[:]
    for _ in range(Q):
        lay=[(nb(y,j),a*(-G),e+(E[nb(y,j)],)) for y,a,e in lay for j in (0,1)];out+=lay
    return out
def table(x,Q,shift=0):  # propagator matrix from walks
    P=np.zeros((4,4),complex)
    for z in range(4):
        for y,a,e in segment(z,Q): P[y,z]+=a*dd(x,key([complex(c+shift) for c in e]))
    return P
def merged(T,nu,Q,B,hop=None):
    """one leg, walks with an insertion at cut c, single merged divided difference. B: diagonal values; hop=j: insertion B(z) P_j (one hop, no time)"""
    P=np.zeros((4,4),complex)
    for z in range(4):
        lay=[((z,),1.)];allw=lay[:]                      # walks whose hops are all thermal
        for _ in range(Q): lay=[(w+(nb(w[-1],j),),a*(-G)) for w,a in lay for j in (0,1)];allw+=lay
        for w,a in allw:
            for c in range(len(w)):
                if hop is None: tail=w[c:];amp=B[w[c]]
                else:                                     # flip the tail: insertion hop at the cut, then the same thermal hops
                    m=2 if hop==0 else 1;tail=tuple(x^m for x in w[c:]);amp=B[w[c]]
                P[tail[-1],z]+=a*amp*dd(T,key([complex(E[x])+nu for x in w[:c+1]]+[complex(E[x]) for x in tail]))
    return P
def merged_exact(T,nu,Bm):
    M=np.zeros((8,8),complex);M[:4,:4]=H;M[4:,4:]=H+nu*np.eye(4);M[:4,4:]=Bm;return expm(T*M)[:4,4:]
Q=9
C=np.array([.3,1.,-.6,.8]);Dd=np.array([1.,.2,.5,-.9]);B0=np.array([.7,-.4,1.1,.25])   # generic diagonal insertions, no symmetry
Xop={0:k(X,I),1:k(I,X)}
for name,T1,T2,nu,T3 in (('Matsubara leg',0.,-1.0,-2j*np.pi,0.),('real-time leg',.25j,-.4j,.9j,-1.0),('tilted leg',.3j,-.5-.3j,.7-.2j,-.5+.1j)):
    for ins in ('diagonal','off-diagonal'):
        hop=None if ins=='diagonal' else 0;Bm=np.diag(B0) if hop is None else Xop[0]@np.diag(B0)
        A=np.trace(np.diag(C)@table(T3,Q)@np.diag(Dd)@table(T1,Q)@merged(T2,nu,Q,B0,hop))
        Ex=np.trace(np.diag(C)@expm(T3*H)@np.diag(Dd)@expm(T1*H)@merged_exact(T2,nu,Bm))
        print('%-14s %-13s walks %.10f%+.10fi  exact %.10f%+.10fi  |diff| %.1e'%(name,ins,A.real,A.imag,Ex.real,Ex.imag,abs(A-Ex)))
