"""Exact Z, event-time modulus and signed trace for periodic transverse-field Ising chains with J=Gamma=beta=1"""
import numpy as np;from scipy.linalg import eigh
def exact(N,ts):
    D=2**N;st=np.arange(D);s=1-2*((st[:,None]>>np.arange(N))&1);H=np.diag(-sum(s[:,i]*s[:,(i+1)%N] for i in range(N)).astype(float));X=np.zeros((D,D))
    for i in range(N): X[st,st^(1<<i)]+=1
    H-=X;w,V=eigh(H);x,Y=eigh(X);U=lambda z:(V*np.exp(z*w))@V.T;R=U(-1.);a=s[:,0].astype(float);c=s[:,1].astype(float);o={}
    for t in ts:
        P=lambda r:np.sum(R*((Y*np.exp(r*x))@Y.T));u=U(-1j*t);ud=U(1j*t);A=ud@(a[:,None]*u)
        o[t]=dict(Z=np.trace(R),path=[P(2*t),P(4*t)],sig=[np.trace(R@A*c),np.trace(R@A@(c[:,None]*A)*c)])
    return o
