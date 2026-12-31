// Average phase of the WALK weights on a contour (hop times integrated by divided differences). Chain J=G=beta=1.
// usage: wphase N t corr(0: <Z0(t)Z1>, 1: OTOC) samples rot_every seed
// Closed walks C are drawn from an explicit distribution P(C) (mixture; every closed walk has P>0); each output is a mean of f(C)/P(C),
// i.e. an unbiased estimate of the sum over closed walks of f:
//  Z     thermal weight W(C)                         (exact value known)
//  path  modulus with event times, sum over cuts     (exact value known: exact.py)
//  cuts  sum over cuts of |product of leg DDs|
//  walk  |sum over cuts of the product|
//  sig   Re of the signed sum                        (exact value known)
//  m2    |w|^2/W: second moment of the estimator w/W under thermal sampling (times Z)
//  rot, m2r: as walk, m2 with w and W also summed over the origin of the closed walk
// Leg weights: e^{-it[..]}, e^{it[..]}, last leg e^{(-1+it)[..]} (thermal leg joined). Amplitudes (-1)^q=1 on closed walks.
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <vector>
using namespace std; typedef complex<double> C; typedef vector<C> V;
static int XT=1; // env XT=2: twice the steps and terms, for the convergence test
static inline C mul(C a,C b){return C(a.real()*b.real()-a.imag()*b.imag(),a.real()*b.imag()+a.imag()*b.real());}
// v <- v exp(T B), B upper bidiagonal with diagonal x and unit superdiagonal: (vB)_j = v_j x_j + v_{j-1}; support starts at lo
static void act(C*v,const double*x,int n,C T,int lo,V&u,V&w){ double R=0;for(int j=0;j<n;j++)R=max(R,fabs(x[j]));
  int m=XT*max(1,(int)ceil(abs(T)*(R+1)/2.)),L=n-lo,KM=XT*(26+min(L,2*L/m+1)); // a step must be able to hold many hops
  C h=T/(double)m;u.resize(n);w.resize(n);
  for(int s=0;s<m;s++){for(int j=lo;j<n;j++)u[j]=v[j]; for(int k=1;k<=KM;k++){C f=h/(double)k;for(int j=n-1;j>lo;j--)u[j]=mul(f,u[j]*x[j]+u[j-1]);u[lo]=mul(f,u[lo]*x[lo]);for(int j=lo;j<n;j++)v[j]+=u[j];}}}
int main(int c,char**a){if(getenv("XT"))XT=atoi(getenv("XT"));int N=atoi(a[1]);double t=atof(a[2]);int oc=atoi(a[3]);long S=atol(a[4]);int re=atoi(a[5]);mt19937_64 g(atol(a[6]));uniform_real_distribution<double>U(0,1);
  int D=1<<N;vector<double>E(D);for(int z=0;z<D;z++){double e=0;for(int i=0;i<N;i++)e-=((z>>i&1)==(z>>((i+1)%N)&1))?1:-1;E[z]=e;}
  auto A=[&](int z){return z&1?-1.:1.;};auto B=[&](int z){return z&2?-1.:1.;};
  double s=(oc?4:2)*t;const int M=4;double bb[M]={.9,.6,.4,.2},la[M]={.5,1+s/3,1+s/2,1+s},Zc[M];vector<vector<double>>cum(M,vector<double>(D));
  for(int m=0;m<M;m++){double q=0;for(int z=0;z<D;z++)cum[m][z]=q+=exp(-bb[m]*E[z]);Zc[m]=q;}
  const char*nm[]={"Z","path","cuts","walk","sig","m2","rot","m2r"};const int K=8;double s1[K]={0},s2[K]={0},mx[K]={0};long cnt[K]={0};
  C I(0,1);V v,u,w,F;vector<double>x,xr;vector<int>z,zr,h;double qs=0;
  auto signedw=[&](const vector<int>&z,const vector<double>&x)->C{int n=x.size();v.assign(n,0);v[0]=B(z[0]);act(v.data(),x.data(),n,-I*t,0,u,w);for(int j=0;j<n;j++)v[j]*=A(z[j]);
    if(oc){act(v.data(),x.data(),n,I*t,0,u,w);for(int j=0;j<n;j++)v[j]*=B(z[j]);act(v.data(),x.data(),n,-I*t,0,u,w);for(int j=0;j<n;j++)v[j]*=A(z[j]);}
    act(v.data(),x.data(),n,-1.+I*t,0,u,w);return v[n-1];};
  auto therm=[&](const vector<double>&x){int n=x.size();v.assign(n,0);v[0]=1;act(v.data(),x.data(),n,-1.,0,u,w);return v[n-1].real();};
  for(long k=0;k<S;k++){int m=g()%M;double r=U(g)*Zc[m];int z0=lower_bound(cum[m].begin(),cum[m].end(),r)-cum[m].begin();if(z0>=D)z0=D-1;h.clear();
    poisson_distribution<int>po(la[m]);for(int i=0;i<N;i++){int n;do n=po(g);while(n&1);for(int j=0;j<n;j++)h.push_back(i);}
    shuffle(h.begin(),h.end(),g);int q=h.size(),n=q+1;qs+=q;z.assign(n,z0);x.resize(n);x[0]=E[z0];for(int j=0;j<q;j++){z[j+1]=z[j]^(1<<h[j]);x[j+1]=E[z[j+1]];}
    double P=0;for(int m=0;m<M;m++)P+=exp(-bb[m]*E[z0]+q*log(la[m])-lgamma(q+1.)-N*log(cosh(la[m])))/Zc[m]/M;
    double f[K];double W=therm(x);f[0]=W;
    // event-time modulus: positive exponentials, (s^c/c!) then thermal leg with |DD| = DD with superdiagonal -1 and T=-1
    v.assign(n,0);{double p=1;for(int j=0;j<n;j++){v[j]=p*(j&1?-1.:1.);p*=s/(j+1);}}act(v.data(),x.data(),n,-1.,0,u,w);f[1]=v[n-1].real();
    C sw=signedw(z,x);f[3]=abs(sw);f[4]=sw.real();f[5]=norm(sw)/W;
    // cuts: moduli of all DDs needed
    F.assign((size_t)n*n,0);for(int i=0;i<n;i++){F[i*n+i]=1;act(&F[i*n],x.data(),n,-1.+I*t,i,u,w);}vector<double>p(n),p2(n);
    V G;if(oc){G.assign((size_t)n*n,0);for(int i=0;i<n;i++){G[i*n+i]=1;act(&G[i*n],x.data(),n,-I*t,i,u,w);}for(int j=0;j<n;j++)p[j]=abs(G[j]);
      for(int l=0;l<2;l++){fill(p2.begin(),p2.end(),0);for(int i=0;i<n;i++)for(int j=i;j<n;j++)p2[j]+=p[i]*abs(G[i*n+j]);p=p2;}}
    else{v.assign(n,0);v[0]=1;act(v.data(),x.data(),n,-I*t,0,u,w);for(int j=0;j<n;j++)p[j]=abs(v[j]);}
    f[2]=0;for(int i=0;i<n;i++)f[2]+=p[i]*abs(F[i*n+n-1]);
    int kk=6;if(k%re==0){kk=8;if(q==0){f[6]=f[3];f[7]=f[5];}else{C sm=sw;double Wm=W;zr=z;xr=x;for(int o=1;o<q;o++){for(int j=0;j<n;j++){zr[j]=z[(j+o)%q];xr[j]=x[(j+o)%q];}sm+=signedw(zr,xr);Wm+=therm(xr);}f[6]=abs(sm)/q;f[7]=norm(sm)/Wm/q;}}
    for(int i=0;i<kk;i++){double y=f[i]/P;s1[i]+=y;s2[i]+=y*y;mx[i]=max(mx[i],fabs(y));cnt[i]++;}}
  printf("{\"N\":%d,\"t\":%g,\"corr\":%d,\"q\":%.1f",N,t,oc,qs/S);for(int i=0;i<K;i++){double m=s1[i]/cnt[i],e=sqrt(max(0.,s2[i]/cnt[i]-m*m)/cnt[i]);printf(",\"%s\":[%.8e,%.2e,%.1e]",nm[i],m,e,mx[i]/cnt[i]/fabs(m));}printf("}\n");}
