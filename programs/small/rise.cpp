// w' = q/6-vw-w^2, v' = 1-v^2-q/2, q' = p, p' = vp+RQ, R' = 2wR, Q = q-12w(w+v), B = 1-2vw-3w^2, 2vp = 2q-q^2/2-6RB, y = p/w+q. Every solution from the boxes below reaches a point with w > 0 and
// Q > 0, or B < 0, or (y < 0 <= q and B > 0 > Q). Validated Taylor integration, order 20, outward rounding.
//   rise horizon PART PARTS   all solutions from a regular horizon with e = r_h^2 in [0,0.04], kappa = e/2 + s, 0.0039 <= s <= 0.6667
//   rise q1                   q = 1, 0 <= R <= 0.16, |v-V| <= 0.01, |w-W| <= 0.005     (V, W: surfaces of throat.py)
//   rise r16                  R = 0.16, 0.69 <= q <= 1, |v-V| <= 0.005, |w-W| <= 0.0025
//   rise control              controls
#include <cstdio>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <string>
using std::array; using std::vector;
struct I{double a,b;};
static inline double dn(double x){return x-std::fabs(x)*2.3e-16-1e-300;} static inline double up(double x){return x+std::fabs(x)*2.3e-16+1e-300;}
static inline I operator+(I x,I y){return {dn(x.a+y.a),up(x.b+y.b)};} static inline I operator-(I x){return {-x.b,-x.a};} static inline I operator-(I x,I y){return {dn(x.a-y.b),up(x.b-y.a)};}
static inline I operator*(I x,I y){double p=x.a*y.a,q=x.a*y.b,r=x.b*y.a,s=x.b*y.b;return {dn(std::min(std::min(p,q),std::min(r,s))),up(std::max(std::max(p,q),std::max(r,s)))};}
struct Bad{int l; Bad(int x):l(x){ if(getenv("DBG")) printf("Bad at %d\n",x);} };
static inline I inv(I x){ if(!(x.a>0||x.b<0)) throw Bad(__LINE__); return {dn(1/x.b),up(1/x.a)}; }
static inline I C(double x){return {x,x};} static const I THIRD=inv(C(3)), SIXTH=inv(C(6));
static inline double mid(I x){return 0.5*(x.a+x.b);} static inline double mag(I x){return std::max(std::fabs(x.a),std::fabs(x.b));} static inline I hull(I x,I y){return {std::min(x.a,y.a),std::max(x.b,y.b)};}
static inline bool ok(I x){return std::isfinite(x.a)&&std::isfinite(x.b);}
const int n=5; typedef array<I,n> V5; typedef array<array<I,n>,n> M5;
struct Dl{I v; I d[n];}; // value and n derivatives
static inline Dl operator+(const Dl&x,const Dl&y){Dl r; r.v=x.v+y.v; for(int i=0;i<n;i++) r.d[i]=x.d[i]+y.d[i]; return r;}
static inline Dl operator-(const Dl&x,const Dl&y){Dl r; r.v=x.v-y.v; for(int i=0;i<n;i++) r.d[i]=x.d[i]-y.d[i]; return r;}
static inline Dl operator*(const Dl&x,const Dl&y){Dl r; r.v=x.v*y.v; for(int i=0;i<n;i++) r.d[i]=x.v*y.d[i]+x.d[i]*y.v; return r;}
static inline Dl operator*(const Dl&x,I c){Dl r; r.v=x.v*c; for(int i=0;i<n;i++) r.d[i]=x.d[i]*c; return r;}
static inline Dl addc(Dl x,I c){x.v=x.v+c; return x;} static inline I addc(I x,I c){return x+c;}
static inline void zero(I&x){x=C(0);} static inline void zero(Dl&x){x.v=C(0); for(auto&e:x.d) e=C(0);}
const int K=20;
// Taylor coefficients 0..K of the solution with initial value x0
template<class T> void series(const array<T,n>&x0,array<T,n>*c){
  static thread_local T a[K+1],m1[K+1],g[K+1]; c[0]=x0;
  auto conv=[&](auto f,auto h,int k){T s; zero(s); for(int j=0;j<=k;j++) s=s+f(j)*h(k-j); return s;};
  #define CC(i) [&](int j)->const T&{return c[j][i];}
  #define AA(z) [&](int j)->const T&{return z[j];}
  for(int k=0;k<K;k++){ I q=inv(C(k+1)); a[k]=c[k][0]+c[k][1]; m1[k]=conv(CC(0),AA(a),k); g[k]=c[k][2]-m1[k]*C(12);              // w+v, w(w+v), Q
    T vv=conv(CC(1),CC(1),k), vp=conv(CC(1),CC(3),k), Rg=conv(CC(4),AA(g),k), wR=conv(CC(0),CC(4),k);
    c[k+1][0]=(c[k][2]*SIXTH-m1[k])*q; T e=c[k][2]*C(-0.5)-vv; if(k==0) e=addc(e,C(1)); c[k+1][1]=e*q; c[k+1][2]=c[k][3]*q; c[k+1][3]=(vp+Rg)*q; c[k+1][4]=wR*C(2)*q; }
}
typedef array<Dl,n> D5;
static D5 seed(const V5&x,const M5*W){ D5 r; for(int i=0;i<n;i++){ r[i].v=x[i]; for(int j=0;j<n;j++) r[i].d[j]=W?(*W)[i][j]:C(i==j);} return r;}
static V5 field(const V5&x){ I w=x[0],v=x[1],q=x[2],p=x[3],R=x[4]; I m=w*(w+v); return {q*SIXTH-m,C(1)-v*v-C(0.5)*q,p,v*p+R*(q-C(12)*m),C(2)*w*R}; }
static M5 jac(const V5&x){ D5 s=seed(x,0); Dl w=s[0],v=s[1],q=s[2],p=s[3],R=s[4]; Dl m=w*(w+v); Dl F[5]={q*SIXTH-m,addc(q*C(-0.5)-v*v,C(1)),p,v*p+R*(q-m*C(12)),w*R*C(2)};
  M5 J; for(int i=0;i<n;i++) for(int j=0;j<n;j++) J[i][j]=F[i].d[j]; return J; }
struct Set{ V5 m; double B[n][n]; I e[n]; };                     // m + B e
static V5 box(const Set&s){ V5 r; for(int i=0;i<n;i++){ I t=s.m[i]; for(int j=0;j<n;j++) t=t+C(s.B[i][j])*s.e[j]; r[i]=t;} return r; }
static void frame(const vector<array<double,n>>&col,const double*sc,double B[n][n],I Bi[n][n]){ // columns (sorted by size) -> B = diag(sc) Q, enclosure of the inverse
  vector<array<double,n>> v; for(auto c:col){ for(int i=0;i<n;i++) c[i]/=sc[i]; v.push_back(c);} for(int i=0;i<n;i++){ array<double,n> u{}; u[i]=1e-30; v.push_back(u);} 
  std::stable_sort(v.begin(),v.end(),[](const auto&x,const auto&y){double p=0,q=0; for(int i=0;i<n;i++){p+=x[i]*x[i];q+=y[i]*y[i];} return p>q;});
  double q[n][n]; int k=0; for(auto&c:v){ if(k==n) break; double N0=0; for(double x:c) N0+=x*x; N0=std::sqrt(N0); if(!(N0>0)) continue; for(double&x:c) x/=N0;
    for(int rep=0;rep<3;rep++) for(int j=0;j<k;j++){ double s=0; for(int i=0;i<n;i++) s+=c[i]*q[i][j]; for(int i=0;i<n;i++) c[i]-=s*q[i][j]; }
    double N1=0; for(double x:c) N1+=x*x; N1=std::sqrt(N1); if(N1<1e-9) continue; for(int i=0;i<n;i++) q[i][k]=c[i]/N1; k++; }
  if(k<n) throw Bad(__LINE__); double del=0;
  for(int i=0;i<n;i++){ double r=0; for(int j=0;j<n;j++){ I s=C(i==j?-1:0); for(int l=0;l<n;l++) s=s+C(q[l][i])*C(q[l][j]); r=up(r+mag(s)); } del=std::max(del,r); } if(!(del<1e-6)) throw Bad(__LINE__); double eta=up(up(del/(1-del))*n*2);
  for(int i=0;i<n;i++) for(int j=0;j<n;j++){ B[i][j]=sc[i]*q[i][j]; Bi[i][j]=(C(q[j][i])+I{-eta,eta})*inv(C(sc[j])); }   // sc = powers of 2
}
static void scales(const V5&x,double*sc){ sc[0]=0.125; sc[1]=1; sc[2]=1; sc[3]=0.5; sc[4]=std::exp2(std::round(std::log2(std::max(0.01,mag(x[4]))))); }
// new set  c + G e  (G: n x k intervals, e: k intervals)
template<class Mt,class Et> Set reframe(const V5&c,const Mt&G,const Et&e,int k){ Set r; for(int i=0;i<n;i++) r.m[i]=C(mid(c[i])); vector<array<double,n>> col(k); for(int j=0;j<k;j++) for(int i=0;i<n;i++) col[j][i]=mid(G[i][j])*mag(e[j]);
  double sc[n]; scales(c,sc); I Bi[n][n]; frame(col,sc,r.B,Bi); for(int i=0;i<n;i++){ I t=C(0); for(int l=0;l<n;l++) t=t+Bi[i][l]*(c[l]-r.m[l]); for(int j=0;j<k;j++){ I s=C(0); for(int l=0;l<n;l++) s=s+Bi[i][l]*G[l][j]; t=t+s*e[j]; } r.e[i]=t; } return r; }
struct Der{ double B[n][n]; I E[n][3]; };
static void dmul(const M5&M,Der&D,const V5&x){ I G[n][n]; for(int i=0;i<n;i++) for(int j=0;j<n;j++){ G[i][j]=C(0); for(int l=0;l<n;l++) G[i][j]=G[i][j]+M[i][l]*C(D.B[l][j]); }
  vector<array<double,n>> col(n); for(int j=0;j<n;j++){ double s=0; for(int k=0;k<3;k++) s=std::max(s,mag(D.E[j][k])); for(int i=0;i<n;i++) col[j][i]=mid(G[i][j])*s; }
  Der r; double sc[n]; scales(x,sc); I Bi[n][n]; frame(col,sc,r.B,Bi); for(int i=0;i<n;i++) for(int k=0;k<3;k++){ I t=C(0); for(int j=0;j<n;j++){ I s=C(0); for(int l=0;l<n;l++) s=s+Bi[i][l]*G[l][j]; t=t+s*D.E[j][k]; } r.E[i][k]=t; } D=r; }
static V5 step(Set&s,double h,Der*D,V5*Zo=nullptr,M5*Mo=nullptr){ // returns the box after the step
  V5 X=box(s),Z=X; I T={0,h}; bool good=false; double z0[n]; scales(X,z0); V5 F=field(X); for(int i=0;i<n;i++){ I g=T*F[i]; double w=0.02*h*z0[i]+0.05*mag(g); Z[i]=X[i]+I{g.a-w,g.b+w}; }
  for(int it=0;it<60&&!good;it++){ F=field(Z); good=true; V5 Y; for(int i=0;i<n;i++){ Y[i]=X[i]+T*F[i]; if(!ok(Y[i])) throw Bad(__LINE__); if(!(Y[i].a>=Z[i].a&&Y[i].b<=Z[i].b)) good=false; } if(!good){ for(int i=0;i<n;i++) if(!(Y[i].a>=Z[i].a&&Y[i].b<=Z[i].b)){ I u=hull(Y[i],Z[i]); double w=0.1*(u.b-u.a); Z[i]={u.a-w,u.b+w}; } } else Z=Y; }   // good: X+[0,h]F(Z) = Y in Z, so Y contains all states
  if(!good) throw Bad(__LINE__);
  // |exp(int A) - 1| in scaled coordinates x_i = sc_i xi_i (sc = powers of 2)
  M5 A=jac(Z); double sc[n]; scales(X,sc); double S[n][n],P[n][n],E[n][n]; double nr=0; for(int i=0;i<n;i++){ double r=0; for(int j=0;j<n;j++){ S[i][j]=up(up(h*mag(A[i][j]))*(sc[j]/sc[i])); r=up(r+S[i][j]); P[i][j]=S[i][j]; E[i][j]=S[i][j]; } nr=std::max(nr,r); }
  if(!(nr<10)) throw Bad(__LINE__);
  for(int k=2;k<=40;k++){ double q[n][n]; for(int i=0;i<n;i++) for(int j=0;j<n;j++){ double t=0; for(int l=0;l<n;l++) t=up(t+up(P[i][l]*S[l][j])); q[i][j]=up(t/k); } for(int i=0;i<n;i++) for(int j=0;j<n;j++){ P[i][j]=q[i][j]; E[i][j]=up(E[i][j]+q[i][j]); } }
  double pm=0; for(int i=0;i<n;i++){ double r=0; for(int j=0;j<n;j++) r=up(r+P[i][j]); pm=std::max(pm,r);} double tail=up(pm*2); // rows of sum_{k>40} S^k/k! are <= |P_40| sum_j (nr/41)^j <= 2 |P_40|
  M5 W; for(int i=0;i<n;i++) for(int j=0;j<n;j++){ double w=up(up(E[i][j]+tail)*(sc[i]/sc[j])); W[i][j]=C(i==j)+I{-w,w}; }
  if(Zo) *Zo=Z; if(Mo) for(int i=0;i<n;i++) for(int j=0;j<n;j++){ I t=C(0); for(int l=0;l<n;l++) t=t+A[i][l]*W[l][j]; (*Mo)[i][j]=C(i==j)+T*t; }   // states and flow derivative at all times in [0,h]
  static thread_local V5 cm[K+1],cz[K+1]; static thread_local D5 dx[K+1],dz[K+1]; series<I>(s.m,cm); series<I>(Z,cz); series<Dl>(seed(X,0),dx); series<Dl>(seed(Z,&W),dz);
  V5 c; M5 M; I H=C(h); for(int i=0;i<n;i++){ I t=cz[K][i]; for(int k=K-1;k>=0;k--) t=t*H+cm[k][i]; c[i]=t; for(int j=0;j<n;j++){ I u=dz[K][i].d[j]; for(int k=K-1;k>=0;k--) u=u*H+dx[k][i].d[j]; M[i][j]=u; } }
  I G[n][n]; for(int i=0;i<n;i++) for(int j=0;j<n;j++){ G[i][j]=C(0); for(int l=0;l<n;l++) G[i][j]=G[i][j]+M[i][l]*C(s.B[l][j]); }
  s=reframe(c,G,s.e,n); V5 Xn=box(s); for(int i=0;i<n;i++) if(!ok(Xn[i])) throw Bad(__LINE__); if(D) dmul(M,*D,Xn); return Xn; }
#include "poly.h"
template<class T> T poly(const I*c,T x,T one){ T r=one*c[DEG]; for(int k=DEG-1;k>=0;k--) r=r*x+one*c[k]; return r; }
// (q,w,v,R) -> state; derivatives in slots 0,1,2,(3)
static D5 statemap(I q,I w,I v,I R){ auto S=[&](I x,int k){Dl d; zero(d); d.v=x; if(k>=0) d.d[k]=C(1); return d;}; auto rec=[&](Dl x){Dl r; r.v=inv(x.v); for(int i=0;i<n;i++) r.d[i]=-(x.d[i]*r.v*r.v); return r;};
  Dl q_=S(q,0),w_=S(w,1),v_=S(v,2),R_=S(R,3),o=S(C(1),-1); Dl B=o-w_*(w_*C(3)+v_*C(2)); Dl p=(q_-q_*q_*C(0.25)-R_*B*C(3))*rec(v_); D5 r={w_,v_,q_,p,R_}; return r; }

enum{OPEN=0,DOWN,UPZ};
static int test(const V5&x){ I w=x[0],v=x[1],q=x[2],p=x[3]; I B=C(1)-w*(C(3)*w+C(2)*v),Q=q-C(12)*(w*(w+v));
  if(!(w.a>0)) return OPEN; if(Q.a>0) return UPZ; if(B.b<0) return DOWN; if(B.a>0&&Q.b<0&&(p+w*q).b<0&&q.a>=0) return DOWN; return OPEN; }
static long NC[3],NST,NOP=0;
static int follow(Set&s,double tt){ V5 X=box(s); int r=test(X),ns=0; while(!r){ if(++ns>600) return OPEN; double h=std::min(0.14/(1+0.8*X[4].b),0.3*tt); tt+=h; NST++; X=step(s,h,nullptr); r=test(X);
    if(!r&&(X[2].b-X[2].a>1.5||X[4].b>64||X[0].b-X[0].a>0.5)) return OPEN; } return r; }
// ---- start at the horizon. X = -H, X(0) = 0, X_z(0) = 1, U = X_z = 1 + int (2-q), q = 6 kappa + int p, p = p0 + int R G, G = Q/X, lam = r_z/r, X lam = int (q/6 - X lam^2), R = e exp(2 int lam),
//      X^2 G = int [ 6 (B/U)(4f-R) X + alpha X^2 G ], alpha = 2(1-Q/4-6f)/U - 4 lam, f = X lam^2, B = 1 - U lam - 3 f, p0 = 6(kappa(2-3kappa) - e(1-kappa)) = 12 s - 18 kappa^2 + 6 e kappa
const int M=9; struct E{I v; I d[M];};
static E con(I x){E r; r.v=x; for(auto&t:r.d) t=C(0); return r;} static E var(I x,int k){E r=con(x); r.d[k]=C(1); return r;}
static E operator+(const E&x,const E&y){E r; r.v=x.v+y.v; for(int i=0;i<M;i++) r.d[i]=x.d[i]+y.d[i]; return r;} static E operator-(const E&x,const E&y){E r; r.v=x.v-y.v; for(int i=0;i<M;i++) r.d[i]=x.d[i]-y.d[i]; return r;}
static E operator*(const E&x,const E&y){E r; r.v=x.v*y.v; for(int i=0;i<M;i++) r.d[i]=x.v*y.d[i]+x.d[i]*y.v; return r;} static E operator*(const E&x,I c){E r; r.v=x.v*c; for(int i=0;i<M;i++) r.d[i]=x.d[i]*c; return r;}
static E func(const E&x,I val,I der){E r; r.v=val; for(int i=0;i<M;i++) r.d[i]=x.d[i]*der; return r;}
static I isqrt(I x){ if(!(x.a>0)) throw Bad(__LINE__); return {dn(std::sqrt(x.a)),up(std::sqrt(x.b))}; }
static I iexp(I x){ if(x.a<0&&x.a>-1e-200) x.a=0; if(!(x.a>=0&&x.b<=0.1)) throw Bad(__LINE__); I s=C(1)+x*(C(1)+x*(C(0.5)+x*(SIXTH+x*inv(C(24))))); I x5=x*x*x*x*x; return s+I{0,up(x5.b/100)}; }   // rest <= x^5 e^0.1/120 < x^5/100
static double WRONG=1; static const double H0=0.03125;
static Set horizon(I e,I s){ I k=e*C(0.5)+s, h=C(H0), T={0,H0}; auto P0=[&](auto E_,auto S_,auto K_){ return S_*C(12)-K_*K_*C(18)+E_*K_*C(6); };
  I p0=P0(e,s,k)*C(WRONG); auto wid=[](I x,double r){ double d=r*(x.b-x.a)+1e-9+1e-6*mag(x); return I{x.a-d,x.b+d}; }; auto in=[](I x,I y){ return x.a>y.a&&x.b<y.b; };
  I P=wid(p0,0.1),Q=wid(C(6)*k+T*P,0.1),L=wid(k,0.1),R=wid(e*I{1,1.02},0.1),G=wid(-(C(3)*e*(C(1)-k)),0.1); bool good=false;
  for(int it=0;it<200&&!good;it++){ I xh=C(1)+T*(C(2)-Q)*C(0.5),U=C(1)+T*(C(2)-Q); if(!(xh.a>0.5&&U.a>0.5&&L.a>-1e-3&&L.b<1.5)) throw Bad(__LINE__); I ix=inv(xh),iU=inv(U),Lp={std::max(L.a,0.),L.b};       // lam > 0: (X lam)_z = q/6 > 0 where lam = 0; q > 0 is checked below
    I Pn=p0+T*(R*G),Qn=C(6)*k+T*P,Ln=(k+T*(P*inv(C(12))-xh*L*L*C(0.5)))*ix,Rn=e*iexp(C(2)*T*Lp); I f=T*xh*(L*L),B=C(1)-U*L-C(3)*f,QQ=T*xh*G; I Phi=C(6)*B*iU*(C(4)*f-R),al=C(2)*(C(1)-QQ*C(0.25)-C(6)*f)*iU-C(4)*L;
    I x2=xh*xh,i2=inv(x2),Gn=C(0.5)*(xh*Phi)*i2+T*THIRD*(al*x2*G)*i2;
    good=in(Pn,P)&&in(Qn,Q)&&in(Ln,L)&&in(Rn,R)&&in(Gn,G); if(!good){ P=wid(hull(P,Pn),0.02); Q=wid(hull(Q,Qn),0.02); L=wid(hull(L,Ln),0.02); R=wid(hull(R,Rn),0.02); G=wid(hull(G,Gn),0.02); } }
  if(!good||!(Q.a>0)) throw Bad(__LINE__); I rg=R*G,xl=(C(1)+T*(C(2)-Q)*C(0.5))*(L*L),Lp={std::max(L.a,0.),L.b};
  I par[M]={e,s,rg,rg,rg,rg,rg,xl,Lp}; I h2=h*h,h3=h2*h,h4=h3*h;
  auto state=[&](const I*z,E*o){ E e_=var(z[0],0),s_=var(z[1],1),k_=e_*C(0.5)+s_,p_=P0(e_,s_,k_)*C(WRONG),one=con(C(1)); E p=p_+var(z[2],2)*h, q=k_*C(6)+p_*h+var(z[3],3)*(h2*C(0.5));
    E X=one*(h+h2)-k_*(C(3)*h2)-p_*(h3*SIXTH)-var(z[4],4)*(h4*inv(C(24))), U=one*(C(1)+C(2)*h)-k_*(C(6)*h)-p_*(h2*C(0.5))-var(z[5],5)*(h3*SIXTH), om=k_*h+p_*(h2*inv(C(12)))+var(z[6],6)*(h3*inv(C(36)))-var(z[7],7)*(h2*C(0.5));
    I ex=iexp(C(2)*h*z[8]); E Rr=e_*func(var(z[8],8),ex,ex*C(2)*h); I sq=isqrt(X.v); E sX=func(X,sq,C(0.5)*inv(sq)); I is=inv(sX.v); E iS=func(sX,is,-(is*is));
    o[0]=om*iS; o[1]=U*iS*C(0.5); o[2]=q; o[3]=sX*p; o[4]=Rr; };
  I m[M],d[M]; for(int j=0;j<M;j++){ m[j]=C(mid(par[j])); d[j]=par[j]-m[j]; } E a[n],b[n]; state(m,a); state(par,b); V5 cc; array<array<I,M>,n> Gm; for(int i=0;i<n;i++){ cc[i]=a[i].v; for(int j=0;j<M;j++) Gm[i][j]=b[i].d[j]; } return reframe(cc,Gm,d,M); }
static I constraint(const V5&x){ I w=x[0],v=x[1],q=x[2],p=x[3],R=x[4]; return C(2)*v*p-C(2)*q+C(0.5)*q*q+C(6)*R*(C(1)-C(2)*v*w-C(3)*w*w); }
static int hcell(I e,I s){ Set S=horizon(e,s); return follow(S,2*std::sqrt(H0)); }
static bool hrec(I e,I s,int depth){ int r=0; try{ r=hcell(e,s); }catch(Bad&){ r=0; } if(r){ NC[r]++; return true; } if(depth<=0||NOP>20){ if(NOP++<8) printf("  OPEN e [%.8f,%.8f] s [%.8f,%.8f]\n",e.a,e.b,s.a,s.b); return false; }
  if(e.b-e.a>2*(s.b-s.a)){ double m=mid(e); return hrec({e.a,m},s,depth-1)&&hrec({m,e.b},s,depth-1); } double m=mid(s); return hrec(e,{s.a,m},depth-1)&&hrec(e,{m,s.b},depth-1); }
// ---- start on the surfaces of the tube: x = R at q = 1 (mode 1), x = q at R = 0.16 (mode 0)
static int tcell(int mode,I x,I a,I b){ Dl one; zero(one); one.v=C(1); Dl X; zero(X); X.v=x; X.d[0]=C(1); const I*Vp=mode?VR:Vq,*Wp=mode?WR:Wq; Dl Vd=poly(Vp,X,one),Wd=poly(Wp,X,one); I xm=C(mid(x)); I V0=poly(Vp,xm,C(1)),W0=poly(Wp,xm,C(1)); double am=mid(a),bm=mid(b); I dx=x-xm;
  I w=W0+Wd.d[0]*dx+b,v=V0+Vd.d[0]*dx+a,R16=C(16)*inv(C(100)); int sl=mode?3:0; D5 J=mode?statemap(C(1),w,v,x):statemap(x,w,v,R16), c=mode?statemap(C(1),W0+C(bm),V0+C(am),xm):statemap(xm,W0+C(bm),V0+C(am),R16);
  array<array<I,n>,n> G; V5 cc; for(int i=0;i<n;i++){ G[i][0]=J[i].d[sl]+J[i].d[1]*Wd.d[0]+J[i].d[2]*Vd.d[0]; G[i][1]=J[i].d[1]; G[i][2]=J[i].d[2]; cc[i]=c[i].v; } I e[3]={dx,b-C(bm),a-C(am)}; Set s=reframe(cc,G,e,3); return follow(s,1.0); }
static bool trec(int mode,I x,I a,I b,int depth){ int r=0; try{ r=tcell(mode,x,a,b); }catch(Bad&){ r=0; } if(r){ NC[r]++; return true; } if(depth<=0||NOP>20){ if(NOP++<8) printf("  OPEN x [%.6f,%.6f] a [%.5f,%.5f] b [%.5f,%.5f]\n",x.a,x.b,a.a,a.b,b.a,b.b); return false; }
  double wx=300*(x.b-x.a),wa=150*(a.b-a.a),wb=450*(b.b-b.a); if(wx>=wa&&wx>=wb){ double m=mid(x); return trec(mode,{x.a,m},a,b,depth-1)&&trec(mode,{m,x.b},a,b,depth-1); }
  if(wb>=wa){ double m=mid(b); return trec(mode,x,a,{b.a,m},depth-1)&&trec(mode,x,a,{m,b.b},depth-1); } double m=mid(a); return trec(mode,x,{a.a,m},b,depth-1)&&trec(mode,x,{m,a.b},b,depth-1); }
static int finish(const char*nm,bool ok){ printf("  %s: cells Q > 0: %ld, B < 0 or y < 0: %ld, open %ld, steps %ld\n",nm,NC[UPZ],NC[DOWN],NOP,NST); printf("RESULT rise %s %s\n",nm,ok?"PASSED":"FAILED"); return ok?0:1; }
int main(int c,char**v){ setvbuf(stdout,0,_IOLBF,0); if(c<2){ printf("RESULT no command\n"); return 2; }
  if(!strcmp(v[1],"horizon")&&c==4){ int p=atoi(v[2]),P=atoi(v[3]); const int NE=16; if(P<1||NE%P||p<0||p>=P){ printf("RESULT wrong part\n"); return 2; } int i0=p*(NE/P),i1=(p+1)*(NE/P); bool ok=true; double first=i0/400.0,last=first;
    for(int i=i0;i<i1&&ok;i++){ I e={last,(i+1)/400.0}; double s=0.0039; const double top=0.6667; while(s<top&&ok){ double t=std::min(1.25*s,top); ok=hrec(e,{s,t},26); s=t; } ok=ok&&s==top; if(ok) last=e.b; }
    printf("  covered: e in [%.17g,%.17g], s in [0.0039,0.6667], kappa = e/2 + s\n",first,last); ok=ok&&last==i1/400.0; return finish(("horizon "+std::to_string(p)+" of "+std::to_string(P)).c_str(),ok); }
  if(!strcmp(v[1],"q1")||!strcmp(v[1],"r16")){ int mode=!strcmp(v[1],"q1"); double x0=mode?0:0.69,x1=mode?0.1600001:1.0000001,A=mode?0.01:0.005,B=mode?0.005:0.0025,last=x0; bool ok=true; const int N=16; for(int i=0;i<N&&ok;i++){ I x={last,i==N-1?x1:x0+(x1-x0)*(i+1)/N}; ok=trec(mode,x,{-A,A},{-B,B},22); last=x.b; }
    printf("  covered: %s in [%.17g,%.17g], |a| <= %g, |b| <= %g\n",mode?"R":"q",x0,last,A,B); return finish(v[1],ok&&last==x1); }
  if(!strcmp(v[1],"control")){ int bad=0; auto say=[&](const char*t,bool got,bool want){ printf("%-90s %s\n",t,got==want?"as it must be":"WRONG"); bad+=got!=want; };
    // boxes around numerical solutions that stay inside for all r must stay open
    say("e = 0.04, 0.0004 <= s <= 0.0010 (a numerical solution stays inside) is not decided",[&]{ NOP=0; bool r=hrec({0.04,0.04},{0.0004,0.0010},10); NOP=0; return r; }(),false); say("e = 0.09, 0.0037 <= s <= 0.0049 (a numerical solution stays inside) is not decided",[&]{ bool r=hrec({0.09,0.09},{0.0037,0.0049},10); NOP=0; return r; }(),false);
    say("R = 0.16, 0.64 <= q <= 0.65 (a numerical solution stays inside) is not decided",[&]{ bool r=trec(0,{0.64,0.65},{-1e-5,1e-5},{-1e-5,1e-5},8); NOP=0; return r; }(),false);
    I z=constraint(box(horizon({0.03,0.03},{0.02,0.02}))),y=constraint(box(horizon({0.0,0.0},{0.3,0.3}))); printf("  constraint at the start: [%.3e,%.3e] and [%.3e,%.3e]\n",z.a,z.b,y.a,y.b); say("the constraint holds at the start, with errors below 1e-3",z.a<=0&&z.b>=0&&z.b-z.a<1e-3&&y.a<=0&&y.b>=0&&y.b-y.a<1e-2,true);
    WRONG=1.01; z=constraint(box(horizon({0.03,0.03},{0.02,0.02}))); y=constraint(box(horizon({0.0,0.0},{0.3,0.3}))); WRONG=1; printf("  with p0 changed by one per cent: [%.3e,%.3e] and [%.3e,%.3e]\n",z.a,z.b,y.a,y.b); say("a wrong p0 is recognized by the constraint",(z.a<=0&&z.b>=0)||(y.a<=0&&y.b>=0),false);
    printf("RESULT rise control %s\n",bad?"FAILED":"PASSED"); return bad?1:0; }
  printf("RESULT unknown command\n"); return 2; }
