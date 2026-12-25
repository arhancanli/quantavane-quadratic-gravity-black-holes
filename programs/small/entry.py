# Interval checks of the inequalities K0, K1, K2, K5, K6 for the deviations from the surfaces v = V(q,R), w = W(q,R) of throat.py. a = v-V, b = w-W, S = q+3R, th = q/S. Exact equations of the deviations (V_q, V_R etc. at the same q, R; dV, dW: defects of the surfaces):
#   a' = -[v+V - V_q g] a + kab b + dV,  g = (q - q^2/4 - 3R + 9 R W^2)/(v V),  kab = -V_q (6R + 9R(w+W)/v) - 2 R V_R
#   b' = -[V + w + W + W_q (6R + 9R(w+W)/v) + 2 R W_R] b - [w - W_q g] a + dW
# (K0) q <= 0.24, R <= 0.0426, q >= 3R: |V-(1-q/6-R/4)| <= 0.003, |W-(q/12+R/4)| <= 0.003
# (K1) 2R <= q <= 1, 0 <= R <= 0.16, |a| <= 0.04, |b| <= 0.02: with L = max(|a|,2|b|): L' <= -0.85 L + 2e-4 S^4
# (K2) 2/5 <= th <= 3/5, 0.1 <= R <= 0.16, a = x 1e-4 S^4, 1 <= |x| <= 3.1, |b| <= 2e-4 S^4, S'/S >= w (1-th) (by hand): |x|' <= -s(|x|), sum of (cell of x)/s <= 2.2; and |b| = 2e-4 S^4 is not crossed outwards
# (K5) q = 2R, 0 < R <= 0.16, |a| <= 1.8e-3 S^4, |b| <= 9e-4 S^4: y < 0, B > 0 > Q
# (K6) in the region of (K1): 4 w^2 < R for 2R <= q <= 3R, |b| <= 0.002, 0.075 <= R <= 0.16
import sys, numpy as np
from fractions import Fraction as F
import throat as T
from throat import I, iv, inv, ipow, homog, dq, RdR, padd, Block
RHO=0.85
def absmax(x): return float(np.maximum(abs(x.a),abs(x.b)).max())
def amag(x): return I(np.zeros_like(x.a),np.maximum(abs(x.a),abs(x.b)))
def fields(P,H,bl):
    B=Block(bl); T.CUR=B; th,S=B.th,B.S; e=lambda k,s=0:T.ev(H[k],th,S,s)
    V,W1=e("V"),e("W",1); return B,th,S,V,S*W1,W1,e("Vq"),e("VR"),e("Wq"),e("WR"),e("dv",4)/V,e("dw",4)/V
def coef(th,S,V,W,Vq,VR,Wq,WR,a,b):
    v=V+a; w=W+b; R=S*(1-th)*iv(F(1,3)); q=S*th; g=(S*(2*th-1-S*th*th*iv(F(1,4)))+9*R*W*W)*inv(v*V); m=6*R+9*R*(w+W)*inv(v)
    return v+V-Vq*g, -(Vq*m)-2*VR, V+w+W+Wq*m+2*WR, w-Wq*g
def parts(c,n): e=np.linspace(-c,c,n+1); return [I(float(e[i]),float(e[i+1])) for i in range(n)]
def k0(P,n=12,tol=0.003,verbose=True):
    V,W=P[:2]; dV=homog(padd((1,V),(-1,{(0,0):F(1)}),(F(1,6),T.q_),(F(1,4),T.R_))); dW=homog(padd((1,W),(F(-1,12),T.q_),(F(-1,4),T.R_))); m=[0,0]
    for i in range(n):
        t0,t1=F(1,2)+F(i,2*n),F(1,2)+F(i+1,2*n); sm=F(24,100)/t0 if t1==1 else min(F(24,100)/t0,F(1278,10000)/(1-t1))
        for k in range(4):
            T.CUR=Block((t0,t1,sm*k/4,sm*(k+1)/4)); m=[max(x,absmax(T.ev(p,T.CUR.th,T.CUR.S))) for x,p in zip(m,(dV,dW))]
    if verbose: print("  (K0) max |V-1+q/6+R/4| <= %.2e, max |W-q/12-R/4| <= %.2e, allowed %.3g"%(*m,tol))
    return max(m)<tol
def k1(P,H,nt,ns,na,nb,A0=0.04,B0=0.02,rho=RHO,verbose=True):
    ra=rb=9.; fv=fw=0.; wa=wb=None
    for bl in T.blocks(nt,ns):
        B,th,S,V,W,W1,Vq,VR,Wq,WR,dV,dW=fields(P,H,bl); fv=max(fv,absmax(dV)); fw=max(fw,absmax(dW))
        for a in parts(A0,na):
            for b in parts(B0,nb):
                ca,kab,cb,kba=coef(th,S,V,W,Vq,VR,Wq,WR,a,b); x=float((ca-amag(kab)*0.5).a.min()); y=float((cb-2*amag(kba)).a.min())
                if x<ra: ra=x; wa=(tuple(round(float(t),3) for t in bl),a.a.item(),b.a.item())
                if y<rb: rb=y; wb=(tuple(round(float(t),3) for t in bl),a.a.item(),b.a.item())
    ok=ra>=rho and rb>=rho and fv<=2e-4 and 2*fw<=2e-4
    if verbose: print("  (K1) rate of |a| >= %.4f at %s, rate of |b| >= %.4f at %s, needed %.2f; defects/S^4: %.2e and 2 x %.2e, allowed 2e-4"%(ra,wa,rb,wb,rho,fv,fw))
    return ok
def k2blocks(nt,ns):
    for i in range(nt):
        t0,t1=F(2,5)+F(i,5*nt),F(2,5)+F(i+1,5*nt); s0,s1=F(3,10)/(1-t0),F(48,100)/(1-t1)
        for k in range(ns): yield (t0,t1,s0+(s1-s0)*k/ns,s0+(s1-s0)*(k+1)/ns)
def k2(P,H,nt,ns,X=(1.,1.15,1.35,1.6,1.9,2.3,2.7,3.1),tmax=2.2):
    s=[9.]*(len(X)-1); mb=9.
    for bl in k2blocks(nt,ns):
        B,th,S,V,W,W1,Vq,VR,Wq,WR,dV,dW=fields(P,H,bl); S4=ipow(S,4); lam=4*W*(1-th)*0.98
        for i in range(len(X)-1):
            for sg in (1,-1):
                x=I(X[i],X[i+1]) if sg>0 else I(-X[i+1],-X[i]); a=S4*(x*1e-4); b=S4*I(-2e-4,2e-4); ca,kab,cb,kba=coef(th,S,V,W,Vq,VR,Wq,WR,a,b)
                s[i]=min(s[i],float(((ca+lam)*X[i]-amag(kab)*2.-amag(dV)*1e4).a.min()))
        for sg in (1,-1):
            a=S4*I(-X[-1]*1e-4,X[-1]*1e-4); b=S4*(sg*2e-4); ca,kab,cb,kba=coef(th,S,V,W,Vq,VR,Wq,WR,a,b); mb=min(mb,float(((cb+lam)*2.-amag(kba)*X[-1]-amag(dW)*1e4).a.min()))
    t=sum((X[i+1]-X[i])/s[i] for i in range(len(s))) if min(s)>0 else 9e9
    print("  (K2) speeds of |x| on the cells %s: %s; time <= %.3f, allowed %.2f; margin for |b| %.3f"%(X,", ".join("%.3f"%y for y in s),t,tmax,mb)); return t<tmax and mb>0
def k5(P,ns=24,at=1.8e-3,bt=9e-4):
    m=[9.]*3
    for k in range(ns):
        smax=F(4,5)+F(1,1000); T.CUR=Block((F(2,5),F(2,5)+F(1,10**6),smax*k/ns,smax*(k+1)/ns)); th,S=T.CUR.th,T.CUR.S; H_,W1,v,w1,w,q,R1,R,G1,qd1,Sm=T.quantities(P,th,S,at,bt)
        m=[min(m[0],float(-(G1+6*R1*v*w+9*R1*w*w+v*w*th).b.max())),min(m[1],float((1-2*v*w-3*w*w).a.min())),min(m[2],float(-(th-12*w1*(w+v)).b.max()))]
    print("  (K5) q = 2R: -v w y/S >= %.3f, B >= %.3f, -Q/S >= %.3f"%tuple(m)); return min(m)>0
def k6(P,H,ns=24):
    m=9.
    for i in range(4):
        t0,t1=F(2,5)+F(i,40),F(2,5)+F(i+1,40); s0,s1=F(225,1000)/(1-t0),F(48,100)/(1-t1)
        for k in range(ns):
            T.CUR=Block((t0,t1,s0+(s1-s0)*k/ns,s0+(s1-s0)*(k+1)/ns)); th,S=T.CUR.th,T.CUR.S; w=T.ev(H["W"],th,S)+I(-0.002,0.002); m=min(m,float((S*(1-th)*iv(F(1,3))-4*w*w).a.min()))
    print("  (K6) R - 4 w^2 >= %.4f"%m); return m>0
if __name__=="__main__":
    P=T.setup(); V,W,dv,dw=P; H={k:homog(p) for k,p in dict(V=V,W=W,Vq=dq(V),VR=RdR(V),Wq=dq(W),WR=RdR(W),dv=dv,dw=dw).items()}
    ok=k0(P); ok=k1(P,H,20,16,4,8) and ok; ok=k2(P,H,8,16) and ok; ok=k5(P) and ok; ok=k6(P,H) and ok
    c=[k0(P,tol=1e-4,verbose=False),k1(P,H,5,4,2,2,rho=1.3,verbose=False)]; print("  controls (tolerance 1e-4 in K0; rate 1.3 in K1) rejected:",not any(c))
    ok=ok and not any(c); print("RESULT entry","PASSED" if ok else "FAILED"); sys.exit(0 if ok else 1)
