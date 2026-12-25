# Interval check of the inequalities F3 to F7 on the tubes |v-V| <= at S^4, |w-W| <= bt S^4 (S = q+3R; V, W of throat.py) for 0.05 <= R <= 0.16, with at, bt from the table PIECES; the widths are cut into parts.
# Region q = 3R + e R^2, 0 <= e <= 3.6+30R; c = R (c0 + c1 R), c3 = k0 + k1 R, nu = 12/q-6, f = w^2, sigma = 2+Q/(6f), P = 6R-p/w, h = (p/w+(7-2 sigma)q)/6, dot = 2R d/dR on functions of R (p, Q as in rise.cpp).
# F3: 2-q+P/6+c min(0,18R-P sigma) > 0.  F4: (7-2 sigma)/6 > c max(0,h-2)/f.  F5: c. + c(2-sigma) > 1/6+c3.  F6: c3. + c3(1+nu) > (7-2 sigma)/6 + c max(0,2-h)/f.  F7, on e = 3.6+30R: p/w > (3R+3.6R^2+30R^3).
# Divided by powers of R (exactly). Exit code 1 on failure.
import sys, numpy as np
from fractions import Fraction as F
from math import comb
import throat as T
from throat import I, iv, padd, pmul, ipow, Block
E0,E1=F(36,10),F(30); RMAX=F(16,100)
# R0, R1, at, bt, parts of e, R, at, bt, only F7. Needed: L = max(|a|,2|b|) <= 0.00295 (R >= 0.05), 2.6e-4 + 2.36e-4 S^4 (R >= 0.06), 1.6e-5 + 2.36e-4 S^4 (0.08), 4e-6 + 2.36e-4 S^4 (0.1); last line: L <= 0.0027
PIECES=[(F(5,100),F(6,100),0.375,0.19,8,6,6,24,0),(F(6,100),F(8,100),0.016,0.008,8,8,2,4,0),(F(8,100),F(10,100),6e-4,3e-4,10,8,1,1,0),(F(10,100),F(16,100),3e-4,2e-4,16,20,1,1,0),(F(115,1000),F(16,100),0.012,0.006,16,16,2,6,1)]
def sub(p): # (q,R) -> {power of R: coefficients in e}
    out={}
    for (i,j),x in p.items():
        for m in range(i+1):
            o=out.setdefault(i+j+m,[]); o+=[F(0)]*(m+1-len(o)); o[m]+=x*comb(i,m)*F(3)**(i-m)
    return out
def msk(x,lo=True): return x
def pos(x): return I(np.maximum(x.a,0),np.maximum(x.b,0))
def run(c0,c1,k0,k1,at,bt,ne,nr,verbose=True,barrier=True,RMIN=F(0),RTOP=RMAX,na=1,nb=1,only=False):
    V,W,_,_=T.setup(); one={(0,0):F(1)}; q_={(1,0):F(1)}
    V_,W_=sub(V),sub(W); assert not any(W_.get(0,[0]))
    # exact polynomials
    qq={1:[F(3)],2:[F(0),F(1)]}                       # q
    def mul(a,b):
        r={}
        for i,x in a.items():
            for j,y in b.items():
                o=r.setdefault(i+j,[]); o+=[F(0)]*(len(x)+len(y)-1-len(o))
                for k,s in enumerate(x):
                    for l,t in enumerate(y): o[k+l]+=s*t
        return r
    def lin(*ps):
        r={}
        for c,p in ps:
            for d,x in p.items():
                o=r.setdefault(d,[]); o+=[F(0)]*(len(x)-len(o))
                for k,s in enumerate(x): o[k]+=F(c)*s
        return {d:x for d,x in r.items() if any(x)}
    ZP=lin((1,mul(qq,V_)),(-6,W_)); YP=lin((1,qq),(-6,mul(V_,W_))); VP=lin((1,{0:[F(1)]}),(-1,mul(V_,V_)))
    assert min(ZP)>=2 and min(YP)>=2 and min(VP)>=1    # qV-6W = O(R^2), q-6VW = O(R^2), 1-V^2 = O(R)
    tot={}
    c0,c1,k0,k1=[iv(F(x)) for x in (c0,c1,k0,k1)]; ga=np.linspace(-at,at,na+1); gb=np.linspace(-bt,bt,nb+1)
    for i in range(nr):
        R0,R1=RMIN+(RTOP-RMIN)*F(i,nr),RMIN+(RTOP-RMIN)*F(i+1,nr); emax=E0+E1*R1
        for j in range(ne):
            e0,e1=emax*F(j,ne),emax*F(j+1,ne); b=Block((e0,e1,R0,R1)); T.CUR=b; e,R=b.th,b.S
            for A,Bt in [(I(float(ga[k]),float(ga[k+1])),I(float(gb[l]),float(gb[l+1]))) for k in range(na) for l in range(nb)]:
                S1=6+e*R; t4=ipow(S1,4); R2=R*R; R3=R2*R; a4=t4*A; b4=t4*Bt                    # a = R^4 a4, b = R^4 b4
                v=T.ev(V_,e,R)+R2*R2*a4; w1=T.ev(W_,e,R,1)+R3*b4; qr=3+e*R; q=R*qr
                cR=c0+c1*R; c3=k0+k1*R                                                         # c/R and c3 on the block
                iw=T.inv(w1); sR=2*R+2*v*iw-qr*iw*iw*iv(F(1,6))                                # (2-sigma) R
                nR=-2*v*iw
                Z=T.ev(ZP,e,R,2)+R2*(R*qr*a4-6*b4)                                            # (q v - 6 w)/R^2
                Y=T.ev(YP,e,R,2)-6*R2*(T.ev(V_,e,R)*b4+T.ev(W_,e,R,1)*R*a4+R3*R*a4*b4)          # (q - 6 v w)/R^2 ; vw-VW = V b + W a + a b
                U=T.ev(VP,e,R,1)-R3*a4*(v+T.ev(V_,e,R))                                        # (1-v^2)/R
                kk=qr+Z*iw*iv(F(1,3))                                                          # (k-2)/R
                g=e-qr*qr*iv(F(1,4))+9*R*w1*w1; pp=g*T.inv(v*w1)                               # -Pt/R ; pi/R = 6 + pp
                hh=6+pp+7*qr-R*Y*Y*iw*iw*iv(F(1,3))-12*U                                       # 6(h-2)/R
                r={}
                r["F3"]=2-q-R*pp*iv(F(1,6))+cR*R*(lambda x:I(np.minimum(x.a,0),np.minimum(x.b,0)))(18*R+2*R*pp-pp*sR)
                r["F4 (x R)"]=R*iv(F(1,2))+sR*iv(F(1,3))-cR*R*pos(hh)*iw*iw*iv(F(1,6))
                r["F5"]=cR*sR+2*c0*R+4*c1*R2-iv(F(1,6))-c3                                     # c. = 2 c0 R + 4 c1 R^2
                r["F6 (x R)"]=2*k1*R2+c3*(12*T.inv(qr)-5*R)-R*iv(F(1,2))-sR*iv(F(1,3))-cR*R*pos(-hh)*iw*iw*iv(F(1,6))
                r["w/R"]=w1; r["p/(w R)"]=6+pp; r["v"]=v; r["2-sigma (x R)"]=sR
                if barrier and j==ne-1 or (barrier and e1>=E0+E1*R0):                          # part with e = 3.6+30R: evaluated on the whole block, enough
                    r["F7"]=pp-R*(4*E0)-R2*(6*E1)
                    bad=e.b<float(E0)+float(E1)*R.a-1e-9; r["F7"]=I(np.where(bad,9.,r["F7"].a),r["F7"].b)
                if only: r={k:r[k] for k in ("F7","p/(w R)","w/R","v") if k in r}
                for k,x in r.items():
                    m=float(np.min(x.a)) if np.all(np.isfinite(x.a)) else -9.
                    if m<tot.get(k,(9e9,))[0]: tot[k]=(m,round(float(e0),2),round(float(R0),4))
    ok=all(x[0]>0 for x in tot.values())
    if verbose:
        for k,x in tot.items(): print("  %-16s minimum %.4e at e=%.2f R=%.4f"%(k,*x),"" if x[0]>0 else "FAIL")
    return ok
if __name__=="__main__":
    C=("0.2359","0.4","0.1999","0.25"); ok=PIECES[0][0]==F(5,100) and all(PIECES[i][1]==PIECES[i+1][0] for i in range(3)) and PIECES[3][1]==F(16,100)        # common end points
    print("c = R(%s+%s R), c3 = %s+%s R; pieces join: %s"%(*C,ok))
    for R0,R1,at,bt,ne,nr,na,nb,only in PIECES:
        print("%s <= R <= %s, |a| <= %g S^4, |b| <= %g S^4%s"%(R0,R1,at,bt,", only F7" if only else "")); ok=run(*C,at,bt,ne,nr,RMIN=R0,RTOP=R1,na=na,nb=nb,only=bool(only)) and ok; sys.stdout.flush()
    print("control 1, c = 0.9 R:"); a=run("0.9","0",*C[2:],6e-4,3e-4,6,6,verbose=False,RMIN=F(8,100),RTOP=F(16,100)); print("control 2, c3 = 0.17:"); b=run(*C[:2],"0.17","0",6e-4,3e-4,6,6,verbose=False,RMIN=F(8,100),RTOP=F(16,100))
    print("controls rejected:",not a and not b); print("RESULT order wide","PASSED" if ok and not a and not b else "FAILED"); sys.exit(0 if ok and not a and not b else 1)
