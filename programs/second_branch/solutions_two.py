"""Two different black holes other than Schwarzschild for one radius?  (numerical, no error bounds; needs numpy; a few seconds)

Y. Huang, D.-J. Liu, H. Zhang, arXiv:2212.13357, report "solutions II" with r_h f'(r_h) < 1 at every radius shown.
This program shows numerically what they are.
 1. The vacuum solution with their value r_h f'(r_h) - 1 = -0.0253 at m r_h = 2 has a light ring but no flat end.
 2. If the third derivative of H (the second derivative of f) is allowed to jump at the light ring, there is a flat end,
    for each of the values of r_h f'(r_h) below 1 that are tried.  Equations (A.1), (A.2) of the paper hold on both sides,
    but one of the field equations has a delta function there: a thin shell of light.  It is not a vacuum solution.
 3. Collocation as in the paper (100 Chebyshev points, L = 1/2) gives their solution; the light ring lies half way between
    two grid points, and the solution changes with the number of points.  Control: the known black hole does not change.
 4. The Chebyshev coefficients of B decay like k^-3 for solution II (a jump of the second derivative).  Control: for the
    known black hole they are at rounding level.
 5. The first law dM = T dS fails along solutions II.  Control: it holds along the known black holes."""
import time
import numpy as np
from math import log,sqrt,pi

# ---------------------------------------------------------------- Taylor integrator
# Taylor integrator (numpy double) for the reduced equations, units m=1.
# metric r(z)^2[dOmega^2-2 du dz+H du^2], h=-r^2 H, s=r'/r^2, f=h s^2, q=H''+2, p=q'
# (e1) q''=6(r r''-2r'^2)  (e2) (H r')'=-q r/6  (e3) 6(H' r r'+3 H r'^2+r^2)=H' p-q^2/2+2q   (only used as a check)
K=30
def horizon(rh,d,K=K):
    r=np.zeros(K+3);H=np.zeros(K+3);q=np.zeros(K+3)
    r[0]=rh;H[1]=-1.;q[0]=6*(1+d);q[1]=6*rh**2*d-(1+d)*(6+18*d)
    for n in range(K):
        H[n+2]=(q[n]-(2 if n==0 else 0))/((n+2)*(n+1))
        # (n+1)[H r']_{n+1} = -(q r)_n/6 ; [H r']_{n+1}=sum_{j>=1} H_j (n+2-j) r_{n+2-j}
        j=np.arange(2,n+2); s=np.dot(H[j],(n+2-j)*r[n+2-j]) if n>=1 else 0.
        r[n+1]=(-np.dot(q[:n+1],r[n::-1])/(6*(n+1))-s)/(-(n+1)) if n>=0 else 0
        if n>=1:   # q_{n+1} from e1 at order n-1 needs r up to n+1
            m=n-1;i=np.arange(m+1)
            t=np.dot(r[m-i],(i+2)*(i+1)*r[i+2])-2*np.dot((i+1)*r[i+1],(m-i+1)*r[m-i+1])
            q[m+2]=6*t/((m+2)*(m+1))
    return r[:K+1],H[:K+1],q[:K+1]
def step(r0,r1,H0,H1,q0,q1,K=K):
    r=np.zeros(K+3);H=np.zeros(K+3);q=np.zeros(K+3)
    r[0],r[1],H[0],H[1],q[0],q[1]=r0,r1,H0,H1,q0,q1
    ar=np.arange(K+4.)
    dr=np.zeros(K+3);dr[0]=r1
    for n in range(K):
        H[n+2]=(q[n]-(2 if n==0 else 0))/((n+2)*(n+1))
        s=np.dot(H[1:n+2],dr[n::-1])            # sum_{j=1}^{n+1} H_j dr_{n+1-j}
        dr[n+1]=(-np.dot(q[:n+1],r[n::-1])/(6*(n+1))-s)/H0
        r[n+2]=dr[n+1]/(n+2)
        t=np.dot(r[n::-1],ar[1:n+2]*dr[1:n+2])-2*np.dot(dr[:n+1],dr[n::-1])
        q[n+2]=6*t/((n+2)*(n+1))
    return r[:K+1],H[:K+1],q[:K+1]
def ev(c,x):
    v=0.;d=0.
    for a in c[::-1]: d=d*x+v; v=v*x+a
    return v,d
def radius(*cs):
    R=1e9
    for c in cs:
        k=len(c)-1; sc=max(abs(c[0]),1e-3)
        for i in (k,k-1):
            if c[i]!=0: R=min(R,(sc/abs(c[i]))**(1./i))
    return R
def quant(st):
    r,v,H,Hp,q,p=st
    s=v/r**2;h=-r*r*H;f=h*s*s;G=-(2*r*v*H+r*r*Hp)/r**2;xi=s*r*G
    return dict(r=r,s=s,h=h,f=f,xi=xi,Q=q-6*xi,B=1-f-xi,Hp=Hp,q=q,p=p,H=H,con=6*(Hp*r*v+3*H*v*v+r*r)-Hp*p+q*q/2-2*q,zeta=xi/f if f!=0 else 0)
def run(rh,d,jump=None,rmax=40.,start=None,stop_at_ring=False,fac=0.22,rec=None):
    """follow the solution; at the FIRST light ring (H'=0) p -> p+jump if given. returns (label, state, ring)"""
    ring=None
    cs=horizon(rh,d) if start is None else step(*start)
    if start is not None: ring='given'
    for it in range(400):
        hs=fac*radius(*cs)
        a=ev(cs[1],0.)[1];b=ev(cs[1],hs)[1]
        hit=False
        if ring is None and a<0<=b:
            lo,hi=0.,hs
            for _ in range(60):
                mid=(lo+hi)/2
                if ev(cs[1],mid)[1]<0: lo=mid
                else: hi=mid
            hs=hi;hit=True
        r,v=ev(cs[0],hs);H,Hp=ev(cs[1],hs);q,p=ev(cs[2],hs)
        st=[r,v,H,Hp,q,p]
        if rec is not None: rec.append((cs,hs))
        if hit:
            ring=quant(st)
            if stop_at_ring: return 'ring',st,ring
            if jump is not None: st[5]=p+jump
        Z=quant(st)
        if v<=0: return 'throat',st,ring
        if H>=0 or abs(H)<1e-14*rh: return 'H=0',st,ring
        if Hp<0 and q<0 and p<0: return 'E',st,ring
        if r>rmax: return 'far',st,ring
        if ring is not None and Z['r']>3*rh and abs(Z['B'])+abs(Z['Q'])>3: return 'run+' if Z['B']+Z['Q']/(3*Z['r'])>0 else 'run-',st,ring
        if hs<1e-9: return 'small step',st,ring
        cs=step(*st)
    return 'steps',st,ring
def side(rh,d,jump=None,rmax=40.,start=None):
    lab,st,ring=run(rh,d,jump,rmax,start); Z=quant(st)
    if lab in('throat','E','H=0'): sg=-1
    else: sg=1 if Z['B']+Z['Q']/(3*Z['r'])>0 else -1
    return sg,lab,Z,ring

# ---------------------------------------------------------------- shooting
def bis(fn,a,b,n=60):
    fa=fn(a);fb=fn(b)
    if fa==fb: return None
    for _ in range(n):
        m=(a+b)/2
        if m==a or m==b: break
        if fn(m)==fa: a=m
        else: b=m
    return (a+b)/2
def flat(rh,d,jump,start=None):
    """follow to the largest radius reached with |B|+|Q| small: returns M,h_inf,rmax"""
    rec=[];lab,st,ring=run(rh,d,jump,60.,start,rec=rec)
    best=None
    for cs,hs in rec:
        Z=quant([*ev(cs[0],0.),*ev(cs[1],0.),*ev(cs[2],0.)]) if cs[1][0]!=0 else None
        if Z is None or Z['r']<3*rh: continue
        e=abs(Z['r']*Z['B'])+abs(Z['r']*Z['Q'])
        if best is None or e<best[0]: best=(e,Z)
    if best is None: return None
    Z=best[1];M=Z['r']*(1-Z['f'])/2
    # h -> c^2 (1-2M/r) : c^2 = h/f up to exponentially small terms
    return M,Z['h']/Z['f'],Z['r'],best[0],lab,ring,rec

# ---------------------------------------------------------------- collocation as in arXiv:2212.13357
def cheb(n):
    k=np.arange(n+1);x=np.cos(np.pi*k/n);c=np.ones(n+1);c[0]=c[-1]=2;c*=(-1.)**k
    X=np.tile(x,(n+1,1)).T;dX=X-X.T;D=np.outer(c,1/c)/(dX+np.eye(n+1));D-=np.diag(D.sum(1));return x,D
def eqs(A,Ar,Arr,B,Br,Brr,r,r0):
    N=1-r0/r;O=r0/(r*r*N);Or=-r0*(2*r-r0)/(r*r-r0*r)**2;e=np.exp(-2*B)/N
    E1=Arr+(2/r+Ar+O/2)*(Ar+Br)+O*Ar+(1-e)/r**2+(Or+O*O)/2+2*O/r
    E2=(Ar+O/2-1/r)*Brr+Br*(3*O*Ar+Ar**2+Ar/r+(1-e)/r**2+5*O*O/4)+Br**2*(2*Ar+O-1/(2*r))+Ar*(2*O/r+O*O/4+Or/2-e)+(3/(2*r)-O)*Ar**2-Ar**3+O*(1/(2*r*r)+Or/4-e/2*(1/r**2+1))-e/r*(1/r**2+.5)+e*e/(2*r)+1/r**3-Or/(2*r)+O*O*(1/(2*r)+O/4)
    return E1*N*r*r, E2*N*N*r**3     # factors only for the scaling
class Spec:
    def __init__(s,n,r0,L):
        y,D=cheb(n);s.x=(1+y)/2;s.D=2*D;s.D2=s.D@s.D;s.n=n;s.r0=r0;s.L=L   # x[0]=1 (infinity), x[n]=0 (horizon)
        x=s.x[1:-1];s.r=(r0+L*x)/(1-x);s.xr=(1-x)**2/(r0+L);s.xrr=-2*(1-x)**3/(r0+L)**2
    def res(s,u,jac=True):
        n=s.n;m=n+1;A,B=u[:m],u[m:];I=slice(1,n);D=s.D[I];D2=s.D2[I];xr=s.xr;xrr=s.xrr
        a=[A[I],D@A,D2@A,B[I],D@B,D2@B]
        def f(a): return eqs(a[0],xr*a[1],xr**2*a[2]+xrr*a[1],a[3],xr*a[4],xr**2*a[5]+xrr*a[4],s.r,s.r0)
        F=np.zeros(2*m);e1,e2=f(a);F[I]=e1;F[m+1:m+n]=e2
        r0,L=s.r0,s.L;dA=s.D[n]@A;dB=s.D[n]@B;b=B[n];g=np.exp(-b)*np.sinh(b)
        F[0]=A[0];F[m]=B[0]
        F[n]=dA+(r0+L)*g*(1/r0+r0/4*np.exp(-2*b));F[m+n]=dB+(r0+L)*g*(1/r0-3*r0/4*np.exp(-2*b))
        if not jac: return F
        J=np.zeros((2*m,2*m));id=np.eye(m)[I];ops=[id,D,D2]
        for k in range(6):
            ac=[z.astype(complex) for z in a];ac[k]=ac[k]+1e-30j;d1,d2=f(ac);d1=d1.imag/1e-30;d2=d2.imag/1e-30
            c=0 if k<3 else m
            J[1:n,c:c+m]+=d1[:,None]*ops[k%3];J[m+1:m+n,c:c+m]+=d2[:,None]*ops[k%3]
        J[0,0]=1;J[m,m]=1;J[n,:m]=s.D[n];J[m+n,m:]=s.D[n]
        def G(b): g=np.exp(-b)*np.sinh(b);return (r0+L)*g*(1/r0+r0/4*np.exp(-2*b)),(r0+L)*g*(1/r0-3*r0/4*np.exp(-2*b))
        ga,gb=G(b+1e-30j);J[n,m+n]+=ga.imag/1e-30;J[m+n,m+n]+=gb.imag/1e-30
        return F,J
    def newton(s,u,it=40,tol=1e-9,damp=True):
        F=s.res(u,False);nf=np.abs(F).max()
        for i in range(it):
            F,J=s.res(u);du=np.linalg.solve(J,-F);t=1.
            while damp and t>1e-3:
                with np.errstate(all='ignore'): F1=s.res(u+t*du,False)
                if np.isfinite(F1).all() and np.abs(F1).max()<(1-.1*t)*nf or np.abs(t*du).max()<1e-10: break
                t/=2
            u=u+t*du;nf=np.abs(s.res(u,False)).max()
            if not np.isfinite(nf): return u,nf,i
            if np.abs(t*du).max()<tol: break
        return u,nf,i
    def ringpos(s,u):
        """position x of the light ring: A'+Omega/2-1/r=0, by interpolation of the polynomial, and the gap (fraction between nodes)"""
        m=s.n+1;xx=np.linspace(.02,.9,4001);P=lambda v:bary(s.x,v,xx)
        r=(s.r0+s.L*xx)/(1-xx);c=P(s.D@u[:m])*(1-xx)**2/(s.r0+s.L)+s.r0/(2*r*(r-s.r0))-1/r
        i=np.where(c[:-1]*c[1:]<0)[0];out=[]
        for k in i:
            x0=xx[k]-c[k]*(xx[k+1]-xx[k])/(c[k+1]-c[k]);th=lambda x:np.arccos(2*x-1)*s.n/np.pi
            out.append((x0,th(x0)))
        return out
def bary(x,v,t):
    n=len(x)-1;w=(-1.)**np.arange(n+1);w[0]/=2;w[-1]/=2
    d=t[:,None]-x[None];d[d==0]=1e-300;W=w/d
    return (W@v)/W.sum(1)

# ---------------------------------------------------------------- output
def grid(S,F,rh,d):
    """values of A, B of a solution from shooting at the points of the grid (start for Newton)"""
    M,h8,r9,_,_,_,rec=F;A=np.zeros(S.n+1);B=np.zeros(S.n+1)
    for i,x in enumerate(S.x):
        if x==1: continue
        r=(S.r0+S.L*x)/(1-x)
        if i==S.n: B[i]=.5*log(1+d);A[i]=.5*log(rh**2/(1+d)/h8);continue
        if r>min(r9,12.): A[i]=B[i]=.5*log((1-2*M/r)/(1-rh/r));continue
        for c,h in rec:
            if ev(c[0],0.)[0]<=r<=ev(c[0],h)[0]:
                lo,hi=0.,h
                for _ in range(50):
                    m=(lo+hi)/2
                    if ev(c[0],m)[0]<r: lo=m
                    else: hi=m
                Z=quant([*ev(c[0],lo),*ev(c[1],lo),*ev(c[2],lo)]);N=1-rh/r;A[i]=.5*log(Z['h']/h8/N);B[i]=.5*log(Z['f']/N);break
    return np.concatenate([A,B])
def values(S,u):
    """r_h f' - 1, mass, temperature"""
    d=np.exp(2*u[-1])-1;return d,.5*(S.r0+2*(S.D@u[:S.n+1])[0]*(S.r0+S.L)),np.exp(u[S.n]+u[-1])/(4*pi*S.r0)
def carry(S,u,n,r0,L):
    T=Spec(n,r0,L);t=np.clip(T.x,1e-12,1-1e-12);g=lambda v:bary(S.x,v,t)
    v,res,it=T.newton(np.concatenate([g(u[:S.n+1]),g(u[S.n+1:])]));return T,v,res
def cube(S,u):
    """k^3 times the mean size of the Chebyshev coefficients of B near k = N/2"""
    n=S.n;w=np.abs(np.polynomial.chebyshev.chebfit(2*S.x-1,u[n+1:],n));return w[n//2-10:n//2+10].mean()*(n/2)**3
if __name__=='__main__':
    ok=True;t0=time.time();rh=2.
    def check(name,c):
        global ok
        ok&=bool(c);print('     [%s] %s'%('ok' if c else 'FAILED',name))
    print('1. vacuum solutions, m r_h = 2')
    for d in (-.0253,-.01):
        l,st,ring=run(rh,d);Z=quant(st);print("   r_h f' - 1 = %g: light ring at r = %.4f; followed to r = %.3f"%(d,ring['r'],Z['r']));check('no flat end',l!='far' and Z['r']<20)
    print("2. with a jump J of the third derivative of H at the light ring (H' = -1 at the horizon)")
    for d,a,b in ((-.0253,8.,20.),(-.01,0.,8.),(-.001,0.,2.)):
        J=bis(lambda x:side(rh,d,x)[0],a,b);F=flat(rh,d,J);R=F[5];E=-R['H']*J/6/sqrt(F[1])
        print("   r_h f' - 1 = %g: J = %.5f, M/r_h = %.5f, A(horizon) = %.5f, energy of the shell / M = %.4f"%(d,J,F[0]/rh,.5*log(rh**2/(1+d)/F[1]),E/F[0]))
        check('flat end: r|B|+r|Q| = %.0e at r = %.1f'%(F[3],F[2]),F[3]<1e-4 and F[2]>10)
        if d==-.0253: F2=F
    print('3. collocation with (A.1), (A.2), L = 1/2, m r_h = 2')
    S=Spec(99,rh,.5);u,res,i=S.newton(grid(S,F2,rh,-.0253));D=[]
    d1=bis(lambda x:side(rh,x)[0],5.,5.2);w,_,_=S.newton(grid(S,flat(rh,d1,None),rh,d1))
    for n in (97,98,99,100,101,102,150,200):
        T,v,res=carry(S,u,n,rh,.5);d=values(T,v)[0];k=T.ringpos(v)[0][1];T2,v2,_=carry(S,w,n,rh,.5);D.append((d,values(T2,v2)[0],k,cube(T,v),cube(T2,v2),n))
        print("   %3d points: solution II %.6f, light ring at grid index %.3f, residual at the grid points %.0e; known black hole %.6f"%(n+1,d,k,res,D[-1][1]))
    a,b,k,c2,c1,_=map(np.array,zip(*D))
    check('100 points: -0.0253 as in the paper',abs(a[2]+.0253)<5e-5)
    check('light ring half way between two grid points',(abs(k%1-.5)<.02).all())
    check('solution II changes with the number of points by more than 0.004',np.ptp(a)>.004)
    check('known black hole: 5.0845, change below 1e-5',np.ptp(b)<1e-5 and abs(b[2]-5.0845)<5e-5)
    print('4. k^3 times the Chebyshev coefficients of B near k = N/2')
    for n in (99,200,400):
        T,v,_=carry(S,u,n,rh,.5);T2,v2,_=carry(S,w,n,rh,.5);x,y=cube(T,v),cube(T2,v2);print('   %3d points: solution II %.3f; known black hole %.1e'%(n+1,x,y))
        check('k^-3 for solution II, not for the known black hole',.5<x<2 and y<1e-3)
    print('5. first law between m r_h = 1 and 1.4')
    for name,v in (('solutions II',u),('known black holes',w)):
        V={}
        for r0 in np.arange(1.99,.995,-.01):
            T=Spec(99,r0,.5);v,res,i=T.newton(v)
            if r0<1.405: V[round(r0,2)]=values(T,v)
        r=np.array(sorted(V));d,M,t=np.array([V[q] for q in r]).T;s=pi*r*r-2*pi*d;I=(.5*(t[1:]+t[:-1])*np.diff(s)).sum()
        print('   %s: change of M %.5f, integral of T dS %.5f'%(name,M[-1]-M[0],I))
        check('first law fails' if name=='solutions II' else 'first law holds',abs(M[-1]-M[0]-I)>.03 if name=='solutions II' else abs(M[-1]-M[0]-I)<1e-3)
    print('   %.1f seconds'%(time.time()-t0));print('RESULT ALL CHECKS PASSED' if ok else 'RESULT AT LEAST ONE CHECK DID NOT PASS');raise SystemExit(0 if ok else 1)
