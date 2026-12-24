#!/usr/bin/env python3
"""The algebra in the proof of Proposition 14 (static positivity), exact rational functions (sympy).
r_h = 1, f = 1-1/r, J = l(l+1), j = J-6. The quadratic form is built from the squares of the frame components of grad rho and from the
sectional curvatures, not copied from the matrix P in the paper; then it is compared with that matrix.
A polynomial is accepted as positive on the open interval 0 < f < 1 if, after division by powers of f and 1-f, it has no root in [0,1] (Sturm) and is positive at 1/2."""
import sys
import sympy as sp
f,J,j=sp.symbols('f J j',positive=True); c,e,V,G,v,Z,W,dl=sp.symbols('c e V G v Z W delta',real=True); r=1/(1-f); a=sp.sqrt(f); sJ=sp.sqrt(J)
checks=[]
def check(name,ok): checks.append(bool(ok)); print(('ok       ' if ok else 'FAILED   ')+name)
def positive(p):
    p=sp.Poly(sp.expand(sp.cancel(p)),f)
    if p.degree()==0: return p.eval(0)>0
    while p.eval(0)==0: p=sp.Poly(sp.cancel(p.as_expr()/f),f)
    while p.eval(1)==0: p=sp.Poly(sp.cancel(p.as_expr()/(1-f)),f)
    return p.eval(sp.Rational(1,2))>0 and (p.degree()==0 or sp.count_roots(p,0,1)==0)
kap2=1/(4*r**3*(r-1))                       # rotation rate of the frame in the direction tau, squared
def form(c,e,V,G,J,g,curv=1):               # g = sqrt((J-2)/2); curv = 1, changed only in the control
    T,X,K,s=-c+e,-c-e,c,sp.sqrt(J)
    grad=2*kap2*r**2*((T-X)**2+V**2)+J*T**2+(s*X-2*a*V)**2+2*(g*V-a*G)**2+4*(a*(X-K)-s*V/2)**2+2*(s*K+a*V)**2+(J-4)*G**2+4*f*V**2-4*a*g*V*G
    return grad-curv*(2/r)*(2*T*X-2*K*(T+X)+2*K**2+V**2-G**2)
hess=lambda q,x:sp.simplify(sp.hessian(sp.expand(q),x)/2)
g=sp.sqrt((J-2)/2)
P=hess(form(c,e,V,G,J,g),(c,e,V,G))
paper=sp.Matrix([[4*J+16-32/r,8*f,8*sp.sqrt(f*J),0],[8*f,2/(r*(r-1))+2*J+4,4*sp.sqrt(f*J),0],[8*sp.sqrt(f*J),4*sp.sqrt(f*J),1/(2*r*(r-1))+2*J+8-12/r,-4*sp.sqrt(f*(J-2)/2)],[0,0,-4*sp.sqrt(f*(J-2)/2),J-2]])
check('the matrix P of the paper',sp.simplify(P-paper)==sp.zeros(4,4))
def three(curv=1):
    q=form(c,e,a*sJ*v,G,J,g,curv); q=sp.expand(q); G0=sp.solve(sp.diff(q,G),G)[0]; return hess(sp.simplify(q.subs(G,G0)),(c,e,v))
M=three()
def coefficients(M,n):
    d=sp.cancel(sp.simplify(M[:n,:n].det())*(f if n>1 else 1)); return sp.Poly(sp.expand(d.subs(J,6+j)),j)
want=[4*j+8*(1+4*f),8*f*j**2+8*(1+8*f+9*f**2)*j+16*(1+5*f)**2,(6+j)*(16*f**2*j**3+4*f*(5+46*f-3*f**2)*j**2+4*(1+30*f+178*f**2-114*f**3+49*f**4)*j+8*(1-f)**2*(1+26*f+129*f**2))]
for n in (1,2,3):
    p=coefficients(M,n); check('leading minor %d as printed'%n,sp.expand(p.as_expr()-want[n-1])==0)
    check('leading minor %d: all coefficients of powers of j positive for 0<f<1'%n,all(positive(t) for t in (p.all_coeffs() if n<3 else sp.Poly(sp.cancel(want[2]/(6+j)),j).all_coeffs())))
# l = 1
x=sp.symbols('x',positive=True); F=1-1/x; A=sp.sqrt(F)
P1=hess(form(c,e,V,0,sp.Integer(2),0),(c,e,V)).subs(f,F)
S=sp.Matrix([[2*F*(x-2)-8*(x-1),0,sp.sqrt(2)*A*(x-2)],[0,0,0],[sp.sqrt(2)*A*(x-2),0,-3*(x-1)]]); D=sp.diag(4,2,2)
Q=sp.simplify(P1-S.diff(x)-S*D.inv()*S/(x*(x-1))); u=sp.Matrix([c,e,sp.sqrt(2)*A*(dl-c)])
q1=sp.simplify((u.T*Q*u)[0].subs(x,r))
check('l = 1: the form in (e,delta) as printed',sp.simplify(q1-(2*(1+f)**2/f*e**2+16*f*e*dl+(1+3*f+20*f**2-4*f**3)*dl**2))==0)
det=sp.cancel(2*(1+f)**2/f*(1+3*f+20*f**2-4*f**3)-64*f**2)
check('l = 1: determinant as printed and positive',sp.expand(det*f-2*(1+5*f+27*f**2+7*f**3+12*f**4-4*f**5))==0 and positive(det*f))
u0=sp.Matrix([-1,0,sp.sqrt(2)*A])/x**2
check('l = 1: the Hessian of (2r-1)Y_1 solves the first order equation',sp.simplify(x*(x-1)*D*u0.diff(x)-S*u0)==sp.zeros(3,1))
check('odd in tau: determinant',sp.simplify((2*J+4)*(2*J-4/r)-16*f*J-4*(J-2)*(J+2/r))==0)
# controls
ctl1=positive(sp.cancel(sp.simplify(M[:1,:1].det())).subs(J,2))            # the pointwise criterion must not hold for l = 1
C=coefficients(three(2),1); ctl2=all(positive(t) for t in C.all_coeffs())   # nor with the curvature term doubled
check('control: without the matrix S the case l = 1 is rejected',not ctl1)
check('control: a doubled curvature term is rejected',not ctl2)
if all(checks): print('RESULT ALL CHECKS PASSED')
else: print('RESULT %d of %d checks did not pass'%(checks.count(False),len(checks))); sys.exit(1)
