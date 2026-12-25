# Arithmetic of constants. Part 1: identities at random rational points, exact. Part 2: a table of lower and upper bounds on six intervals of R. Part 3: a list of constants.
# Parts 2 and 3 are in floating point; every comparison has a margin far above the rounding errors. Exit code 1 on failure. Standard library only.
import random, sys
from fractions import Fraction as F
from math import sqrt, exp, log
bad = []
def need(name, ok, text=''):
    print('  %-58s %s %s' % (name, 'ok' if ok else 'NOT OK', text)); bad.extend([] if ok else [name])
# ---- part 1. State (R, w, v, q); W = w ph; dot = (1/w) d/dtau
def identities(wrong=0):
    random.seed(30); ok = True
    for _ in range(200):
        rnd = lambda lo, hi: F(random.randint(lo, hi), random.randint(7, 29))
        R, w, v, q = rnd(1, 60), rnd(1, 30), rnd(1, 40), rnd(1, 60)
        B = 1 - 2*v*w - 3*w*w; Q = q - 12*w*w - 12*v*w; W = (2*q - q*q/2 - 6*R*B)/(2*v); p = W/w; f = w*w; m = v*w
        w1, v1, W1 = q/6 - v*w - w*w, 1 - v*v - q/2, v*W + R*Q                               # d/dtau
        dw, dv, dq, dp = w1/w, v1/w, p, (W1/w - W*w1/(w*w))/w                                # dots
        dQ = dq - 24*w*dw - 12*(dv*w + v*dw); s = 2 + Q/(6*f); ds = dQ/(6*f) - Q*2*w*dw/(6*f*f)
        G = (p + (7 - 2*s)*q)/6; dG = (dp + (7 - 2*s)*dq - 2*ds*q)/6; Ps = q*(2 - s); dPs = dq*(2 - s) - q*ds; Th = (G - 2)/f; dTh = dG/f - (G - 2)*2*w*dw/(f*f)
        T0 = 12 - 12*m - (24 + wrong)*f - 2*q - p; J = 2*p - 4*q + 2*Ps + (3*p - 6*R)*Ps/q
        ok &= dPs == q/(3*f)*(T0/2 - Ps*(1 - 6*f/q - 3*p*f/q**2)) and 6*f*dTh == J - 3*q*Th + 6*Ps*f/q*Th
        ok &= v1*w + v*w1 == v*(q/6 - 2*m - w*w) + m/v*(1 - q/2) and m*(p - 6*R) == q - q*q/4 - 3*R + 9*R*f
        ok &= 2*W*W1 - (2*q - q*q/2)*W == 2*R*W*(Q - 3*B)                                    # derivative of W^2 - q^2 (1 - q/6)
        ok &= dG*6 == p*(1 - s) - 6*R*(2 - s) + (7 - 2*s)*p - 2*q*(s + Th)
    return ok
print('part 1: identities at 200 random rational points'); need('identities', identities()); need('a wrong coefficient is rejected', not identities(1))
# ---- part 2
k = lambda R: 3 + 3.6*R + 30*R*R
g = lambda R: R*k(R)
def row(a, b, c0=.2359, c1=.4, k0=.1999, k1=.25):                                            # bounds for a <= R <= b, 3R <= q <= g(R)
    q = g(b); u = 1 - q/2; th = 1 - q/6/u; p = 6*b + 12/th*(1 - 3/k(b)); m = q/6/u; f = q*q/36/u; al = q/6 + p/12
    lo = 6 - 6*m - 12*f - q - p/2; hi = 6*(1 - al)/(1 - al/u); D0 = 3 - hi/(6*u); K = ((2*p + 2*hi)*q + (3*p - 6*a)*hi)/(D0 - p/(3*u)); cq = (c0 + c1*b)/3; Pm = min(0., 6*a - p)
    return (p, lo, hi, 2 - q + Pm/6 + cq*hi*Pm, lo/3 - cq*K, (c0 + c1*a)/k(b)*lo + 2*c0*a + 4*c1*a*a - 1/6 - k0 - k1*b, (k0 + k1*a)*(12 - 5*q) - (3*q + 2*hi)/6 - b*(c0 + c1*b)*q*4/D0)
TABLE = [(0, .01, (.215, 5.831, 6.002, 1.83, 1.77, .084, .352)), (.01, .02, (.450, 5.648, 6.010, 1.68, 1.50, .073, .332)), (.02, .03, (.705, 5.452, 6.024, 1.52, 1.17, .060, .306)),
         (.03, .04, (.979, 5.241, 6.047, 1.33, .76, .046, .274)), (.04, .045, (1.122, 5.130, 6.063, 1.26, .53, .045, .270)), (.045, .05, (1.269, 5.016, 6.083, 1.15, .25, .037, .249))]
UNIT = (1e-3, 1e-3, 1e-3, 1e-2, 1e-2, 1e-3, 1e-3)
print('part 2: table'); need('intervals join', TABLE[0][0] == 0 and TABLE[-1][1] == .05 and all(x[1] == y[0] for x, y in zip(TABLE, TABLE[1:])))
for a, b, t in TABLE:
    r = row(a, b); need('R from %g to %g' % (a, b), min(r[3:]) > .01 and all(abs(x - y) <= 1.01*z for x, y, z in zip(r, t, UNIT)), ' '.join('%.4f' % x for x in r))
need('a smaller c is rejected', min(row(0, .01, c0=.16)[3:]) < 0)
# ---- part 3
print('part 3: constants'); e, d = .04, .024; q0 = 3*e + d; qz = q0 + 4*d; X2 = 6 - (2*q0 + 8*d/3); i1 = log(2.824)/.912; ln = q0/6*i1 + d/6*(2 - i1)/.912; R1 = e*exp(2*ln); eps = 1/(4*X2)
need('q, X, R at z = 2', qz <= .24 + 1e-12 and X2 >= 5.648 - 1e-12 and 1 - q0/2 - 2*d/3 >= .912 - 1e-12 and ln <= .0311 and R1 <= .04257, '%.5f %.5f %.5f' % (qz, X2, R1))
C = [(E, H) for E in (0, e) for H in (0, d)]; t = lambda q: 1/24 - q/2; grid = [i*.24/200 for i in range(201)]; sx = sqrt(X2)
a_hi = max(eps/2 + .003 - (E/2 + H/6)/2 + 2/3*H + exp(2*ln)/4*E for E, H in C); a_lo = min(1 + t(q)/2 - t(q)**2/7 - 1 + q/6 - .003 for q in grid)
b_hi = max((2*(3*E + H) + 4*H)/6/sx - (3*E + H)/12 - E/4 + .003 for E, H in C); b_lo = min(((3*E + H)/3 - 2*(.04/sqrt(.88))**2)/sqrt(6) - (3*E + 5*H)/12 - exp(2*ln)/4*E - .003 for E, H in C)
need('a and b at z = 2', a_hi <= .0399 and a_lo >= -.004 and b_hi <= .0112 and b_lo >= -.0157 and all(sqrt(1 + t(q)) >= 1 + t(q)/2 - t(q)**2/7 for q in grid), '%.5f %.5f %.5f %.5f' % (a_lo, a_hi, b_lo, b_hi))
T = lambda a, b: 3*sqrt(1 - g(b)/2)/k(b)*(1/a - 1/b)
ts = [T(R1, .05), T(.05, .06), T(.06, .08), T(.08, .1), T(.06, .075), T(.1, .13) + T(.13, .16)]; fl = 2e-4/.85
need('times', all(x >= y for x, y in zip(ts, (3.08, 2.85, 3.33, 1.85, 2.71, 2.30))) and fl <= 2.36e-4, ' '.join('%.3f' % x for x in ts))
L = [.04*exp(-.85*sum(ts[:i])) for i in (1, 2, 3, 4)]; need('decaying part', L[0] + 2.36e-4*(g(.06) + .18)**4 <= .00295 and L[1] <= 2.6e-4 and L[2] <= 1.6e-5 and L[3] <= 4e-6, ' '.join('%.2e' % x for x in L))
zm = (1 - q0)/(2*d); X = zm + zm**2*(1 - q0/2) - d*zm**3/3; tb = .5*log(X/6)/sqrt(1 + eps); need('q = 1', zm >= 17.8 and X >= 267 and tb >= 1.85 and sqrt(1 + eps) <= 1.022 and .04*exp(-.85*tb) + fl*1.48**4 <= .0095, '%.2f %.1f %.3f' % (zm, X, tb))
w = 1/6/sqrt(.5); tc = log(.16/R1)/2/w; need('R = 0.16 with q <= 1', w <= .2358 and tc >= 2.80 and .04*exp(-.85*tc) + fl*1.48**4 <= .0049, '%.3f' % tc)
w = g(.16)/6/sqrt(1 - g(.16)/2); td = log(.115/R1)/2/w; need('point on the curve, R >= 0.115', w <= .1435 and td >= 3.46 and .04*exp(-.85*td) + fl*1.176**4 <= .0026, '%.3f' % td)
for a, b, x, y in ((0, .05, 2.28, 1.17), (.05, .08, 3.63, 2.31), (.08, .1, 3.97, 3.24), (.1, .11, 4.11, 3.77), (.11, .115, 4.13, 4.04)):
    l, n = 6*(3.6 + 30*a - k(a)**2/4)*(1 - g(b)/2)/k(b), 14.4*b + 180*b*b; need('curve, R from %g to %g' % (a, b), l >= x > y >= n - 1e-9, '%.3f %.3f' % (l, n))
need('the bracket increases', min(30 - k(R)/2*(3.6 + 60*R) for R in [i*.16/400 for i in range(401)]) > 1)
S = .375; LL = .04*exp(-.85*(ts[0] + ts[1] + ts[4])); need('q = 2R', LL <= 2.6e-5 and LL/S**4 + 2.36e-4 <= 1.8e-3); need('R = 0.1', 4e-6/.5**4 + 2.36e-4 <= 3.1e-4)
for a, a1, b1, c in ((.05, .375, .19, None), (.06, .016, .008, 2.6e-4), (.08, 6e-4, 3e-4, 1.6e-5), (.1, 3e-4, 2e-4, 4e-6), (.115, .012, .006, 0)):
    s = (6*a)**4; n = .00295 if c is None else .0026 if c == 0 else c + 2.36e-4*s; need('box from R = %g on' % a, a1*s >= n and b1*s >= n/2, '%.3e %.3e' % (a1*s, n))
rho = .08; M = 3.75*rho; m = M/6/(1 - M/2); f = M*M/36/(1 - M/2); need('small q', m <= .7353*rho + 1e-12 and f <= .46*rho**2 and 9*rho*(rho/4 - .46*rho**2) >= 1.836*rho**2 and .7353*rho/.85*log(9*1.25*.7353/1.836) <= .1042 and exp(2*.1042) <= 1.232 and 2 - 2*sqrt(1 - .225) <= .2394)
print('RESULT constants', 'FAILED: ' + '; '.join(bad) if bad else 'PASSED'); sys.exit(1 if bad else 0)
