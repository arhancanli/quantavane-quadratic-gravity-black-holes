# Exact check of the formulas in the proof of Theorem 24 (Section 12), units m = 1. Standard library only, under one second.
# Random rational values of r, r', H, H', q; p from equation (4); derivatives in z from (2), (3) and the definition q = H'' + 2.
# The proof in the paper is by hand; this program repeats its algebra. It does not check the continuity arguments.
from fractions import Fraction as F
import random, sys
random.seed(24)
class D:                                                    # value and derivative along the solution
    def __init__(s, v, d=0): s.v, s.d = F(v), F(d)
    def __add__(a, b): b = b if isinstance(b, D) else D(b); return D(a.v + b.v, a.d + b.d)
    __radd__ = __add__
    def __neg__(a): return D(-a.v, -a.d)
    def __sub__(a, b): return a + (-(b if isinstance(b, D) else D(b)))
    def __rsub__(a, b): return (-a) + b
    def __mul__(a, b): b = b if isinstance(b, D) else D(b); return D(a.v * b.v, a.v * b.d + a.d * b.v)
    __rmul__ = __mul__
    def __truediv__(a, b): b = b if isinstance(b, D) else D(b); q = a.v / b.v; return D(q, (a.d - q * b.d) / b.v)
result = {}
def check(name, a, b): n, bad = result.get(name, (0, 0)); result[name] = (n + 1, bad + (a != b))
def true(name, x): check(name, bool(x), True)
rnd = lambda: F(random.randint(1, 60), random.randint(1, 30)); sg = lambda: random.choice([-1, 1])
wrong = [0, 0, 0]; points = 0
while points < 300:
    r, r1, H, H1, q = rnd(), rnd(), -rnd(), sg() * rnd(), sg() * rnd()
    if points % 3 == 1:                                     # a point with Q = 0: q = 6 xi
        q = 6 * (-(2 * H * r1 / r + H1) * r1 / r)
    p = (6 * (H1 * r * r1 + 3 * H * r1**2 + r * r) + q * q / 2 - 2 * q) / H1                      # (4)
    r2 = (-q * r / 6 - H1 * r1) / H; p1 = 6 * (r * r2 - 2 * r1**2)                               # (3), (2)
    r, r1, H, H1, q, p = D(r, r1), D(r1, r2), D(H, H1), D(H1, q - 2), D(q, p), D(p, p1)
    s = r1 / (r * r); h = -(r * r * H); f = h * s * s; xi = -((2 * H * r1 / r + H1) * r1 / r); Q = q - 6 * xi; B = 1 - f - xi; E = r * r * B; a = s * r; dot = lambda x: x.d / a.v
    if B.v == 0 or (3 * f - 1 + B).v == 0: continue
    points += 1
    N = 3 * f - 1 + B; K = (2 - 4 * B + Q / 2 + N * N / f).v; P = 6 * r * r1 - p; U = -(p / a) - q; W = -(H * r1)
    check('N = s r H\' = 2f - xi', N.v, a.v * H1.v); check('N = 2f - xi', N.v, (2 * f - xi).v); check('(P)  P\' = 18 r\'^2', P.d, 18 * r1.v**2); check('W\' = r q/6', W.d, r.v * q.v / 6)
    check('(sr)\' = r^2 Q/(6h) + s^2 r^2', a.d, r.v**2 * Q.v / (6 * h.v) + a.v**2); check('p\' = r^4 Q/h', p.d, r.v**4 * Q.v / h.v); check('6E\' = H\' r^4 Q/h', 6 * E.d, H1.v * r.v**4 * Q.v / h.v)
    check('6E = H\'p - q^2/2 + 2q', 6 * E.v, H1.v * p.v - q.v**2 / 2 + 2 * q.v)
    check('first formula: Upsilon\' = -PQ/(6f)', U.d, -P.v * Q.v / (6 * f.v)); wrong[0] += U.d == -P.v * Q.v / (5 * f.v) and Q.v != 0
    check('p/(sr) from (i4)', p.v / a.v, dot(Q) - 6 * (xi.v + F(2, 3) * Q.v - 2 * B.v) + xi.v / f.v * Q.v)
    if Q.v == 0:
        check('second formula: Q\' = -sr(Upsilon + 12B) at Q = 0', Q.d, -a.v * (U.v + 12 * B.v)); wrong[1] += Q.d == -a.v * (U.v + 6 * B.v)
        check('N dQ/dlnr = 6B(r^2 - 4f) at Q = 0', N.v * dot(Q), 6 * B.v * (r.v**2 - 4 * f.v))
    check('dB/dlnr', dot(B), -2 * B.v + N.v * Q.v / (6 * f.v)); check('N dQ/dlnr', N.v * dot(Q), 6 * B.v * (r.v**2 - 4 * f.v) + Q.v * K); check('df/dlnr', dot(f), 1 - f.v - B.v + Q.v / 3)
    check('d(f-B)/dlnr', dot(f - B), 1 - (f - B).v + Q.v * (1 - B.v - f.v) / (6 * f.v)); check('d(r^2-4f)/dlnr', dot(r * r - 4 * f), 3 * r.v**2 - 4 + 4 * B.v - F(4, 3) * Q.v - (r.v**2 - 4 * f.v))
    # d(Q/B)/dlnr as a function of (r, f, B, Q), evaluated at Q = 4B
    def ratio(rv, fv, Bv, Qv): Nv = 3 * fv - 1 + Bv; return ((6 * Bv * (rv**2 - 4 * fv) + Qv * (2 - 4 * Bv + Qv / 2 + Nv**2 / fv)) / Nv - Qv / Bv * (-2 * Bv + Nv * Qv / (6 * fv))) / Bv
    check('d(Q/B)/dlnr', dot(Q / B), ratio(r.v, f.v, B.v, Q.v)); check('d(Q/B)/dlnr at Q = 4B', ratio(r.v, f.v, B.v, 4 * B.v), 6 * r.v**2 / N.v + F(4, 3) * N.v / f.v)
    wrong[2] += ratio(r.v, f.v, B.v, 3 * B.v) == 6 * r.v**2 / N.v + F(4, 3) * N.v / f.v
    # at H' = 0 (N = 0): f = (1-B)/3, Q = q - 4 + 4B, 6E = q(4-q)/2
    q0, B0 = q.v, B.v; f0 = (1 - B0) / 3; check('Q at a zero of N', q0 - 6 * 2 * f0, q0 - 4 + 4 * B0)
    x = B.v; check('bound for K', 2 - 2 * x + (1 + x)**2 / 2, ((x - 1)**2 + 4) / 2)
for _ in range(300):                                        # data at the horizon, Lemma 4: sr = kappa, q = 6 kappa, p = 6 rh^2 d - (1+d)(6+18d)
    k, R2 = rnd(), rnd() * rnd(); d = k - 1; p0 = 6 * R2 * d - k * (6 + 18 * d); q0 = 6 * k
    check('third formula: Upsilon at the horizon', -p0 / k - q0, 6 * d * (2 - R2 / k)); check('P at the horizon', 6 * k * R2 - p0, 6 * (R2 + k * (3 * k - 2))); check('p(0)/6', p0 / 6, k * (2 - 3 * k) - R2 * (1 - k))
    k = F(random.randint(1, 999), 1000); R2 = 2 * k + rnd() * random.choice([0, 1]); true('p(0)/6 <= -kappa^2 for kappa < 1, rh^2 >= 2 kappa', k * (2 - 3 * k) - R2 * (1 - k) <= -k * k)
    top = max(F(0), 6 * k - 2)**2 / (12 * k * k); below = k <= F(1, 2) or (6 * k - 3)**2 <= 3        # kappa <= (3+sqrt 3)/6 means 6 kappa - 3 <= sqrt 3
    true('(6 kappa - 2)^2/(12 kappa^2) <= 1 exactly for kappa <= (3+sqrt 3)/6', (top <= 1) == below)
    z = rnd(); true('the quadratic in z is below its maximum', (6 * k - 2) * z - 3 * k * k * z * z <= top)
rh2 = 2 * F(7886, 10000); true('constants: 2 kappa_0 > 3/2, (9/4)(3/2) - 4/3 > 0, 3(9/4)(3/2) - 8 > 0', (6 * F(7886, 10000) - 3)**2 < 3 and rh2 > F(3, 2) and F(27, 8) - F(4, 3) > 0 and F(81, 8) - 8 > 0)
bad = 0
for name, (n, b) in result.items(): bad += b; print('%-75s %4d exact checks%s' % (name, n, '' if b == 0 else '  FAILED %d' % b))
print('controls (wrong factors in the first and second formula, Q = 3B instead of 4B) accepted:', wrong)
ok = bad == 0 and wrong == [0, 0, 0] and all(n > 50 for name, (n, b) in result.items() if not name.startswith('constants'))
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
