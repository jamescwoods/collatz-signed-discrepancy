# Exact integral structure of the 2,5 forms: integrality after clearing by lcm, interval signs, coefficient sign,
# size envelopes; for all 16 sign/parity choices (inhomogeneous) and both parities (homogeneous).  My own code.
from fractions import Fraction as Fr
from math import lcm
from itertools import product
import mpmath as mp, io, contextlib
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import five11 as F5
    PR = {name: F5.profile(name) for name in ('hom100', 'inh8', 'inh11')}
mp.mp.dps = 110
ENDS = [(36, 40), (40, 45), (45, 48)]
def build(P, ws):
    out = [1]
    for p, w in zip(P, ws):
        for _ in range(w): out = F5.pmul(out, p)
    return out
def check(P, ws, z, L, signs, numeric=True):
    c = build(P, ws); d = len(c) - 1
    assert d >= z and (c[z] > 0) == ((d - z) % 2 == 0) and c[z] != 0
    Q = L*c[z]; res = []
    for (y0, y1), sg in zip(ENDS, signs):
        mid = Fr(y0 + y1, 2); val = F5.pev(c, mid)
        assert (val > 0) == (sg > 0), 'interval sign'
        J = sum(Fr(cj)*(Fr(y1)**(j - z) - Fr(y0)**(j - z))/(j - z) for j, cj in enumerate(c) if j != z)*L
        assert J.denominator == 1, 'not integral'
        exact = Q*mp.log(mp.mpf(y1)/y0) + int(J)
        assert (exact > 0) == (sg > 0)
        if numeric:
            q = mp.quad(lambda x: mp.polyval(c[::-1], x)/x**(z + 1), mp.linspace(y0, y1, 17))*L
            assert abs(q/exact - 1) < mp.mpf(10)**-12, (float(abs(q/exact - 1)))
        res.append(exact)
    return Q, res, d
tests = 0
for name in ('inh8', 'inh11'):
    pr = PR[name]; P, W, B = pr['P'], pr['W'], pr['B']; G = max(pr['peaks'])
    for n in (1, 2, 3, 4, 5):
        L = lcm(*range(1, n + 2*B + 1)); worstE = -mp.inf; worstQ = -mp.inf
        for s1, s2, s3, par in product((0, 1), repeat=4):
            target = [par, (s1 + s2) % 2, (s2 + s3) % 2, s3] + [0]*(len(P) - 4)
            ws = []
            for w, tp in zip(W, target):
                v = -((-w.numerator*n)//w.denominator); ws.append(v + (v % 2 != tp))
            assert all(0 <= v - w*n < 2 for v, w in zip(ws, W))
            Q, res, d = check(P, ws, n, L, [(-1)**s1, (-1)**s2, (-1)**s3], numeric=(n == 1 and (s1, s2, s3, par) in ((0, 0, 0, 0), (1, 0, 1, 1))))
            assert d < 2*n + 2*B
            # envelopes used in the proof:  |integral_i| <= (12/36) F0 (max G)^n  and  |Q| <= L Q0 C^n
            for r in res: worstE = max(worstE, mp.log(abs(r)/L, 2) - (mp.log(mp.mpf(12)/36, 2) + pr['F0'] + n*G))
            worstQ = max(worstQ, mp.log(abs(Q)/L, 2) - (pr['Q0'] + n*pr['logC']))
            tests += 1
        print('%s n=%d: 16 signatures pass (integrality with lcm(1..n+%d), interval signs, coefficient sign); envelope slack (bits): integrals %.1f, coefficient %.1f' % (name, n, 2*B, float(-worstE), float(-worstQ)))
mp.mp.dps = 1200      # the homogeneous forms cancel several hundred digits
pr = PR['hom100']; P, W, a = pr['P'], pr['W'], pr['a']; G = max(pr['peaks'])
for n in (1, 2):
    z = a*n; L = lcm(*range(1, z + 1))
    for par in (0, 1):
        target = [par, 0, 1, 0, 0, 0]
        ws = [int(w)*n + ((int(w)*n) % 2 != tp) for w, tp in zip(W, target)]
        Q, res, d = check(P, ws, z, L, [-1, -1, 1], numeric=False)
        assert d <= 2*z
        tests += 1
        sl = min(-(mp.log(abs(mp.mpf(r))/L, 2) - (mp.log(mp.mpf(12)/36, 2) + pr['F0'] + n*G)) for r in res)
        print('hom100 n=%d parity(36)=%d: integrality with lcm(1..%d), signs (-,-,+), sign of c_z = %+d ; envelope slack integrals %.1f bits, coefficient %.1f bits' % (n, par, z, 1 if Q > 0 else -1, float(sl), float(-(mp.log(mp.mpf(abs(Q))/L, 2) - (pr['Q0'] + n*pr['logC'])))))
print('all', tests, 'exact structure tests pass')
# transformation checks
import random
rng = random.Random(1)
for _ in range(200):
    u, v, w, p = (rng.randint(-50, 50) for _ in range(4))
    A = (2*u + 3*v + 5*w, 3*u + 5*v + 7*w, 2*u + 3*v + 4*w)
    Ls = (mp.log(mp.mpf(40)/36), mp.log(mp.mpf(45)/40), mp.log(mp.mpf(48)/45))
    assert abs(p + sum(a_*l for a_, l in zip(A, Ls)) - (p + u*mp.log(2) + v*mp.log(3) + w*mp.log(5))) < mp.mpf(10)**-45
    assert sum(abs(x) for x in A) <= 34*max(abs(u), abs(v), abs(w), 0)
    k, m = rng.randint(1, 10**6), rng.randint(1, 10**6)
    assert abs((2*k - 5*m)*Ls[0] + (3*k - 7*m)*Ls[1] + (2*k - 4*m)*Ls[2] - (k*mp.log(2) - m*mp.log(5))) < mp.mpf(10)**-40
print('determinant of the (u,v,w)->(A1,A2,A3) map:', 2*(5*4 - 7*3) - 3*(3*4 - 7*2) + 5*(3*3 - 5*2))
