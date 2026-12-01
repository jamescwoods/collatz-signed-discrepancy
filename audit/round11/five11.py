# Independent check of the Track 11C logarithmic forms in 2, 5 (and 1, 2, 3, 5).  My own code, exact rationals
# for counting/sign/integrality decisions, mpmath (80 digits) for logarithms with explicit slack.
from fractions import Fraction as Fr
from math import lcm, gcd
from functools import reduce
from itertools import product
import mpmath as mp, sys
mp.mp.dps = 80
SL = mp.mpf(10)**-50
def pmul(a, b):
    r = [0]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] += x*y
    return r
def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
def pev(p, x):
    r = 0
    for c in reversed(p): r = r*x + c
    return r
def der(p): return [i*c for i, c in enumerate(p)][1:]
def pdivmod(a, b):
    a = [Fr(x) for x in a]; q = [Fr(0)]*max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        co = a[-1]/b[-1]; q[len(a) - len(b)] = co
        for i in range(len(b)): a[len(a) - len(b) + i] -= co*b[i]
        a.pop()
    while a and a[-1] == 0: a.pop()
    return q, a
def sturm(p):
    ch = [[Fr(x) for x in p], [Fr(x) for x in der(p)]]
    while True:
        _, r = pdivmod(ch[-2], ch[-1])
        if not r: break
        ch.append([-x for x in r])
    return ch
def changes(ch, x):
    v = [pev(f, x) for f in ch]; v = [y for y in v if y != 0]
    return sum(1 for a, b in zip(v, v[1:]) if (a > 0) != (b > 0))
def nroots(ch, a, b): return changes(ch, Fr(a)) - changes(ch, Fr(b))
def isolate(ch, a, b, k, tol=Fr(1, 10**28)):
    if k == 0: return []
    a, b = Fr(a), Fr(b)
    if k == 1:
        while b - a > tol:
            m = (a + b)/2
            if nroots(ch, a, m) == 1: b = m
            else: a = m
        return [(a, b)]
    m = (a + b)/2; kl = nroots(ch, a, m)
    return isolate(ch, a, m, kl, tol) + isolate(ch, m, b, k - kl, tol)
def lg(x): return mp.log(mp.mpf(x.numerator)/mp.mpf(x.denominator), 2)
def frm(w): return mp.mpf(w.numerator)/w.denominator
def vp(n, p):
    if n == 0: return 10**9
    a = 0
    while n % p == 0: a += 1; n //= p
    return a
BASE = [[-36, 1], [-40, 1], [-45, 1], [-48, 1], [-75, 2], [1740, -84, 1]]
CONF = {
 'hom100':  (BASE, [Fr(w) for w in (43, 58, 38, 34, 2, 2)], 100),
 'hom1000': (BASE, [Fr(w) for w in (431, 580, 379, 339, 20, 21)], 1000),
 'inh8':    (BASE + [[4860, -242, 3], [-140, 3]], [Fr(w, 10**8) for w in (43158103, 58022453, 37892653, 33879177, 2035028, 1976320, 3994, 69570)], 1),
 'inh11':   (BASE + [[-140, 3], [96768, -4640, 55], [12384, -592, 7], [8880, -424, 5], [107280, -5145, 61]],
             [Fr(w, 10**9) for w in (431158357, 579503798, 378564643, 338948002, 20837040, 20270621, 671537, 14179, 154540, 143824, 8548)], 1)}
R = Fr(262, 5)
def profile(name):
    P, W, a = CONF[name]
    Q = reduce(pmul, P, [1]); ch = sturm(Q)
    assert len(ch[-1]) == 1, 'repeated root'
    nreal = nroots(ch, -10**9, 10**9); inside = nroots(ch, Fr(36) - Fr(1, 10**9), 48)
    assert nreal == len(Q) - 1 == inside and pev(Q, 36) == 0 == pev(Q, 48)
    # stationary polynomial of log G:  x sum W_i P_i' prod_{h != i} P_h - a prod P_i   (cleared of denominators)
    den = reduce(lcm, [w.denominator for w in W])
    S = [-a*den*c for c in Q]
    for i, w in enumerate(W):
        rest = reduce(pmul, [p for h, p in enumerate(P) if h != i], [1])
        S = padd(S, [int(w*den)*c for c in pmul([0, 1], pmul(rest, der(P[i])))])
    chS = sturm(S); assert len(chS[-1]) == 1
    ns = nroots(chS, 36, 48)
    st = isolate(chS, 36, 48, ns); rts = isolate(ch, Fr(36) - Fr(1, 10**9), 48, inside)
    order = sorted([(float(x), 'r') for x, _ in rts] + [(float(x), 's') for x, _ in st])
    assert ''.join(k for _, k in order) == 'r' + 'sr'*ns and ns == len(Q) - 2
    DM = [sum(abs(k*c)*48**(k - 1) for k, c in enumerate(p) if k) for p in P]
    peaks = []
    for l, u in st:
        mid = (l + u)/2
        v = sum(frm(w)*lg(abs(pev(p, mid)) + (u - l)*dm) for p, w, dm in zip(P, W, DM)) - a*lg(l) + SL
        peaks.append(v)
    def supabs(p):
        c = [abs(pev(p, Fr(36))), abs(pev(p, Fr(48)))]
        if len(p) == 3:
            vx = Fr(-p[1], 2*p[2])
            if 36 < vx < 48: c.append(abs(pev(p, vx)))
        return max(c)
    pw = 1 if a > 1 else 2                       # rounding surplus: one extra power (homogeneous) or < 2 (inhomogeneous)
    F0 = sum(pw*lg(max(Fr(1), supabs(p))) for p in P); Q0 = sum(pw*lg(max(Fr(1), abs(pev(p, -R)))) for p in P)
    logC = sum(frm(w)*lg(abs(pev(p, -R))) for p, w in zip(P, W)) - a*lg(R) + SL
    cont = {}
    for pr, e in ((2, 4), (3, 2), (5, 1)):
        cont[pr] = sum(w*min(vp(c, pr) + e*j for j, c in enumerate(p)) for p, w in zip(P, W)) - e*a
        assert cont[pr] >= 0
    degw = sum(w*(len(p) - 1) for p, w in zip(P, W))
    print('%-8s roots %d real simple in [36,48]; stationary points %d (one per gap); weighted degree %s; content surplus (2,3,5): %s'
          % (name, nreal, ns, float(degw), [float(cont[p]) for p in (2, 3, 5)]))
    return dict(P=P, W=W, a=a, peaks=peaks, F0=F0, Q0=Q0, logC=logC, B=sum(len(p) - 1 for p in P))
LN2LO = mp.mpf('0.6931471805599453')
def hom_row(pr, t, A, name):
    a = pr['a']; G = max(pr['peaks'])
    ell = a*(1 + 1/mp.mpf(t))/LN2LO
    h = -G - ell; j = pr['logC'] + ell; c = A/LN2LO
    e0 = c + mp.log(mp.mpf(2*12)/36, 2) + pr['F0'] + 2
    Pl = 2 + c + pr['Q0'] + j + (j/h)*e0
    print('   %-34s h=%s j=%s  exponent j/h=%s  prefactor bits %d' % (name, mp.nstr(h, 9), mp.nstr(j, 10), mp.nstr(j/h, 10), int(mp.ceil(Pl))))
def inh_row(pr, d, A, name):
    B = pr['B']; G = max(pr['peaks'])
    ell = (1 + d)/LN2LO; c = (2*B*(1 + d) + A)/LN2LO
    h = -G - ell; j = pr['logC'] + ell
    U = mp.log(mp.mpf(34*12)/36, 2) + pr['F0']; V = pr['Q0']
    loss = 2 + c + V + j + (j/h)*(c + U + 2)
    print('   %-34s exponent j/h=%s  loss %d' % (name, mp.nstr(j/h, 12), int(mp.ceil(loss))))
d0 = mp.mpf('1.93378e-8')
if __name__ == '__main__':
    for name in ('hom100', 'hom1000'):
        pr = profile(name)
        print('   peaks 100*log2 G (ceil):', [int(mp.ceil(100*v)) for v in pr['peaks']])
        t, A = ((1000, 114) if name == 'hom100' else (4000, 396))
        hom_row(pr, t, A, 'psi <= (1+1/%d)x + %d' % (t, A))
        hom_row(pr, mp.mpf(625)/66, 0, 'elementary psi <= 1.1056 x')
    for name in ('inh8', 'inh11'):
        pr = profile(name)
        print('   peaks 1e9*log2 G (ceil):', [int(mp.ceil(10**9*v)) for v in pr['peaks']])
        inh_row(pr, mp.mpf(1)/8000, 827, 'd=1/8000, A=827')
        for d in (mp.mpf(10)**-5, mp.mpf(10)**-6):
            inh_row(pr, d, mp.mpf('1.42620')**2/(4*(d - d0)), 'standalone d=%s' % mp.nstr(d, 3))
        inh_row(pr, mp.mpf('.1056'), 0, 'elementary psi <= 1.1056 x')
        Gm = max(pr['peaks']); print('   limit exponent as d -> 0 for this profile: %s' % mp.nstr((pr['logC'] + 1/mp.log(2))/(-Gm - 1/mp.log(2)), 10))
