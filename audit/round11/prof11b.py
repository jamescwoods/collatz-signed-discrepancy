# Part 2 of my third-profile check: sharp lower intervals, exact integrals at n=1..8 in both
# parity orientations, integrality after clearing, sizes against the claimed envelopes, (K,mu) tables.
from fractions import Fraction as Fr
from math import comb, lcm, gcd
from functools import reduce
import mpmath as mp, pickle, sys
mp.mp.dps = 120
d = pickle.load(open('prof_11.pkl', 'rb'))
P, NUM, CONT = d['P'], d['NUM'], d['CONT']; DEN = 10**8; W = [Fr(w, DEN) for w in NUM]
Uhi, logB, crate = d['U'], d['logB'], d['c']
def pmul(a, b):
    r = [0]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] += x*y
    return r
def pev(p, x):
    r = 0
    for c in reversed(p): r = r*x + c
    return r
def der(p): return [i*c for i, c in enumerate(p)][1:]
def lg(x): return mp.log(mp.mpf(x.numerator)/mp.mpf(x.denominator), 2)
SL = mp.mpf(10)**-60
# ---- sharp lower bounds on the two lower intervals (second-order Taylor enclosure of each factor)
ulo = []
for c0 in (9811031, 39033100):
    hw = Fr(1, 10**8); mid = Fr(c0, 10**6); l, u = mid - hw, mid + hw
    tot = mp.mpf(0); smallloss = mp.mpf(0)
    for p, w in zip(P, W):
        v = abs(pev(p, mid)); d1 = abs(pev(der(p), mid)); d2 = sum(abs(k*(k - 1)*c)*49**(k - 2) for k, c in enumerate(p) if k >= 2)
        mn = v - hw*d1 - hw*hw*d2/2; assert mn > 0
        tot += mp.mpf(w.numerator)/w.denominator*lg(mn); smallloss += -2*lg(min(Fr(1), mn))
    lo = tot - lg(1225 - l) - SL; ulo.append(lo)
    print('lower interval %.8f +- 1e-8: log2 G >= %s ; extra-power loss %.3f ; with width and D: %d bits'
          % (float(mid), mp.nstr(lo, 13), float(smallloss), int(mp.ceil(smallloss)) + int(mp.ceil(mp.log(14*1225/(2*hw), 2)))))
print('claimed: log2 U < -3.98097090 (mine %s), log2 u > -3.98097093 and -3.980970926' % mp.nstr(Uhi, 13))
assert Uhi < mp.mpf('-3.98097090') and ulo[0] > mp.mpf('-3.98097093') and ulo[1] > mp.mpf('-3.980970926')
# ---- exact integrals
PR = (2, 3, 5, 7); US = (4, 1, 2, 2)
def as_x(p):
    tot = [0]; term = [1]
    for c in p:
        tot = [a + b for a, b in zip(tot + [0]*(len(term) - len(tot)), [c*v for v in term])]; term = pmul(term, [1225, -70, 1])
    return tot
PX = [as_x(p) for p in P]
def powers(n, same):
    out = []
    for i, w in enumerate(W):
        v = -((-w.numerator*n)//w.denominator)
        if same: v += v % 2
        else: v += (v % 2 != (1 if i < 2 else 0))
        out.append(v)
    return out
def triple(n, same):
    es = powers(n, same)
    N = [1]
    for e, px in zip(es, PX):
        for _ in range(e): N = pmul(N, px)
    assert len(N) - 1 < 3*n + 84 + 1 and len(N) - 1 == 2*sum(e*(len(p) - 1) for e, p in zip(es, P))
    # Laurent coefficients a_j at x=0 of N/(x(70-x))^(n+1)
    ser = [Fr(comb(n + i, i), 70**(n + 1 + i)) for i in range(n + 1)]
    a = {j: sum(N[l]*ser[n + 1 - j - l] for l in range(0, n + 2 - j) if l < len(N)) for j in range(1, n + 2)}
    # polynomial part by exact division by (70x - x^2)^(n+1)
    Dp = [1]
    for _ in range(n + 1): Dp = pmul(Dp, [0, 70, -1])
    rem = [Fr(c) for c in N]; Wq = [Fr(0)]*(len(N) - len(Dp) + 1)
    while len(rem) >= len(Dp):
        co = rem[-1]/Dp[-1]; Wq[len(rem) - len(Dp)] = co
        for i in range(len(Dp)): rem[len(rem) - len(Dp) + i] -= co*Dp[i]
        rem.pop()
    assert all(c.denominator == 1 for c in Wq)
    # identity check: rem == sum_j a_j [ x^(n+1-j)(70-x)^(n+1) + (70-x)^(n+1-j) x^(n+1) ]
    chk = [Fr(0)]*(2*n + 2)
    for j, aj in a.items():
        t1 = [0]*(n + 1 - j) + [1]
        m70 = [1]
        for _ in range(n + 1): m70 = pmul(m70, [70, -1])
        t1 = pmul(t1, m70)
        t2 = [1]
        for _ in range(n + 1 - j): t2 = pmul(t2, [70, -1])
        t2 = pmul(t2, [0]*(n + 1) + [1])
        for i, c in enumerate(t1): chk[i] += aj*c
        for i, c in enumerate(t2): chk[i] += aj*c
    assert chk == (rem + [Fr(0)]*(2*n + 2 - len(rem)))[:2*n + 2], 'partial fractions fail'
    def prim(x):
        v = sum(c*Fr(x)**(i + 1)/(i + 1) for i, c in enumerate(Wq))
        for j, aj in a.items():
            if j >= 2: v += aj/(j - 1)*(-Fr(1, x**(j - 1)) + Fr(1, (70 - x)**(j - 1)))
        return v
    r1 = prim(40) - prim(35); r2 = prim(42) - prim(40)
    V = [sum(e*v for e, v in zip(es, row)) for row in CONT]
    C = 70*lcm(*range(1, n + 85))
    for p, u, v in zip(PR, US, V): C *= p**max(0, u*n - v)
    return es, a, r1, r2, C, N
def Rn(es, x, n):
    t = (x - 35)**2; v = mp.mpf(1)
    for e, p in zip(es, P): v *= mp.polyval(list(reversed(p)), t)**e
    return v/(1225 - t)**(n + 1)
ok = True
for same in (False, True):
    for n in range(1, 9):
        es, a, r1, r2, C, N = triple(n, same)
        ints = all((C*z).denominator == 1 for z in (a[1], r1, r2))
        # is the lcm index tight?  (diagnostic)
        w1 = a[1]*mp.log(mp.mpf(4)/3) + mp.mpf(r1.numerator)/r1.denominator
        w2 = a[1]*mp.log(mp.mpf(9)/8) + mp.mpf(r2.numerator)/r2.denominator
        mp.mp.dps = 40
        q1 = mp.quad(lambda x: Rn(es, x, n), mp.linspace(35, 40, 41)); q2 = mp.quad(lambda x: Rn(es, x, n), mp.linspace(40, 42, 41))
        mp.mp.dps = 120
        rel = max(abs(q1/w1 - 1), abs(q2/w2 - 1))
        signs = (w1 > 0 and w2 > 0) if same else (w1 > 0 > w2)
        envU = all(mp.log(abs(w), 2) < 389 + n*Uhi for w in (w1, w2))
        envu = all(mp.log(abs(w), 2) > -40 + n*min(ulo) for w in (w1, w2))
        enva = mp.log(abs(a[1]), 2) < 658 + n*logB
        psi = mp.log(lcm(*range(1, n + 85)))
        ok &= ints and signs and envU and envu and enva and rel < mp.mpf(10)**-25
        print('all even' if same else 'two odd ', 'n=%d' % n, 'C*(a1,r1,r2) integers:', ints, '| signs ok:', signs,
              '| quad rel err %.1e' % float(rel), '| log2|w1|,|w2| = %.2f %.2f (cap %.2f, floor %.2f)' % (float(mp.log(abs(w1), 2)), float(mp.log(abs(w2), 2)), float(389 + n*Uhi), float(-40 + n*min(ulo))),
              '| log2|a1| = %.2f (cap %.2f)' % (float(mp.log(abs(a[1]), 2)), float(658 + n*logB)), '| bits of C*a1: %d' % abs(C*a[1]).numerator.bit_length())
print('ALL EXACT CHECKS PASS' if ok else 'FAILURE')
# ---- (K, mu) tables
L2E_hi = mp.mpf('1.442695041'); LN2_hi = mp.mpf('.69314718057')
def row(delta, A, inh, EU=389, E=658, F0=40, off=84, u=None):
    u = min(ulo) if u is None else u
    lim = (1 + delta)*L2E_hi
    a0 = A + off*(1 + delta)
    C0 = 7 + a0*(L2E_hi if a0 >= 0 else 1/LN2_hi)
    h = -Uhi - crate - lim; j = logB + crate + lim; s = logB - u
    mu = max(j/h, s/h - 1)
    add = 4 if inh else 1
    K = mp.ceil(max(1 + C0 + E + j*(C0 + EU + add)/h + j, 3 + F0 + E + s*(C0 + EU + add)/h + s))
    return int(K), mu, h, C0
print('finite psi rows (hom K, inhom K, mu):')
for dd, A in ((500, 63), (1000, 114), (2000, 229), (4000, 396), (6000, 683), (8000, 827), (6700, -427)):
    K, mu, h, C0 = row(mp.mpf(1)/dd, A, False, u=ulo[0]); K2 = row(mp.mpf(1)/dd, A, True)[0]
    print('   d=%d A=%d  K=%d  K_inhom=%d  mu=%s  h=%s' % (dd, A, K, K2, mp.nstr(mu, 11), mp.nstr(h, 9)))
print('standalone rows:')
for dd in (1000, 5000, 20000, 100000, 1000000):
    delta = mp.mpf(1)/dd; A = mp.mpf('1.42620')**2/(4*(delta - mp.mpf('1.93378e-8')))
    K, mu, h, C0 = row(delta, A, False, u=ulo[0]); K2 = row(delta, A, True)[0]
    print('   d=%d  K=%d  K_inhom=%d  mu=%s' % (dd, K, K2, mp.nstr(mu, 11)))
# tail row: n > 16,000,000 when log2 m >= 2^25, and the join with the bridge
K, mu, h, C0 = row(mp.mpf(1)/6700, -427, False, u=ulo[0])
print('tail row: K=%d mu=%s ; least n at log2 m = 2^25 is at least %d' % (K, mp.nstr(mu, 12), int(mp.floor((2**25 + C0 + 389 + 1)/h))))
for nu in ('4.11422', '4.1142', '4.11419', '4.11418', '4.11417'):
    print('   exponent %s: spare bits at m = 2^(2^25): %d' % (nu, int(mp.floor((mp.mpf(nu) - mu)*2**25 - K))))
# what exponent would a perfect prime bound (delta = 0, A = 0) give with this profile?
h0 = -Uhi - crate - mp.log(mp.e, 2); j0 = logB + crate + mp.log(mp.e, 2); s0 = logB - ulo[0]
print('limit exponent of this profile as delta -> 0: max(%s, %s)' % (mp.nstr(j0/h0, 11), mp.nstr(s0/h0 - 1, 11)))
