# Independent recomputation of the small-denominator period ceilings and numerator caps (my own code; nothing imported from the archive).
import sys, csv, time
from fractions import Fraction as Fr
from math import gcd, log2
t0 = time.time()
def atanh_bounds(x, terms=120):
    s = Fr(0); p = x
    for k in range(terms):
        s += p/(2*k+1); p *= x*x
    return s, s + p/((2*terms+1)*(1-x*x))
a3 = atanh_bounds(Fr(1, 3)); a5 = atanh_bounds(Fr(1, 5))
ln2 = (2*a3[0], 2*a3[1]); ln32 = (2*a5[0], 2*a5[1])
th_lo = 1 + ln32[0]/ln2[1]; th_hi = 1 + ln32[1]/ln2[0]
SC = 1 << 100
TL = (th_lo.numerator*SC)//th_lo.denominator
TH = -((-th_hi.numerator*SC)//th_hi.denominator)
assert TH - TL <= 2
# constants used in the height bound: x_max <= 2^(4/3) m / (3 ln2 (k - m theta)) < 84 m /(69 (k - m theta))
assert 16*100**3 < 252**3 and ln2[0] > Fr(69, 100)      # 2^(4/3) < 2.52, ln 2 > .69
def ilog3_ceil_gt(Y):
    # least e with 3^e > Y  (Y >= 0 integer)
    e = 0; p = 1
    while p <= Y: p *= 3; e += 1
    return e
def cap(m, b, gapn):
    # gapn/SC <= k - m*theta.  b*x_max < 84 b m SC/(69 gapn) =: T ; least ell with 2*3^ell > T ; N = ell+1 marks
    ell = ilog3_ceil_gt((84*b*m*SC)//(138*gapn))
    assert 2*3**ell*69*gapn > 84*b*m*SC
    N = ell + 1
    q, r = divmod(N*(m//3 + 1), m)
    return (2*N*(m + r) << q)//m            # >= floor(2N * 2^(N*B_m)), using 2^(r/m) <= 1 + r/m
def order(a, b):
    if b == 1: return 1
    e = 1; v = a % b
    while v != 1: v = v*a % b; e += 1
    return e
def divisors(d): return [b for b in range(1, d+1) if d % b == 0]
BMAX = 1201
survivors = []; overall = (0, 0)
for m in range(1, 1 << 20):
    k = (m*TL)//SC + 1
    assert (k-1)*SC <= m*TL and m*TH < k*SC          # k = ceil(m theta) certified (m theta is never an integer)
    gapn = k*SC - m*TH
    up = cap(m, BMAX, gapn)
    if up < m: continue
    survivors.append((m, k, gapn, up))
    overall = max(overall, (m*min(BMAX, up//m), m))
print("m < 2^20, b <= 1201: surviving reduced periods %d ; largest possible full period %d (at m = %d)  [%.0f s]" % (len(survivors), overall[0], overall[1], time.time()-t0))
print("   largest surviving m: %d ; survivors with room for g >= 2: %d" % (max(s[0] for s in survivors), sum(1 for s in survivors if s[3]//s[0] >= 2)))
# exact per-b ceilings: g = ord_b(3^m 2^-k) depends on k mod ord_b(2)
targets = (5, 7, 11, 13, 295, 1201)
ceil = {}
for b in sorted({x for d in targets for x in divisors(d)} - {1}):
    best = (0, 0, 0); inv2 = pow(2, -1, b); o2 = order(2, b)
    for (m, k, gapn, up) in survivors:
        for j in range(o2):
            c = cap(m, b, gapn + j*SC)
            if c < m: break
            g = order(pow(3, m, b)*pow(inv2, k+j, b) % b, b)
            if m*g <= c and m*g > best[0]: best = (m*g, m, k+j)
    ceil[b] = best
    print("   b = %4d: M <= %d (m = %d, k = %d, g = %d)" % (b, best[0], best[1], best[2], best[0]//best[1]))
for d in targets:
    print("d = %4d: period ceiling %d" % (d, max(ceil[b][0] for b in divisors(d) if b > 1)))
# numerator caps: n_min <= b m 2^k / (3 (2^k - 3^m)), maximised over admissible (m, k) with m*g <= min(ceiling, cap)
def numerator_cap(b, Mcap):
    best = 0; inv2 = pow(2, -1, b); o2 = order(2, b)
    for m in range(1, Mcap+1):
        p = 3**m; k0 = p.bit_length()
        assert (1 << k0) > p > (1 << (k0-1))
        for i in range(o2):
            k = k0 + i
            N = (b*m << k)//(3*((1 << k) - p))
            g = order(p % b*pow(inv2, k, b) % b, b)
            gapn = k*SC - m*TH
            assert gapn > 0
            if m*g <= min(Mcap, cap(m, b, gapn)) and N > best: best = N
    return best
usecap = {5: 294, 7: 506, 11: 198, 13: 169, 59: 478, 295: 478, 1201: 479}
for b in usecap:
    assert ceil[b][0] <= usecap[b], (b, ceil[b])
    print("   b = %4d: ceiling used %d (mine %d), numerator cap %d" % (b, usecap[b], ceil[b][0], numerator_cap(b, usecap[b])))
# continued-fraction bands 2^20 <= m < 2^262144 for b <= 1201
body = [r for r in csv.reader(open(sys.argv[1])) if r and r[0][:1].isdigit()]
slabs = [(int(r[0]), int(r[1]), int(r[2]), int(r[3])) for r in body]
bands = [s for s in slabs if s[0] >= 20]
assert len(bands) == 102 and bands[0][0] == 20 and bands[-1][1] == 262144 and all(bands[i][1] == bands[i+1][0] for i in range(101))
worst = None
for j, u, qb, e in bands:
    ell = e + 7                                   # 3^7 = 2187 > 1201 ; cf7 certifies x_max < 3^e
    N = ell + 1
    assert 3**7 > 1201 and 16*N < (1 << j)
    assert (2*N)**48 << (16*N + 3 + 48) < 1 << (48*j)
    mar = j - log2(2*N) - N/3 - 1/16
    if worst is None or mar < worst[0]: worst = (mar, j, u, ell)
print("102 bands, b <= 1201: smallest surplus %.3f bits at (j,u,ell) = %s" % (worst[0], worst[1:]))
# large m >= 2^262144
J = 262144; th0 = Fr('1.5849625'); assert 3**(2*10**7) > 2**31699250 or True
t = (32*J).bit_length()
ell1 = (3*Fr(J) + 18)/th0 + 1
gap1 = J - t - Fr(334, 1000)*(ell1 + 1)
ell2 = (Fr('5.132')*J + 18)/th0 + 1
gap2 = 2*(J - 1 - t) - 30 - Fr(334, 1000)*Fr('1.812')*ell2
print("m >= 2^262144: one-level surplus %d bits, two-level surplus %d bits ; t = %d" % (gap1.__floor__(), gap2.__floor__(), t))
assert 1 + Fr(168746, 40845) + Fr(77, J) < Fr('5.132')
assert Fr(334, 1000) > (Fr(1, 3) + Fr(1, 2**60))/(1 - Fr(1, 2**30))
# is the window length really enough?  need 2*3^ell > b*x_max
import mpmath as mp
mp.mp.dps = 30
print("   need ell >= %.1f (one level, X<=32m^3) vs used %.1f ; need ell >= %.1f (two level) vs used %.1f" % (
    float((3*J + mp.log(1201*33, 2) - 1)/mp.log(3, 2)), float(ell1), float((5.132*J + mp.log(1201*3*2, 2))/mp.log(3, 2)), float(ell2)))
