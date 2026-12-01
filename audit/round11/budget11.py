# Independent recomputation of the Track 11A information budget (formula (1)) in all three period ranges.
# My own enumeration of the 558 slopes and my own convergents for the 102 bands; nothing imported from the archive.
import mpmath as mp, math, sys
from math import gcd
mp.mp.dps = 60
th = mp.log(3, 2); ln2 = mp.log(2)
def HU(s): return float(mp.log(1 + s, 2) + s*mp.log(1 + 1/mp.mpf(s), 2))      # entropy cap of a nonnegative integer with mean <= s
print('quotient entropy caps: s=1/3 -> %.4f (claimed < 1.082), s=1/5 -> %.4f, s=1/6 -> %.4f (claimed < .8)' % (HU(mp.mpf(1)/3), HU(mp.mpf(1)/5), HU(mp.mpf(1)/6)))
CUT = 285820186
# ---- range 2^14 <= m < 2^20 : individual slopes
rows = []
thq = mp.mpf(th)
for m in range(2**14, 2**20):
    k = int(mp.floor(m*th)) + 1
    gap = k - m*th
    if gcd(k, m) != 1: continue
    # x_min <= m/(3 ln2 (k - m theta)); keep the row only if this does not contradict x_min > CUT (with ln2 > .69)
    if m/(mp.mpf('2.07')*gap) <= CUT: continue
    ell0 = 0
    while 2*mp.mpf(3)**ell0 <= m/(mp.mpf('.69')*gap): ell0 += 1
    rows.append((m, k, ell0))
print('surviving reduced slopes in [2^14, 2^20):', len(rows), '(claimed 558)')
def surplus(logm, N, H, q, r): return logm - math.log2(N + H + 2) - q - (r*N + 1)
w = min((surplus(math.log2(m), ell0 + 2, 64, 1.082, .314), m, ell0 + 2) for m, k, ell0 in rows)
print('   r=.314, quotient 1.082, H=64: minimum surplus %.4f bits at m=%d, N=%d (claimed .085)' % w)
w = min((surplus(math.log2(m), ell0 + 2, 64, .8, .32), m, ell0 + 2) for m, k, ell0 in rows)
print('   r=.32,  quotient .8,    H=64: minimum surplus %.4f bits at m=%d, N=%d (claimed .225)' % w)
# largest r each range could carry
def rmax(items, H, q):
    return min((lm - math.log2(N + H + 2) - q - 1)/N for lm, N in items)
print('   largest admissible r on this range: %.5f' % rmax([(math.log2(m), e + 2) for m, k, e in rows], 64, 1.082))
# ---- range 2^20 <= m < 2^262144 : continued-fraction bands (my own convergents of theta)
PREC = 600000
mp.mp.prec = PREC + 200
a = int(mp.floor(mp.log(3, 2)*mp.mpf(2)**PREC)); d = 1 << PREC
qs = []; q0, q1 = 1, 0; A, Bq = a, d
while q1.bit_length() <= 262200:
    t, r = divmod(A, Bq); A, Bq = Bq, r
    q0, q1 = q1, t*q1 + q0; qs.append(q1)
mp.mp.dps = 60
qbits = sorted(set(q.bit_length() for q in qs))
print('convergent denominators generated up to %d bits (%d convergents)' % (qs[-1].bit_length(), len(qs)))
bands = []; ok = True; last = 20
for line in open(sys.argv[1]):
    p = line.strip().split(',')
    if len(p) == 8 and p[0].isdigit():
        j, u, qb, ell = map(int, p[:4])
        assert j == last; last = u
        # a convergent with exactly qb bits and denominator > 2^u must exist; ell must satisfy 2*3^ell > 8*2^u*Q
        cands = [q for q in qs if q.bit_length() == qb and q > (1 << u)]
        good = bool(cands) and all(2*3**ell > 8*(1 << u)*q for q in cands[:1])
        # for m < 2^u < Q (Q a convergent denominator): |m theta - k| > 1/(2Q)
        ok &= good
        bands.append((j, u, qb, ell))
assert last == 262144
print('CF bands read: %d (claimed 102), contiguous 20 -> 262144; every band has a convergent of the recorded size with 2*3^ell > 8*2^u*Q: %s' % (len(bands), ok))
w = min((surplus(j, ell + 2, 64, 1.082, .314), j, ell + 2) for j, u, qb, ell in bands)
print('   r=.314, quotient 1.082, H=64: minimum surplus %.4f bits at j=%d, N=%d (claimed 1.255)' % w)
print('   largest admissible r on this range: %.5f' % rmax([(j, e + 2) for j, u, qb, e in bands], 64, 1.082))
# ---- tail j >= 262144
def tail(j, P, r, H=16384, q=.8):
    ell = math.ceil(P*(j + 1)/1.5849625) + 1; N = ell + 1
    return j - math.log2(N + H + 2) - q - (r*N + 1), N
for P, r, name in ((5.132, .3086, 'old form'), (5.132, .3088, 'old form'), (5.11419, .30988, 'new form')):
    s, N = tail(262144, P, r)
    print('tail %s: P=%.5f r=%.5f: surplus at j=262144: %.3f bits (N=%d, N+16386 < 4j: %s)' % (name, P, r, s, N, N + 16386 < 4*262144))
# monotonicity of the new tail margin and the E U < 1/6 requirement
vals = [tail(j, 5.11419, .30988)[0] for j in (262144, 262145, 300000, 10**6, 2**25, 2**40)]
print('   new-form tail surplus at j = 262144, 262145, 3e5, 1e6, 2^25, 2^40:', ['%.2f' % v for v in vals])
j = 262144; ell = math.ceil(5.11419*(j + 1)/1.5849625) + 1
lhs = ell*float(th) + 1                    # log2 W = 1 + ell*theta
rhs = 5.11418*(j + 1) + math.log2(3/(3*math.log(4/3))) + math.log2(6)     # log2(6 * m hbar/(3 Lambda)) with hbar<=3, m<2^(j+1)
print('   W > 6*xbar at j=262144: log2 W = %.2f vs %.2f (spare %.2f bits)' % (lhs, rhs, lhs - rhs))
print('   largest r the new tail carries at j=262144 with 0 spare bits: %.6f ; theta/5.11419 = %.6f' % ((j - math.log2(tail(j, 5.11419, 0)[1] + 16386) - 1.8)/tail(j, 5.11419, 0)[1], float(th)/5.11419))
# ---- bootstrap and final constants
for A_, L_, mu, extra in ((.0831, .1234, 168746/40845, 73/14), (.08355, .12394, 4.11418, 1/14)):
    v = 10.0
    assert 1.45 + A_ + L_*v <= 2**(v/2) and L_ < math.log(2)/2*2**(v/2)
    rhs10 = mu + extra + v/28
    print('bootstrap (A=%.5f, L=%.5f): at v=10 the bound gives v <= %.3f < 10 ; hbar <= %.3f < 3' % (A_, L_, rhs10, 1.45 + A_ + 10*L_))
for H, r, A_, L_ in ((64, .314, .08355, .12394), (16384, .30988, .08355, .12394), (16384, .30988, .0835, .1238), (16384, .3088, .0831, .1234), (64, .314, .0831, .1234)):
    lam = 2.5*2**(1/H)
    print('H=%5d r=%.5f (A,L)=(%.5f,%.5f): slack per site in millionths: intercept %.1f, slope %.1f' % (H, r, A_, L_, (r - .100970 - lam*A_)*1e6, (r - lam*L_)*1e6))
