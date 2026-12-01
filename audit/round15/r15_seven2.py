# Round 15, 7x+1 cycles: my own finite certificate (span <= 2, reduced m < 2^2048), sparse constants and controls.
from fractions import Fraction as Fr
from math import gcd, ceil, floor, log2, log
import mpmath as mp, time, itertools, random
t0 = time.time()
mp.mp.prec = 6000
TH = mp.log(7, 2); SC = 1 << 5200; TLO = int(mp.floor(TH*SC)); THI = TLO + 1
def step(x):
    v = 7*x + 1; d = (v & -v).bit_length() - 1
    return v >> d, d
def length(n):                  # least i with 7^i > n
    i = 0; q = 1
    while q <= n: i += 1; q *= 7
    return i
# (i) tiny periods m < 128 under mean h <= 16
cap = Mmax = 0
for m in range(1, 128):
    v = 7**m; A = 1 << v.bit_length()
    cap = max(cap, m*A//(7*(A - v))); Mmax = max(Mmax, 16*m*A//(7*(A - v)))
found = []
for z in range(1, cap + 1, 2):
    x = z
    for i in range(1, Mmax + 1):
        x, d = step(x)
        if x < z or x > Mmax**2: break
        if x == z: found.append((z, i)); break
print('(i) m < 128: caps (min, period, max) = (%d, %d, %d) (claimed 618, 9893, 97871449); returns found: %s' % (cap, Mmax, Mmax**2, found))
# (ii) 2 <= m < 2^128, span <= 2
def row_ok(m, k):
    gap_hi = k*SC - m*TLO; gap_lo = k*SC - m*THI           # gap in (gap_lo, gap_hi)/SC
    if gap_lo <= 0 or k >= 3*m or gcd(k, m) != 1: return None
    capm = m*SC//gap_lo                                     # upper bound for m/(k - m theta)
    if capm < m: return None
    ell = length(capm)
    if (ell + 1) << ell < m: return None
    return capm
rows = []
SC2 = 1 << 200; TLO2 = TLO >> 5000; THI2 = TLO2 + 1
for m in range(2, 1 << 24):
    k = m*TLO2//SC2 + 1
    gap_lo = k*SC2 - m*THI2
    if gap_lo <= 0: continue
    if (m << 200) < m*gap_lo: continue                      # cap = floor(m/gap) < m
    c = row_ok(m, k)
    if c is not None: rows.append((m, k, c))
nsmall = len(rows)
# convergents from above for m >= 2^20 (Legendre applies: checked below)
p0, q0, p1, q1 = 1, 0, int(mp.floor(TH)), 1; num, den = TLO - int(mp.floor(TH))*SC, SC
while q1.bit_length() <= 129:
    a = den//num; num, den = den - a*num, num
    p0, q0, p1, q1 = p1, q1, a*p1 + p0, a*q1 + q0
    if (1 << 24) <= q1 < (1 << 128):
        c = row_ok(q1, p1)
        if c is not None: rows.append((q1, p1, c))
# Legendre check: any candidate with m >= 2^20 has gap < 1/(2m)
for j in range(24, 128):
    s = 1 << j; ell = 0
    while (ell + 2) << (ell + 1) < s: ell += 1              # largest ell with (ell+1) 2^ell < s
    # a candidate in [s, 2s) needs cap >= 7^(length-1) with (length+1) 2^length >= m >= s, so length > ell and cap >= 7^ell
    assert 2*(2*s)**2 < 7**ell, j                           # gap <= m/7^ell < 2s/7^ell < 1/(2*2s) <= 1/(2m)
print('(ii) candidate rows with 2 <= m < 2^128: %d (%d below 2^24 by exhaustion, %d convergents above) (claimed 31)' % (len(rows), nsmall, len(rows) - nsmall))
def cells_exclude(m, k, capm):
    for ell in range(1, length(capm) + 1):
        cuts = sorted({0, m} | {(-t*k) % m for t in range(ell + 1)})
        for a, z in zip(cuts, cuts[1:]):
            v = z - a; diam = 3*m//14 + -(-7*capm*(v - 1)//(10*m))
            if v > (1 << ell)*(1 + diam//7**ell): return True
    return False
surv = [r for r in rows if not cells_exclude(*r)]
starts = 0; sols = []
for m, k, capm in surv:
    ell = length(capm); mod = 7**ell; res = {0}; shift = 1
    for t in range(ell):
        i = ((ell - t)*k) % m; d = (k + (i - k) % m - i)//m
        vals = (1,) if i == 0 else (1, 2)
        res = {(7*x + c*shift) % mod for x in res for c in vals}; shift = (shift << d) % mod
    inv = pow(shift, -1, mod)
    for value in res:
        x0 = (value*inv) % mod
        if 0 < x0 <= capm and x0 & 1:
            starts += 1; x = x0; H = 0
            for i in range(1, m + 1):
                x, d = step(x); H += m*d - k
                if H < 0 or H > 2*m or x > capm: break
                if x == x0:
                    if i == m and H == 0: sols.append((x0, m, k))
                    break
print('     rows surviving the clock-cell test: %d (claimed 4): %s ; root starts tested %d (claimed 40); cycles found: %s ; largest surviving period %d (claimed 571)' % (len(surv), [(m, k) for m, k, c in surv], starts, sols, max(m for m, k, c in surv)))
# (iii) bands 2^128 .. 2^2048 with my own convergents (ratio 13/12)
qs = []; p0, q0, p1, q1 = 1, 0, int(mp.floor(TH)), 1; num, den = TLO - int(mp.floor(TH))*SC, SC
while q1.bit_length() <= 2600:
    a = den//num; num, den = den - a*num, num
    p0, q0, p1, q1 = p1, q1, a*p1 + p0, a*q1 + q0; qs.append(q1)
j = 128; nb = 0; minsur = 10**9
while j < 2048:
    u = min(2048, j + max(1, j//12)); Q = next(q for q in qs if q > (1 << u))
    capm = 14*Q << u; ell = length(capm)
    assert (ell + 1) << ell < 1 << j
    minsur = min(minsur, j - ell - (ell + 1).bit_length()); nb += 1; j = u
print('(iii) 2^128 <= m < 2^2048: %d bands with my own convergent denominators, (ell+1) 2^ell < 2^j in all; least surplus %d bits (their 57 bands: 19)' % (nb, minsur))
# the long tables: metadata conditions
for nm in ('cf_bands.txt', 'cf_extension.txt'):
    pass
# (iv) sparse constants
mp.mp.dps = 40
p = mp.mpf('117.897'); J = 2**22
assert p >= 1 + mp.mpf('116.847110') + (206737 + 2*mp.mpf('116.847110') + 2)/J
print('(iv) height power: 1 + mu + (K + 2 mu + 2)/2^22 = %s <= 117.897' % mp.nstr(1 + mp.mpf('116.847110') + (206737 + 2*mp.mpf('116.847110') + 2)/J, 10))
nmax = p*J/mp.mpf('2.80735') + 3; r = (J - mp.log(nmax + 258, 2) - 2)/nmax
print('     tail information rate r = %s (claimed .0238117)' % mp.nstr(r, 9))
cref = 3 - mp.log(7, 2)
def pressure(z, L, t):
    if z == 1: return mp.log(1 + t, 2)
    DEN = 10**17; c = int(mp.floor(cref*DEN))
    cuts = sorted({0, DEN} | {(-i*c) % DEN for i in range(L)})
    acc = mp.mpf(0)
    for left, right in zip(cuts, cuts[1:]):
        v = [mp.mpf(1)] + [t]*z; i = (left + right)/2.0
        ph = (left + right)//2
        for _ in range(1, L):
            ph += c; d = 2 if ph >= DEN else 3; ph %= DEN
            v = [(t if y else 1)*sum(v[:y + d]) for y in range(z + 1)]
        acc += (right - left)*mp.log(sum(v), 2)
    seam = mp.log(1/(1 - z*t), 2)
    return acc/(L*DEN) + 4*(mp.mpf(2)**-64 + L*(4*mp.mpf(2)**-64 + mp.mpf(2)/DEN))*seam
claims = {1: (2332, 9), 2: (2126, 10), 3: (2125, 10)}
for z in (1, 2, 3):
    best = max(((r - pressure(z, 128, mp.mpf(2)**-ex))/ex, ex) for ex in (8, 9, 10, 11))
    print('     z = %d: best alpha = %s at t = 2^-%d (claimed .%06d at 2^-%d); hbar <= 1.45 + 2(2^z - 1) alpha = %.4f < 16' % (z, mp.nstr(best[0], 7), best[1], claims[z][0], claims[z][1], 1.45 + 2*(2**z - 1)*float(best[0])))
cN = sum(mp.log(1 + t_ + t_**3/(1 - t_**4), 2) for t_ in (mp.mpf(2)**(-7*mp.mpf(2)**(mp.mpf(i)/256)) for i in range(256)))/256 + mp.mpf(2)**-32
fac = mp.mpf('1.00272'); assert fac**256 > 2
print('     unrestricted: c = %s, A = (r - c)/(7*1.00272) = %s (claimed .002986), B = r/(7*1.00272) = %s (claimed .003392); bootstrap 255 + 300/8 = %.1f < 300' % (mp.nstr(cN, 8), mp.nstr((r - cN)/(7*fac), 7), mp.nstr(r/(7*fac), 7), 255 + 300/8))
# brute-force legality transfer check on short windows
okb = 0
for clocks in itertools.product((2, 3), repeat=3):
    for z in (2, 3):
        t = Fr(1, 16); w = [Fr(1)] + [t]*z
        for d in clocks: w = [(t if u else 1)*sum(w[:u + d]) for u in range(z + 1)]
        Zb = sum(t**sum(u > 0 for u in seq) for seq in itertools.product(range(z + 1), repeat=4) if all(d + v - u >= 1 for d, u, v in zip(clocks, seq, seq[1:])))
        assert Zb == sum(w); okb += 1
print('     transfer recursion equals brute-force legal-word sums on %d clock words' % okb)
# (v) rational controls
for x0, word in ((Fr(227, 4661), (1, 3, 3, 7)), (Fr(1, 463), (1, 2, 3, 12)), (Fr(3, 5), (1, 5))):
    x = x0; ok = True
    for w in word:
        y = 7*x + 1; n = y.numerator; d = (n & -n).bit_length() - 1
        ok &= (d == w); x = y/2**w
    M = len(word); K = sum(word); g = gcd(M, K); ks = [0]
    for w in word: ks.append(ks[-1] + w)
    H = [M*t - jj*K for jj, t in enumerate(ks[:-1])]; span = Fr(max(H) - min(H), M)
    b = x0.denominator; m, k = M//g, K//g; unit = pow(7, m, b)*pow(pow(2, k, b), -1, b) % b; o = 1; v = unit
    while v != 1: v = v*unit % b; o += 1
    print('(v) rational control %s: word %s closes: %s, M = %d, K = %d, gcd %d, span %s, order of 7^m 2^-k mod %d = %d' % (x0, word, ok and x == x0, M, K, g, span, b, o))
print('[%.0f s]' % (time.time() - t0))
