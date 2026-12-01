# Round 15, signed 3x-1 cycles: my own recomputation of the finite certificate numbers and the tail constants.
from fractions import Fraction as Fr
from math import gcd, ceil, floor, log2
import mpmath as mp, sys, time
mp.mp.dps = 80
t0 = time.time()
# --- S1: cap for reduced m < 2^14
best = (0, 0, 0); p = 1
for m in range(1, 1 << 14):
    p *= 3; k0 = p.bit_length() - 1                       # 2^k0 <= 3^m < 2^(k0+1)
    assert (1 << k0) < p
    v = (m*p//3)//(p - (1 << k0))                         # floor(m 3^(m-1) / (3^m - 2^k0))
    v2 = (m*p)//(3*(p - (1 << k0)))
    assert v == v2
    if v > best[0]: best = (v, m, k0)
print('S1: max over 1 <= m < 2^14 of floor(m 3^(m-1)/(3^m - 2^k0)) = %d at (m, k0) = (%d, %d)  (claimed 212,968,215 at (16266, 25781))' % best)
# direct check of the inequality x_min <= 1/(3 - 2^(k/m)) <= m 3^(m-1)/(3^m - 2^k) on the known cycles
for word in ([1], [1, 2], [1, 1, 1, 2, 1, 1, 4]):
    M = len(word); K = sum(word); g = gcd(M, K); m, k = M//g, K//g
    # recover the cycle from the word: x = sum 3^(M-1-j) 2^(K_j) / (3^M - 2^K) with sign convention of 3x-1
    Ks = [0]
    for w in word: Ks.append(Ks[-1] + w)
    num = sum(3**(M - 1 - j)*2**Ks[j] for j in range(M)); den = 3**M - 2**K
    x0 = Fr(num, den); xs = [x0]; x = x0
    for w in word:
        x = (3*x - 1)/2**w; xs.append(x)
    assert xs[-1] == x0 and all(v.denominator == 1 for v in xs)
    xmin = min(xs); bound = 1/(3 - mp.mpf(2)**(mp.mpf(k)/m)) if k*1.0/m < 1.58496 else mp.inf
    print('   word %s: cycle %s, x_min = %s, 1/(3 - 2^(k/m)) = %s' % (word, [int(v) for v in xs[:-1]], xmin, mp.nstr(bound, 8)))
# --- S3: individual rows 2^14 <= m < 2^20 on the negative side
SC = 1 << 220; TH = int(mp.floor(mp.log(3, 2)*SC)); mp.mp.dps = 80
assert mp.mpf(TH)/SC < mp.log(3, 2) < mp.mpf(TH + 1)/SC
Hmin = 1_500_000_000
def l2lo(x): return mp.log(x, 2) - mp.mpf(10)**-40
def l2hi(x): return mp.log(x, 2) + mp.mpf(10)**-40
rows = 0; strong = 0; rec = (0, 0, 0); b32 = (10**9, 0); b314 = (10**9, 0)
for m in range(1 << 14, 1 << 20):
    k = m*TH//SC                                           # floor(m theta); m theta is irrational
    if gcd(k, m) > 1: continue
    gap = m*TH - k*SC                                      # lower bound of (m theta - k) SC, > 0
    if gap <= 0: gap = 1
    if 100*m*SC <= 207*Hmin*gap: continue                  # x_min < m/(2.07 gap) <= H: excluded by the minimum test
    rows += 1
    ell = 0; c = 2*69*gap
    while c <= 100*m*SC: c *= 3; ell += 1                  # least ell with 2*3^ell > 100 m /(69 gap)
    rec = max(rec, (ell, m, k)); N = ell + 1
    assert 16*N < m
    # width test log2 m <= log2(2N) + N(beta + 1/m) must FAIL, beta = .44
    lhs = l2lo(m); rhs = l2hi(2*N) + N*(mp.mpf(44)/100 + mp.mpf(1)/m)
    if not lhs > rhs: strong += 1
    N2 = ell + 2
    s32 = l2lo(m) - l2hi(N2 + 66) - mp.mpf('.8') - mp.mpf('.32')*N2 - 1
    s314 = l2lo(m) - l2hi(N2 + 66) - mp.mpf('1.082') - mp.mpf('.314')*N2 - 1
    if s32 < b32[0]: b32 = (s32, m)
    if s314 < b314[0]: b314 = (s314, m)
print('S3: rows with 2^14 <= m < 2^20, k = floor(m log2 3), gcd 1, surviving the minimum filter: %d (claimed 107); rows where the simple width inequality does not already fail: %d (claimed 0); largest (ell, m, k) = %s (claimed (24, 873350, 1384227))' % (rows, strong, rec))
print('    least budget surpluses: .32 budget %s bits at m = %d (claimed .790968 at 111202) ; .314 budget %s bits at m = %d (claimed .652968 at 111202)  [%.0f s]' % (mp.nstr(b32[0], 7), b32[1], mp.nstr(b314[0], 7), b314[1], time.time() - t0))
# --- S4: bands (data identical to the Round 13 tables I verified with my own convergents); re-evaluate the signed inequalities
last = 20; nb = 0; m32 = (10**9, 0); m314 = (10**9, 0)
for line in open(sys.argv[1] + '/signed/short-band-data.txt').read().splitlines():
    if not line or not line[0].isdigit(): continue
    j, u, qb, ell, _ = line.split(','); j, u, qb, ell = map(int, (j, u, qb, ell))
    if j < 20: continue
    assert j == last; last = u; nb += 1; N = ell + 1
    assert 2*3**ell > 8*(1 << u)*(1 << (qb - 1)) and 16*N < (1 << j)  # necessary for 2*3^ell > 8*2^u*Q; existence of the convergent was checked in band13.py
    assert j > l2hi(2*N) + N*(mp.mpf(44)/100 + mp.mpf(2)**(-j))         # the width inequality fails on the whole band
    N2 = ell + 2
    s32 = j - l2hi(N2 + 66) - mp.mpf('.8') - mp.mpf('.32')*N2 - 1; s314 = j - l2hi(N2 + 66) - mp.mpf('1.082') - mp.mpf('.314')*N2 - 1
    if s32 < m32[0]: m32 = (s32, j)
    if s314 < m314[0]: m314 = (s314, j)
print('S4: %d medium bands to 2^%d: width inequality refuted on all; least budget surpluses %s (.32) and %s (.314) bits at j = %d, %d (claimed 1.345290, 1.255290 at j = 20)' % (nb, last, mp.nstr(m32[0], 7), mp.nstr(m314[0], 7), m32[1], m314[1]))
marg = 10**12; nl = 0
for line in open(sys.argv[1] + '/signed/long-band-data.txt').read().splitlines()[1:]:
    j, u, qb, ell, _ = map(int, line.split()); assert j == last; last = u; nl += 1; N = ell + 1
    assert ell*mp.log(3, 2) + 1 > u + qb + 3 - 1
    sur = j - (l2hi(2*N) + N*(mp.mpf(44)/100 + mp.mpf(2)**(-j))); marg = min(marg, sur)
print('    %d long bands to 2^%d: least surplus of log2 m over log2(2N) + N(.44 + 1/m): %s bits (their integer bound 43,029)' % (nl, last, mp.nstr(marg, 9)))
# --- S5: sparse rates
cm = mp.mpf('.4150374993') - mp.mpf(2)/10**9
t = mp.mpf(9)/80; al = mp.mpf('.0687')
r2 = mp.log(1 + t, 2) - cm*mp.log((1 + t)**2/(1 + t + t*t), 2) + al*mp.log(1/t, 2)
print('S5: binary marks, t = 9/80, alpha = .0687: rate %s (claimed < .313287; available .31353 tail / .314 finite); hbar <= 1.45 + 2 alpha = %.4f < 3' % (mp.nstr(r2, 9), 1.45 + 2*.0687))
# brute-force check of the exact partition formula on short windows
import itertools
def Zbrute(ds, tt):
    n = len(ds) + 1; tot = 0
    for w in itertools.product((0, 1), repeat=n):
        if all(d + w[i + 1] - w[i] >= 1 for i, d in enumerate(ds)): tot += tt**sum(w)
    return tot
import random
rng = random.Random(15); okf = 0
for trial in range(200):
    x = rng.random(); c = float(cm) + rng.random()*4e-9; n = rng.randint(2, 12)
    ds = [2 - int(((x + i*c) % 1) + c >= 1) for i in range(n - 1)]
    assert all(not (ds[i] == 1 and ds[i + 1] == 1) for i in range(len(ds) - 1))
    tt = 9/80; zf = (1 + tt)**n*((1 + tt + tt*tt)/(1 + tt)**2)**ds.count(1)
    assert abs(Zbrute(ds, tt) - zf) < 1e-12; okf += 1
print('    exact formula Z = (1+t)^N [(1+t+t^2)/(1+t)^2]^(#d=1 edges) confirmed by brute force on %d random windows' % okf)
# ternary: 512-site exact phase-integrated partition function at the reference clock
a, b = 21, 200; L = 512; DEN = 10**10; CR = 4150374993
cuts = sorted({(-(i + 1)*CR) % DEN for i in range(L - 1)} | {0, DEN})
tot = mp.mpf(0)
for lo, hi in zip(cuts, cuts[1:]):
    x2 = lo + hi; vec = [b, a, a]
    for i in range(L - 1):
        ph2 = (x2 + 2*i*CR) % (2*DEN); d = 1 if ph2 + 2*CR >= 2*DEN else 2
        new = []
        for u in range(3):
            sm = sum(vec[v] for v in range(3) if v < u + d)
            new.append((b if u == 0 else a)*sm)
        vec = new
    tot += mp.mpf(hi - lo)/DEN*(mp.log(sum(vec), 2) - L*mp.log(b, 2))
tt = mp.mpf(a)/b; s = -mp.log(1 - 2*tt, 2); al3 = mp.mpf('.06745')
r3 = tot/L + 4*s*(mp.mpf(2)**-14 + 513*mp.mpf(2)/10**9) + al3*mp.log(1/tt, 2)
print('    ternary marks, t = 21/200, alpha = .06745: F_ref/512 = %s, repair s = %s, rate %s (claimed < .313354); hbar <= 1.45 + 6 alpha = %.4f < 3  [%.0f s]' % (mp.nstr(tot/L, 9), mp.nstr(s, 6), mp.nstr(r3, 9), 1.45 + 6*.06745, time.time() - t0))
# how far could alpha go with these trial weights?
print('    largest alpha passing against .31353: binary %.5f, ternary %.5f' % (float((mp.mpf('.31353') - (r2 - al*mp.log(1/t, 2)))/mp.log(1/t, 2)), float((mp.mpf('.31353') - (r3 - al3*mp.log(1/tt, 2)))/mp.log(1/tt, 2))))
# --- S6: unbounded-height comparisons (same affine tests as Round 14, with the signed budgets)
for (A, Lc) in ((Fr('.08501'), Fr('.12388')), (Fr('.08428'), Fr('.12423'))):
    def gap(rate, guard, v): return rate*(1 + v) - Fr('.100970') - Fr(5, 2)*guard*(A + Lc*v)
    g1 = [gap(Fr('.32'), Fr('1.011'), Fr(v)) for v in (0, Fr('2.1'))]; g2 = [gap(Fr('.314'), Fr('1.011'), Fr(v)) for v in (Fr('2.1'), 10)]; g3 = [gap(Fr('.31353'), Fr('1.000043'), Fr(v)) for v in (0, 10)]
    print('S6: (A, L) = (%s, %s): gaps .32 on [0,2.1]: %.2e, %.2e ; .314 on [2.1,10]: %.2e, %.2e ; tail .31353 on [0,10]: %.2e, %.2e ; hbar at 2.1: %.6f ; bootstrap: 4.054323765 + (1 + 10/2)/14 = %.4f < 10' %
          (A, Lc, *[float(x) for x in g1 + g2 + g3], float(Fr('1.45') + A + Fr('2.1')*Lc), 4.054323765 + 6/14))
    assert min(g1 + g2 + g3) > 0
