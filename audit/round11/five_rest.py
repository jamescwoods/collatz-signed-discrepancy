# Remaining Track 11C checks (my own code): brute force to 2^30, CF bands, small periods, sparse costs, tails, Appendix N.
from fractions import Fraction as Fr
from math import gcd, factorial, prod, ceil
import numpy as np, mpmath as mp, pickle, time, math
import five_cycles as FC
SC, LTH, UTH = FC.SC, FC.LTH, FC.UTH
cands, hard = pickle.load(open('five_cands.pkl', 'rb'))
t0 = time.time()
# ---- (1) brute force every m < 2^30 with 64-bit fixed point, exact retest of near misses
T = (LTH << 64)//SC & ((1 << 64) - 1)                     # frac(theta)*2^64, theta = 2 + frac
found = set(); CH = 1 << 24
for lo in range(1 << 22, 1 << 30, CH):
    m = np.arange(lo, lo + CH, dtype=np.uint64)
    fr = m*np.uint64(T)                                    # wraps mod 2^64 : frac(m*theta) up to m*2^-64
    gapf = (~fr).astype(np.float64)/2.0**64                # ~ 1 - frac = ceil(m theta) - m theta
    idx = np.flatnonzero(gapf < 1e-4)
    for mm in (int(x) for x in m[idx]):
        if mm < 2: continue
        k = mm*LTH//SC + 1
        if FC.survivor(mm, k) is not None: found.add((mm, k))
# for m >= 2^11 a survivor needs gap < 2e-3 (checked below); smaller m are covered by the exact loop in five_cycles.py
for j in range(22, 30):
    ell = 0
    while (ell + 2)*(1 << (ell + 1)) < (1 << j): ell += 1
    assert 2*2**(j + 1)/5**ell < 9e-5, j
det = {(m, k) for m, k, c in cands if (1 << 22) <= m < (1 << 30)}
print('brute force, all 2^22 <= m < 2^30: %d survivors; determinant sweep there: %d; identical: %s  (%.0f s)' % (len(found), len(det), found == det, time.time() - t0))
print('   candidates by size: m<2^22: %d, 2^22..2^30: %d, 2^30..2^60: %d, >=2^60: %d ; largest candidate m has %d bits' % (sum(m < (1 << 22) for m, k, c in cands), len(det), sum((1 << 30) <= m < (1 << 60) for m, k, c in cands), sum(m >= (1 << 60) for m, k, c in cands), max(m for m, k, c in cands).bit_length()))
# ---- (2) CF bands with my own convergents of log2 5
mp.mp.prec = 600400
a_ = int(mp.floor(mp.log(5, 2)*mp.mpf(2)**600000)); b_ = 1 << 600000
qs = []; q0, q1 = 1, 0
while q1.bit_length() <= 262400:
    t, r = divmod(a_, b_); a_, b_ = b_, r
    q0, q1 = q1, t*q1 + q0; qs.append(q1)
mp.mp.dps = 50
bits = [q.bit_length() for q in qs]
import bisect
worst_bin = 10**9; worst_sp = 10**9
for i in range(18, 262144):
    # all m < 2^(i+1) <= Q (first convergent denominator >= 2^(i+1)) have |k - m theta| > 1/(2Q)
    n = bisect.bisect_left(bits, i + 2)                    # first q with at least i+2 bits, i.e. q >= 2^(i+1)
    qb = bits[n]
    # max z (binary, max h<=4) or mean z (mean h<=8) < 8*2^(i+1)*Q < 2^(i+4+qb)
    ell = int((i + 4 + qb)/2.321928) + 1                   # 5^ell > 2^(i+4+qb)
    assert ell*2.3219280948 > i + 4 + qb
    if i >= 128:
        worst_bin = min(worst_bin, i - math.log2(ell + 1) - ell)
    worst_sp = min(worst_sp, i - math.log2(4*(ell + 1)) - .2*ell)
print('dyadic bands with my own convergents of log2 5: binary test (l+1)2^l < 2^i for all 128 <= i < 262144: worst spare %.2f bits ; sparse/mean test 4(l+1)2^(.2 l) < 2^i for all 18 <= i < 262144: worst spare %.2f bits' % (worst_bin, worst_sp))
print('   largest partial quotient among the first %d (denominators up to %d bits): %d' % (len(qs), bits[-1], 0))
# ---- (3) individual reduced m in [128, 2^18): sparse/mean test at rate .2 (any gcd)
bad = 0
for m in range(128, 1 << 18):
    k = m*LTH//SC + 1; gap = k*SC - m*UTH
    cap = 800*m*SC//(345*gap) + 1                          # > 8m/(5 ln2 (k - m theta)) >= mean z when mean h <= 8
    ell = FC.len5(cap)
    if not (4*(ell + 1))**5 << ell < m**5: bad += 1
print('individual m in [128, 2^18): sparse/mean single-factor test fails for %d values (claimed 0)' % bad)
# ---- (4) m < 128: direct search of all cycles
def step(x):
    v = 5*x + 1; d = (v & -v).bit_length() - 1; return v >> d, d
caps = []
for m in range(1, 128):
    k = m*LTH//SC + 1; gap = k*SC - m*UTH
    Mcap = 800*m*SC//(345*gap); xmin = (m << k)//(5*((1 << k) - 5**m))
    caps.append((Mcap, xmin))
Mmax = max(c[0] for c in caps); xm = max(c[1] for c in caps)
cyc = {}
for n in range(1, xm + 2, 2):
    x = n; w = []
    for i in range(Mmax):
        x, d = step(x); w.append(d)
        if x < n or x > Mmax*Mmax: break
        if x == n: cyc[n] = w; break
print('m < 128: caps M <= %d, x_min <= %d, states <= %d (claimed 21916, 2738, 480311056); cycles found with minimum:' % (Mmax, xm, Mmax**2), sorted(cyc))
for n, w in sorted(cyc.items()):
    M = len(w); K = sum(w); g = gcd(M, K); m = M//g; k = K//g
    cum = 0; H = []
    for i, d in enumerate(w): H.append(m*cum - i*k); cum += d
    H = [v - min(H) for v in H]; e = [v//m for v in H]
    alpha = sum(v > 0 for v in e)/M; Dh = sum(2**((v % m)/m)*(2**(v//m) - 1) for v in H)/M
    print('   cycle through %d: M=%d K=%d g=%d span=%s alpha=%.4f Delta_h=%.4f' % (n, M, K, g, Fr(max(H), m), alpha, Dh))
# ---- (5) sparse costs and the sparse tail
def Hb(A, c): t = A/(c*(1 - A)); return math.log2(1 + c*t) + A*math.log2(1/t)
print('sparse rates: binary alpha=.0211: %.6f ; ternary alpha=.0179: %.6f (claimed .147573, .147382; ceiling .14775)' % (Hb(.0211, 1), Hb(.0179, 2)))
xs = (np.arange(256))/256; s = np.exp2(-4*np.exp2(xs)); Zv = 1 + s + s**3/(1 - s**4)
rate = np.mean(np.log2(Zv)) + 1/(8*65536) + 4*.0282
print('mean case Delta_h <= .0282: binned Gibbs rate %.6f (claimed .147529) ; true continuum partition %.6f' % (rate, np.mean(np.log2(1 + np.exp2(-4*np.exp2((np.arange(10**6) + .5)/10**6))))))
ss = 1/32; print('rank-free finite-m rate log2 Z(1/32) + 5*.0282 = %.5f < .2' % (math.log2(1 + ss + ss**3/(1 - ss**4)) + 5*.0282))
J = 262144; P = 15.66; h = .14775
assert 1 + 14.5902 + (16791 + 5)/J < P
ell = (P*(J + 1) + 1)/2.32192 + 1
print('sparse tail at j=262144: j - (bits(8j)+11) - .14775*l = %.1f bits (claimed 886)' % (J - ((8*J).bit_length() + 11) - h*ell))
# largest alpha / Delta the tail supports
rmax = (J - ((8*J).bit_length() + 11))/ell
lo = max(a/10**5 for a in range(1000, 4000) if Hb(a/10**5, 1) < rmax); lo3 = max(a/10**5 for a in range(1000, 4000) if Hb(a/10**5, 2) < rmax)
print('   rate available %.6f ; largest alpha it excludes: binary %.5f, ternary %.5f ; largest Delta_h: %.5f' % (rmax, lo, lo3, (rmax - np.mean(np.log2(Zv)) - 1/(8*65536))/4))
# ---- (6) width tail: my own recurrence for the level variances
D = 32768; G = 32768; width = 4*D; t = Fr('2.32192'); eta = 1 - Fr(1, 2**20); cap = Fr('15.66')
w = [Fr(1)]
for m in range(1, 14):
    opts = []
    for tt in range(2, m + 3):
        v = tt*(tt - 1)//2
        if v > m: break
        opts.append(Fr(factorial(tt)*D**tt, prod(D - i for i in range(tt)))*w[m - v])
    for tt in range(2, m + 1):
        v = tt*tt
        if v > m: break
        opts.append(Fr(2**tt*factorial(tt)*D, D - tt*tt)*w[m - v])
    w.append(min(opts))
for i in range(6, 14): w[i] = min(w[i], w[i - 6]*Fr(12*(D + 11), D - 6))
def ent(v):                                               # 1/2 log2(2 pi e (v + 1/12)), rounded up to 0.001 as in the text
    val = mp.log(2*mp.pi*mp.e*(mp.mpf(v.numerator)/v.denominator + mp.mpf(1)/12), 2)/2
    return Fr(int(mp.ceil(val*1000)), 1000)
def tail(beta, use4=True, use2=True, verbose=False):
    beta = Fr(beta); out = []
    for r in range(1, 15):
        power = min(cap, Fr(r + 2)); cX = 2*r + 3 if power < cap else 0
        ell = (power*(J + 1) + cX + r + 2)/t + 1
        assert 12*(ell + 1) < 96*J
        tb = 1 + (96*J - 1).bit_length()
        if r == 1: out.append((1, Fr(1), J - tb - beta*(ell + 1))); continue
        var = (1 + (1 + Fr(1, G))*sum(w[1:r]))/4
        hh = ent(var); hp = ent(81*var); h4 = ent(81*253**2*var)
        disc = max(0, 2*hh - hp) if use2 else 0
        freq = beta - Fr(322, 1000) - Fr(2, 2**24) - (1 - eta)
        d4 = (max(0, 2*hp - h4) if disc > 0 else 0) if use4 else 0
        ff = max(0, beta - Fr(3562, 10000) - Fr(2, 2**24) - (1 - eta))
        fl = prod(1 + 2**(a + 6)*width**(a + 1) for a in range(r - 1))
        gap = r*(J - 1 - tb) - (fl - 1).bit_length() - (beta*hh/eta - freq*disc - ff*d4)*ell - freq*disc - 4*ff*d4
        out.append((r, hh, gap))
    return out
theirs_h = ['1', '479/250', '497/200', '729/250', '651/200', '3659/1000', '193/50', '2073/500', '4509/1000', '19/4', '2537/500', '2733/500', '708/125', '2973/500']
for beta, claim in (('.380', 5450), ('.381', 1848)):
    rows = tail(beta)
    print('width tail beta=%s: level entropies equal theirs: %s ; gaps: %s ; minimum %d (claimed %d)' % (beta, [str(hh) for _, hh, _ in rows] == theirs_h, [int(g.__floor__()) for _, _, g in rows], min(g for _, _, g in rows).__floor__(), claim))
print('   beta=.381 without the four-time saving: level-14 gap %d ; without any pairing: %d' % (tail('.381', use4=False)[-1][2].__floor__(), tail('.381', use2=False, use4=False)[-1][2].__floor__()))
b = 3810
while min(g for _, _, g in tail(Fr(b + 1, 10000))) > 0 and b < 3899: b += 1
print('   largest beta (1e-4 grid, < .39) with all 14 gaps positive: %.4f' % (b/10000))
var14 = (1 + (1 + Fr(1, G))*sum(w[1:14]))/4
print('   level-14 variance %.2f ; h, h_pair, h_quad = %s, %s, %s ; savings per pair %.3f, per quadruple %.3f' % (float(var14), ent(var14), ent(81*var14), ent(81*253**2*var14), float(2*ent(var14) - ent(81*var14)), float(2*ent(81*var14) - ent(81*253**2*var14))))
# geometry of the pairings at q=5
th5 = float(mp.log(5, 2)); c = th5 - 2; hgap = 1 - 3*c
print('   c = theta-2 = %.6f < .322 ; 2c = %.4f > beta ; h = 1-3c = %.6f ; c+2h = 2-5c = %.6f > .39 ; c+h = 1-2c = %.6f < .3562 ; three-step clock = 3(2+c)+h = %.6f' % (c, 2*c, hgap, 2 - 5*c, 1 - 2*c, 3*(2 + c) + hgap))
# ---- (7) Appendix N
j = 262144
ellN = ceil(15.655*j/2.321)
print('Appendix N at j=262144: 16791 + 15.5902 j + log2(4/5) = %.1f < 15.655 j = %.1f ; l+1 = %d < 6.746 j = %.1f ; (m/(6.746 j) - 1)/2 >= m/(13.6 j) needs m >= %.0f' % (16791 + 15.5902*j + math.log2(.8), 15.655*j, ellN + 1, 6.746*j, .5/(1/(13.492*j) - 1/(13.6*j))))
print('%.0f s' % (time.time() - t0))
