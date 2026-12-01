# Round 16 cycles/: 7x+1 all-period tail with separate stencils and one shared dilation -- my own stencil statistics,
# two-active price table, block prices (own DP) and height-slab cover.
from fractions import Fraction as Fr
from flint import fmpz_poly
import subprocess, sys, time
t0 = time.time()
ARCH = sys.argv[1]; DP = sys.argv[2]
R = 128; J = 1 << 24; DEN = 10**18; BITS = 1024; T = 128
rows = [list(map(int, l.split())) for l in open(ARCH + '/cycles/stencils16.txt').read().split('\n')[:128]]
assert len(rows) == 128 and rows[0] == [] and all(len(rw) == t for t, rw in enumerate(rows))
def lg_exact(x):                         # ceil(1024 log2 x) for a positive rational, exact
    x = Fr(x); N = x.numerator**1024; M = x.denominator**1024
    k = N.bit_length() - M.bit_length() - 1                      # 2^k < N/M possible; find least k with N <= M 2^k
    while (N > (M << k)) if k >= 0 else ((N << -k) > M): k += 1
    while (N <= (M << (k - 1))) if k - 1 >= 0 else ((N << (1 - k)) <= M): k -= 1
    return k
stats = []; corr = fmpz_poly([0]); total_l = 0; degree = 1; maxd = 0
for t, steps in enumerate(rows):
    maxd = max([maxd] + steps)
    P = fmpz_poly([1])
    for d in steps: P = P*fmpz_poly([1] + [0]*(d - 1) + [-1])
    co = [int(c) for c in P.coeffs()]
    assert sum(co) == (1 if t == 0 else 0)
    degree = max(degree, len(co) - 1); total_l += sum(abs(c) for c in co)
    if t:
        n = len(co); pr = P*fmpz_poly(co[::-1]); corr += fmpz_poly([int(c) for c in pr.coeffs()][n - 1:])
    cc = [int(c) for c in corr.coeffs()] or [0]
    v = cc[0]; s = sum(c for c in cc[1:] if c > 0); neg = s + v//2
    assert 2*sum(cc[1:]) == -v
    if s:
        E = Fr((neg - s)*s**(T + 1), neg**(T + 1) - s**(T + 1)); E = Fr(-((-E.numerator*65536)//E.denominator), 65536)
    else: E = Fr(0)
    var = (1 + Fr(32769, 32768)*Fr(1024, 1023)*(v + 2*E))/4
    gauss = -(-lg_exact(Fr(1708, 100)*(var + Fr(1, 12)))//2)
    rng = BITS*(1 + total_l).bit_length()
    H = 1024 if t == 0 else min(rng, gauss)
    u = 10 + (T + 1)*degree.bit_length()
    stats.append(dict(H=H, u=u, adjust=(t + 1)*(11*(t + 1) + 24) + t*u, v=v, s=s, var=var, gauss=gauss, rng=rng, deg=len(co) - 1))
hs = [st['H'] for st in stats]
print('stencils: 128 lists, largest step %d (<= 1024), largest degree %d (< 2^17 = 131072: %s), sum of L1 norms %d (< 2^32: %s); the Gaussian price is the smaller one at every order >= 1: %s' %
      (maxd, degree, degree < 2**17, total_l, total_l < 2**32, all(st['gauss'] <= st['rng'] for st in stats[1:])))
print('   v, s at r = 2, 8, 32, 128 levels: %s; variance bound: %s; prices h/1024: h_1 %.4f, h_2 %.4f, h_8 %.4f, h_32 %.4f, h_127 %.4f; u at the top level %d  [%.0f s]' %
      ([(stats[i]['v'], stats[i]['s']) for i in (1, 7, 31, 127)], [round(float(stats[i]['var']), 4) for i in (1, 7, 31, 127)], hs[1]/1024, hs[2]/1024, hs[8]/1024, hs[32]/1024, hs[127]/1024, stats[127]['u'], time.time() - t0), flush=True)
# ---------- two-active price table (my own)
rho = [Fr(i, 32) for i in range(32)] + [1 - Fr(1, 2**i) for i in range(6, 16)]
def ceil2(x): return -((-x)//2)
pairrows = []
for u in range(1, 11):
    for d in range(2*u, 3*u + 1):
        a, b = 7**u, 2**d
        bounds = [(ceil2(lg_exact(a*a + b*b + 2*a*b*r_)), ceil2(lg_exact(1 - r_*r_))) for r_ in rho]
        single = lg_exact(a + b)
        for i in range(1, R):
            h = hs[i]; v = min(max(l, h + j) for l, j in bounds)
            if v < min(h, single): pairrows.append((u, d, i, v))
print('two-active table: %d rows (u <= 10, 2u <= d <= 3u, 127 levels) improve on both the singleton and the range price; e.g. u=1,d=2 (a=7,b=4): range price %.4f bits; pair price at level 127: %s' %
      (len(pairrows), lg_exact(11)/1024, next((v/1024 for (u, d, i, v) in pairrows if (u, d, i) == (1, 2, 127)), 'none')), flush=True)
def prices(beta, L, usepair=True):
    b = beta*DEN; assert b.denominator == 1
    inp = [L, int(b), R - 1] + hs[1:] + ([len(pairrows)] + [x for rw in pairrows for x in rw] if usepair else [0])
    out = subprocess.run([DP], input=' '.join(map(str, inp)), text=True, capture_output=True, check=True)
    acc = [0] + list(map(int, out.stdout.split()))
    fn = ARCH + '/cycles/prices_%d_%d_%d_t128.txt' % (beta.numerator, beta.denominator, L)
    try:
        ref = list(map(int, open(fn).read().split())); same = (ref[1:] == acc[1:]); ndiff = sum(1 for x, y in zip(ref[1:], acc[1:]) if x != y)
    except FileNotFoundError: same = None; ndiff = -1
    q = [beta*BITS*DEN*L] + acc[1:]
    return [(Fr(x, DEN*L*BITS) + Fr(12*L*(L + 1)*h, BITS*DEN))*Fr(2**30, 2**30 - 1) for x, h in zip(q, hs)], same, ndiff
def cover(ps, pmax, L):
    offs = []
    for r in range(1, R + 1):
        st = stats[r - 1]
        loss = r*((512*J).bit_length() + 4) + r*(2*r + 50) + 4 + st['adjust']
        assert (1 << (1 + st['u'] + 17 + 15))*512*J*2**30 < 1 << J
        thr = Fr(2807, 1000); a = (J + 1)*ps[r - 1]/thr; b = (40/thr + 2)*ps[r - 1] + loss + Fr(L*hs[r - 1], BITS)
        offs.append((a, b))
    def hull(cost):
        iv = []
        for r, (a, b) in enumerate(offs, 1):
            b = b + cost
            if r == 1:
                high = (J - b)/a
                if high >= 1: iv.append((Fr(0), high))
            elif a < J:
                low = max(Fr(r), (J + b)/(J - a)); high = (r*J - b)/a
                if high >= low: iv.append((low, high))
        until = Fr(0)
        for u_, v_ in sorted(iv):
            if u_ > until: break
            until = max(until, v_)
        return until
    lo, hi = -J, J
    while hi - lo > 1:
        mid = (lo + hi)//2
        if hull(mid) >= pmax: lo = mid
        else: hi = mid
    return lo
P = Fr('33.366')
assert P > 1 + Fr('32.365536663') + Fr(5, 2**24)
print('height cap: 1 + 32.365536663 + 5/2^24 = %.9f < 33.366 (cycles file uses nu = 32.365536663; the best certified nu is 32.361637622)' % float(1 + Fr('32.365536663') + Fr(5, 2**24)))
for beta, L, claim in ((Fr('.55'), 512, 5912680), (Fr('.5588'), 2048, 161768), (Fr('.559'), 2048, 22959), (Fr('.5591'), 4096, 2107)):
    ps, same, nd = prices(beta, L, True); bits = cover(ps, P, L)
    ps0, same0, nd0 = prices(beta, L, False); bits0 = cover(ps0, P, L)
    print('width %s, block %d, cap 33.366: my margin %d bits (claimed %d); my 127 block prices identical to the stored table: %s (%d differ); without the two-active table: margin %d bits (%d prices differ from the stored table)  [%.0f s]' %
          (1 + beta, L, bits, claim, same, nd, bits0, nd0, time.time() - t0), flush=True)
for beta, L in ((Fr('.5592'), 4096), (Fr('.5595'), 4096), (Fr('.56'), 4096)):
    ps, same, nd = prices(beta, L, True)
    print('   beyond the claim: width %s, block %d: margin %d bits  [%.0f s]' % (1 + beta, L, cover(ps, P, L), time.time() - t0), flush=True)
# sensitivity to the height cap with the best certified exponent
P2 = 1 + Fr('32.361637622') + Fr(5, 2**24)
ps, same, nd = prices(Fr('.5591'), 4096, True)
print('   width 1.5591 with the cap from the best exponent (%.6f): margin %d bits' % (float(P2), cover(ps, P2, 4096)))
