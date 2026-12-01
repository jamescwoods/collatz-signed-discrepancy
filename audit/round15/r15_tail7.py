# Round 15, 7x+1 all-period tail: my own stencil statistics, block prices (own DP) and height-slab cover.
from fractions import Fraction as Fr
from math import ceil, floor
from flint import fmpz_poly
import mpmath as mp, subprocess, sys, time
mp.mp.dps = 60
t0 = time.time()
ARCH = sys.argv[1]; DP = sys.argv[2]
steps = list(map(int, open(ARCH + '/sevencycles/widths7.txt').read().split()))
R = 128; J = 1 << 22; DEN = 10**18; BITS = 1024; T = 128; G = 1 << 15; D = 1024
assert len(steps) >= R and max(steps[:R]) <= 512
def lg_upper(v):                        # ceil(1024 log2 v), exact
    v = Fr(v); N = v.numerator**1024; M = v.denominator**1024
    k = N.bit_length() - M.bit_length() - 2
    while (M << k) < N if k >= 0 else M < (N << -k): k += 1
    return k
stats = []; P = fmpz_poly([1]); sumL = 0; sumV = Fr(0); logW = 0; fiber = 0
for t in range(R):
    co = [int(c) for c in P.coeffs()]; v = sum(c*c for c in co); sumL += sum(abs(c) for c in co)
    if t:
        n = len(co); prod = P*fmpz_poly(co[::-1]); pc = [int(c) for c in prod.coeffs()]
        cc = pc[n - 1:]                                       # autocorrelation at lags 0..n-1
        assert cc[0] == v and 2*sum(cc[1:]) == -v             # zero-sum stencil
        pos = sum(c for c in cc[1:] if c > 0); neg = pos + v//2
        err = Fr((neg - pos)*pos**(T + 1), neg**(T + 1) - pos**(T + 1))
        sumV += Fr(D, D - 1)*(v + 2*err)*(1 + Fr(1, G))
        wk = 10 + (T + 1)*(n - 1).bit_length(); logW += wk; fiber += t*wk
    hh = min(lg_upper(1 + sumL), -(-lg_upper(18*(Fr(1, 12) + (1 + sumV)/4))//2))
    stats.append((hh, logW, fiber, v, len(co) - 1))
    P = P*fmpz_poly([1] + [0]*(steps[t] - 1) + [-1])
assert sumL < 2**32 and max(s[4] for s in stats) < 2**16
hs = [s[0] for s in stats]
print('stencils: 128 levels, largest degree %d, sum of L1 norms %d (< 2^32), prices h_r/1024: h_1 = %.4f, h_2 = %.4f, h_16 = %.4f, h_64 = %.4f, h_128 = %.4f  [%.0f s]' % (max(s[4] for s in stats), sumL, hs[0]/1024, hs[1]/1024, hs[15]/1024, hs[63]/1024, hs[127]/1024, time.time() - t0), flush=True)
th = mp.log(7, 2); C = 807354922057604107
assert mp.mpf(C)/DEN < th - 2 < mp.mpf(C + 1)/DEN
def prices(beta, L):
    b = beta*DEN; assert b.denominator == 1
    out = subprocess.run([DP], input=' '.join(map(str, [7, L, int(b), R - 1] + hs[1:])), text=True, capture_output=True, check=True)
    acc = [0] + list(map(int, out.stdout.split()))
    fn = ARCH + '/sevencycles/prices_%d_%d_%d_t128.txt' % (beta.numerator, beta.denominator, L)
    try:
        ref = list(map(int, open(fn).read().split())); same = ref[1:] == acc[1:]
    except FileNotFoundError: same = None
    q = [beta*BITS*DEN*L] + acc[1:]
    return [(Fr(x, DEN*L*BITS) + Fr(12*L*(L + 1)*h, BITS*DEN))*Fr(2**30, 2**30 - 1) for x, h in zip(q, hs)], same
def cover(beta, pmax, L):
    ps, same = prices(beta, L); offs = []
    for r in range(1, R + 1):
        loss = r*((512*J).bit_length() + 4) + r*(2*r + 50) + 4 + stats[r - 1][2]
        assert (1 << (1 + stats[r - 1][1] + 17 + 15))*512*J*2**30 < 1 << J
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
        for u, v in sorted(iv):
            if u > until: break
            until = max(until, v)
        return until
    lo, hi = -J, J
    while hi - lo > 1:
        mid = (lo + hi)//2
        if hull(mid) >= pmax: lo = mid
        else: hi = mid
    return lo, same, ps
assert Fr('117.897') >= 1 + Fr('116.847110') + Fr(206737 + 2*117 + 2, 2**24)
for beta, L, claim in ((Fr('.181'), 512, 5790297), (Fr('.182'), 2048, 1801661)):
    bits, same, ps = cover(beta, Fr('117.897'), L)
    print('width %s, block %d, cap 117.897: certified %d bits (claimed %d); my 127 block prices identical to the stored table: %s; per-step prices c_2 = %.5f, c_64 = %.5f, c_128 = %.5f  [%.0f s]' % (1 + beta, L, bits, claim, same, float(ps[1]), float(ps[63]), float(ps[127]), time.time() - t0), flush=True)
for beta in (Fr('.183'), Fr('.185'), Fr('.19')):
    print('   width %s, block 2048: %d bits' % (1 + beta, cover(beta, Fr('117.897'), 2048)[0]), flush=True)
