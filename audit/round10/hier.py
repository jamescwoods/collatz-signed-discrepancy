# Independent recomputation of the narrow-span binary occupancy rows (my own code).
from fractions import Fraction as Fr
from math import prod
import mpmath as mp
mp.mp.dps = 50
EPS = mp.mpf(10)**-40
GRIDMODE = [False]
def L2grid(q):
    # upper log2 on a 14-bit mantissa grid, as described in trade10.md (my own implementation)
    q = Fr(q)
    if q == 1: return mp.mpf(0)
    d = q.numerator.bit_length() - q.denominator.bit_length()
    u = q/Fr(2)**d
    if u < 1: u *= 2; d -= 1
    idx = -((-u.numerator*16384)//u.denominator)
    v = Fr(pow(idx, 4096).bit_length(), 4096) - 14 + d
    return mp.mpf(v.numerator)/v.denominator
def L2up(x):
    if GRIDMODE[0]: return L2grid(x)
    return mp.log(mp.mpf(x.numerator)/x.denominator, 2) + EPS
def fr_up(v, digits=30):
    if GRIDMODE[0]: return Fr(int(mp.nint(v*mp.mpf(2)**80)), 2**80)
    return Fr(int(mp.floor(v*mp.mpf(10)**digits)) + 1, 10**digits)
D = 32768; W = 4*D; J = 262144; TH0 = Fr(792481, 500000); eta = 1 - Fr(1, 2**30)
assert 3**500000 > 2**792481
ks = [Fr(1), 2*Fr(D, D-1), 4*Fr(D, D-1)**2, 6*Fr(D*D, (D-1)*(D-2))]
knobs = {43: [(86, 85), (93, 93), (96, 97)], 44: [(84, 75), (92, 89), (96, 95)], 45: [(83, 69), (91, 85), (95, 91)], 46: [(80, 61), (91, 81), (95, 89)],
         48: [(77, 51), (89, 75), (94, 85)], 50: [(74, 43), (88, 71), (93, 83)], 53: [(71, 37), (86, 65), (92, 79)]}
def costs(B, A, tune=False):
    p = A/B; assert p <= Fr(1, 2)
    h = {1: fr_up(mp.mpf(B.numerator)/B.denominator*L2up(1/(1-p)) + mp.mpf(A.numerator)/A.denominator*L2up((1-p)/p))}
    for r, n in ((2, 3), (3, 7), (4, 13)):
        kap = sum(ks[:r]); var = (kap - 1)*A*(1 - p)
        def val(t, s):
            z = sum(t**(4*w*(w-1))*s**w for w in range((1-n)//2, (1+n)//2 + 1))
            assert z >= 1
            return (mp.mpf(B.numerator)/B.denominator*L2up(z) + 4*mp.mpf(var.numerator)/var.denominator*L2up(1/t) + mp.mpf(A.numerator)/A.denominator*L2up(1/s))/(mp.mpf(eta.numerator)/eta.denominator)
        t, s = (Fr(j, 100) for j in knobs[int(B*100)][r-2])
        v = val(t, s)
        if tune:
            v = min(val(Fr(i, 200), Fr(j, 200)) for i in range(120, 200) for j in range(60, 201, 2))
        h[r] = fr_up(v)
    return h
tbits = (32*J - 1).bit_length()
def box(lo, hi, r, h):
    ell = (hi*(J+1) + r + 3)/TH0 + 1
    assert 4*(ell+1) < 32*J
    if r == 1: return J - tbits - (ell+1)*h[1]
    if lo < r or (lo - r)*J < 2*r - 1: return None
    fam = prod(1 + 2**(a+6)*W**(a+1) for a in range(r-1))
    loss = 2*r + 1 + (r + 1 - min(Fr(r+1), lo))*(J+1)
    return r*(J - 1 - tbits) - (fam-1).bit_length() - loss - ell*h[r]
cuts = [Fr(0)] + [Fr(i, 200) for i in range(200, 1027)] + [Fr('5.132')]
def worst(B, A, tune=False):
    h = costs(B, A, tune); w = None
    for lo, hi in zip(cuts, cuts[1:]):
        best = max(x for x in (box(lo, hi, r, h) for r in (1, 2, 3, 4)) if x is not None)
        if w is None or best < w[0]: w = (best, lo, hi)
    return h, w
claimed = [('1.43', '.168', 415131, 2821), ('1.44', '.140', 397149, 2690), ('1.45', '.122', 379429, 5213), ('1.46', '.108', 361762, 9054),
           ('1.48', '.092', 338453, 8066), ('1.5', '.080', 317242, 7790), ('1.53', '.072', 303867, 4195)]
print("S, alpha, one-level cost (their ceiling), level costs r=2,3,4, worst tail margin (theirs), worst box")
for S_, A_, h1c, marg in claimed:
    B = Fr(S_) - 1; A = Fr(A_)
    GRIDMODE[0] = True
    hg, (wg, _, _) = worst(B, A)
    GRIDMODE[0] = False
    h, (w, lo, hi) = worst(B, A)
    assert 2**((1+B).numerator) < 3**((1+B).denominator)         # 2^S < 3, so the span-1.43 height table still applies
    assert h[1] + Fr(4, 2**14) < Fr(43, 100)                     # intermediate range reuses the .43 certificates
    print("  %-5s %-5s %.6f (grid %.6f, theirs %.6f)  %.5f %.5f %.5f   exact-log margin %d ; grid-log margin %d (theirs %d)  box [%s, %s]" % (S_, A_, float(h[1]), float(hg[1]), h1c/1e6, float(h[2]), float(h[3]), float(h[4]), w.__floor__(), wg.__floor__(), marg, lo, hi))
    assert wg.__floor__() == marg and w >= wg
    # how far could alpha be pushed at this S with these Gibbs knobs?
    lo_, hi_ = int(A*1000), int(A*1000) + 60
    while hi_ - lo_ > 1:
        mid = (lo_ + hi_)//2
        try:
            hh, (ww, _, _) = worst(B, Fr(mid, 1000)); ok = ww > 0 and hh[1] + Fr(4, 2**14) < Fr(43, 100)
        except AssertionError: ok = False
        if ok: lo_ = mid
        else: hi_ = mid
    print("        largest alpha (1e-3 grid) these knobs still exclude: %.3f" % (lo_/1000))
