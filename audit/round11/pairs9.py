# Independent recomputation: Gibbs pair discounts, pairing geometry, and the ten tail rows (my own code).
from fractions import Fraction as Fr
from math import prod, ceil
import mpmath as mp
mp.mp.dps = 60
EPS = mp.mpf(10)**-45
def log2_up(x):  return mp.log(mp.mpf(x.numerator)/x.denominator, 2) + EPS
def log2_dn(x):  return mp.log(mp.mpf(x.numerator)/x.denominator, 2) - EPS
def to_fr_up(v, digits=40):
    s = mp.floor(v*mp.mpf(10)**digits) + 1; return Fr(int(s), 10**digits)
def to_fr_dn(v, digits=40):
    s = mp.floor(v*mp.mpf(10)**digits); return Fr(int(s), 10**digits)

def support(n): return list(range((1-n)//2, (1+n)//2+1))
def weights(n, t): return {w: t**((2*w-1)**2) for w in support(n)}
def pair_discount(n, t, A, B):
    a = weights(n, t); Z = sum(a.values())
    fib = {}
    for x, ax in a.items():
        for y, ay in a.items():
            z = A*x + B*y
            if ax*ay > fib.get(z, 0): fib[z] = ax*ay
    ZAB = sum(fib.values())
    return Z, ZAB, len(a)**2 - len(fib)
print("support sizes:", len(support(7)), len(support(13)), support(7)[0], support(7)[-1], support(13)[0], support(13)[-1])
claims = {(7, 3, 4): Fr('0.0865007'), (13, 3, 4): Fr('0.2614831'), (7, 9, 8): Fr(0), (13, 9, 8): Fr('0.0010787')}
trial = {7: Fr('0.93265'), 13: Fr('0.96232')}
disc = {}
for (n, A, B), claim in claims.items():
    Z, ZAB, coll = pair_discount(n, trial[n], A, B)
    d = mp.log(mp.mpf((Z*Z/ZAB).numerator)/(Z*Z/ZAB).denominator, 2)
    disc[(n, A, B)] = d
    print("n=%2d weights (%d,%d): collisions %3d  delta = %s  claimed >= %s" % (n, A, B, coll, mp.nstr(d, 12), float(claim)))
    assert (claim == 0 and ZAB == Z*Z) or d - EPS >= mp.mpf(claim.numerator)/claim.denominator
# Brute-force sanity of the entropy inequality: random joint laws on S_n x S_n
import random
rng = random.Random(7)
def H(p): return -sum(v*mp.log(v, 2) for v in p.values() if v > 0)
worst = mp.mpf(10)
for n in (7, 13):
    t = trial[n]; a = weights(n, t); S = support(n)
    for (A, B) in ((3, 4), (9, 8)):
        Z, ZAB, _ = pair_discount(n, t, A, B)
        for trialno in range(400):
            # adversarial-ish joint laws: sparse random, concentrated, uniform, product Gibbs
            mode = trialno % 4
            pts = [(x, y) for x in S for y in S]
            if mode == 0: w = {q: rng.random()**6 for q in pts}
            elif mode == 1: w = {q: (1.0 if rng.random() < 0.1 else 0.0) for q in pts}; w[pts[0]] = 1.0
            elif mode == 2: w = {q: 1.0 for q in pts}
            else: w = {q: float(a[q[0]]*a[q[1]])*rng.random() for q in pts}
            tot = sum(w.values()); w = {q: mp.mpf(v)/tot for q, v in w.items() if v > 0}
            law = {}
            for (x, y), v in w.items(): law[A*x+B*y] = law.get(A*x+B*y, 0) + v
            Eq = sum(v*((2*x-1)**2 + (2*y-1)**2) for (x, y), v in w.items())
            bound = mp.log(mp.mpf(ZAB.numerator)/ZAB.denominator, 2) - Eq*mp.log(mp.mpf(t.numerator)/t.denominator, 2)
            worst = min(worst, bound - H(law))
print("min over 3200 joint laws of [pair Gibbs bound - H(AW+BW')] = %s (must be >= 0)" % mp.nstr(worst, 6))
assert worst >= 0
# the bound is attained by the max-fibre Gibbs law itself (so the discounts cannot be raised at this trial t)

# ---- pairing geometry -------------------------------------------------------
th = mp.log(3, 2)
th_lo, th_hi = to_fr_dn(th), to_fr_up(th)
c_lo, c_hi = 2 - th_hi, 2 - th_lo
a_lo, a_hi = 2*th_lo - 3, 2*th_hi - 3
print("c = 2-theta = %.9f, a = 2theta-3 = %.9f" % (float(c_lo), float(a_lo)))
for B in (Fr('0.429'), Fr('0.4274')):
    assert 0 < B - c_hi and B - c_lo < a_lo and 2*a_hi < c_lo and 2*a_hi < B
    I1 = (0.0, float(B - c_lo)); I4 = (float(B - c_lo), float(a_lo)); I3 = (float(a_lo + B - c_lo), float(2*a_lo)); I2 = (float(c_lo), float(B))
    print("B=%s: starts lag1 %s -> ends %s ; starts lag2 %s -> ends %s ; f1=%.7f f2=%.7f" % (B, I1, I2, I3, I4, float(B-c_hi), float(a_lo-B+c_lo)))
    assert I1[1] <= I4[0] + 1e-15 and I4[1] <= I3[0] and I3[1] <= I2[0] and I2[1] <= float(B)
B = Fr(1, 3)
assert a_hi < B < 2*a_lo and B < c_lo
print("B=1/3: lag-2 starts (a, B) = (%.6f, %.6f) -> ends (0, %.6f); f2 = %.7f ; lag 1 impossible since B < c" % (float(a_lo), float(B), float(B-a_lo), float(B-a_hi)))
# exhaustive finite check of the pairing rule on actual rotations
from math import gcd
def check_rotation(m, k, B):
    ranks = [(-k*j) % m for j in range(m)]
    d = [(k + ranks[(j+1) % m] - ranks[j])//m for j in range(m)]
    cm, am = Fr(2*m-k, m), Fr(2*k-3*m, m)
    used = set(); n1 = n2 = 0
    for j, i in enumerate(ranks):
        x = Fr(i, m)
        if 0 < x < B - cm:
            j2 = (j+1) % m
            assert d[j] == 2 and Fr(ranks[j2], m) < B and j not in used and j2 not in used
            used |= {j, j2}; n1 += 1
        elif am + B - cm < x < 2*am:
            j2 = (j+2) % m
            assert d[j] + d[(j+1) % m] == 3 and Fr(ranks[j2], m) < B and j not in used and j2 not in used
            used |= {j, j2}; n2 += 1
    return n1, n2
tests = 0
for m in range(200, 1200, 7):
    k = int(m*float(th)) + 1
    if gcd(m, k) > 1: continue
    for B in (Fr('0.429'), Fr('0.4274')):
        cm, am = Fr(2*m-k, m), Fr(2*k-3*m, m)
        if not (0 < B - cm < am and 2*am < min(cm, B)): continue
        n1, n2 = check_rotation(m, k, B); tests += 1
        assert abs(n1 - float(B-cm)*m) <= 1 and abs(n2 - float(am-B+cm)*m) <= 1
print("pairing rule verified on %d actual rotations (clock sums 2 and 3, eligibility, disjointness, counts)" % tests)

# ---- Gibbs ceilings ----------------------------------------------------------
D = 32768; W = 4*D; J = 262144
kap = [Fr(1), Fr(2*D, D-1), Fr(4*D*D, (D-1)**2), Fr(6*D*D, (D-1)*(D-2))]
ns = {2: 3, 3: 7, 4: 13}; tr = {2: Fr('0.87169'), 3: Fr('0.93265'), 4: Fr('0.96232')}
hh = {1: Fr(1)}
for r in (2, 3, 4):
    t = tr[r]; Z = 2*sum(t**(i*i) for i in range(1, ns[r]+1, 2)); kk = sum(kap[:r])
    v = log2_up(Z) + (mp.mpf(kk.numerator)/kk.denominator)*log2_up(1/t)
    hh[r] = to_fr_up(v, 30)
    # how far is the trial t from optimal?
    best = mp.findroot(lambda s: mp.diff(lambda u: mp.log(2*sum(u**(i*i) for i in range(1, ns[r]+1, 2)), 2) - (mp.mpf(kk.numerator)/kk.denominator)*mp.log(u, 2), s), float(t))
    vb = mp.log(2*sum(best**(i*i) for i in range(1, ns[r]+1, 2)), 2) - (mp.mpf(kk.numerator)/kk.denominator)*mp.log(best, 2)
    print("r=%d n=%2d kappa=%.6f  h_r = %s  (optimal trial %s gives %s; claimed ceilings 1.811291, 2.447785, 2.897241)" % (r, ns[r], float(kk), mp.nstr(v, 10), mp.nstr(best, 6), mp.nstr(vb, 10)))
assert hh[2] < Fr('1.811291') and hh[3] < Fr('2.447785') and hh[4] < Fr('2.897241')
hceil = {1: Fr(1), 2: Fr('1.811291'), 3: Fr('2.447785'), 4: Fr('2.897241')}

# ---- tail rows ----------------------------------------------------------------
eta = 1 - Fr(1, 2**30); TH0 = Fr(792481, 500000)
assert 3**500000 > 2**792481
assert (128*J)*4*W*2**30 < 2**J
t25 = ceil(mp.log(128*J, 2) - mp.mpf(10)**-30); assert 2**t25 >= 128*J and t25 == 25
def discounts(use_exact=False):
    if use_exact:
        return {3: (to_fr_dn(disc[(7, 3, 4)]), Fr(0)), 4: (to_fr_dn(disc[(13, 3, 4)]), to_fr_dn(disc[(13, 9, 8)]))}
    return {3: (Fr('0.0865007'), Fr(0)), 4: (Fr('0.2614831'), Fr('0.0010787'))}
def prices(beta, h, ds, pairs=True):
    err = 1 - eta + Fr(1, 2**60)
    f1 = beta - c_hi - err; f2 = a_lo - (beta - c_lo) - err
    A = {1: beta, 2: beta*h[2]/eta}
    for r in (3, 4):
        A[r] = beta*h[r]/eta - ((f1*ds[r][0] + f2*ds[r][1]) if pairs else 0)
    if pairs: assert f1 > 0 and f2 > 0
    return A
def gap(r, p, cap, c, part, A, ds, pairs=True):
    ell = (cap*(J+1) + c + r + 2)/TH0 + 1
    assert 12*(ell+1) < 128*J
    if r == 1: return J - t25 - A[1]*(ell+1)
    f = prod(1 + 2**(a+6)*W**(a+1) for a in range(r-1))
    fb = (f-1).bit_length()                       # ceil(log2 f)
    val = r*(J-1-t25) - fb - A[r]*ell - (2*sum(ds[r]) if (pairs and r >= 3) else 0)
    if part: val -= 2*r+1 + (r+1-p)*(J+1)
    return val
def table(beta, cap, h=hceil, ds=None, pairs=True):
    ds = ds or discounts()
    A = prices(beta, h, ds, pairs)
    cuts = [None, 1 + A[2]/A[1], 1 + 2*A[3]/A[2], 1 + 3*A[4]/A[3]]
    rows = [(1, 'full', cuts[1], gap(1, 0, cuts[1], 0, False, A, ds, pairs))]
    for r in (2, 3, 4):
        lo = cuts[r-1]; hi = cuts[r] if r < 4 else cap
        assert r <= lo < r+1 and hi > r+1
        for p in (lo, Fr(r+1)):
            rows.append((r, 'partial', p, gap(r, p, p, 2*r+1, True, A, ds, pairs)))
        rows.append((r, 'full', hi, gap(r, 0, hi, 0, False, A, ds, pairs)))
    return rows, A
rows, A = table(Fr('0.4274'), Fr('5.132'))
print("beta = 0.4274, cap 5.132:  A_r =", [float(A[r]) for r in (1, 2, 3, 4)])
for r, kind, p, g in rows: print("   %d %-7s %.8f  %d" % (r, kind, float(p), g.__floor__()))
claimed = [63387, 114775, 140082, 50455, 68063, 94845, 699, 749, 27111, 167]
assert [g.__floor__() for _, _, _, g in rows] == claimed
def minmargin(beta, cap, **kw): return min(g for *_, g in table(beta, cap, **kw)[0])
# largest beta on a 1e-6 grid with all ten margins positive
def maxbeta(cap, **kw):
    lo, hi = 420000, 440000
    while hi - lo > 1:
        mid = (lo+hi)//2
        try: ok = minmargin(Fr(mid, 10**6), cap, **kw) > 0
        except AssertionError: ok = False
        if ok: lo = mid
        else: hi = mid
    return Fr(lo, 10**6)
bm = maxbeta(Fr('5.132'))
print("largest beta (1e-6 grid) the tail carries at cap 5.132: %s  (min margin there %d bits)" % (float(bm), minmargin(bm, Fr('5.132')).__floor__()))
print("   same without pair compression: %s" % float(maxbeta(Fr('5.132'), pairs=False)))
print("   with the exact cap 1+j/h+74/262144 = 5.131657: %s" % float(maxbeta(1 + Fr(168746, 40845) + Fr(74, 262144))))
for b in ('0.425', '0.426', '0.427', '0.4274', '0.4275'):
    rws, _ = table(Fr(b), Fr('5.132'))
    worst = min(rws, key=lambda z: z[3])
    print("beta %s: min margin %d bits at row (%d %s %.5f); margins: %s" % (b, worst[3].__floor__(), worst[0], worst[1], float(worst[2]), [g.__floor__() for *_, g in rws]))
print("scale: one unit of 1e-5 in beta costs about %.0f bits on the last row" % float((minmargin(Fr('0.42740'), Fr('5.132')) - minmargin(Fr('0.42741'), Fr('5.132')))))
