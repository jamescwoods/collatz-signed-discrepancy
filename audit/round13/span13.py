# Round 13 component 1 (cycle payoff): my own recomputation of the Span > 1.43536 slab arithmetic.
from fractions import Fraction as Fr
from itertools import product
from math import prod, ceil, gcd
import mpmath as mp, io, contextlib, sys, random
mp.mp.dps = 60
EPS = mp.mpf(10)**-40
def l2up(x): return mp.log(mp.mpf(x.numerator)/x.denominator, 2) + EPS
def frup(v, d=30): return Fr(int(mp.floor(v*mp.mpf(10)**d)) + 1, 10**d)
J = 2**25; D = 2**15; G = 2**17; eta = 1 - Fr(1, 2**30); W = 4*D
TH = Fr('1.5849625'); assert 2**TH.numerator < 3**TH.denominator
def gibbs(n, ks, weights, ticks):
    odd = list(range(-n, n + 1, 2))                         # the symbol o = 2w-1
    t = [Fr(x, 10**6) for x in ticks]
    best = {}
    for pt in product(odd, repeat=len(t)):
        v = sum(a*(o + 1)//2 for a, o in zip(weights, pt))  # same linear statistic as sum a_i w_i
        x = prod(ti**(o*o) for ti, o in zip(t, pt))
        if x > best.get(v, 0): best[v] = x
    Z = sum(best.values())
    return frup(l2up(Z) + sum(mp.mpf(ks.numerator)/ks.denominator*l2up(1/ti) for ti in t)), len(odd)**len(t) - len(best)
var = [Fr(2*D, D - 1), Fr(4*D*D, (D - 1)**2), Fr(6*D*D, (D - 1)*(D - 2))]
h2, _ = gibbs(3, 1 + (1 + Fr(1, G))*var[0], [1], [871690])
h3, _ = gibbs(7, 1 + (1 + Fr(1, G))*sum(var[:2]), [1], [932650])
k4 = 1 + (1 + Fr(1, G))*sum(var)
h4, _ = gibbs(13, k4, [1], [962320])
pair98, c98 = gibbs(13, k4, [9, 8], [962492, 962492])
pair34, c34 = gibbs(13, k4, [3, 4], [962320, 962320])
triple, c3 = gibbs(13, k4, [27, 24, 32], [964922, 976147, 973532])
disc = 2*h4 - pair98; gain = 3*h4 - triple; d34 = 2*h4 - pair34
print('Gibbs ceilings: h2 %.8f h3 %.8f h4 %.8f (Round 9-11 ceilings 1.811291, 2.447785, 2.897241)' % (float(h2), float(h3), float(h4)))
print('  pair (9,8): %.8f -> discount %.8f (collisions %d) ; pair (3,4): discount %.8f (Round 9-11 used 0.2614831)' % (float(pair98), float(disc), c98, float(d34)))
print('  triple (27,24,32): %.8f -> gain 3h - triple = %.8f (collisions %d of 2744); the pair (3,4) discount it replaces is %.8f' % (float(triple), float(gain), c3, float(d34)))
lo3 = Fr(int(mp.floor(mp.log(3, 2)*10**40)), 10**40); hi3 = lo3 + Fr(1, 10**40)
def margins(beta, P, triple_on=True):
    beta = Fr(beta); P = Fr(P); err = (1 - eta) + Fr(1, 2**60)
    f = beta - (2 - lo3) - err; f2 = (2*lo3 - 3) - (beta - (2 - hi3)) - err
    assert min(f, f2) > 0
    ch4 = beta*h4/eta - (f*gain + f2*disc if triple_on else f*d34 + f2*disc)
    charges = [0, beta/eta, beta*h2/eta, beta*h3/eta, ch4]
    tb = (128*J - 1).bit_length() + 1
    assert 20*(6*J + 1)*(G + 1)*4*W*2**30 < 2**J
    def margin(r, p, u):
        p = Fr(p); u = Fr(u)
        if r == 1: return J - tb - (u*(J + 1)/TH + 2)*charges[1]
        k0 = 2*r + 2; ff = prod(1 + 2**(a + 6)*W**(a + 1) for a in range(r - 1))
        ell = (u*(J + 1) + k0 + r + 2)/TH + 1
        assert (p - r)*J > 2*r + 2 and 20*(ell + 1) < 128*J
        return min(Fr(r), p - 1)*J - r*(2 + tb) - (ff - 1).bit_length() - 2*r - 4 - charges[r]*ell - 3*gain - 2*disc
    rows = [(1, 0, '2.5'), (2, '2.5', '2.5'), (2, 3, 3), (2, 3, '3.8'), (3, '3.8', '3.8'), (3, 4, 4), (3, 4, '4.25'), (4, '4.9', '4.9'), (4, 5, 5), (4, 5, P)]
    out = [margin(r, p, u) for r, p, u in rows]
    for p in (Fr('4.25'), Fr('4.9')):
        out.append((2*p + 2)*J/3 - 50000 - 4*(J.bit_length() + 7) - (p*(J + 1)/TH + 7/TH + 1)*Fr('2.898')*beta/eta)
    return [v.__floor__() for v in out], f, f2
for b in ('.435', '.43536'):
    m, f, f2 = margins(b, '5.05493')
    print('beta %s, P 5.05493: 12 margins %s -> minimum %d bits at row %d ; triple fraction f = %.6f, pair fraction f2 = %.6f' % (b, m, min(m), 1 + m.index(min(m)), float(f), float(f2)))
def maxbeta(P, **kw):
    lo, hi = 4200000, 4400000
    while hi - lo > 1:
        mid = (lo + hi)//2
        try: ok = min(margins(Fr(mid, 10**7), P, **kw)[0]) > 0
        except AssertionError: ok = False
        if ok: lo = mid
        else: hi = mid
    return lo/10**7
print('largest beta (1e-7 grid) with all 12 margins positive at P = 5.05493: with the three-time gain %.7f ; with Round 11 pair discounts only %.7f' % (maxbeta('5.05493'), maxbeta('5.05493', triple_on=False)))
print('   same at the Round 11 cap P = 5.114181: with three-time gain %.7f ; pairs only %.7f (Round 11 certified .4292)' % (maxbeta('5.114181'), maxbeta('5.114181', triple_on=False)))
m1 = margins('.43536', '5.05493')[0][9]; m2 = margins('.43537', '5.05493')[0][9]; m3 = margins('.43536', '5.05494')[0][9]
print('   last row: 1e-5 in beta costs %d bits; 1e-5 in the height exponent costs %d bits' % (m1 - m2, m1 - m3))
# --- three-time geometry on actual rotations: start rank x in (a, a + B - c): lag 2 (clock sum 3), then lag 1 (clock sum 2)
th = mp.log(3, 2)
def check_rotation(m, k, Bq):
    ranks = [(-k*j) % m for j in range(m)]
    d = [(k + ranks[(j + 1) % m] - ranks[j])//m for j in range(m)]
    cm, am = Fr(2*m - k, m), Fr(2*k - 3*m, m)
    used = set(); n3 = n2 = 0
    for j, i in enumerate(ranks):
        x = Fr(i, m)
        if am < x < am + Bq - cm:                                  # triple j, j+2, j+3
            j2, j3 = (j + 2) % m, (j + 3) % m
            assert d[j] + d[(j + 1) % m] == 3 and d[j2] == 2
            assert 0 < x < Bq and 0 < Fr(ranks[j2], m) < Bq and 0 < Fr(ranks[j3], m) < Bq
            assert not ({j, j2, j3} & used); used |= {j, j2, j3}; n3 += 1
        elif am + Bq - cm < x < 2*am:                              # lag-2 pair j, j+2
            j2 = (j + 2) % m
            assert d[j] + d[(j + 1) % m] == 3 and 0 < Fr(ranks[j2], m) < Bq
            assert not ({j, j2} & used); used |= {j, j2}; n2 += 1
    return n3, n2
tests = 0
for m in range(300, 2400, 11):
    k = int(m*float(th)) + 1
    if gcd(m, k) > 1: continue
    for Bq in (Fr('.435'), Fr('.43536')):
        cm, am = Fr(2*m - k, m), Fr(2*k - 3*m, m)
        if not (0 < Bq - cm < am and 2*am < min(cm, Bq)): continue
        n3, n2 = check_rotation(m, k, Bq); tests += 1
        assert abs(n3 - float(Bq - cm)*m) <= 1 and abs(n2 - float(am - Bq + cm)*m) <= 1
print('three-time geometry verified on %d actual rotations: triples (ranks x, x-a, x-a+c; clock sums 3 then 2; weights 27,24,32) and lag-2 pairs are disjoint, eligible, with counts (beta-c)m and (a-beta+c)m' % tests)
# --- the Gibbs inequality for triples, brute force on random joint laws
odd = list(range(-13, 14, 2)); tks = [Fr(x, 10**6) for x in (964922, 976147, 973532)]
best = {}
for pt in product(odd, repeat=3):
    v = sum(a*(o + 1)//2 for a, o in zip((27, 24, 32), pt)); x = prod(float(ti)**(o*o) for ti, o in zip(tks, pt))
    best[v] = max(best.get(v, 0), x)
logZ = mp.log(sum(best.values()), 2); rng = random.Random(13); worst = mp.mpf(10)
pts = list(product(odd, repeat=3))
for trial in range(300):
    mode = trial % 3
    if mode == 0: w = {q: rng.random()**8 for q in rng.sample(pts, 400)}
    elif mode == 1: w = {q: prod(float(ti)**(o*o) for ti, o in zip(tks, q))*rng.random() for q in pts}
    else: w = {q: 1.0 for q in rng.sample(pts, 60)}
    tot = sum(w.values()); law = {}
    for q, v in w.items():
        key = sum(a*(o + 1)//2 for a, o in zip((27, 24, 32), q)); law[key] = law.get(key, 0) + v/tot
    Hh = -sum(v*mp.log(v, 2) for v in law.values() if v > 0)
    bound = logZ + sum(sum(v/tot*q[i]**2 for q, v in w.items())*mp.log(1/mp.mpf(float(tks[i])), 2) for i in range(3))
    worst = min(worst, bound - Hh)
print('Gibbs bound for the three-time statistic: min over 300 random joint laws of [bound - entropy] = %s (must be >= 0)' % mp.nstr(worst, 5))
