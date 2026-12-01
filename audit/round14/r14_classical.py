# Round 14 cycles, classical 3x+1: my own recomputation of the four-time grouped Gibbs code on the rotation partition,
# the complete-block join and the 12 slab margins.  Nothing imported from the archive; the trial parameters t_i are data.
from fractions import Fraction as Fr
from math import prod, ceil
import mpmath as mp, sys, time
mp.mp.dps = 70
t0 = time.time()
J = 2**25; D = 2**15; G = 2**17; eta = 1 - Fr(1, 2**30); Wd = 4*D; TH = Fr('1.5849625'); assert 2**TH.numerator < 3**TH.denominator
DEN = 10**18; C = 415037499278843818
c_true = 2 - mp.log(3, 2); assert mp.mpf(C)/DEN < c_true < mp.mpf(C + 1)/DEN
var = [Fr(2*D, D - 1), Fr(4*D*D, (D - 1)**2), Fr(6*D*D, (D - 1)*(D - 2))]
KS = {1: Fr(1), 3: 1 + (1 + Fr(1, G))*var[0], 7: 1 + (1 + Fr(1, G))*sum(var[:2]), 13: 1 + (1 + Fr(1, G))*sum(var)}
TAU = {3: 871690, 7: 932650, 13: 962320}
FIXED = {(1,): (962325,), (3, 4): (975628, 972954), (9, 8): (962499, 962494), (27, 32): (962324, 962328), (27, 24, 32): (964917, 976141, 973525), (27, 36, 32): (975851, 973203, 963277), (81, 72, 64): (962650, 962658, 962657), (243, 216, 256): (962490, 962492, 962324), (243, 288, 256): (962324, 962490, 962492), (243, 216, 192, 256): (964863, 965094, 976655, 974095), (243, 216, 288, 256): (965003, 976366, 973774, 963457), (243, 324, 288, 256): (976054, 973427, 963464, 963356), (2187, 1944, 1728, 2048): (962655, 962661, 962666, 962325), (2187, 1944, 2304, 2048): (962493, 962497, 962495, 962490), (2187, 2592, 2304, 2048): (962325, 962655, 962661, 962666), (6561, 7776, 6912, 8192): (962322, 962493, 962489, 962320)}
GRID = 10**7
def mpq(x): return mp.mpf(x.numerator)/x.denominator
def gridceil(v):
    k = int(mp.ceil(v*GRID)); assert k - v*GRID > mp.mpf(10)**-40
    return k
PC = {}
def price(n, ws):
    """upper bound, in units of 1e-7 bit, for the entropy of sum ws_i W_i, W_i in {(1-n)//2..(n+1)//2}, E(2W_i-1)^2 <= KS[n]"""
    if (n, ws) in PC: return PC[(n, ws)]
    syms = list(range((1 - n)//2, (n + 1)//2 + 1)); ks = mpq(KS[n])
    if n == 1:
        keys = {0}
        for a in ws: keys = {k + a*j for k in keys for j in syms}
        out = GRID if len(ws) == 1 else gridceil(mp.log(len(keys), 2))
        PC[(n, ws)] = out; return out
    # same t at all positions: for every value of the statistic keep the least energy sum (2j-1)^2
    best = {0: 0}
    for a in ws:
        nb = {}
        for k, e in best.items():
            for j in syms:
                kk = k + a*j; ee = e + (2*j - 1)**2
                if ee < nb.get(kk, 10**9): nb[kk] = ee
        best = nb
    cnt = {}
    for e in best.values(): cnt[e] = cnt.get(e, 0) + 1
    out = 10**30
    for delta in (0, 3, 7, 11, 16):
        u = mp.mpf(TAU[n])/10**6 + mp.mpf(delta)/1000
        val = mp.log(sum(c*u**e for e, c in cnt.items()), 2) + len(ws)*ks*mp.log(1/u, 2)
        out = min(out, gridceil(val))
    if n == 13 and ws in FIXED:
        ts = [mp.mpf(x)/10**6 for x in FIXED[ws]]
        bestp = {0: mp.mpf(1)}
        for a, t in zip(ws, ts):
            tab = {j: t**((2*j - 1)**2) for j in syms}; nb = {}
            for k, p in bestp.items():
                for j in syms:
                    kk = k + a*j; pp = p*tab[j]
                    if pp > nb.get(kk, 0): nb[kk] = pp
            bestp = nb
        val = mp.log(sum(bestp.values()), 2) + ks*sum(mp.log(1/t, 2) for t in ts)
        out = min(out, gridceil(val))
    PC[(n, ws)] = out; return out
STATS = {}
def mean(beta, L, n=13, maxgroup=4, maxdur=8):
    B = beta*DEN; assert B.denominator == 1; B = int(B)
    cuts = sorted({(a - u*C) % DEN for a in (0, B) for u in range(L + 1)} | {DEN})
    assert cuts[0] == 0
    unit = price(n, (1,)); charge = 0; used = {}
    for lo, hi in zip(cuts, cuts[1:]):
        x2 = lo + hi                                           # twice the midpoint phase at time 0
        ph = [(x2 + 2*u*C) % (2*DEN) for u in range(L)]
        ds = [1 if p >= 2*(DEN - C) else 2 for p in ph]        # valuation at each time (wrap of the forward rotation)
        act = [u for u, p in enumerate(ph) if p < 2*B]
        cum = [0]
        for d in ds: cum.append(cum[-1] + d)
        dp = [0]; choice = []
        for h, j in enumerate(act):
            best = dp[-1] + unit; pick = 1
            for a in range(h - 1, max(-1, h - maxgroup), -1):
                i = act[a]
                if j - i > maxdur: break
                ws = tuple(3**(j - v)*2**(cum[v] - cum[i]) for v in act[a:h + 1])
                val = dp[a] + price(n, ws)
                if val < best: best = val; pick = h + 1 - a
            dp.append(best); choice.append(pick)
        # group-size statistics along the optimal path
        h = len(act)
        while h > 0:
            used[choice[h - 1]] = used.get(choice[h - 1], 0) + (hi - lo); h -= choice[h - 1]
        charge += (hi - lo)*dp[-1]
    eps = Fr(12*L*(L + 1), DEN)
    STATS[(beta, L)] = (len(cuts) - 1, {k: float(Fr(v, DEN*L)) for k, v in sorted(used.items())})
    return (Fr(charge, DEN*L*GRID) + eps*Fr(unit, GRID))/eta
def rows(beta, cap, L, join=False):
    hh = mean(beta, L)
    if join:
        assert L*(L - 1) < 4*J//2
        hh = max(hh, mean(beta, L - 1))
    tb = (128*J - 1).bit_length() + 1
    single = {1: Fr(1), 2: Fr(price(3, (1,)), GRID), 3: Fr(price(7, (1,)), GRID)}
    def margin(r, p, u, group):
        p = Fr(p); u = Fr(u)
        charge = hh if group else beta/eta*single[r]
        if r == 1: return J - tb - (u*(J + 1)/TH + 2)*charge
        k0 = 2*r + 2; ff = prod(1 + 2**(a + 6)*Wd**(a + 1) for a in range(r - 1))
        ell = (u*(J + 1) + k0 + r + 2)/TH + 1
        assert (p - r)*J > 2*r + 2 and 20*(ell + 1) < 128*J
        if group and join: assert ell > L*(L - 1)             # every position lies in a complete block
        return min(Fr(r), p - 1)*J - r*(2 + tb) - (ff - 1).bit_length() - 2*r - 4 - charge*ell - (0 if (join and group) else 5*L)
    rws = [(1, 0, '2.5', False), (2, '2.5', '2.5', False), (2, 3, 3, False), (2, 3, '3.8', False), (3, '3.8', '3.8', False), (3, 4, 4, False), (3, 4, '4.25', False), (4, '4.9', '4.9', True), (4, 5, 5, True), (4, 5, cap, True)]
    res = [margin(*d) for d in rws]
    for p in (Fr('4.25'), Fr('4.9')):
        res.append((2*p + 2)*J/3 - 50000 - 4*(J.bit_length() + 7) - (p*(J + 1)/TH + 7/TH + 1)*Fr('2.898')*beta/eta)
    return hh, [x.__floor__() for x in res]
assert 1 + Fr('4.054323765') + Fr(3, J) < Fr('5.054325')
CAP = Fr('5.054325')
claims = {('.43555', 384, False): (12541752, 15595), ('.43560', 384, False): (None, 2019), ('.43561', 768, True): (None, 2541), ('.435618', 768, True): (12543354, 369)}
for (b, L, join), (cst, bits) in claims.items():
    hh, res = rows(Fr(b), CAP, L, join)
    ncell, used = STATS[(Fr(b), L)]
    print('beta %s, block %d%s: %d phase cells; mean price per step x1e7 = %d%s; 12 margins %s -> minimum %d bits at row %d (claimed %d)  [%.0f s]'
          % (b, L, ' joined with %d' % (L - 1) if join else '', ncell, ceil(hh*GRID), '' if cst is None else ' (claimed %d)' % cst, res, min(res), 1 + res.index(min(res)), bits, time.time() - t0), flush=True)
    print('      share of eligible marks by group size on the optimal path: %s ; distinct priced weight tuples so far: %d' % ({k: round(v/float(Fr(b)), 4) for k, v in used.items()}, len(PC)))
# how the margin moves: beta and the height exponent
def mrg(b, cap, L=768, join=True): return min(rows(Fr(b), Fr(cap), L, join)[1])
print('sensitivity at the 1.435618 row: beta +1e-6 -> %d bits ; cap 5.054325 -> 5.054326: %d bits ; cap 5.05493 (Round 13): %d bits' % (mrg('.435619', '5.054325'), mrg('.435618', '5.054326'), mrg('.435618', '5.05493')))
print('without the complete-block join (768 with the 5L charge): %d bits ; with 384-step blocks at .435618: %d bits' % (mrg('.435618', '5.054325', 768, False), mrg('.435618', '5.054325', 384, False)))
# Gibbs inequality sanity on random joint laws for one four-time tuple
import random
rng = random.Random(14); ws = (243, 216, 192, 256); ts = [x/10**6 for x in FIXED[ws]]; syms = list(range(-6, 8))
bestp = {0: 1.0}
for a, t in zip(ws, ts):
    nb = {}
    for k, p in bestp.items():
        for j in syms:
            kk = k + a*j; pp = p*t**((2*j - 1)**2)
            if pp > nb.get(kk, 0): nb[kk] = pp
    bestp = nb
import math
logZ = math.log2(sum(bestp.values())); worst = 1e9
for trial in range(200):
    pts = [tuple(rng.choice(syms) for _ in range(4)) for _ in range(rng.choice((5, 50, 500)))]
    w = [rng.random()**rng.choice((1, 6)) for _ in pts]; tot = sum(w)
    law = {}
    for q, v in zip(pts, w):
        key = sum(a*j for a, j in zip(ws, q)); law[key] = law.get(key, 0) + v/tot
    Hh = -sum(v*math.log2(v) for v in law.values())
    bound = logZ + sum(sum(v/tot*(2*q[i] - 1)**2 for q, v in zip(pts, w))*math.log2(1/ts[i]) for i in range(4))
    worst = min(worst, bound - Hh)
print('Gibbs cross-entropy bound on 200 random joint laws of a four-time tuple: min [bound - entropy] = %.4f (must be >= 0)   [%.0f s]' % (worst, time.time() - t0))
