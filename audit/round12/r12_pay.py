# Round 12, cycles: my own recomputation of (a) the dilation stencils, (b) the 160-step grouped price for 5x+1,
# (c) the margins at beta = .520 and .525.  Nothing imported from the archive (the stencil sets T_a are data, retyped).
from fractions import Fraction as Fr
from math import prod, ceil, floor
import mpmath as mp, sys, time, itertools, random
mp.mp.dps = 120
t0 = time.time()
TA = [(), (1,), (1,2), (1,2,3), (1,2,3,5), (1,2,3,5,7), (1,2,3,4,5,7), (1,2,3,4,5,7,11), (1,2,3,5,7,8,11,13), (1,2,3,4,5,7,9,11,13),
      (1,2,3,4,5,7,9,11,13,17), (1,2,3,5,7,8,9,11,13,17,19), (1,2,3,5,6,7,8,9,11,13,17,19), (1,2,3,4,5,7,9,11,13,16,17,19,23), (1,2,5,6,7,8,9,11,13,15,17,19,20,25)]
H = 55; D = 32768; G = 32768; eta = 1 - Fr(1, 2**20); L = 160; MAXG = 64; GRID = 1024
def clog2_grid(x):
    """ceil(1024*log2(x)) for a positive rational or integer x (guarded against near-integers)"""
    v = 1024*mp.log(mp.mpf(x.numerator)/x.denominator if isinstance(x, Fr) else mp.mpf(x), 2)
    k = int(mp.ceil(v)); assert k - v > mp.mpf(10)**-60 or v == k
    return k
ws = [None]; widths = [1]; masses = [1]; degs = [0]
for a, T in enumerate(TA[1:], 1):
    q = [1]
    for d in T:
        q = [x - y for x, y in zip(q + [0]*d, [0]*d + q)]
    assert sum(q) == 0
    # zero of exact order a at Z = 1
    assert all(sum(c*i**k for i, c in enumerate(q)) == 0 for k in range(a)) and sum(c*i**a for i, c in enumerate(q)) != 0
    v = sum(c*c for c in q)
    b = [sum(q[i]*q[i + d] for i in range(len(q) - d)) for d in range(1, len(q))]
    s = sum(x for x in b if x > 0); t = -sum(x for x in b if x < 0)
    assert 2*(t - s) == v and t > s
    Z = Fr(t**(H + 1) - s**(H + 1), t - s)
    w = (v + 2*Fr(s**(H + 1))/Z)*Fr(D, D - 1)
    ws.append(w); widths.append(D*(len(q) - 1)**(H + 1)); masses.append(v); degs.append(len(q) - 1)
print('stencil masses v_a:', masses[1:], '(claimed 2,4,6,8,10,12,16,16,20,24,28,36,44,52)')
print('degrees:', degs[1:], '; largest correction 2 s^56/Z relative to v: %.3e ; log2 of the largest width: %.1f bits' % (max(float((w*Fr(D - 1, D) - v)/v) for w, v in zip(ws[1:], masses[1:])), float(mp.log(max(widths), 2))))
# brute-force test of the telescoping inequality E|Q(e^{ixU|A-B|})|^2 <= v + 2 s^(h+1)/Z on small cases
rng = random.Random(1); worst = -1e9
for a in (1, 2, 3, 4, 5):
    q = [1]
    for d in TA[a]: q = [x - y for x, y in zip(q + [0]*d, [0]*d + q)]
    v = sum(c*c for c in q); b = {d: sum(q[i]*q[i + d] for i in range(len(q) - d)) for d in range(1, len(q))}
    P = {d: x for d, x in b.items() if x > 0}; Nn = {d: -x for d, x in b.items() if x < 0}
    s = sum(P.values()); t = sum(Nn.values())
    for h in (0, 1, 2, 3):
        def conv(m1, m2):
            r = {}
            for i, x in m1.items():
                for j, y in m2.items(): r[i*j] = r.get(i*j, 0) + x*y
            return r
        def power(m, e):
            r = {1: 1}
            for _ in range(e): r = conv(r, m)
            return r
        Lh = {}
        for i in range(h + 1):
            for k_, x in conv(power(P, i), power(Nn, h - i)).items(): Lh[k_] = Lh.get(k_, 0) + x
        Zm = sum(Lh.values()); assert Zm*(t - s) == t**(h + 1) - s**(h + 1)
        for Dd in (2, 3, 5):
            for trial in range(6):
                x = mp.mpf(rng.random())*2*mp.pi
                val = mp.mpf(0)
                for U, wgt in Lh.items():
                    for A in range(Dd):
                        for B in range(Dd):
                            z = mp.expj(x*U*abs(A - B))
                            val += wgt*abs(sum(c*z**i for i, c in enumerate(q)))**2
                val /= Zm*Dd*Dd
                worst = max(worst, float(val - (v + mp.mpf(2*s**(h + 1))/Zm)))
print('telescoping bound, brute force on 5 stencils x 4 depths x 3 widths x 6 angles: max of [E|Q|^2 - (v + 2 s^(h+1)/Z)] = %.3e (must be <= 0)' % worst)
# ---- grouped time symbols on the rational rotation
DEN = 10**12; C = 321928094887
assert Fr(C, DEN) < Fr(int(mp.floor((mp.log(5, 2) - 2)*10**30)), 10**30) and (mp.log(5, 2) - 2)*DEN < C + 1
LOGCACHE = {}
def lg(n):
    if n not in LOGCACHE: LOGCACHE[n] = clog2_grid(n)
    return LOGCACHE[n]
def cells(b):
    cuts = sorted({(c + t*C) % DEN for t in range(L + 1) for c in (0, b)} | {DEN, 0})
    out = []
    for lo, hi in zip(cuts, cuts[1:]):
        x2 = lo + hi                                   # twice the midpoint
        rank2 = [(x2 - 2*t*C) % (2*DEN) for t in range(L)]
        elig = [r < 2*b for r in rank2]; clock = [2 + (r < 2*C) for r in rank2]
        opts = []
        for t in range(L):
            row = []
            if elig[t]:
                n = 1
                for u in range(t - 1, max(-1, t - MAXG), -1):
                    n = n*2**clock[u] + (5**(t - u) if elig[u] else 0)
                    if elig[u]: row.append((u, lg(n)))
            opts.append((elig[t], row))
        out.append((hi - lo, opts))
    return out
def prices(beta):
    b = int(beta*DEN); assert Fr(b, DEN) == beta
    cl = cells(b)
    hs = [None, Fr(1)]; cs = [None, beta/eta]
    for r in range(2, 16):
        var = (1 + (1 + Fr(1, G))*sum(ws[1:r]))/4
        k = clog2_grid(Fr(1708, 100)*(var + Fr(1, 12)))
        hh = (k + 1)//2                                # ceil(k/2), in units of 1/1024 bit
        charge = 0
        for length, opts in cl:
            dp = [0]
            for ok, others in opts:
                dp.append(min([dp[-1] + hh] + [dp[u] + hh + c for u, c in others]) if ok else dp[-1])
            charge += length*dp[-1]
        h = Fr(hh, GRID); hs.append(h)
        eps = Fr(12*L*(L + 1), DEN)
        cs.append((Fr(charge, DEN*GRID*L) + eps*h)/eta)
    return hs, cs, len(cl)
J = 2**22; TH = Fr('2.32192'); assert 2**232192 < 5**100000
def margins(beta, cap=Fr('15.65501')):
    hs, cs, ncell = prices(beta)
    assert 1 + Fr('14.655') + Fr(2, J) < cap
    assert (max(widths)*(G + 1)*128*J) << 20 < 1 << J
    over = []
    for r in range(1, 16):
        W = max(widths[:r]); f = prod(1 + 2**(a + 6)*W**(a + 1) for a in range(r - 1))
        over.append(r*(2 + (128*J - 1).bit_length()) + (f - 1).bit_length() + 8*r + 1000)
    def bound(r, p):
        if r > 1 and (p - r)*J < 2*r + 4: return Fr(-100*J)
        ell = (max(p, 1)*(J + 1) + 4*r + 10)/TH + 1
        assert 4*(ell + 1) < 128*J
        dim = 1 if r == 1 else min(Fr(r), p - 1)
        return dim*J - over[r - 1] - ell*cs[r] - L*hs[r]
    p0 = Fr(0); worst = None
    while p0 < cap:
        p1 = min(p0 + Fr(1, 200), cap)
        arr = [bound(r, p0) - (p1 - p0)*(J + 1)*cs[r]/TH for r in range(1, 16)]
        q = max(arr)
        if worst is None or q < worst[0]: worst = (q, p0, 1 + arr.index(q))
        p0 = p1
    return worst, cs, hs, over, ncell
for beta, claim in ((Fr('.520'), 303842), (Fr('.525'), 2252)):
    (q, p0, r), cs, hs, over, ncell = margins(beta)
    print('beta %s: %d phase cells; minimum margin %d bits at p = %s, level %d (claimed %d); per-step prices x1e5: %s' % (beta, ncell, floor(q), p0, r, claim, [ceil(c*100000) for c in cs[1:]]))
    print('    fibre overhead at 15 levels: %d bits of J = %d ; h_15 = %.5f bits' % (over[14], J, float(hs[15])))
# how far can beta go?
lo, hi = 5250, 5300
while hi - lo > 1:
    mid = (lo + hi)//2
    if margins(Fr(mid, 10**4))[0][0] > 0: lo = mid
    else: hi = mid
print('largest beta on a 1e-4 grid with positive margin: %.4f   [%.0f s]' % (lo/10**4, time.time() - t0))
