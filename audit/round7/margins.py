# Independent recomputation of the two tail tables (my own cost recurrence, entropies by mpmath, exact fibers).
from fractions import Fraction as Fr
from math import factorial, prod
import mpmath as mp
mp.mp.dps = 60
theta = mp.log(3, 2)
TH0 = Fr(792481, 500000)
assert 3**500000 > 2**792481 and mp.mpf(TH0.numerator)/TH0.denominator < theta
print("theta_0 = 792481/500000 = %s < log2(3) = %s ; (792481/50000 would be %s)" % (mp.nstr(mp.mpf(792481)/500000, 12), mp.nstr(theta, 12), mp.nstr(mp.mpf(792481)/50000, 8)))
def costs(D, top, g2):
    w = [Fr(1)]; parts = [""]
    for m in range(1, top + 1):
        opts = []
        for t in range(2, 9):
            k = t*(t-1)//2
            if k <= m: opts.append((w[m-k]*Fr(factorial(t)*D**t, prod(D - i for i in range(t))), parts[m-k] + "V%d " % t))
            k = t*t
            if k <= m: opts.append((w[m-k]*Fr(2**t*factorial(t)*D, D - t*t), parts[m-k] + "S%d " % t))
        if m >= 6 and g2 is not None: opts.append((w[m-6]*g2, parts[m-6] + "G "))
        best = min(opts, key=lambda o: o[0]); w.append(best[0]); parts.append(best[1])
    return w, parts
def table(name, beta, rows, D, J, width, j0, g2):
    w, parts = costs(D, 12, g2)
    eta = 1 - mp.mpf(2)**-20
    t = int(mp.ceil(mp.log(40*j0, 2)))
    assert (J + 1)*12*width*40*j0*2**20 < 2**j0
    worst = None
    out = []
    for (r, p, c, kind, lower) in rows:
        E = (p + (p + c + r + 2 + mp.mpf(TH0.numerator)/TH0.denominator)/j0)/(mp.mpf(TH0.numerator)/TH0.denominator)
        assert 4*(E + mp.mpf(1)/j0) < 40
        if r == 1:
            h = mp.mpf(1); fb = 0
            gap = j0 - t - beta*(E*j0 + 1)
        else:
            U = (1 + (1 + mp.mpf(1)/J)*sum(mp.mpf(x.numerator)/x.denominator for x in w[1:r]))/4
            h = mp.log(2*mp.pi*mp.e*(U + mp.mpf(1)/12), 2)/2
            fiber = prod(1 + 2**(m + 6)*width**(m + 1) for m in range(r - 1))
            fb = (fiber - 1).bit_length()
            gap = r*(j0 - 1 - t) - fb - beta*E*j0*h/eta
            if kind == 'q':  gap -= mp.mpf(j0)/4 + 28          # partial last level, 5/4 table
            if kind == 't':  gap -= 21 + (11 - lower)*(j0 + 1) # partial last level, 13/10 table
        out.append((r, p, float(h), fb, int(mp.floor(gap))))
        if worst is None or gap < worst[0]: worst = (gap, r, p)
    return out, worst, w, parts
# ---- 5/4 with Rhin: D = 32768, J = 16384, width = 4D, j0 = 262144, G2 cost 13D/(D-6)
D, J, j0 = 32768, 16384, 262144
rows54 = [(r, mp.mpf(r + 2), 2*r + 3, '', None) for r in range(1, 12)] + [(12, mp.mpf(55)/4, 0, '', None), (13, mp.mpf(14), 27, 'q', None), (13, mp.mpf(143)/10, 14, '', None)]
out, worst, w, parts = table("5/4", mp.mpf(1)/4, rows54, D, J, 4*D, j0, Fr(13*D, D - 6))
claimed54 = [138071, 207312, 272526, 324904, 368249, 362041, 392739, 370078, 288849, 249034, 145109, 30242, 40263, 35120]
print("5/4 table (Rhin): my margins at j0 vs the paper's (mine use the unrounded entropy, so they are a little larger)")
for (r, p, h, fb, g), cl in zip(out, claimed54):
    print("   r=%2d p=%-6s h=%.4f fiber bits=%4d margin=%7d  paper %7d  %s" % (r, mp.nstr(p, 5), h, fb, g, cl, "ok" if g >= cl and g - cl < 400 else "CHECK"))
print("   block choice for orders 0..12:", " | ".join(p.strip() or "1" for p in parts))
print("   spectral costs w_1..w_12:", ", ".join("%.3f" % float(x) for x in w[1:]))
# largest beta the same 14 rows would carry
def maxbeta(rows, D, J, width, j0, g2, lo, hi):
    for _ in range(60):
        mid = (lo + hi)/2
        o, wst, _, _ = table("", mid, rows, D, J, width, j0, g2)
        if wst[0] > 0: lo = mid
        else: hi = mid
    return lo
print("   largest width these rows carry: %s" % mp.nstr(maxbeta(rows54, D, J, 4*D, j0, Fr(13*D, D - 6), mp.mpf('0.2'), mp.mpf('0.3')), 6))
# ---- 13/10 with the derived bound X < 2^125 M^11: G2 cost 12(D+11)/(D-6)
g2 = Fr(12*(D + 11), D - 6)
rows1310 = [(r, mp.mpf(r + 2), 2*r + 3, '', None) for r in range(1, 9)] + [(9, mp.mpf(1047)/100, 0, '', None)]
for u in range(1047, 1100):
    rows1310.append((10, mp.mpf(u + 1)/100, 125 if u == 1099 else 0, 't', mp.mpf(u)/100))
out2, worst2, w2, parts2 = table("13/10", mp.mpf(3)/10, rows1310, D, J, 4*D, j0, g2)
claimed = [113262, 143932, 169773, 180214, 179821, 119965, 110654, 39201, 15915, 11350]
print("13/10 table: %d rows; first ten margins mine/paper:" % len(out2), ", ".join("%d/%d" % (o[4], c) for o, c in zip(out2, claimed)))
print("   all rows positive: %s ; smallest margin %d bits at r=%d, upper power %s ; last row margin %d (paper 24995)" %
      (all(o[4] > 0 for o in out2), int(mp.floor(worst2[0])), worst2[1], mp.nstr(worst2[2], 6), out2[-1][4]))
print("   largest width these 62 rows carry: %s" % mp.nstr(maxbeta(rows1310, D, J, 4*D, j0, g2, mp.mpf('0.25'), mp.mpf('0.35')), 6))
# sensitivity: what if the order-six cost were 13 instead of 12(D+11)/(D-6), or the height cap were worse?
o3, w3, _, _ = table("", mp.mpf(3)/10, rows1310, D, J, 4*D, j0, Fr(13*D, D - 6))
print("   same 62 rows with order-six cost 13D/(D-6) instead: smallest margin %d bits (so 13/10 %s on the sharper cost)" % (int(mp.floor(w3[0])), "depends" if w3[0] < 0 else "does not depend"))
o4, w4, _, _ = table("", mp.mpf(3)/10, rows1310, D, J, 4*D, j0, None)
print("   same rows with no order-six block at all: smallest margin %d bits" % int(mp.floor(w4[0])))
