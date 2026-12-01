# Independent recomputation of the nine tail rows, the entropy costs and the 108 finite slabs at 843/2500.
import csv, sys
from fractions import Fraction as Fr
from math import factorial, prod
import mpmath as mp
mp.mp.dps = 60
theta = mp.log(3, 2)
TH0 = Fr(792481, 500000); assert 3**500000 > 2**792481
th0 = mp.mpf(792481)/500000
D, J, j0 = 32768, 16384, 262144
W = 4*D
def costs(top, g2):
    w = [Fr(1)]; parts = [""]
    for m in range(1, top + 1):
        opts = []
        for t in range(2, 9):
            k = t*(t - 1)//2
            if k <= m: opts.append((w[m-k]*Fr(factorial(t)*D**t, prod(D - i for i in range(t))), parts[m-k] + "V%d " % t))
            k = t*t
            if k <= m: opts.append((w[m-k]*Fr(2**t*factorial(t)*D, D - t*t), parts[m-k] + "S%d " % t))
        if m >= 6: opts.append((w[m-6]*g2, parts[m-6] + "G "))
        b = min(opts, key=lambda o: o[0]); w.append(b[0]); parts.append(b[1])
    return w, parts
w, parts = costs(8, Fr(12*(D + 11), D - 6))
wf = [mp.mpf(x.numerator)/x.denominator for x in w]
def h(r):
    if r == 1: return mp.mpf(1)
    U = (1 + (1 + mp.mpf(1)/J)*sum(wf[1:r]))/4
    return mp.log(2*mp.pi*mp.e*(U + mp.mpf(1)/12), 2)/2
print("spectral costs w_1..w_7:", ", ".join("%.4f" % float(x) for x in wf[1:8]), "| blocks:", " | ".join(p.strip() for p in parts[1:8]))
paper_h = [1, 1.916, 2.485, 2.916, 3.255, 3.659, 3.860, 4.146]
print("entropy costs h_1..h_8 (exact / paper's rounded-up value):", ", ".join("%s/%s" % (mp.nstr(h(r), 7), paper_h[r-1]) for r in range(1, 9)))
assert all(h(r) <= paper_h[r-1] and paper_h[r-1] - h(r) < 0.001 for r in range(1, 9))
# last round's values with the order-six cost 13D/(D-6)
w13, _ = costs(8, Fr(13*D, D - 6)); w13f = [mp.mpf(x.numerator)/x.denominator for x in w13]
h13 = lambda r: mp.log(2*mp.pi*mp.e*((1 + (1 + mp.mpf(1)/J)*sum(w13f[1:r]))/4 + mp.mpf(1)/12), 2)/2
print("   with the older order-six cost 13D/(D-6): h_7 = %s, h_8 = %s" % (mp.nstr(h13(7), 6), mp.nstr(h13(8), 6)))
eta = 1 - mp.mpf(2)**-20; t = int(mp.ceil(mp.log(40*j0, 2)))
assert (1 + J)*7*W*40*j0*2**20 < 2**j0
def margin(beta, r, p, c, partial, hfun=None, rounded=False):
    R = (p + (p + c + r + 2 + th0)/j0)/th0
    assert 4*(R + mp.mpf(1)/j0) < 40
    if r == 1: return j0 - t - beta*(R*j0 + 1)
    hr = mp.mpf(str(paper_h[r-1])) if rounded else h(r)
    fb = (prod(1 + 2**(a + 6)*W**(a + 1) for a in range(r - 1)) - 1).bit_length()
    gap = r*(j0 - 1 - t) - fb - beta*R*j0*hr/eta
    if partial:
        assert r <= p <= r + 1 and (p - r)*j0 >= 2*(r - 1) + 1          # X >= m^p >= C_{r-1} m^r
        gap -= 2*r + 1 + (r + 1 - p)*(j0 + 1)
    return gap
rows = [(r, mp.mpf(r + 2), 2*r + 3, False, "C_%d m^%d" % (r + 1, r + 2)) for r in range(1, 6)]
rows += [(6, mp.mpf('7.40'), 0, False, "m^7.40"), (7, mp.mpf('7.40'), 15, True, "partial, at m^7.40"), (7, mp.mpf(8), 15, True, "partial, at C_7 m^8"),
         (7, mp.mpf('8.519'), 0, False, "m^8.519"), (8, mp.mpf('8.519'), 0, True, "partial, at m^8.519"), (8, mp.mpf('8.79'), 0, True, "partial, at m^8.79")]
paper = [94803, 96777, 93325, 72565, 39630, 62313, 84049, 112170, 468, 463, 8842]
beta = mp.mpf(843)/2500 + mp.mpf(2)**-40
print("tail rows at j = 262144, width 843/2500 + 2^-40: my margin with exact entropies / with the paper's rounded entropies / archive")
allok = True
for (r, p, c, partial, label), pm in zip(rows, paper):
    g1 = margin(beta, r, p, c, partial); g2 = margin(beta, r, p, c, partial, rounded=True)
    allok &= (g2 > 0) and int(mp.floor(g2)) == pm
    print("   %d levels, upper height %-22s %8d / %8d / %8d" % (r, label, int(mp.floor(g1)), int(mp.floor(g2)), pm))
print("   all rows positive and equal to the archive's figures when its rounded entropies are used:", allok)
def maxbeta(rounded):
    lo, hi = mp.mpf('0.33'), mp.mpf('0.35')
    for _ in range(60):
        mid = (lo + hi)/2
        if all(margin(mid, r, p, c, partial, rounded=rounded) > 0 for (r, p, c, partial, _) in rows): lo = mid
        else: hi = mid
    return lo
print("   largest width these rows carry: %s with the rounded entropies, %s with exact ones (claimed 0.3372)" % (mp.nstr(maxbeta(True), 7), mp.nstr(maxbeta(False), 7)))
# heights are covered contiguously: 0 .. C2 m^3 .. C6 m^7 .. m^7.40 .. C7 m^8 .. m^8.519 .. m^8.79
print("   junction of the two tight rows: 1 + 7 h_8/h_7 = %s (the split is at 8.519)" % mp.nstr(1 + 7*h(8)/h(7), 7))
# ---- finite range: 108 slabs at 843/2500 with the extra 1/12 bit for rank zero
rws = [r for r in csv.reader(open(sys.argv[1])) if r and r[0].isdigit()]
assert len(rws) == 108
last = 14; tight = 0; arg = None
for r in rws:
    j, u, ell = int(r[0]), int(r[1]), int(r[3])
    assert j == last and 12*(ell + 1) < (1 << j); last = u
    # exact: (3(l+1))^(12*2500) * 2^(12*843*(l+1) + 2500) < 2^(12*2500*j)
    assert (3*(ell + 1))**30000 << (12*843*(ell + 1) + 2500) < 1 << (30000*j)
    side = (mp.log(3*(ell + 1), 2) + mp.mpf(843)/2500*(ell + 1) + mp.mpf(1)/12)/j
    if side > tight: tight = side; arg = (j, u, ell)
assert last == 262144
print("finite range: all 108 slabs satisfy log2(3(l+1)) + (843/2500)(l+1) + 1/12 < j exactly, at 843/2500 itself for every row; tightest ratio %s at %s" % (mp.nstr(tight, 5), arg))
