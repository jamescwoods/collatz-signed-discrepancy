# Independent check of the conditional (energy-hypothesis) numbers: Gibbs charges, thresholds and the strip optimisation (my own LP).
from fractions import Fraction as Fr
from itertools import combinations
import mpmath as mp
mp.mp.dps = 50
TH = Fr('1.58496250'); PM = Fr('5.116201')
th = mp.log(3, 2)
th_lo = Fr(int(mp.floor(th*10**40)), 10**40); th_hi = th_lo + Fr(1, 10**40)
H4 = {1: Fr(1), 2: Fr('1.811278126'), 3: Fr('2.447753933'), 4: Fr('2.897193197')}
def L2(q): return mp.log(mp.mpf(q.numerator)/q.denominator, 2)
def down(v, d=30): return Fr(int(mp.floor(v*mp.mpf(10)**d)), 10**d)
def up(v, d=30): return Fr(int(mp.floor(v*mp.mpf(10)**d)) + 1, 10**d)
# ---- Gibbs charges for supports {-n, -n+2, ..., n} ----
def gibbs(n, t):
    w = {j: t**((2*j - n)**2) for j in range(n+1)}
    Z = sum(w.values()); return w, Z
def disc_general(w, Z, A, B):
    fib = {}
    for x, wx in w.items():
        for y, wy in w.items():
            z = A*x + B*y
            if wx*wy > fib.get(z, 0): fib[z] = wx*wy
    return L2(Z*Z/sum(fib.values()))
SPEC = {5: (Fr('.91054'), Fr('2.198895')), 10: (Fr('.95151'), Fr('2.707463')), 11: (Fr('.95572'), Fr('2.776461'))}
HN = {}; DN = {}
print("n, trial t, Gibbs charge log2(Z/t^n) (claimed ceiling), optimum over t, discounts (3,4) and (9,8)")
for n, (t, cap) in SPEC.items():
    w, Z = gibbs(n, t); h = L2(Z) - n*L2(t)
    g = lambda s: mp.log(sum(s**((2*j - n)**2) for j in range(n+1)), 2) - n*mp.log(s, 2)
    topt = mp.findroot(lambda s: mp.diff(g, s), float(t))
    d34 = disc_general(w, Z, 3, 4); d98 = disc_general(w, Z, 9, 8)
    print("  %2d  %s  %.7f (%s)  min %.7f at t = %.5f   %.7f  %.7f" % (n, t, float(h), cap, float(g(topt)), float(topt), float(d34), float(d98)))
    assert h < mp.mpf(cap.numerator)/cap.denominator
    HN[n] = cap; DN[n] = (down(d34, 7), max(Fr(0), down(d98, 7)))
assert DN[5] == (Fr('0.0324623'), Fr(0)) and DN[10] == (Fr('0.1739255'), Fr('0.0001141')) and DN[11] == (Fr('0.2040650'), Fr('0.0002975'))
c10 = 2 - 2*HN[10]/H4[4]; c11 = 4 - 4*HN[11]/H4[4]
print("break-even c: ten-term %.6f (= %s), eleven-term %.6f (= %s)" % (float(c10), c10, float(c11), c11))
assert c10 == Fr(379460394, 2897193197) and c11 == Fr(482928788, 2897193197)
# two-leading-bit entropy bound 1.5
mx = max(float(-sum(q*mp.log(q, 2) for q in ((1-p)*(1-r), p*(1-r) + r*(1-p), p*r) if q > 0)) for p in [mp.mpf(i)/50 for i in range(51)] for r in [mp.mpf(i)/50 for i in range(51)])
print("max entropy of the sum of two independent Bernoulli bits: %.6f (<= 1.5)" % mx)
# ---- Round 9 charges with pair discounts (same construction as in my Round 9 audit) ----
def disc9(n, t, A, B):
    S = range((1-n)//2, (1+n)//2+1); a = {w_: t**((2*w_-1)**2) for w_ in S}
    Z = sum(a.values()); fib = {}
    for x in S:
        for y in S:
            z = A*x + B*y; fib[z] = max(fib.get(z, 0), a[x]*a[y])
    return down(L2(Z*Z/sum(fib.values())))
D34 = {3: disc9(7, Fr('0.93265'), 3, 4), 4: disc9(13, Fr('0.96232'), 3, 4)}
D98 = {3: disc9(7, Fr('0.93265'), 9, 8), 4: disc9(13, Fr('0.96232'), 9, 8)}
def charges(B):
    a_lo, a_hi = 2*th_lo-3, 2*th_hi-3; c_lo, c_hi = 2-th_hi, 2-th_lo
    if B > c_hi:
        f1 = B - c_hi; f2 = a_lo - B + c_lo
        assert 0 < f1 and B - c_lo < a_lo and 2*a_hi < min(B, c_lo)
    else:
        assert a_hi < B < min(c_lo, 2*a_lo); f1 = Fr(0); f2 = B - a_hi
    A = {1: B, 2: B*H4[2], 'pure': Fr(3, 2)*B}
    for r in (3, 4): A[r] = B*H4[r] - f1*D34[r] - f2*D98[r]
    for n in (5, 10, 11): A[n] = B*HN[n] - f1*DN[n][0] - f2*DN[n][1]
    return A
def solve3(M, rhs):
    def det(m): return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0]) + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
    d = det(M)
    if d == 0: return None
    out = []
    for c in range(3):
        Mc = [row[:] for row in M]
        for r_ in range(3): Mc[r_][c] = rhs[r_]
        out.append(det(Mc)/d)
    return out
def lp(fs, lo, hi, integer):
    cons = [((a, b, Fr(-1)), -c0) for a, b, c0 in fs]
    cons += [((Fr(1), Fr(0), Fr(0)), hi), ((Fr(-1), Fr(0), Fr(0)), -lo), ((Fr(0), Fr(1), Fr(0)), Fr(0) if integer else Fr(1)), ((Fr(0), Fr(-1), Fr(0)), Fr(0))]
    best = None
    for trip in combinations(range(len(cons)), 3):
        sol = solve3([list(cons[i][0]) for i in trip], [cons[i][1] for i in trip])
        if sol is None: continue
        p, v, s = sol
        if all(a*p + b*v + c*s <= r_ for (a, b, c), r_ in cons) and (best is None or s < best[0]): best = (s, p, v)
    return best
def strip_lines(lo, c):
    out = [(Fr(1), Fr(0), Fr(1), 1)]
    for r in (2, 3, 4):
        if lo < r: continue
        if lo >= r+1: out.append((Fr(r), Fr(0), Fr(1), r)); continue
        out.append((Fr(-1), Fr(1), Fr(1), r)); out.append((Fr(1, r), Fr(r-1, r), Fr(0), r))
    if 4 <= lo < 5: out.append((Fr(2, 3), Fr(2, 3), Fr(1, 3) if lo >= Fr(17, 4) else Fr(0), 4))
    out.append((2 - c, Fr(0), Fr(0), 'pure') if lo >= 3 - c else (Fr(-1), Fr(1), Fr(0), 'pure'))            # centred head pair: min(2-c, p-1)
    if lo >= 2: out.append(((3 - c, Fr(0)) if lo >= 4 - c else (Fr(-1), Fr(1))) + (Fr(1), 5))                   # five terms: 1 + min(2-c, p-2) + v
    if lo >= 3:
        a, b = (2 - c, Fr(0)) if lo >= 5 - c else (Fr(-3), Fr(1))
        out += [(2 - c + a, b, Fr(1), 10), (2 + a, b, Fr(1), 11)]                                              # ten and eleven terms
    return out
def surplus(B, gamma, c=Fr(0), integer=False, penalty=Fr(0)):
    A = charges(B)
    base = [Fr(1), Fr(2), Fr(3), Fr(4), Fr(17, 4), Fr(5), PM]
    powers = sorted(set(x for x in base + [3 - c, 4 - c, 5 - c] if 1 <= x <= PM))
    worst = None
    for lo, hi in zip(powers, powers[1:]):
        def fn(line):
            a, b, vc, key = line
            if key in (5, 11, 'pure'): a = a - penalty
            if key == 10: a = a - 2*penalty
            return (TH*b - A[key], TH*vc - A[key]*gamma, TH*a - A[key]*gamma)
        fs = [fn(l) for l in strip_lines(lo, c)]
        # lifted pure head pair: min(2-c+v, p-1) -> union of two half-planes in the contrary problem
        alt = [lp(fs + [fn(extra)], lo, hi, integer) for extra in ((2 - c, Fr(0), Fr(1), 'pure'), (Fr(-1), Fr(1), Fr(0), 'pure'))]
        s = min(alt)
        if worst is None or s[0] < worst[0]: worst = (s[0], s[1], s[2], lo, hi)
    return worst
for B, g, c, integer, label, claimed in ((Fr('0.46'), Fr(0), Fr(0), True, "integer B=.460, c=0", '.008'), (Fr(1, 3), Fr('1.79'), Fr(0), False, "rational gamma=1.79, c=0", '.0027'), (Fr('0.43'), Fr(0), Fr('0.15'), True, "integer B=.430, c=.15", '.00001')):
    s, p, v, lo, hi = surplus(B, g, c, integer)
    print("%s: smallest surplus %.6f at p=%.4f v=%.4f in strip [%s,%s] (claimed > %s)" % (label, float(s), float(p), float(v), lo, hi, claimed))
    assert s > Fr(claimed)
def bis(fn, lo, hi):
    while hi - lo > 1:
        mid = (lo + hi)//2
        try: ok = fn(mid)
        except AssertionError: ok = False
        if ok: lo = mid
        else: hi = mid
    return lo
print("conditional (c=0) sup B, millionths: %d (claimed 460619)" % bis(lambda x: surplus(Fr(x, 10**6), Fr(0), Fr(0), True)[0] > Fr(1, 100000), 429000, 500000))
print("conditional (c=0) sup gamma, millionths: %d (claimed 1793409)" % bis(lambda x: surplus(Fr(1, 3), Fr(x, 10**6))[0] > Fr(1, 100000), 1350000, 2000000))
for eta, B, G, s0, s1 in ((Fr(1, 2000), '.460', '1.790', '.006', '.001'), (Fr(1, 100), '.457', '1.76', '.0001', '.0001'), (Fr(1, 20), '.448', '1.64', '.0001', '.0001'), (Fr(1, 10), '.436', '1.51', '.0001', '.0001')):
    a = surplus(Fr(B), Fr(0), Fr(0), True, eta)[0]; b = surplus(Fr(1, 3), Fr(G), Fr(0), False, eta)[0]
    print("eta = %s: integer B=%s surplus %.5f (> %s), rational gamma=%s surplus %.5f (> %s)" % (eta, B, float(a), s0, G, float(b), s1))
    assert a > Fr(s0) and b > Fr(s1)
assert 3*TH - Fr('1.79') > Fr('2.96') and (3*TH - Fr('1.79'))/PM > Fr('.57') and Fr('1.79') < 3*TH - PM/2
