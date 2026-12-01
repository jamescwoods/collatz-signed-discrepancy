# Independent checks: six-term energy identity, and the exact minimax over the six p-strips (my own LP by vertex enumeration).
from fractions import Fraction as Fr
from itertools import combinations, product
import mpmath as mp, random, cmath, math
mp.mp.dps = 50

# ---- 1. algebra: E|P|^2 for P = (x-1)(y-1)(x-y), x,y independent, E x^i = a_|i|, E y^j = b_|j| -------------
def lmul(A, B):
    C = {}
    for (i, j), u in A.items():
        for (k, l), v in B.items():
            C[(i+k, j+l)] = C.get((i+k, j+l), 0) + u*v
    return {k: v for k, v in C.items() if v}
f1 = {(0, 0): 2, (1, 0): -1, (-1, 0): -1}            # |x-1|^2
f2 = {(0, 0): 2, (0, 1): -1, (0, -1): -1}            # |y-1|^2
f3 = {(0, 0): 2, (1, -1): -1, (-1, 1): -1}           # |x-y|^2
E = lmul(lmul(f1, f2), f3)
# collect by (|i|,|j|)
col = {}
for (i, j), v in E.items(): col[(abs(i), abs(j))] = col.get((abs(i), abs(j)), 0) + v
col = {k: v for k, v in col.items() if v}
print("E|P|^2 = sum c[i,j] a_i b_j with c =", dict(sorted(col.items())))
# claimed: 6 - 4a1(1-b2) - 4b1(1-a2) - 2(a2+b2+a2b2)
claimed = {(0, 0): 6, (1, 0): -4, (1, 2): 4, (0, 1): -4, (2, 1): 4, (2, 0): -2, (0, 2): -2, (2, 2): -2}
assert col == claimed
# monomials of P itself
P = lmul(lmul({(1, 0): 1, (0, 0): -1}, {(0, 1): 1, (0, 0): -1}), {(1, 0): 1, (0, 1): -1})
print("P monomials:", P, "| signed mass", sum(abs(v) for v in P.values()))
assert sum(abs(v) for v in P.values()) == 6 and sum(P.values()) == 0
# ---- numeric: exact energy over the actual law, any two frequencies, any h, D -------------------------------
rng = random.Random(11)
worst = 0.0; worstc = 0.0
for trial in range(3000):
    D = rng.choice([2, 3, 4, 5, 8, 13, 32]); h = rng.choice([1, 2, 3, 7, 50, 1000])
    w1 = cmath.exp(2j*math.pi*rng.random()); w2 = cmath.exp(2j*math.pi*rng.random()) if trial % 2 else w1
    tot = 0.0; totc = 0.0; pc = 0
    for u1, u2, v1, v2 in product(range(D), repeat=4):
        U, V = u1-u2, v1-v2
        x, y = w1**(h*U), w2**V
        e = abs((x-1)*(y-1)*(x-y))**2
        tot += e
        if U != 0 and V != 0 and h*U != V: totc += e; pc += 1
    tot /= D**4
    worst = max(worst, tot)
    if pc: worstc = max(worstc, (totc/pc)*(1-3/D) if D > 3 else 0)
    a = lambda jj: abs(sum(w1**(jj*h*u) for u in range(D))/D)**2
    b = lambda jj: abs(sum(w2**(jj*v) for v in range(D))/D)**2
    form = 6 - 4*a(1)*(1-b(2)) - 4*b(1)*(1-a(2)) - 2*(a(2)+b(2)+a(2)*b(2))
    assert abs(tot-form) < 1e-9 and tot <= 6+1e-9
print("3000 random (D,h,frequencies): max E|P|^2 = %.6f <= 6 ; max conditioned energy*(1-3/D) = %.6f <= 6" % (worst, worstc))

# ---- 2. the six strips -----------------------------------------------------------------------------------------
TH = Fr('1.58496250'); PM = Fr('5.116201')
Hlim = {1: Fr(1), 2: Fr('1.811278126'), 3: Fr('2.447753933'), 4: Fr('2.897193197')}
th = mp.log(3, 2)
th_lo = Fr(int(mp.floor(th*10**40)), 10**40); th_hi = th_lo + Fr(1, 10**40)
assert TH < th_lo
# limiting Gibbs costs must dominate the true optimum; recompute the optimum myself
for r, n in ((2, 3), (3, 7), (4, 13)):
    g = lambda t: mp.log(2*sum(t**(i*i) for i in range(1, n+1, 2)), 2) - n*mp.log(t, 2)
    topt = mp.findroot(lambda s: mp.diff(g, s), 0.9)
    print("r=%d: min_t Gibbs cost = %s (used %s)" % (r, mp.nstr(g(topt), 12), float(Hlim[r])))
    assert g(topt) <= mp.mpf(Hlim[r].numerator)/Hlim[r].denominator + mp.mpf(10)**-9
def disc(n, t, A, B):
    S = range((1-n)//2, (1+n)//2+1); a = {w: t**((2*w-1)**2) for w in S}
    Z = sum(a.values()); fib = {}
    for x in S:
        for y in S:
            z = A*x+B*y; fib[z] = max(fib.get(z, 0), a[x]*a[y])
    q = Z*Z/sum(fib.values())
    v = mp.log(mp.mpf(q.numerator)/q.denominator, 2)
    return Fr(int(mp.floor(v*10**30)), 10**30)          # rounded down
# the Gibbs trial used for the discount must be one whose single-time cost is <= Hlim (same t in both places)
for n, t, r in ((7, Fr('0.93265'), 3), (13, Fr('0.96232'), 4)):
    tt = mp.mpf(t.numerator)/t.denominator
    cost = mp.log(2*sum(tt**(i*i) for i in range(1, n+1, 2)), 2) - n*mp.log(tt, 2)
    assert cost < mp.mpf(Hlim[r].numerator)/Hlim[r].denominator, (n, cost)
    print("   trial t=%s: single-time cost %s <= %s" % (t, mp.nstr(cost, 12), float(Hlim[r])))
D34 = {3: disc(7, Fr('0.93265'), 3, 4), 4: disc(13, Fr('0.96232'), 3, 4)}
D98 = {3: disc(7, Fr('0.93265'), 9, 8), 4: disc(13, Fr('0.96232'), 9, 8)}
def charges(B):
    a_lo, a_hi = 2*th_lo-3, 2*th_hi-3; c_lo, c_hi = 2-th_hi, 2-th_lo
    if B > c_hi:
        f1 = B - c_hi; f2 = a_lo - B + c_lo
        assert 0 < f1 and B - c_lo < a_lo and 2*a_hi < min(B, c_lo)
    else:
        assert a_hi < B < min(c_lo, 2*a_lo)
        f1 = Fr(0); f2 = B - a_hi
    A = {1: B, 2: B*Hlim[2]}
    for r in (3, 4): A[r] = B*Hlim[r] - f1*D34[r] - f2*D98[r]
    return A
def lines(lo, hi, with_mixed=True, with_returns=True, with_sheet=True):
    # each line: (const, p-coef, v-coef, level r): lower rank dimension L = const + pc*p + vc*v, cost A_r
    out = [(Fr(1), Fr(0), Fr(1), 1)]
    for r in (2, 3, 4):
        if lo < r: continue
        if lo >= r+1: out.append((Fr(r), Fr(0), Fr(1), r)); continue
        out.append((Fr(-1), Fr(1), Fr(1), r))                       # whole-cycle partial peeling: p-1+v
        if with_returns: out.append((Fr(1, r), Fr(r-1, r), Fr(0), r))   # rank return: p-1+(r+1-p)/r
    if 4 <= lo < 5 and with_mixed:
        out.append((Fr(2, 3), Fr(2, 3), (Fr(1, 3) if (lo >= Fr(17, 4) and with_sheet) else Fr(0)), 4))
    return out
def solve3(M, rhs):
    # Cramer on 3x3 Fractions
    def det(m): return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0]) + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
    d = det(M)
    if d == 0: return None
    sol = []
    for c in range(3):
        Mc = [row[:] for row in M]
        for r_ in range(3): Mc[r_][c] = rhs[r_]
        sol.append(det(Mc)/d)
    return sol
def minimax(lo, hi, B, gamma, integer, **kw):
    A = charges(B)
    # f_i(p,v) = TH*L_i - A_r*(p + gamma*(1+v)); want min over rectangle of max_i f_i
    fs = []
    for c, pc, vc, r in lines(lo, hi, **kw):
        fs.append((TH*pc - A[r], TH*vc - A[r]*gamma, TH*c - A[r]*gamma))    # coefficients of p, v, const
    # constraints in (p,v,s): f_i - s <= 0 ; bounds
    cons = [((a, b, Fr(-1)), -c0) for a, b, c0 in fs]                      # a p + b v - s <= -c0
    vmax = Fr(0) if integer else Fr(1)
    cons += [((Fr(1), Fr(0), Fr(0)), hi), ((Fr(-1), Fr(0), Fr(0)), -lo), ((Fr(0), Fr(1), Fr(0)), vmax), ((Fr(0), Fr(-1), Fr(0)), Fr(0))]
    best = None
    for trip in combinations(range(len(cons)), 3):
        M = [list(cons[i][0]) for i in trip]; rhs = [cons[i][1] for i in trip]
        sol = solve3(M, rhs)
        if sol is None: continue
        p, v, s = sol
        if all(a*p + b*v + c*s <= r_ for (a, b, c), r_ in cons):
            if best is None or s < best[0]: best = (s, p, v)
    return best
strips = [Fr(1), Fr(2), Fr(3), Fr(4), Fr(17, 4), Fr(5), PM]
for B, gamma, integer, label in ((Fr('0.4290'), Fr(0), True, "integer, B=.4290"), (Fr(1, 3), Fr('1.3595'), False, "rational, B=1/3, gamma=1.3595")):
    print(label)
    for lo, hi in zip(strips, strips[1:]):
        s, p, v = minimax(lo, hi, B, gamma, integer)
        print("   strip [%s, %s]: min-max surplus = %.6f at p=%.6f v=%.6f" % (lo, hi, float(s), float(p), float(v)))
def worst(B, gamma, integer, **kw):
    return min(minimax(lo, hi, B, gamma, integer, **kw)[0] for lo, hi in zip(strips, strips[1:]))
def sup_B(**kw):
    lo, hi = 41600, 44000                        # 1e-5 grid; needs B > c = .41504 for the 4-interval scheme
    while hi - lo > 1:
        mid = (lo+hi)//2
        try: ok = worst(Fr(mid, 10**5), Fr(0), True, **kw) > 0
        except AssertionError: ok = False
        if ok: lo = mid
        else: hi = mid
    return Fr(lo, 10**5)
def sup_gamma(**kw):
    lo, hi = 120000, 150000
    while hi - lo > 1:
        mid = (lo+hi)//2
        if worst(Fr(1, 3), Fr(mid, 10**5), False, **kw) > 0: lo = mid
        else: hi = mid
    return Fr(lo, 10**5)
print("largest B (1e-5 grid) with every strip contradictory, integer case: %s" % float(sup_B()))
print("largest gamma (1e-5 grid), rational case at B=1/3: %s" % float(sup_gamma()))
print("   without the lattice-basis v/3 term on [17/4,5]: gamma = %s" % float(sup_gamma(with_sheet=False)))
print("   without the mixed cubic at all: gamma = %s ; without any rank return: gamma = %s" % (float(sup_gamma(with_mixed=False)), float(sup_gamma(with_mixed=False, with_returns=False))))
print("   integer B without mixed cubic: %s ; without any rank return: %s" % (float(sup_B(with_mixed=False)), float(sup_B(with_mixed=False, with_returns=False))))
# other necessary side conditions used for the rational claim
g = Fr('1.3595')
assert g < TH and g < 3*TH - PM/2
print("side conditions: gamma < theta and gamma < 3 theta - P/2 = %.6f hold" % float(3*TH - PM/2))
