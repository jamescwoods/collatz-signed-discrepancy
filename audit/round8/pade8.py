# Independent certification of the six-factor estimate (my own code; exact rationals, flint for big polynomials).
import sys, time
from fractions import Fraction as Fr
from math import lcm, prod
import mpmath as mp
import numpy as np
from flint import fmpz_poly, fmpz
t0 = time.time()
FACT = [[-2, 1], [-3, 1], [-4, 1], [-12, 5], [144, -102, 17], [144, -108, 19]]     # low-to-high coefficients
WT = [553, 705, 448, 108, 38, 56]
c = Fr(2727, 1000)
assert sum((len(f) - 1)*a for f, a in zip(FACT, WT)) == 2002
ev = lambda f, x: sum(co*x**i for i, co in enumerate(f))
# ---------- (1) stationary points of |F(x)|/x^1000: numerator N(x) of sum a_i f_i'/f_i - 1000/x
def pmul(a, b):
    out = [0]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i + j] += x*y
    return out
der = lambda f: [i*f[i] for i in range(1, len(f))]
allprod = [1]
for f in FACT: allprod = pmul(allprod, f)
N = [-1000*x for x in allprod] + [0]
for i, (f, a) in enumerate(zip(FACT, WT)):
    term = der(f)
    for j, g in enumerate(FACT):
        if j != i: term = pmul(term, g)
    term = [0] + [a*x for x in term]                      # times x
    for j, x in enumerate(term): N[j] += x
while N[-1] == 0: N.pop()
assert len(N) - 1 == 8 and N[-1] == (2002 - 1000)*5*17*19
# Sturm chain for the exact count of distinct real roots
def polydivmod(a, b):
    a = [Fr(x) for x in a]; q = []
    while len(a) >= len(b):
        coef = a[-1]/b[-1]
        for i in range(len(b)): a[len(a) - len(b) + i] -= coef*b[i]
        a.pop()
    while a and a[-1] == 0: a.pop()
    return a
def sturm(p):
    chain = [[Fr(x) for x in p], [Fr(x) for x in der(p)]]
    while True:
        r = polydivmod(chain[-2], chain[-1])
        if not r: break
        chain.append([-x for x in r])
    return chain
def changes(chain, x):
    vals = [ev(f, x) for f in chain]; vals = [v for v in vals if v != 0]
    return sum(1 for a, b in zip(vals, vals[1:]) if (a > 0) != (b > 0))
chain = sturm(N)
count = lambda a, b: changes(chain, Fr(a)) - changes(chain, Fr(b))
print("(1) stationary polynomial has degree 8; distinct real roots: %d in total, %d in (2,4), %d negative, %d in (0,2], %d in [4, inf)"
      % (count(-10**6, 10**6), count(2, 4), count(-10**6, 0), count(0, 2), count(4, 10**6)))
mp.mp.dps = 60
roots_F = sorted([mp.mpf(2), mp.mpf(3), mp.mpf(4), mp.mpf(12)/5] + [(102 + s*mp.sqrt(612))/34 for s in (1, -1)] + [(108 + s*mp.sqrt(720))/38 for s in (1, -1)])
print("    roots of F in [2,4]:", ", ".join(mp.nstr(r, 7) for r in roots_F))
logphi = lambda x: sum(a*mp.log(abs(ev(f, x)), 2) for f, a in zip(FACT, WT)) - 1000*mp.log(abs(x), 2)
LOGC = 1002*mp.log(mp.mpf(2727)/1000, 2)
worst = -mp.inf
for lo, hi in zip(roots_F, roots_F[1:]):
    a = Fr(int(mp.floor(lo*2**40)) + 1, 2**40); b = Fr(int(mp.floor(hi*2**40)), 2**40)
    assert count(a, b) == 1                                # exactly one stationary point strictly inside the gap
    sa = ev(N, a) > 0
    for _ in range(90):
        mid = (a + b)/2
        if (ev(N, mid) > 0) == sa: a = mid
        else: b = mid
    # rigorous cap on the bracket [a,b]: factorwise maxima over the bracket, smallest x in the denominator
    def fmax(f):
        vals = [abs(ev(f, a)), abs(ev(f, b))]
        if len(f) == 3:
            v = Fr(-f[1], 2*f[2])
            if a < v < b: vals.append(abs(ev(f, v)))
        return max(vals)
    tops = [fmax(f) for f in FACT]
    lhs = c**1002 * prod(t**w for t, w in zip(tops, WT)) * 2**725
    assert lhs < a**1000
    val = LOGC + logphi(mp.mpf(a.numerator)/a.denominator)
    worst = max(worst, val)
    print("    gap (%s, %s): maximum at x = %s, log2 of c^1002 |F|/x^1000 = %s" % (mp.nstr(lo, 6), mp.nstr(hi, 6), mp.nstr(mp.mpf(a.numerator)/a.denominator, 12), mp.nstr(val, 10)))
print("    largest value on [2,4]: 2^%s  (claimed below 2^-725; slack %s bits)" % (mp.nstr(worst, 10), mp.nstr(-725 - worst, 5)))
# dense floating scan as a cross-check that nothing was missed
xs = np.linspace(2, 4, 8_000_001)[1:-1]
lg = np.zeros_like(xs)
with np.errstate(divide='ignore'):
    for f, a in zip(FACT, WT): lg += a*np.log2(np.abs(sum(co*xs**i for i, co in enumerate(f))))
lg -= 1000*np.log2(xs); lg += float(LOGC)
print("    dense scan of 8 million points: largest value 2^%.6f at x = %.7f" % (lg.max(), xs[int(np.argmax(lg))]))
# ---------- (2) the coefficient bound at -14/5
R = Fr(14, 5)
cap = c**1002 * prod(abs(ev(f, -R))**a for f, a in zip(FACT, WT)) / R**1000
assert cap < 2**5615
print("(2) c^1002 |F(-14/5)|/(14/5)^1000 = 2^%s  (claimed below 2^5615)" % mp.nstr(mp.log(mp.mpf(cap.numerator), 2) - mp.log(mp.mpf(cap.denominator), 2), 10))
neg = mp.findroot(lambda x: sum(co*x**i for i, co in enumerate(N)), -2.8)
print("    the eighth stationary point is at x = %s; the best possible radius gives 2^%s" % (mp.nstr(neg, 8), mp.nstr(LOGC + logphi(neg), 10)))
# ---------- (3) exact integrality, sign pattern and the size of the integrals, n = 1 and 3
polys = [fmpz_poly(f) for f in FACT]
for n in (1, 3):
    base = fmpz_poly([1])
    for f, a in zip(polys, WT): base *= f**(a*n)
    L = lcm(*range(1, 1002*n + 2))
    for d in (0, 1):
        P = base*fmpz_poly([-2, 1]) if d else base
        deg = P.degree(); assert deg == 2002*n + d
        co = [int(P[i]) for i in range(deg + 1)]
        assert all(v != 0 and (v > 0) == ((deg - i) % 2 == 0) for i, v in enumerate(co))          # alternating signs
        Q = L*co[1000*n]; assert (Q > 0) == (d == 0)
        assert max(abs(i - 1000*n) for i in range(deg + 1)) <= 1002*n + 1
        for i in range(1000*n):
            s = 1000*n - i
            assert co[i] % (4**s) == 0 and co[i] % (3**s) == 0                                   # endpoint denominators at 2, 3, 4
        Js = []
        for (A, B) in ((2, 3), (3, 4)):
            J = 0
            for i, v in enumerate(co):
                h = i - 1000*n
                if h > 0: J += (L//h)*v*(B**h - A**h)
                elif h < 0: J -= (L//(-h))*(v//B**(-h) - v//A**(-h))
            Js.append(J)
        mp.mp.prec = 7200*n + 400
        I23 = Q*mp.log(mp.mpf(3)/2) + Js[0]; I34 = Q*mp.log(mp.mpf(4)/3) + Js[1]
        assert I23 < 0 < I34
        l23 = mp.log(abs(I23), 2); l34 = mp.log(abs(I34), 2)
        assert max(l23, l34) < mp.log(3, 2) - 725*n
        assert mp.log(abs(mp.mpf(Q)), 2) < 4 + 5615*n
        # direct quadrature for n = 1 as an independent confirmation of the decomposition
        extra = ""
        if n == 1:
            mp.mp.prec = 400
            lgL = mp.log(mp.mpf(L), 2)
            def integrand(x):
                val = (x - 2)**d
                for f, a in zip(FACT, WT): val *= mp.mpf(ev(f, x))**a
                return val/x**1001
            def fine(cuts):
                out = []
                for a_, b_ in zip(cuts, cuts[1:]): out += [a_ + (b_ - a_)*mp.mpf(k_)/40 for k_ in range(40)]
                return out + [cuts[-1]]
            cuts23 = fine([r for r in roots_F if 2 <= r <= 3]); cuts34 = fine([r for r in roots_F if 3 <= r <= 4])
            q23 = mp.mpf(L)*mp.quad(integrand, cuts23, maxdegree=8); q34 = mp.mpf(L)*mp.quad(integrand, cuts34, maxdegree=8)
            mp.mp.prec = 7600
            rel = max(abs(q23/I23 - 1), abs(q34/I34 - 1))
            assert rel < mp.mpf(10)**-6, mp.nstr(rel, 5)
            extra = "; numerical quadrature agrees to relative %s" % mp.nstr(rel, 3)
        # the combination for a few (m, k) in the strip with the matching sign
        cnt = 0
        for m in range(2, 400):
            for k in range(m + 1, 2*m):
                if ((1 << k) > 3**m) != (d == 1): continue
                if (1 << (725*n)) < 6*m: continue
                v, u = k - m, 2*m - k
                assert v*Js[1] - u*Js[0] >= 1; cnt += 1
                if cnt >= 3000: break
            if cnt >= 3000: break
        print("(3) n=%d d=%d: degree %d, alternating signs, endpoint divisibility and integer J hold; Q has %d bits (cap %d); log2|I_23| = %s, log2|I_34| = %s (cap %s)%s; integer part >= 1 on %d (m,k) pairs  [%.0f s]"
              % (n, d, deg, abs(Q).bit_length(), 4 + 5615*n, mp.nstr(l23, 8), mp.nstr(l34, 8), mp.nstr(mp.log(3, 2) - 725*n, 8), extra, cnt, time.time() - t0), flush=True)
# ---------- (4) constants
mp.mp.dps = 40
ok = lambda name, cond: print(("    ok   " if cond else "    FAIL ") + name)
print("(4) constants")
ok("2.727 * (14/5 + 2) < 16", c*(R + 2) < 16)
ok("prefactor: 5 + 2*5615 + ceil(3*5615/725) = 11259", 5 + 2*5615 + -(-3*5615//725) == 11259)
ok("5615/725 = 1123/145", Fr(5615, 725) == Fr(1123, 145))
ok("exact: 32 * 2^11230 * 6^(1123/145) < 2^11259", 32**145 * 6**1123 < 2**((11259 - 11230)*145))
ok("height: 1 + 1123/145 + 11260/262144 < 8.79", 1 + Fr(1123, 145) + Fr(11260, 262144) < Fr(879, 100))
ok("onset: n >= 362 at m >= 2^262144, so 1002n+1 >= 250000", -(-262144//725) >= 362 and 1002*362 + 1 >= 250000)
ok("error: 2.727 * m * 2^(-725n) <= 2.727/6 < 1/2", c/6 < Fr(1, 2))
print("    exponent if the estimates were used unrounded: %s (claimed 1123/145 = %s)" % (mp.nstr((LOGC + logphi(neg))/(-worst), 8), mp.nstr(mp.mpf(1123)/145, 8)))
