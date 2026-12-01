# Independent audit of the symmetric three-factor integral (my own code; nothing imported from the archive).
from fractions import Fraction as Fr
from math import comb, gcd, lcm, factorial
import mpmath as mp
mp.mp.dps = 80

def pmul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b): c[i+j] += x*y
    return c
def pev(p, x):
    s = 0
    for c in reversed(p): s = s*x + c
    return s
def der(p): return [i*c for i, c in enumerate(p)][1:]
def polydivmod(a, b):
    a = [Fr(x) for x in a]; q = [Fr(0)]*max(0, len(a)-len(b)+1)
    while len(a) >= len(b):
        coef = a[-1]/b[-1]; q[len(a)-len(b)] = coef
        for i in range(len(b)): a[len(a)-len(b)+i] -= coef*b[i]
        a.pop()
    while a and a[-1] == 0: a.pop()
    return q, a
def sturm(p):
    chain = [[Fr(x) for x in p], [Fr(x) for x in der(p)]]
    while True:
        _, r = polydivmod(chain[-2], chain[-1])
        if not r: break
        chain.append([-x for x in r])
    return chain
def changes(chain, x):
    vals = [pev(f, x) for f in chain]; vals = [v for v in vals if v != 0]
    return sum(1 for a, b in zip(vals, vals[1:]) if (a > 0) != (b > 0))
def nroots(p, a, b):
    ch = sturm(p); return changes(ch, Fr(a)) - changes(ch, Fr(b))
def bisect(p, a, b, steps=120):
    a, b = Fr(a), Fr(b); fa = pev(p, a)
    assert fa*pev(p, b) < 0
    for _ in range(steps):
        mid = (a+b)/2; fm = pev(p, mid)
        if fm == 0: return mid, mid
        if (fm > 0) == (fa > 0): a = mid
        else: b = mid
    return a, b

# ---- 1. stationary points -------------------------------------------------
Fpoly = [0, 1225, -74, 1]                      # F(t) = t(t-25)(t-49)
assert Fpoly == pmul(pmul([0, 1], [-25, 1]), [-49, 1])
# T_inf = F'(1225-t) + 2F  (numerator of G')
Tinf = [a+b for a, b in zip(pmul(der(Fpoly), [1225, -1]), [2*c for c in Fpoly])]
assert Tinf == [1500625, -180075, 3675, -1], Tinf
def Tn(n): return [n*a + b for a, b in zip(Tinf, Fpoly)]
for n in (1, 2, 3, 5, 7, 101, 64181):
    assert Tn(n) == [1500625*n, 1225-180075*n, 3675*n-74, 1-n]
print("T_inf and T_n identities hold")

def G(t): return Fr(t)*(t-25)*(t-49)/(1225-t)**2
def absG_box(lo, hi):
    # rigorous enclosure of |G| on [lo,hi] not containing 0,25,49
    assert all(not (lo <= v <= hi) for v in (0, 25, 49))
    num_hi = num_lo = Fr(1)
    for v in (0, 25, 49):
        num_hi *= max(abs(lo-v), abs(hi-v)); num_lo *= min(abs(lo-v), abs(hi-v))
    return num_lo/(1225-lo)**2, num_hi/(1225-hi)**2

for label, pol in [("G (T_inf)", Tinf)] + [("n=%d" % n, Tn(n)) for n in (1, 3, 5, 7, 9, 64181, 10**6+1)]:
    while pol[-1] == 0: pol = pol[:-1]
    k = nroots(pol, 0, 49)
    tot = nroots(pol, -10**9, 10**9)
    b1 = bisect(pol, 10, 11); b2 = bisect(pol, 38, 39)
    assert nroots(pol, 10, 11) == 1 and nroots(pol, 38, 39) == 1 and k == 2
    print(label, "roots in (0,49):", k, "real roots:", tot, "brackets %.12f %.12f" % (float(b1[0]), float(b2[0])))
# symbolic Sturm remainders claimed for n>=2 (checked as rational identities for many n)
for n in list(range(2, 60)) + [64181, 10**6+1]:
    ch = sturm(Tn(n))
    assert len(ch) == 4
    r2 = ch[2]; r3 = ch[3]
    assert r2 == [Fr(2*(324135000*n*n-2160900*n+45325), 9*(n-1)), Fr(-2*(12965400*n*n+1801), 9*(n-1))]
    assert r3 == [Fr(-1944810000*(n-1)*(155584800*n**4+21609*n*n+2*n+1), (12965400*n*n+1801)**2)]
    s0 = [1 if pev(f, 0) > 0 else -1 for f in ch]; s49 = [1 if pev(f, 49) > 0 else -1 for f in ch]
    assert s0 == [1, -1, 1, -1] and s49 == [1, 1, -1, -1]
print("Sturm remainders and sign patterns confirmed for n = 2..59 and two large n")

# sup |G| on [0,49]
b1 = bisect(Tinf, 10, 11); b2 = bisect(Tinf, 38, 39)
up1 = absG_box(*b1)[1]; up2 = absG_box(*b2)[1]; lo1 = absG_box(*b1)[0]
print("max |G| near t=%.9f : in [%.14f, %.14f]" % (float(b1[0]), float(lo1), float(up1)))
print("second extremum near t=%.9f : |G| <= %.14f" % (float(b2[0]), float(up2)))
ustar = Fr(397448, 10**8); dstar = Fr(397447, 10**8)
assert up1 < ustar and up2 < ustar
# |G| is 0 at 0,25,49 and its only interior critical points are these two, so sup|G| = max of the two values.
# lower bound on x in [38.26110, 38.26111]
xl, xh = Fr(3826110, 10**5), Fr(3826111, 10**5)
tl, th = (xl-35)**2, (xh-35)**2
assert tl < b1[0] and b1[1] < th            # the maximiser is inside, G unimodal on (0,25)
assert G(tl) > dstar and G(th) > dstar
print("G(t_lo), G(t_hi) on [38.26110,38.26111]: %.14f %.14f  (> 0.00397447)" % (float(G(tl)), float(G(th))))
print("slack: u* - Gmax = %.3e ; Gmin - d* = %.3e" % (float(ustar-up1), float(min(G(tl), G(th))-dstar)))

# ---- 2. exact partial fractions, valuations, integer triples ---------------
def val(x, p):
    x = Fr(x)
    if x == 0: return 10**9
    v = 0; n, d = x.numerator, x.denominator
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v
roots = [28, 42, 30, 40, 35, 35]
Fx = [1]
for v in roots: Fx = pmul(Fx, [-v, 1])
def coeffs_a(n):
    P = [1]
    for _ in range(n): P = pmul(P, Fx)
    a = {}
    for i in range(1, 2*n+2):
        d = 2*n+1-i
        a[i] = sum(Fr(P[l]*comb(2*n+d-l, d-l), 70**(2*n+1+d-l)) for l in range(d+1))
    # polynomial part: divide F^n by [x(70-x)]^(2n+1)
    den = [1]
    for _ in range(2*n+1): den = pmul(den, [0, 70, -1])
    Q, rem = polydivmod(P, den)
    return P, a, Q, den
def triple(n):
    P, a, Q, den = coeffs_a(n)
    assert all(c.denominator == 1 for c in Q) and len(Q) == 2*n-1
    # identity check at a few rational points
    for x in (Fr(3), Fr(-7, 2), Fr(101, 3)):
        lhs = pev(P, x)/pev(den, x)
        rhs = pev(Q, x) + sum(a[i]*(x**-i + (70-x)**-i) for i in a)
        assert lhs == rhs
    def prim(x):   # primitive of the non-log part at x
        s = sum(Q[e]*Fr(x)**(e+1)/(e+1) for e in range(len(Q)))
        for i in range(2, 2*n+2):
            s += a[i]*(-Fr(x)**(-(i-1)) + Fr(70-x)**(-(i-1)))/(i-1)
        return s
    L = lcm(*range(1, 2*n+1)); C = 70*2**n*L
    return C*a[1], C*(prim(40)-prim(35)), C*(prim(42)-prim(40)), a, C
for n in range(1, 16, 2):
    Ca1, N1, N2, a, C = triple(n)
    assert Ca1.denominator == 1 and N1.denominator == 1 and N2.denominator == 1
    for i in a:
        assert val(a[i], 2) >= 3*i-4-n and val(a[i], 3) >= i-1 and val(a[i], 5) >= i-2 and val(a[i], 7) >= i-2
        assert all(val(a[i], p) >= 0 for p in (11, 13, 17, 19, 23, 29, 31))
        assert (70*2**n*a[i]).denominator == 1
        for e in (35, 40, 42, 30, 28): assert (70*2**n*a[i]/e**(i-1)).denominator == 1
    g = gcd(int(Ca1), int(N1), int(N2))
    # numerical cross-check by quadrature
    f = lambda x: (((x-35)**2)*((x-35)**2-25)*((x-35)**2-49))**n/(x*(70-x))**(2*n+1)
    I = mp.quad(f, mp.linspace(35, 40, 11)); J = mp.quad(f, mp.linspace(40, 42, 5))
    e1 = abs(C*I-(int(Ca1)*mp.log(mp.mpf(4)/3)+int(N1))); e2 = abs(C*J-(int(Ca1)*mp.log(mp.mpf(9)/8)+int(N2)))
    print("n=%2d gcd=%d  I=%s J=%s  |C*I-form|=%s |C*J-form|=%s" % (n, g, mp.nstr(I, 8), mp.nstr(J, 8), mp.nstr(e1, 3), mp.nstr(e2, 3)))
    if n <= 5: print("     triple:", int(Ca1), int(N1), int(N2))
    assert I > 0 > J
    # Cauchy bound and integral bounds
    assert abs(a[1]) < Fr(8102)**n/44
    assert abs(I) < 5*mp.mpf(ustar.numerator)/ustar.denominator**1*0+5*(mp.mpf(397448)/10**8)**n/1176
    assert abs(J) < 5*(mp.mpf(397448)/10**8)**n/1176
    assert I > (mp.mpf(397447)/10**8)**n/(10**5*1225)

# ---- 3. Cauchy circle constant and the three comparisons -------------------
R = Fr(126, 5)
for v in roots: assert (70-v)*(R*R-70*v) < 0
base = Fr(1)
for v in roots: base *= (R+v)
base /= (R*(70+R))**2
print("Cauchy base = %.6f (< 8102), 70-R = %s" % (float(base), 70-R))
assert base < 8102 and 70-R > 44
# growth of exact a_1 versus the bound
for n in (5, 15, 25, 35):
    P = [1]
    for _ in range(n): P = pmul(P, Fx)
    a1 = sum(Fr(P[l]*comb(4*n-l, 2*n-l), 70**(4*n+1-l)) for l in range(2*n+1))
    print("n=%d |a_1|^(1/n) = %.3f" % (n, float(mp.mpf(abs(a1).numerator)/abs(a1).denominator)**(1.0/n)))
cap = Fr(7415, 1000)
h, j, s = Fr(40845, 10**4), Fr(168746, 10**4), Fr(209591, 10**4)
assert (2*cap*ustar)**10000*2**40845 < 1
assert (2*cap*8102)**10000 < 2**168746
assert (Fr(8102)/dstar)**10000 < 2**209591
assert j+h == s and j/h == s/h-1 == Fr(168746, 40845)
print("h,j,s comparisons hold; exponent j/h = %.12f" % float(j/h))
print("true -log2(2*7.415*u*) = %.6f, log2(2*7.415*8102) = %.6f, log2(8102/d*) = %.6f" % (
    float(-mp.log(2*7.415*0.00397448, 2)), float(mp.log(2*7.415*8102, 2)), float(mp.log(8102/0.00397447, 2))))
assert 2+2*j+j/h < 40 and 25+2*s+s/h < 73
print("2+2j+j/h = %.4f ; 25+2s+s/h = %.4f" % (float(2+2*j+j/h), float(25+2*s+s/h)))
assert Fr(44, 8*10**5*1225) > Fr(1, 2**25)
assert Fr(350, 1176) < Fr(1, 2)*2 and Fr(70, 44) < 2     # E < (350/1176) m 2^-hn <= .149 ; C|a1| < 2*2^(jn)
assert 7*3**16 > 8*2**25
# n > 64000 for m >= 2^262144
import math
nmin = math.ceil(Fr(262145)/h); nmin += (nmin % 2 == 0)
print("least admissible odd n at m = 2^262144:", nmin)
assert nmin > 64000
assert 1+j/h+Fr(74, 262144) < Fr(5132, 1000)
print("1 + j/h + 74/262144 = %.9f < 5.132" % float(1+j/h+Fr(74, 262144)))
