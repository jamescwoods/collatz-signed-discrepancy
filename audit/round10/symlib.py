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
