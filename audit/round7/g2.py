# Independent check of the order-six stencil and its spectral cost (my own code).
import itertools, math, random
from collections import Counter
from fractions import Fraction as Fr
import numpy as np
# ---- (a) symbolic expansion: Q = prod_{i<j}(x_i - x_j) * prod_i (x_i^2 - x_j x_k)
def pmul(p, q):
    out = Counter()
    for a, s in p.items():
        for b, t in q.items(): out[tuple(x + y for x, y in zip(a, b))] += s*t
    return {k: v for k, v in out.items() if v}
e = [(1,0,0), (0,1,0), (0,0,1)]
Q = {(0,0,0): 1}
for i, j in itertools.combinations(range(3), 2): Q = pmul(Q, {e[i]: 1, e[j]: -1})
for i in range(3):
    j, k = [t for t in range(3) if t != i]
    Q = pmul(Q, {tuple(2*x for x in e[i]): 1, tuple(a + b for a, b in zip(e[j], e[k])): -1})
def alt(ex):
    out = {}
    for perm in itertools.permutations(range(3)):
        sign = 1
        for a in range(3):
            for b in range(a+1, 3):
                if perm[a] > perm[b]: sign = -sign
        out[tuple(ex[perm[i]] for i in range(3))] = sign
    return out
A1, A2 = alt((6,2,1)), alt((5,4,0))
target = Counter(A1); target.subtract(A2); target = {k: v for k, v in target.items() if v}
print("(a) expansion has", len(Q), "monomials, all coefficients +-1:", set(Q.values()) <= {1, -1},
      "| equals alt(6,2,1) - alt(5,4,0):", Q == target, "| homogeneous of degree", {sum(k) for k in Q})
# ---- (b) E|Q|^2 as a polynomial in s_1..s_6 (s_0 = 1), from the 144 pairs of monomials
poly = Counter()
for a, s in Q.items():
    for b, t in Q.items():
        key = tuple(sorted(abs(x - y) for x, y in zip(a, b) if x != y))
        poly[key] += s*t
poly = {k: v for k, v in poly.items() if v}
G = {(): 12, (1,2,3): 24, (1,4,5): 24, (2,4,6): 12, (1,1,2): -12, (4,4): -12, (3,3,6): -12, (1,1): -12, (2,2,4): -12, (5,5): -12}
print("(b) cross terms: 144 pairs collapse to", len(poly), "monomials in s_j; equals 12*(G):", poly == G, "| largest lag used:", max(max(k) for k in poly if k))
def sj(D, j, xi):
    x = np.pi*j*xi
    den = D*np.sin(x)
    with np.errstate(divide='ignore', invalid='ignore'):
        v = (np.sin(D*x)/den)**2
    return np.where(np.abs(np.sin(x)) < 1e-13, 1.0, v)
def Gval(D, xi):
    a, b, c, d, ee, h = (sj(D, j, xi) for j in range(1, 7))
    return 1 + 2*a*b*c + 2*a*d*ee + b*d*h - a*a*b - d*d - c*c*h - a*a - b*b*d - ee*ee
# ---- (c) direct enumeration of E|Q|^2 over the triangular law, small D, random and resonant frequencies
random.seed(3); worst = 0.0
for D in (2, 3, 4, 5, 7):
    us = np.arange(1 - D, D); wts = (D - np.abs(us)).astype(float)/D**2
    U1, U2, U3 = np.meshgrid(us, us, us, indexing='ij'); W = wts[:, None, None]*wts[None, :, None]*wts[None, None, :]
    for xi in [random.random() for _ in range(6)] + [1/3, 1/4, 1/6, 0.2, 1/(2*D), 1/D + 0.01]:
        z = np.exp(2j*np.pi*xi)
        val = sum(s * z**(k[0]*U1 + k[1]*U2 + k[2]*U3) for k, s in Q.items())
        direct = float(np.sum(W*np.abs(val)**2))
        worst = max(worst, abs(direct - 12*float(Gval(D, np.array([xi]))[0])))
print("(c) direct enumeration vs 12*(G), D in {2,3,4,5,7}, 12 frequencies each: largest discrepancy %.2e" % worst)
# ---- (d) supremum over all frequencies, for many D, with a fine scan around every a/q, q <= 6, at scale 1/D
def sup_excess(D):
    best = -1.0; where = None
    pts = sorted({Fr(a, q) for q in range(1, 13) for a in range(0, q + 1)})
    t = np.linspace(-60, 60, 240001)
    for c in pts:
        xi = float(c) + t/D
        g = Gval(D, xi) - 1
        i = int(np.argmax(g))
        if g[i] > best: best, where = float(g[i]), (c, float(t[i]))
    xi = np.linspace(0, 1, 2000001)
    g = Gval(D, xi) - 1
    i = int(np.argmax(g))
    if g[i] > best: best, where = float(g[i]), ("grid", float(xi[i]))
    return best, where
print("(d) sup over frequency of E|Q|^2/12 - 1, compared with the proved 11/D and with what 13 needs (1/12):")
for D in (32, 33, 48, 64, 100, 127, 128, 512, 4096, 16384, 32768, 131072):
    ex, where = sup_excess(D)
    print("    D=%6d  sup excess = %.6f  = %.3f/D  (bound 11/D = %.6f; 1/12 = 0.0833)  at %s" % (D, ex, ex*D, 11/D, where))
# ---- (e) the conditioning event
for D in range(2, 14):
    us = range(1 - D, D); wt = {u: D - abs(u) for u in us}
    good = sum(wt[x]*wt[y]*wt[z] for x in us for y in us for z in us
               if len({x, y, z}) == 3 and 2*x != y + z and 2*y != x + z and 2*z != x + y)
    assert Fr(good, D**6) >= 1 - Fr(6, D)
print("(e) P(all six spacings nonzero) >= 1 - 6/D for D = 2..13 by enumeration")
D = 32768
print("    conditional cost at D = 32768: 12(D+11)/(D-6) = %.6f ; 13D/(D-6) = %.6f" % (12*(D+11)/(D-6), 13*D/(D-6)))
