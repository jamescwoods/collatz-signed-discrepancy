# Bonus checks: prime9 (common-prime deletion on the old six-factor integral) and stencil_factor9 (planar PTE factorisation).
from fractions import Fraction as Fr
from itertools import combinations
from math import floor, gcd
from flint import nmod_poly
a = (553, 705, 448, 108, 38, 56); bdeg = (1, 1, 1, 1, 2, 2)
assert sum(x*y for x, y in zip(a, bdeg)) == 2002
def frac(x): return x - floor(x)
def S(t): return sum(bi*frac(ai*t) for ai, bi in zip(a, bdeg)) - frac(1000*t)
pts = sorted({Fr(j, d) for d in a + (1000,) for j in range(d+1)})
cells = list(zip(pts, pts[1:]))
neg = []
for lo, hi in cells:
    sl = S(lo); sr = sl + 1002*(hi-lo)          # right limit on the cell
    assert S((lo+hi)/2) == sl + 1002*(hi-lo)/2  # affine with slope 1002 inside the cell
    if sl < 0:
        # zero crossing inside the cell?
        end = hi if sr <= 0 else lo - sl/1002
        neg.append((lo, end))
print("cells:", len(cells), "| S<0 on:", [(str(x), str(y)) for x, y in neg])
l, r = Fr(50092, 10**5), Fr(50098, 10**5)
mx = max(S(l), S(r) , S(l) + 1002*(r-l))
print("max of S on [l,r] <= %s = %.6f ; so even d=1 leaves residual degree below the forbidden class" % (max(S(l) + 1002*(r-l), S(l)), float(S(l) + 1002*(r-l))))
assert all(lo <= l and r <= hi for lo, hi in neg[:1]) or any(lo <= l and r <= hi for lo, hi in neg)
assert (1 - Fr(1, 10**6))/l - (1 + Fr(1, 10**6))/r > Fr(1, 5000)
print("Chebyshev coefficient (1-1e-6)/l - (1+1e-6)/r = %.6f > 1/5000" % float((1 - Fr(1, 10**6))/l - (1 + Fr(1, 10**6))/r))
# direct test of the vanishing residue class modulo p for a few (n,p,d)
polys = [[-2, 1], [-3, 1], [-4, 1], [-12, 5], [144, -102, 17], [144, -108, 19]]
def isprime(n):
    if n < 2: return False
    i = 2
    while i*i <= n:
        if n % i == 0: return False
        i += 1
    return True
tested = 0
for n in (251, 261, 263, 301, 401):
    ps = [p for p in range(int(n/float(r)), int(n/float(l))+2) if isprime(p) and Fr(n, r) < p <= Fr(n, l) and p*p > 1002*n+1]
    for p in ps:
        for d in (0, 1):
            P = nmod_poly([1], p)
            for f, ai in zip(polys, a): P *= nmod_poly(f, p)**(ai*n)
            if d: P *= nmod_poly([-2, 1], p)
            A = 1000*n
            co = P.coeffs()
            bad = [i for i in range(A % p, len(co), p) if co[i] != 0]
            assert not bad, (n, p, d, bad[:3])
            tested += 1
print("direct mod-p test: all coefficients in the class i = 1000n (mod p) vanish in %d (n,p,d) cases" % tested)
# a control just outside the band must fail
n, p = 261, 523
P = nmod_poly([1], p)
for f, ai in zip(polys, a): P *= nmod_poly(f, p)**(ai*n)
co = P.coeffs(); print("control p=523 (t=%.5f outside the band): nonzero entries in the class: %d" % (n/p, sum(1 for i in range((1000*n) % p, len(co), p) if co[i] != 0)))

# ---- planar PTE factorisation ----
def moments(pts, deg):
    return tuple(sum(x**i*y**j for x, y in pts) for i in range(deg+1) for j in range(deg+1-i))
def Lform(A, B, n, t, u): return sum((t*x+u*y)**n for x, y in A) - sum((t*x+u*y)**n for x, y in B)
def collinear(pts):
    pts = list(pts); (x0, y0) = pts[0]
    dirs = [(x-x0, y-y0) for x, y in pts[1:] if (x, y) != (x0, y0)]
    return all(dirs[0][0]*dy - dirs[0][1]*dx == 0 for dx, dy in dirs)
found = {}
for n, G in ((2, 5), (3, 5), (4, 4)):
    grid = [(x, y) for x in range(G) for y in range(G)]
    by = {}
    for A in combinations(grid, n): by.setdefault(moments(A, n-1), []).append(A)
    cnt = col = 0
    for mom, sets in by.items():
        for A, B in combinations(sets, 2):
            if set(A) & set(B): continue
            cnt += 1
            # L = n * prod_i (A_1 - B_i) as polynomials in (t,u): test at several points
            for t, u in ((1, 2), (3, -5), (7, 11), (-2, 9), (5, 1)):
                prod = n
                for bx, by_ in B: prod *= t*(A[0][0]-bx) + u*(A[0][1]-by_)
                assert Lform(A, B, n, t, u) == prod
            facs = [(A[0][0]-bx, A[0][1]-by_) for bx, by_ in B]
            assert all(f != (0, 0) for f in facs)
            prop = any(f1[0]*f2[1] - f1[1]*f2[0] == 0 for f1, f2 in combinations(facs, 2))
            if collinear(A + B): col += 1
            else: assert not prop, (A, B)
    found[n] = (cnt, col)
print("planar PTE pairs (sets on small grids) n: (pairs, collinear):", found, "| L = n*prod(A_1-B_i) always; factors pairwise non-proportional whenever non-collinear")
