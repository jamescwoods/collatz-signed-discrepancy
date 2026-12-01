"""Finite falsification tests for the fixed-denominator Track A lemmas. Standard library only."""
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction
from itertools import product
from random import Random


def floor_scaled(m, i, scale):
    # floor(scale * 2**(-i/m)), certified using integer powers.
    low, high = 0, scale + 1
    target = scale**m
    while high - low > 1:
        v = (low + high) // 2
        if (v**m << i) <= target:
            low = v
        else:
            high = v
    return low


def pair_counts(a, b):
    return Counter(x+y for x in a for y in b)


def correlation(count, shift):
    return sum(v * count[t-shift] for t, v in count.items())


def test_rounding():
    nchecks = 0
    for m in range(2, 23):
        grid = 1 << 48
        fine = [floor_scaled(m, i, grid) for i in range(m)]
        coarse = [floor_scaled(m, i, 16*m*m) for i in range(m)]
        assert all(x > y for x, y in zip(coarse, coarse[1:]))
        assert all(x+z > 2*y for x,y,z in zip(coarse,coarse[1:],coarse[2:]))
        empirical = 0
        for i,j,k,l in product(range(m), repeat=4):
            d = abs(fine[i]+fine[j]-fine[k]-fine[l])
            # The actual scaled discrepancy belongs to an open interval of radius 2.
            if (d-2)*m*m <= grid:
                assert abs(coarse[i]+coarse[j]-coarse[k]-coarse[l]) <= 18
                empirical += 1
        h = pair_counts(coarse, coarse)
        e = correlation(h, 0)
        total_bound = sum(correlation(h,s) for s in range(-18,19))
        assert empirical <= total_bound <= 37 * e
        nchecks += m**4
    print("rounded convex lists and near-quadruples: 21 slopes,", nchecks, "quadruples")


def check_head_tail():
    rng = Random(3511)
    trials = 0
    for m in range(12, 32):
        X = 3*m**5
        true_main = [floor_scaled(m, i, X) for i in range(m)]
        for pattern in ("alternating", "half", "random", "001011"):
            if pattern == "alternating":
                mask = [(-1)**i for i in range(m)]
            elif pattern == "half":
                mask = [1 if i*2 < m else -1 for i in range(m)]
            elif pattern == "random":
                mask = [rng.randrange(-1,2) for i in range(m)]
            else:
                mask = [2*int("001011"[i%6])-1 for i in range(m)]
            Y = [a+m*b for a,b in zip(true_main,mask)]
            ix = range(m-7)
            def diff2(i,u,v,p,q):
                return Y[i+u+p]+Y[i+v+q]-Y[i+u+q]-Y[i+v+p]
            # Different stencils with subset-sum repetitions in the first.
            a = [diff2(i,0,1,0,1) for i in ix]
            b = [diff2(i,0,2,0,3) for i in ix]
            e_a = correlation(pair_counts(a,a),0)
            e_b = correlation(pair_counts(b,b),0)
            tail = pair_counts(a,b)
            e_tail = correlation(tail,0)
            assert e_tail**2 <= e_a*e_b
            head = pair_counts(Y[:len(ix)],Y[:len(ix)])
            range_tail = max(tail)-min(tail)
            full = Counter()
            for h,w in head.items():
                for t,v in tail.items():
                    full[h+t] += w*v
            near = sum(u*v for h,u in head.items() for j,v in head.items() if abs(h-j)<=range_tail)
            assert correlation(full,0) <= near*e_tail
            trials += 1
    print("adversarial signed-head/tail Cauchy-Schwarz checks:", trials)



def check_huang_reduction():
    # The small-tolerance chart bound and uniqueness of c are exact implications.
    # Use a superset dyadic test for quadruples (2 units rounding slack).
    count = 0
    charts = 0
    for m in (8, 13, 17, 41, 61):
        scale = 1 << 46
        y = [floor_scaled(m, i, scale) for i in range(m)]
        asc = y[::-1]
        den = 51*m  # delta < 1/(40*m)
        radius = scale//den+2
        triples = Counter()
        def f(a):
            return y[a] if a >= 0 else 2*y[a+m]
        for i,j,k in product(range(m), repeat=3):
            goal = y[i]+y[j]-y[k]
            lo,hi = bisect_left(asc,goal-radius),bisect_right(asc,goal+radius)
            for d in range(lo,hi):
                l=m-1-d
                a,b,c=j-i,k-i,l-i
                height = scale+f(a)-f(b)
                assert 8*height >= 3*scale and 8*height <= 17*scale
                assert abs(height-f(c))*den <= 2*scale+16*den
                triples[a,b,c] += 1
                count += 1
        assert len({(a,b) for a,b,c in triples}) == len(triples)
        assert max(triples.values()) <= m
    for ai,bi in product(range(4,17), repeat=2):
        A,B = Fraction(ai,8),Fraction(bi,8)
        S=1+A-B
        if S <= Fraction(1,4):
            continue
        # Entries of (ln 2)^(-1) Hess Phi.
        aa,ab,bb = -A*(1-B)/S**2,-A*B/S**2,B*(1+A)/S**2
        assert aa*bb-ab**2 == -A*B/S**3 < 0
        charts += 1
    print("fixed mesh surface checks:",count,"near tuples;",charts,"exact Hessians")


def verify_energy_aux():
    test_rounding()
    check_head_tail()
    check_huang_reduction()


if __name__ == "__main__":
    verify_energy_aux()
