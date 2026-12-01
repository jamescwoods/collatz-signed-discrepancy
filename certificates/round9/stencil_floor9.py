"""Exact finite attacks on the two-scale moment obstruction."""
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import gcd, lcm, prod


def normalized_kernel(ds):
    # Denominators of the standard alternant nullvector.
    w = [Fraction(1, prod(d - e for e in ds if e != d)) for d in ds]
    common = lcm(*(z.denominator for z in w))
    v = [int(z * common) for z in w]
    content = reduce(gcd, v)
    return [z // content for z in v]


def mul(p, q):
    out = Counter()
    for (a,b), v in p.items():
        for (c,d), w in q.items():
            out[a+c,b+d] += v*w
    return {key: value for key,value in out.items() if value}


def moments(p, n):
    return {(i,j):sum(value * a**i * b**j for (a,b),value in p.items())
            for i in range(n+1) for j in range(n+1-i)}


def brute(n, D, X):
    # Exhaust all remaining x-pair choices after exact first-moment constraints.
    tested = 0
    for ds in combinations(range(D+1), n):
        v = normalized_kernel(ds)
        assert all(sum(s*d**j for s,d in zip(v,ds)) == 0 for j in range(n-1))
        assert sum(s*d**(n-1) for s,d in zip(v,ds))
        for multiplier in range(1, X // max(map(abs,v)) + 1):  # negation symmetric
            svals = [multiplier*s for s in v]
            for base in product(*(range(X-abs(s)+1) for s in svals)):
                pairs = [(b + max(s,0), b - min(s,0), d) for b,s,d in zip(base,svals,ds)]
                tested += 1
                # Direct independent check of the mixed Taylor conditions.
                forbidden = any(sum((a**i-b**i)*d**j for a,b,d in pairs)
                                for i in range(2,n+1) for j in range(n+1-i))
                assert forbidden, (ds,pairs)
    return tested


def run():
    ux = {(1,0):1,(0,0):-1}
    uy = {(0,1):1,(0,0):-1}
    xy = {(1,0):1,(0,1):-1}
    quad = mul(ux,uy)
    cube = mul(quad,xy)
    assert sum(map(abs,quad.values()))==4 and sum(map(abs,cube.values()))==6
    for p, n in ((quad,2),(cube,3)):
        m=moments(p,n)
        assert all(z==0 for (i,j),z in m.items() if i+j<n or i==0)
        print('degree',n,'nonzero leading raw moments', {i:z for i,z in m.items() if z})
    for n,D,X in ((3,6,5),(4,6,6),(5,6,7),(6,8,10)):
        print('n,D,X',n,D,X,'paired stencils tested',brute(n,D,X))


if __name__=='__main__':
    run()
