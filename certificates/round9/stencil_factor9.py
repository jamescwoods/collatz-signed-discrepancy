"""Classify small integral bivariate ideal moment tables and test factor identity."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations,combinations_with_replacement,product
from math import gcd,prod


def directional_key(a,b):
    v,w=a,b
    if v<0 or v==0 and w<0: v,w=-v,-w
    g=gcd(v,w)
    return (v//g,w//g)


def audit(a,b):
    n=len(a)
    assert not (set(a)&set(b))
    pts=list(a)+list(b)
    origin=pts[0]
    delta=[(x-origin[0],y-origin[1]) for x,y in pts[1:] if (x,y)!=origin]
    collinear=all(v*delta[0][1]==w*delta[0][0] for v,w in delta)
    dir0=Counter(directional_key(origin[0]-x,origin[1]-y) for x,y in b)
    assert (len(dir0)==1 if collinear else len(dir0)==n)
    for p in a:
        assert Counter(directional_key(p[0]-x,p[1]-y) for x,y in b)==dir0
    for t,u in ((1,0),(0,1),(1,2),(-3,5),(2,-7)):
        ap=[t*x+u*y for x,y in a]
        bp=[t*x+u*y for x,y in b]
        x=sum(z**n for z in ap)-sum(z**n for z in bp)
        assert x==n*prod(ap[0]-z for z in bp)
    return int(not collinear)


def census(n):
    pts=list(product(range(4),repeat=2))
    powers=[(i,t-i) for t in range(1,n) for i in range(t+1)]
    rows=[tuple(x**i*y**j for i,j in powers) for x,y in pts]
    bins=defaultdict(list)
    for inds in combinations_with_replacement(range(16),n):
        moments=tuple(map(sum,zip(*(rows[i] for i in inds))))
        bins[moments].append(inds)
    tested=proper=0
    for group in bins.values():
        for aa,bb in combinations(group,2):
            if set(aa)&set(bb): continue
            tested+=1
            proper+=audit([pts[i] for i in aa],[pts[i] for i in bb])
    return tested,proper


if __name__=='__main__':
    for n in range(2,7): print('n, proper, collinear',n,*(lambda x:(x[1],x[0]-x[1]))(census(n)))
    a=[(0,0),(2,-5),(40,-16),(76,-22),(74,-17),(36,-6)]
    b=[(-4,-2),(24,-12),(66,-21),(80,-20),(52,-10),(10,-1)]
    assert all(sum(x**i*y**j for x,y in a)==sum(x**i*y**j for x,y in b)
               for i in range(6) for j in range(6-i))
    assert audit(a,b)==1
    print('Alpers–Tijdeman degree-five example: six distinct linear factors')
