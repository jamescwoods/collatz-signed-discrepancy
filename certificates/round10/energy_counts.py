"""Exact ordered four-tuple counts at tolerance m**-2. Python 3.11+, NumPy."""
from bisect import bisect_left, bisect_right
from decimal import Decimal, localcontext
from itertools import product
from random import Random
from math import log
import numpy as np

BITS=60
SCALE=1<<BITS

def dyadic(m,bits=BITS):
    # Decimal is used only to guess the floor of a single root, certified below.
    guard=bits+80
    scale=1<<guard
    with localcontext() as ctx:
        ctx.prec=80
        q=int(Decimal(scale)*(-Decimal(2).ln()/m).exp())
    goal=1<<(guard*m-1)
    assert q**m<=goal<(q+1)**m
    lo=hi=scale
    data=[]
    for i in range(m):
        a=lo>>(guard-bits)
        assert (hi>>(guard-bits))==a
        data.append(a)
        lo=lo*q//scale
        hi=(hi*(q+1)+scale-1)//scale
    return data

def ordered_count(points,rad):
    """Weights 2 minus a diagonal indicator on the upper triangle."""
    m=len(points)
    y=np.asarray(points,dtype=np.int64)
    diag=np.sort(2*y)
    N=m*(m+1)//2
    s=np.empty(N,dtype=np.int64)
    p=0
    for i in range(m):
        s[p:p+m-i]=y[i]+y[i:]
        p+=m-i
    s.sort()
    assert p==N
    def near(A,B,g):
        c=0
        for u in range(0,len(A),160000):
            a=A[u:u+160000]
            low=np.searchsorted(B,a-g,'left')
            high=np.searchsorted(B,a+g,'right')
            c+=int(np.sum(high-low,dtype=np.int64))
        return c
    def count(g):
        return 4*near(s,s,g)-4*near(diag,s,g)+near(diag,diag,g)
    a,b=rad
    lower=count(a);upper=count(b)
    return lower,upper

def audit_tuple(pts,m):
    """Actual off-diagonal edge with four distinct indices, using exact intervals."""
    # Deterministic samples across the interval; ascending ordinate in the search array.
    s=SCALE
    a=pts[::-1]; rng=Random(237*m); best=None
    for _ in range(48):
        i,j=sorted(rng.sample(range(m),2))
        u=pts[i]+pts[j]
        for k,val in enumerate(pts):
            lo=bisect_left(a,u-val-(s//m**2-2))
            hi=bisect_right(a,u-val+(s//m**2-2))
            for d in range(lo,hi):
                h=m-1-d
                if k>=h or min(abs(i-k),abs(i-h),abs(j-k),abs(j-h))<=1:
                    continue
                diff=abs(pts[k]+pts[h]-u)
                if diff and (best is None or diff>best[0]):
                    best=(diff,i,j,k,h)
    if best is None: return None
    diff,i,j,k,h=best
    return ((i,j,k,h),(10**6*(diff-2)*m*m)//s,(10**6*(diff+2)*m*m+s-1)//s)

def run(m,show=False):
    a=dyadic(m)
    R=SCALE//m**2
    # True scaled GAP differs from the integral GAP by strictly <2.
    # Both thresholds are rounded out, on purpose; if these counts agree the total is exact.
    x,y=ordered_count(a,(R-2,R+2))
    assert x==y,(m,x,y)
    if m<21:
        brute=sum(abs(a[i]+a[j]-a[k]-a[l])<=R for i,j,k,l in product(range(m),repeat=4))
        assert brute==x
    diag=2*m*m-m
    print(m,x,x-diag,format(x/m**2,'.6f'),format(x/(m**2*log(m)),'.6f'))
    if show:
        w,lo,hi=audit_tuple(a,m)
        assert 0<lo<hi<=10**6 and len(set(w))==4
        print('  disjoint index pairs',w,'m^2*gap in millionths',lo,hi)
    return x

if __name__=='__main__':
    print('m E2 ordered-nonpermutation E2/m^2 E2/(m^2 ln m)')
    for m in (4,7,13,20,32,64,128,256,512,1000,2000,3000,4096,5000,6000):
        run(m,m in (1000,5000,6000))

    # Certify the actual continued-fraction cylinder by exact exponent comparisons.
    P0,P,Q0,Q=0,1,1,0
    den=[]
    for a in (1,1,1,2,2,3,1,5,2,23):
        P0,P,Q0,Q=P,P0+a*P,Q,Q0+a*Q
        den.append(Q)
    assert ((1<<P)-3**Q)*((1<<(P+P0))-3**(Q+Q0))<0
    print('continued-fraction denominators',den,'last numerator',P)
    for m in den[-5:]:
        run(m,m==15601)
