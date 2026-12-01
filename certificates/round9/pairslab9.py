"""Fully effective matched-neighbor entropy certificates.
Needs neighboring slab9.py, entropy9.py and sibling round7/asym7.py.
"""
from fractions import Fraction as F
from math import prod
from functools import lru_cache
import entropy9
import slab9

E=slab9.RETAIN
J=slab9.J0

@lru_cache(None)
def model():
    thlo,thhi=entropy9.log2_bounds(F(3))
    h=slab9.costs()
    ds=((F(0),F(0)),(F(0),F(0)),
        (F('0.0865007'),F(0)),(F('0.2614831'),F('0.0010787')))
    for n,t,i in ((7,F('0.93265'),2),(13,F('0.96232'),3)):
        for (A,B),claim in zip(((3,4),(9,8)), ds[i]):
            _,d=entropy9.costs(n,t,A,B)
            assert d>=claim
    assert thlo>slab9.THETA
    assert (128*J)*4*slab9.W*2**30 < 2**J
    return thlo,thhi,h,ds

def prices(beta):
    lo,hi,h,ds=model()
    # For r>=3 (X>=m^2), lambda-theta<2/m². ceil/floor of interval
    # endpoints and timing errors cost <=12/m. Dropping ranks costs 1-eta.
    c_hi=2-lo; c_lo=2-hi
    a_lo=2*lo-3
    a_hi=2*hi-3
    # The 2^-60 margin here pays for 12/m and the reduced-slope errors.
    err=1-E+F(1,2**60)
    assert J>100 and beta-c_lo+err<a_lo and 2*a_hi+err<min(c_lo,beta)
    f1=beta-c_hi-err
    f2=a_lo-(beta-c_lo)-err
    assert min(f1,f2)>0
    return [None, beta, beta*h[2]/E]+[
        beta*h[r]/E-f1*ds[r-1][0]-f2*ds[r-1][1] for r in (3,4)]

def gap(r,p,cap,c,part,A,ds):
    ell=(cap*(J+1)+c+r+2)/slab9.THETA+1
    assert 12*(ell+1)<128*J
    t=(128*J-1).bit_length()
    if r==1:return J-t-A[1]*(ell+1)
    f=prod(1+2**(a+6)*slab9.W**(a+1) for a in range(r-1))
    val=r*(J-1-t)-(f-1).bit_length()-A[r]*ell-2*sum(ds[r-1])
    if part:
        assert (p-r)*J>=2*r-1
        val-=2*r+1+(r+1-p)*(J+1)
    return val

def test(beta,cap,printing=False):
    _,_,_,ds=model()
    A=prices(beta)
    cuts=[0]+[1+r*A[r+1]/A[r] for r in (1,2,3)]+[cap]
    rows=[]
    for r in range(1,5):
        low,hi=cuts[r-1:r+1]
        assert r==1 or r<=low<r+1
        if r==1: rows.append((r,low,hi,0,False))
        else:
            rows.extend((r,p,p,2*r+1,True) for p in (low,min(hi,r+1)))
            if hi>r+1:rows.append((r,0,hi,0,False))
    gaps=[gap(*row,A,ds) for row in rows]
    if printing:
        for row,z in zip(rows,gaps): print(" ",row[0],"partial" if row[-1] else "full",round(float(row[2]),8),z.__floor__())
    return min(gaps)

if __name__=='__main__':
    for cap in map(F,['5.142','5.134','5.132','5.13','5.126','5.12','5.116201']):
        b=F('.425')
        while test(b+F(1,100000),cap)>25: b+=F(1,100000)
        print('cap',cap,'beta',b,'smallest margin',int(test(b,cap)))
        if cap==F('5.132'):test(b,cap,True)
    print("Headline all-period row, 5.132 and beta=0.4274:")
    assert test(F('.4274'),F('5.132'),True)>167
