"""Explicit period ceilings at small d. No orbit enumeration or floating comparisons."""
from functools import lru_cache
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
from bisect import bisect_right
import sys
BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/'round9'))
from entropy9 import log2_bounds

S=1<<70
L,U=log2_bounds(Q(3))
THLO=(L*S).__floor__()
THHI=(U*S).__ceil__()
D=1201
assert 2**4*100**3<252**3
assert Q(69,100)<2*(Q(1,3)+Q(1,81))
pow3=[3**i for i in range(100)]
divisors=lambda d: [b for b in range(1,d+1) if d%b==0]

def cap(m,b,gap):
    # x_max < 84*m*S/(69*gap); least ell with 2*3^ell>b*xmax_bound.
    e=bisect_right(pow3,(84*b*m*S)//(138*gap))
    assert e<len(pow3)
    l=e+1
    q,r=divmod(l*(m//3+1),m)
    # 2^(r/m) <= 1+r/m by convexity on [0,1].
    return ((2*l*(m+r))<<q)//m

@lru_cache(None)
def order(a,b):
    if b==1:return 1
    assert gcd(a,b)==1
    e=1;v=a%b
    while v!=1:v=v*a%b;e+=1
    return e

def small():
    targets=(5,7,11,13,295,1201)
    rec={b:(0,0,0) for d in targets for b in divisors(d)}
    rec[1]=(1,1,2)  # Round 9 excludes any other positive integer row of this span.
    overall=(0,0);passed=0
    for m in range(1,1<<20):
        k=(m*THLO)//S+1
        assert (k-1)*S<=m*THLO and m*THHI<k*S
        gap=k*S-m*THHI
        up=cap(m,D,gap)
        if up<m:continue
        passed+=1
        overall=max(overall,(m*min(D,up//m),m))
        for b in rec:
            if b==1:continue
            if m*min(b,up//m)<=rec[b][0]: continue
            qb=cap(m,b,gap)
            if qb<m:continue
            two=pow(2,-1,b) if b>1 else 0
            t=pow(3,m,b)*pow(two,k,b)%b
            for j in range(order(two,b)):
                tcap=cap(m,b,gap+j*S) if j else qb
                if tcap<max(m,rec[b][0]+1):break
                M=m*order(t,b)
                if M<=tcap and M>rec[b][0]:rec[b]=(M,m,k+j)
                t=t*two%b
    print('m<2^20, universal b<=1201, surviving reduced periods',passed,'max full-period bound and reduced period',overall)
    for d in targets:
        b=max(divisors(d),key=lambda x:rec[x][0]);print('d',d,'M <=',rec[b][0],'; extreme upper-certificate (b,m,least k in class)',b,*rec[b][1:])
    return rec,overall

def middle():
    cnt=0;last=20;worst=None
    for line in (BASE/'round7/cf7.out').read_text().splitlines():
        if not line[:1].isdigit():continue
        j,u,q,e,label=line.split(',');j,u,e=map(int,(j,u,e))
        if j<20:continue
        assert j==last
        ell=e+7
        assert 3**7>1201 and 16*(ell+1)<1<<j
        # The exact integer comparison certifies at least one full bit of space.
        rhs=(2*(ell+1))**48 << (16*(ell+1)+3+48)
        assert rhs<1<<(48*j)
        cnt+=1;last=u
    assert last==262144
    print('continued-fraction bands for all b<=1201:',cnt,'with >=1 guarded bit')
    j=Q(262144);theta=Q('1.5849625')
    assert 1+Q(168746,40845)+Q(77,j)<Q('5.132')
    ell=(Q('5.132')*j+18)/theta+1
    assert 4*(ell+1)<32*j and 32*j*(1<<18)*2**30<2**j
    t=(32*int(j)).bit_length()
    assert Q(334,1000)> (Q(1,3)+Q(1,2**60))/(1-Q(1,2**30))
    gap=2*(j-1-t)-30-Q('0.334')*Q('1.812')*ell
    assert gap>9000
    gap1=j-t-Q('0.334')*((3*j+18)/theta+2)
    assert gap1>90000
    print('large m >= 2^262144 local rank entropy surplus (bits)',int(gap1),int(gap))

if __name__=='__main__':
    small()
    middle()
