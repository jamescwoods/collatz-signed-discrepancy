"""Exact Syracuse controls. Run from the extracted archive with Python 3.11+."""
import csv
import gzip
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd
from pathlib import Path

Q = 1 << 90
BASE = Path(__file__).resolve().parent.parent
def v2(n):
    assert n
    return (abs(n) & -abs(n)).bit_length()-1

@lru_cache(maxsize=None)
def dyadic(h,m):
    """Directed integer endpoints for Q times 2^(h/m)."""
    if h<0:
        lo,hi=dyadic(-h,m)
        return Q*Q//hi,-(-Q*Q//lo)
    w,r=divmod(h,m)
    if r==0:return (Q<<w,Q<<w)
    if w:
        lo,hi=dyadic(r,m)
        return lo<<w,hi<<w
    low,high=Q,2*Q
    while high-low>1:
        mid=(low+high)//2
        if mid**m<=Q**m<<r:low=mid
        else:high=mid
    return low, high

def cycle(q,w,C0=None,D0=None):
    M=len(w); K=sum(w); g=gcd(M,K); m,k=M//g,K//g
    H=[0]; C=0; Kt=0
    for u in w:
        C=q*C+(1<<Kt)
        Kt+=u
        H.append(m*Kt-len(H)*k)
    D=(1<<K)-q**M; common=gcd(C,D); b=abs(D)//common
    if C0 is not None:assert (C,D)==(C0,D0)
    assert gcd(b,2*q)==1 and H[-1]==0
    H.pop()
    span=max(H)-min(H); lifts=[h-min(H) for h in H]
    ranks=[h%m for h in lifts]; es=[h//m for h in lifts]
    x=C//common*(1 if D>0 else -1); first=x; points=[]
    # Check every step of the exact affine recurrence in integer numerators.
    # Direct dyadic comparison bounds the irrational normalized drift.
    tiny,large=dyadic(max(lifts),m)
    alow,ahigh=dyadic(-k,m)
    for j,val in enumerate(w):
        nxt=(j+1)%M; step=q*x+b; u=v2(step); assert val==u
        xnew=step>>val
        d,rem=divmod(k+ranks[nxt]-ranks[j],m)
        assert rem==0 and val==d+es[nxt]-es[j]
        assert ((xnew<<es[nxt])<<d)==q*(x<<es[j])+(b<<es[j])
        assert ranks[nxt]==(ranks[j]-k)%m
        if x>0:
            ll,lh=dyadic(lifts[j],m); rl,rh=dyadic(lifts[nxt],m)
            if span==0:assert xnew==x
            else:
                error=max(abs(xnew*rl-x*lh),abs(xnew*rh-x*ll))
                assert error*Q<=b*alow*(tiny-Q), (q,w,x,j)
        points.append(x);x=xnew
    assert x==first and len(set(points))==M
    return Fraction(span,m),tuple(es),g,b,points

def word_from_start(q,x):
    den=x.denominator;y=x.numerator; first=y;visited=set();w=[]
    while y not in visited:
        assert len(w)<512
        visited.add(y); z=q*y+den; val=v2(z)
        w.append(val); y=z>>val
    assert y==first
    return w

def controls():
    for q,x in [(3,Fraction(x)) for x in ['-1','-5','-17','1/5','19/5','23/5','2471/295','233/101','3293/1201','-2059/139']]+[(5,Fraction(y)) for y in (17,13)]:
        w=word_from_start(q,x)
        S,marks,g,b,nums=cycle(q,w)
        assert nums[0]==x.numerator and b==x.denominator
        alpha=Fraction(sum(e>0 for e in marks),len(w))
        if x==-17:assert marks==(2,1,1,0,1,0,0) and alpha==Fraction(4,7)
        print('q,start,M,g,S,marks-at-start,alpha:',q,x,len(w),g,S,''.join(map(str,marks)),alpha)
    # Only explicit cycles are claimed in this table. Start given as an odd integer.
    for d,x in [(5,19),(5,23),(5,187),(7,5),(11,1),(13,211),(295,2471),(1201,3293),(13,283),(295,1121)]:
        rat=Fraction(x,d);w=word_from_start(3,rat)
        S,e,g,b,nums=cycle(3,w)
        assert b==rat.denominator and d%b==0
        if (d,x)==(5,187):assert len(w)==17 and S==Fraction(66,17)
        start=x
        for val,num in zip(w,nums):
            assert x==num*(d//b) and v2(3*x+d)==val
            x=(3*x+d)>>val
        assert x==start
        print('d,start,M,g,b,S:',d,start,len(w),g,b,S)

def extra_rows():
    counts=Counter()
    for q in (3,5):
        for M in range(2,9):
            first=(q**M).bit_length()
            for K in range(first,first+3):
                for cuts in combinations(range(1,K),M-1):
                    v=(0,)+cuts+(K,)
                    w=tuple(b-a for a,b in zip(v,v[1:]))
                    if any(w[j:]+w[:j]<=w for j in range(1,M)):continue
                    hh=[M*v[j]-j*K for j in range(M)];rg=max(hh)-min(hh)
                    if not 2*M<rg<3*M:continue
                    S,_,g,b,_=cycle(q,w)
                    assert 2<S<3
                    counts[q,g>1]+=1
    print('additional positive primitive 2<span<3, by (q,g>1):',sorted(counts.items()))

def main():
    controls()
    old=Counter()
    with gzip.open(BASE/'round7/census/all_necklaces.csv.gz','rt') as src:
        for row in csv.DictReader(src):
            q=int(row['q']); w=tuple(map(int,row['valuation_word'].split('.')))
            span,_,g,b,_=cycle(q,w,int(row['C']),int(row['2^K-q^M']))
            assert span==Fraction(int(row['span_times_M']),int(row['span_denominator_M'])) and b==int(row['reduced_denominator'])
            old[q]+=1
    print('prior necklace rows (q,count):',sorted(old.items()))
    assert sum(old.values())==96134
    extra_rows()
if __name__=='__main__':main()
