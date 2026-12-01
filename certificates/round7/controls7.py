"""Integer-only census audit of normalized rank recurrence, curve and all differences.
Default input is census/all_necklaces.csv.gz beside this script, with a development fallback.
All odd-state numerators are recovered by iterating the actual multiplier with the
constant denominator. D=2 variance tests are exact on actual masks, without sampling.
"""
from collections import Counter
from csv import DictReader
from fractions import Fraction
from functools import lru_cache
import gzip
from math import gcd
from pathlib import Path
import sys

SCALE=1<<96
HERE=Path(__file__).resolve().parent

@lru_cache(None)
def root_bounds(m,p):
    """Outward multiples of 2^-96 bracketing 2^(p/m)."""
    value=1<<(96*m+p)
    high=1<<((value.bit_length()+m-1)//m); low=0
    while high-low>1:
        mid=(low+high)//2
        if mid**m<=value: low=mid
        else: high=mid
    if low**m==value: high=low
    assert low**m<=value<=high**m
    return low,high

@lru_cache(None)
def models(m,order):
    """Outward bounds, at SCALE, for 2^(-r/M)(1-2^(-1/M))^order."""
    S=SCALE
    a,b=root_bounds(m,-1)
    down=(S-b)**order; up=(S-a)**order; divisor=S**order
    return [(root_bounds(m,-r)[0]*down//divisor,
             -(-root_bounds(m,-r)[1]*up//divisor))
            for r in range(m-order)]

def diff(row):
    return [b-a for a,b in zip(row,row[1:])]

@lru_cache(None)
def mask_check(bits):
    """Centered universe of actual cell, iid levels, pairs drawn from {0,1}.
    An m-fold random evaluated stencil is a symmetric sign times difference^m.
    All levels J sample uniformly in the same finite trimmed cell.
    """
    n=len(bits); ds=[bits]
    for m in range(1,min(n,13)):
        ds.append(diff(ds[-1]))
    cases=0
    for r in range(1,len(ds)+1):
        live=n-r+1
        t=sum(bits[:live])
        variance_num=t*(live-t)  # denominator live^2
        cap=live*live # numerator, denominator 4live^2
        for m in range(1,r):
            moment=sum(c*c for c in ds[m][:live])
            assert 4*moment<=n*4**m  # zero-padding/finite-interval bound
            variance_num+=live*moment
            cap+=live*n*4**m
        assert 4*variance_num<=cap
        cases+=1
    return cases

def phase_cells(m,k,B,ell):
    # backward window of ell steps. Bits already in terminal-rank order.
    # Each jth input rank is r+jK; its base step changes at 0,K mod M.
    p={0,m}
    for j in range(ell+1):
        for b in (0,1,B+1):
            p.add((b-j*k)%m)
    p=sorted(p)
    return list(zip(p,p[1:]))

@lru_cache(None)
def small_mask_pass(m,k,mask):
    # Every layer and every nonempty backward cell up to a full rotation
    # for every original necklace with reduced denominator <=10000.
    B=max([0]+[r for r in range(m) if mask[r]])
    checked=0
    for ell in range(1,m+1):
        for a,b in phase_cells(m,k,B,ell):
            for t in range(1,ell+1):
                sub=tuple(mask[(r+t*k)%m] for r in range(a,b))
                checked+=mask_check(sub)
    return checked

def audit(q,w,counts,expected=None,verbose=False):
    m=len(w);k=sum(w);s=0;c=0;hs=[]
    for j,d in enumerate(w):
        hs.append(m*s-j*k)
        c=q*c+(1<<s); s+=d
    D=(1<<k)-q**m; g=gcd(c,D)
    X0=Fraction(c,D)
    if expected is not None:
        assert (c,D,g,abs(D)//g)==expected
    den=X0.denominator;numerator=X0.numerator
    xx=[]
    for d in w:
        xx.append(numerator)
        numerator,remainder=divmod(q*numerator+den,1<<d)
        assert remainder==0 and numerator%2
    assert numerator==X0.numerator
    shift=hs.index(min(hs))
    w=w[shift:]+w[:shift];xx=xx[shift:]+xx[:shift]
    s=0;hs=[]
    for j,d in enumerate(w):
        hs.append(m*s-j*k);s+=d
    assert min(hs)==0
    Y=[None]*m;E=[None]*m;time=[None]*m
    for j,h in enumerate(hs):
        level,r=divmod(h,m)
        assert Y[r] is None
        Y[r]=xx[j]<<level;E[r]=level;time[r]=j
    X=Y[0]
    span_n=max(hs);S=SCALE
    cap_lo=root_bounds(m,-k)[0]*(root_bounds(m,span_n)[0]-S)
    for r in range(m):
        nr=(r-k)%m; base=(k+nr-r)//m
        assert (Y[nr]<<base)==q*Y[r]+den*(1<<E[r])
        if max(E)<=1: assert (Y[nr]<<base)==q*Y[r]+den*(1+E[r])
        lo,hi=root_bounds(m,-r)
        dist=min(time[r],m-time[r])
        error=max(abs(Y[r]*S-X*lo),abs(Y[r]*S-X*hi))
        assert error*S*S<=den*dist*cap_lo*lo
        counts['states']+=1
    ys=Y
    for s in range(1,min(13,m-1)+1):
        ys=diff(ys)
        raw_cap=den*(m//2)*cap_lo*(1<<s) # scaled at S^2
        for value,(lo,hi) in zip(ys,models(m,s)):
            val=value*(-1)**s
            err=max(abs(val*S-X*lo),abs(val*S-X*hi))
            assert S*err<=raw_cap
            if abs(X)*lo*S>raw_cap:
                assert val*X>0
                counts['strict forced signs']+=1
            counts['differences']+=1
    if max(E)<=1:
        bits=tuple(E)
        counts['whole-mask level tests']+=mask_check(bits)
        if den<=10000:
            counts['small-denominator rows']+=1
            counts['actual time/cell/level variance tests']+=small_mask_pass(m,k,bits)
    counts['rows']+=1
    if verbose:
        print('control',q,str(X0),'M,K',m,k,'span',str(Fraction(span_n,m)),
              'b',den,'minimum-height start',str(Fraction(X,den)), 'raised levels',tuple(E))

def main():
    names=[HERE/'census'/'all_necklaces.csv.gz',HERE.parent/'round6'/'census'/'all_necklaces.csv.gz']
    src=Path(sys.argv[1]) if len(sys.argv)>1 else next(p for p in names if p.exists())
    for q,w in [(3,(2,)),(3,(1,)),(3,(1,2)),(3,(1,1,1,2,1,1,4)),
                (3,(1,1,3)),(3,(1,2,2)),(3,(3,2,1,2,2,2,1)),(5,(1,3,3)),(5,(1,1,5))]:
        audit(q,w,Counter(),verbose=True)
    counts={3:Counter(),5:Counter()}
    with gzip.open(src,'rt',newline='') as f:
        for rec in DictReader(f):
            q=int(rec['q']);w=tuple(int(s) for s in rec['valuation_word'].split('.'))
            expected=tuple(int(rec[key]) for key in ('C','2^K-q^M','cancelled_factor','reduced_denominator'))
            audit(q,w,counts[q],expected)
    assert (counts[3]['rows'],counts[5]['rows'])==(34947,61187)
    for q,stats in counts.items():print('q',q,dict(sorted(stats.items())))
    print('Every root interval uses directed integer powers at 96 binary fractional bits; failures 0.')

if __name__=='__main__':main()
