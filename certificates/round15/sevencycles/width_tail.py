"""Deterministic integer finite-difference hierarchies and rank-slab coverage for 7x+1."""
from fractions import Fraction as F
from pathlib import Path
import os,subprocess,math,sys
from functools import lru_cache
from seven import lo,hi,S
from stencil_audit import data
DIR=Path(__file__).resolve().parent
R=128
J=1<<22
DEN=10**18; C=807354922057604107
assert (2*DEN+C)*S<DEN*lo<DEN*hi<(2*DEN+C+1)*S
BITS=1024
def ceil(x):return -(-x.numerator//x.denominator)
@lru_cache(None)
def thresholds():
    out=[]
    for r in range(BITS+1):
        a=1<<40;b=(2<<40)+1
        while b-a>1:
            t=(a+b)//2
            if t**BITS<=1<<(40*BITS+r):a=t
            else:b=t
        out.append(a)
    return out
@lru_cache(None)
def constants():
    from bisect import bisect_left
    steps=list(map(int,(DIR/'widths7.txt').read_text().split()))
    assert len(steps)>=R and max(steps[:R])<=512
    mass=0;P=[1];Hs=[];maxmass=0
    for t in range(R):
        mass+=sum(map(abs,P));v=mass+1;bits=v.bit_length()-1
        Hs.append(BITS*bits+bisect_left(thresholds(),-(-(v<<40)//(1<<bits))))
        d=steps[t];P=[a-b for a,b in zip(P+[0]*d,[0]*d+P)]
    assert mass<2**32 and len(P)<2**16
    return Hs
def cpp(beta,L,hs):
    a=[L,int(beta*DEN),*hs,*thresholds()]
    assert 0<beta<1 and beta*DEN==int(beta*DEN)
    exe=os.environ.get('GROUPS7')
    if exe is None:raise ValueError('compile groups7.cpp with -O3 -lgmpxx -lgmp and set GROUPS7')
    out=list(map(int,subprocess.check_output([exe],input=' '.join(map(str,a)),text=True).split()))
    assert len(out)==R
    return out
@lru_cache(None)
def rates(beta,L,T):
    hs=constants() if T<0 else [x[0] for x in data(T)]
    filename=DIR/f'prices_{beta.numerator}_{beta.denominator}_{L}_t{T}.txt'
    if filename.exists() and '--rebuild' not in sys.argv:out=list(map(int,filename.read_text().split()))
    else:
        out=cpp(beta,L,hs)
        if filename.exists():assert list(map(int,filename.read_text().split()))==out
        else:filename.write_text(' '.join(map(str,out))+'\n')
    q=[beta*BITS*DEN*L]+out[1:]
    return [(F(x,DEN*L*BITS)+F(12*L*(L+1)*h,BITS*DEN))*F(2**30,2**30-1) for x,h in zip(q,hs)]
def cover(beta,pmax,L=128,verbose=True,T=32):
    stats=[(h,0,0,0) for h in constants()] if T<0 else data(T)
    hs=[x[0] for x in stats];ps=rates(beta,L,T)
    # 0<=p<=pmax (bounded by 125). Given j>=J and m in [2^j,2^(j+1))
    # log2 Mmax<=p(j+1). +40 covers 2 sum |coeff| and max(X,m).
    assert pmax<126;offsets=[]
    for r in range(1,R+1):
        # see proof: each lower recovery interval has at most 2^((2r)+50) candidates,
        # final one gets that constant times max(1,m^(r+1-p)).
        loss= r*((512*J).bit_length()+4) + r*(2*r+50)+4 + stats[r-1][2]
        assert (1 << (1+stats[r-1][1]+17+15)) * 512*J*2**30 < 1<<J
        th=F(2807,1000);a=(J+1)*ps[r-1]/th
        b=(40/th+2)*ps[r-1]+loss+F(L*hs[r-1],BITS)
        offsets.append((a,b))
    def hull(cost):
        intervals=[]
        for r,(a,b) in enumerate(offsets,1):
            b+=cost
            if r==1:
                high=(J-b)/a
                if high>=1:intervals.append((F(0),high))
            elif a<J:
                low=max(F(r),(J+b)/(J-a))
                high=(r*J-b)/a
                if high>=low: intervals.append((low,high))
        until=F(0)
        for u,v in sorted(intervals):
            if u>until:break
            until=max(until,v)
        return until
    a=-J;b=J
    while b-a>1:
        mid=(a+b)//2
        if hull(mid)>=pmax:a=mid
        else:b=mid
    if verbose:print('width',1+beta,'cap',pmax,'block',L,'bits',a,'p frontier at 1 bit',float(hull(1)),flush=True)
    return a
if __name__=='__main__':
    args=[s for s in sys.argv[1:] if not s.startswith('--')]
    defaults=['.19','120','128']
    bb,p,L=(args+defaults[len(args):])[:3]
    cover(F(bb),F(p),int(L))
