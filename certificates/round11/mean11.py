"""No-span entropy budget. Finite margins use directed rational log bounds."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys
BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/'round9'))
from entropy9 import log2_bounds
J=262144
TH=F('1.5849625')
MU=F(168746,40845)
def down(q,s=1000000):
    return F((q*s).__floor__(),s)
@lru_cache(None)
def interval(n):
    lo,hi=log2_bounds(F(n))
    return down(lo),-down(-hi)

def budgets():
    # The general entropy budget applies for mean h <= 9/5.
    # The main contradiction Delta_h <= 0.1 implies the stronger 31/20 cap.
    assert F(31,20)>1/F(69,100)+F(1,10)
    assert 1+MU+F(73,J)<F('5.132')
    # Intermediate N=ell_old+2. E quotient < (9/5)/9 = 1/5.
    # Geometric(1/2) is also a feasible trial, but a = 1/6 gives <.8 bit.
    assert F(9,5)/9==F(1,5)
    quot_cost=interval(F(6,5))[1]+interval(6)[1]*F(1,5)
    assert quot_cost<F('.8')
    groups=[[],[]]
    expanded=[[],[]]
    wide_q=interval(F(4,3))[1]+F(2,3)
    assert wide_q<F(1082,1000)
    for line in (BASE/'round9/tables9.out').read_text().splitlines():
        if not line[0].isdigit():continue
        p=line.split(',')
        if len(p)==9:
            m=int(p[0]); lj=interval(m)[0]; ell=int(p[5]); group=0;idx=m
        else:
            j=int(p[0]);lj=F(j);ell=int(p[3]);group=1;idx=j
        n=ell+2
        # one additional phase cut per marked position + 64 original-phase cuts.
        # Allow 2 spare cells rather than assuming boundary alignment at rank zero.
        cells=n+66
        surplus=lj-interval(cells)[1]-F('.8')-F('.32')*n-1
        groups[group].append((down(surplus,1000),idx,n))
        margin=lj-interval(cells)[1]-F(1082,1000)-F(314,1000)*n-1
        expanded[group].append((down(margin,1000),idx,n))
    assert [len(x) for x in groups]==[558,102]
    for g,rows in zip(('slopes','CF bands'),groups):
        worst=min(rows)
        print('intermediate',len(rows),g,'H>0.32 N+1; minimum guarded bits, row, N:',*worst)
        assert worst[0]>0
    for g,rows in zip(('slopes','CF bands'),expanded):
        worst=min(rows)
        print('hbar<=3, intermediate',len(rows),g,'H>0.314 N+1; guarded bits, row, N:',*worst)
        assert worst[0]>0
    # Large-period ell=ceil(5.132(j+1)/TH)+1: 2*3^ell > 6 E x, q <1/6.
    n=F('5.132')*(J+1)/TH+3
    assert n+16386<4*J
    # log(4j)/j and n(j)/j decline, and the additive losses/j decline.
    surplus=J-(J.bit_length()+1)-F('.8')-F('.3086')*n-1
    assert surplus>178
    print('j>=262144: H>0.3086 N+1; guarded bit surplus at bridge',down(surplus,1000))
    sharper=J-20-F('.8')-F('.3088')*n-1
    assert sharper>9
    print('sharper tail H>0.3088 N+1; surplus at bridge',down(sharper,1000))

def gcd_extension(A,slope,tail):
    # Distinct positive odd states imply M<=xbar. At v>=10 the contrary
    # hbar<h0+A+slope*v<=2^(v/2); using h0<1.45 and elementary convexity.
    assert F(100,69)<F(145,100)
    assert F(145,100)+A+10*slope<2**5 and F(69,100)*2**5/2>slope
    assert MU+F(73,14)+F(10,28)<10 and F(145,100)+A+slope*10<3
    for H,factor,rate in ((64,F(1011,1000),F(314,1000)),(16384,F(1000043,1000000),tail)):
        assert factor**H>2
        charge=F(100970,1000000); lam=F(5,2); seam=F(291,1000)
        base=rate-charge-lam*factor*A
        gain=rate-lam*factor*slope
        assert min(base,gain)>0 and seam<1
        print('H',H,'A, L:',str(A),str(slope),'; intercept and slope margin per step, millionths',
              (base*10**6).__floor__(),(gain*10**6).__floor__())

def quotient_sanity():
    # Independent direct residue-decoding and prefix/Markov checks on signed-control positive cycles.
    from math import gcd
    runs=0
    for q,d,x in [(3,5,19),(3,5,23),(3,295,2471),(3,1201,3293),(3,5,187),(5,1,17),(5,1,13)]:
        nums=[];word=[];v=x
        while v not in nums:
            nums.append(v);a=q*v+d;z=(a&-a).bit_length()-1
            word.append(z);v=a>>z
        assert v==x
        for ell in range(1,2*len(nums)+1):
            keys=[];rs={};B=2*q**ell
            for j,n in enumerate(nums):
                w=tuple(word[h%len(word)] for h in range(j-ell,j));r=n%B
                assert w not in rs or rs[w]==r
                rs[w]=r
                keys.append((w,n//B))
            assert len(set(keys))==len(nums)
            assert sum(n//B for n in nums)*B<=sum(nums)
            runs+=1
    print('independent endpoint quotient and history checks:',runs)

if __name__=='__main__':
    budgets()
    for A,L,T in ((F('.082'),F('.12'),F('.3086')),(F('.083'),F('.123'),F('.3086')),(F('.0831'),F('.1234'),F('.3088'))):
        gcd_extension(A,L,T)
    quotient_sanity()
