"""One shared autocorrelation dilation. All prices and final coverage use integers/rationals."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import math,sys
import width_tail as w
from stencil_audit import ac,ceil
DIR=Path(__file__).resolve().parent
@lru_cache(None)
def spectra(T):
    rows=[list(map(int,l.split())) for l in (DIR/'stencils16.txt').read_text().splitlines()]
    assert len(rows)==128 and len(rows[0])==0
    hsum=[];corr=[0];total_l=0;degree=1
    for t,steps in enumerate(rows):
        assert len(steps)==t and all(1<=d<=1024 for d in steps)
        P=[1]
        for d in steps:P=[x-y for x,y in zip(P+[0]*d,[0]*d+P)]
        degree=max(degree,len(P)-1);total_l+=sum(map(abs,P))
        assert degree<2**17 and total_l<2**32
        if t:
            cc=ac(P)
            if len(corr)<len(cc):corr +=[0]*(len(cc)-len(corr))
            for i,x in enumerate(cc):corr[i]+=x
        v=corr[0];s=sum(max(x,0) for x in corr[1:]);neg=s+v//2
        assert 2*sum(corr[1:])==-v
        if s:
            E=F((neg-s)*s**(T+1),neg**(T+1)-s**(T+1))
            # single outward rounding before powering
            E=F(ceil(E*65536),65536)
        else:E=0
        var=(1+F(32769,32768)*F(1024,1023)*(v+2*E))/4
        H=min(w.BITS*(1+total_l).bit_length(),
              ceil(F((ceil((F(1708,100)*(F(var)+F(1,12)))**1024)-1).bit_length(),2)))
        # 2 pi e < 17.08 via pi < 355/113, e < 2.71829
        if not t:H=1024
        else:assert H==ceil(F((ceil((F(1708,100)*(F(var)+F(1,12)))**1024)-1).bit_length(),2))
        u=10+(T+1)*degree.bit_length()
        # W <= 2^17 U, log U<=u. Per-level new constants for nonnested stencils.
        adjust=(t+1)*(11*(t+1)+24)+(t)*u
        hsum.append((H,u,adjust,v))
    return hsum
def setup(J=1<<24):
    w.J=J;w.data=spectra
if __name__=='__main__':
    import os
    args=sys.argv[1:];B,p,L,T=args[:4]
    setup();w.cover(F(B),F(p),int(L),T=int(T))
