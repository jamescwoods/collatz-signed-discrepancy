"""Exact integer autocorrelations by carry-free base-256 packing."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import math
def ceil(x):return -(-x.numerator//x.denominator)
def ac(P):
    a=max(map(abs,P));n=len(P)
    width=(int(4*n*a*a).bit_length()+7)//8
    def pack(V):return int.from_bytes(b''.join((x+a).to_bytes(width,'little') for x in V),'little')
    conv=(pack(P)*pack(P[::-1])).to_bytes(width*(2*n-1),'little')
    cs=[0]
    for v in P:cs.append(cs[-1]+v)
    return [int.from_bytes(conv[(n+i-1)*width:(n+i)*width],'little')-a*(cs[n-i]+cs[-1]-cs[i])-a*a*(n-i) for i in range(n)]
@lru_cache(None)
def data(T=48):
    def lg_upper(v): # rigorous 1/1024 upward binary log
        v=F(ceil(v*2**30),2**30);return (ceil(v**1024)-1).bit_length()
    out=[];P=[1];sumL=0;sumV=F(0);logW=0;fiber=0;G=1<<15;D=1024
    steps=list(map(int,Path(__file__).with_name('widths7.txt').read_text().split()))
    for t in range(128):
        v=sum(x*x for x in P);sumL+=sum(map(abs,P))
        if t:
            cc=ac(P)
            assert cc[0]==v and sum(cc[1:])*2==-v
            pos=sum(max(0,x) for x in cc[1:]);neg=pos+v//2
            err=F((neg-pos)*pos**(T+1),neg**(T+1)-pos**(T+1))
            s=F(D,D-1)*(v+2*err)*(1+F(1,G))
            sumV+=s
            wk=10+(T+1)*(len(P)-1).bit_length()
            logW+=wk;fiber+=t*wk
        # Integral envelope 2 pi e<18. Bounding the combined second moment.
        # Both entropies work after multiplication by an integer coefficient sum.
        hh=min(lg_upper(F(1+sumL)),ceil(F(lg_upper(18*(F(1,12)+(1+sumV)/4)),2*1)))
        out.append((hh,logW,fiber,v))
        d=steps[t];P=[a-b for a,b in zip(P+[0]*d,[0]*d+P)]
    return out
if __name__=='__main__':print(data()[-1])
