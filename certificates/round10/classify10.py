"""Exhaust all possible cycle minima after applying the effective period and height caps."""
from math import gcd
from fractions import Fraction
from period10 import order, cap, S, THHI, divisors

CAPS={5:294,7:506,11:198,13:169,59:478,295:478,1201:479}

def min_cap(b,Mcap):
    best=0
    for m in range(1,Mcap+1):
        p=3**m
        for i in range(order(2,b)):
            k=p.bit_length()+i
            N=(b*m*(1<<k))//(3*((1<<k)-p))
            if N<=best: break
            g=order(pow(3,m,b)*pow(2,-k,b)%b,b)
            if m*g<=min(Mcap,cap(m,b,k*S-m*THHI)):
                best=N
    return best

def enumerate_minima(b,N,Mcap):
    cycles=[]
    for x in range(1,N+1,2):
        if gcd(x,b)>1:continue
        v=x; prefix=[0]
        for M in range(1,Mcap+1):
            v=3*v+b
            delta=(v&-v).bit_length()-1
            v>>=delta
            prefix.append(delta+prefix[-1])
            if v<x: break
            if v==x:
                K=prefix[-1]
                heights=[M*s-K*j for j,s in enumerate(prefix[:-1])]
                span=Fraction(max(heights)-min(heights),M)
                if span<=Fraction(4,3):cycles.append((x,M,span))
                break
    return cycles

def run():
    known={1:[(1,1,Fraction(0))]}
    for b,Mcap in CAPS.items():
        N=min_cap(b,Mcap)
        known[b]=enumerate_minima(b,N,Mcap)
        print('reduced b',b,'full period cap',Mcap,'minimum numerator cap',N,'primitive minima',[(x,M,str(s)) for x,M,s in known[b]])
    for d in (5,7,11,13,295,1201):
        minima=sorted((x*(d//b),M) for b in divisors(d) for x,M,span in known[b])
        print('d',d,'complete set of (integer minimum, odd period) at span <=4/3',minima)

if __name__=='__main__':run()
