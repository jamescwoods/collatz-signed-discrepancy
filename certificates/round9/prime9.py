"""Frobenius deletion in the original six-factor integral. All comparisons exact."""
from fractions import Fraction as Q
from itertools import pairwise
from math import isqrt

factors=[(-2,1),(-3,1),(-4,1),(-12,5),(144,-102,17),(144,-108,19)]
a=[553,705,448,108,38,56]
b=[len(f)-1 for f in factors]
A=1000
left,right=Q(50092,10**5),Q(50098,10**5)

def verify_intervals():
    cuts=sorted(set(Q(j,t) for t in a+[A] for j in range(t+1)))
    good=[]
    for x,y in pairwise(cuts):
        slope=sum(i*j for i,j in zip(a,b))-A
        start=sum(w*(z*x%1) for z,w in zip(a,b))-(A*x%1)
        if start<0: good.append((x,min(y,x-start/slope)))
    assert good==[(Q(277,553),Q(251,501))]
    x,y=good[0]
    assert x<left<right<y
    assert not any(left<t<right for t in cuts)
    for t in left,right:
        assert sum(w*(z*t%1) for z,w in zip(a,b)) - (A*t%1) <= -Q(18,1000)
    print(len(cuts)-1,'open-right fractional-part cells; negative interval [277/553,251/501).')

def prime(n):
    return n>=2 and not any(n%i==0 for i in range(2,isqrt(n)+1))

def multiply_linear(f, coeff,mod):
    out=[0]*(len(f)+len(coeff)-1)
    for i,v in enumerate(f):
        for j,w in enumerate(coeff): out[i+j]+=v*w
    return [v%mod for v in out]

def evalp(f,x,mod):
    s=0
    for y in reversed(f):s=(s*x+y)%mod
    return s

def main():
    verify_intervals()
    eps=Q(1,10**6)
    assert (1-eps)/left-(1+eps)/right>Q(1,5000)
    # e>2.7, e^40>2^56 and ln 2>2/3 are elementary from their series.
    assert Q(27,10)**20>10**8 and Q(193378,10**13)+3*Q(103883,10**5)/10**8<eps
    cnt=0;first=None
    for n in range(251,8000,2):
        for p in range(int(n/right)+1,int(n/left)+1):
            if not prime(p) or not left<=Q(n,p)<right:continue
            for d in (0,1):
                assert p>3 and 1002*n+1<p*p
                residual=[1]
                for i,(f,ex) in enumerate(zip(factors,a)):
                    # The optional x-2 is appended after Frobenius, even at a carry.
                    for _ in range(n*ex%p):residual=multiply_linear(residual,f,p)
                if d:residual=multiply_linear(residual,factors[0],p)
                assert len(residual)-1<1000*n%p
                for z in range(1,12):
                    direct=pow(z-2,d,p); reduced=evalp(residual,z,p)
                    for f,ex in zip(factors,a):
                        direct=direct*pow(evalp(f,z,p),n*ex,p)%p
                        reduced=reduced*pow(evalp(f,pow(z,p,p),p),n*ex//p,p)%p
                    assert direct==reduced
                cnt+=1
                if first is None:first=(n,p,len(residual)-1,1000*n%p)
            if cnt>=8:break
        if cnt>=8:break
    assert cnt>=8
    print('Safe-band checks including both endpoint offsets:',cnt,'first (n,p,residual-degree,forbidden degree)',first)
    print('Chebyshev lower coefficient exceeds 1/5000; applies n >= 2^60.')
if __name__=='__main__':main()
