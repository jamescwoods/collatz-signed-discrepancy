"""Rigorous R16 sparse pressure and rate optimization with an imported height cap."""
from fractions import Fraction as F
import sparse7 as s
from math import ceil
from functools import lru_cache
@lru_cache(None)
def norm(a,ms=512):
    z=F(0)
    for i in range(ms):
        x=a*s.power2low(F(i,ms));b=int(x)
        t=1/(2**b*s.power2low(x-b))
        z+=s.up(1+t+t**3/(1-t**4))
    return z/ms+F(ms,2**64)
@lru_cache(None)
def part(z,t):
    return s.partition_degree(z,128,t)
def verify(p,display=True):
    assert p>25 and p<128
    j=2**24; nmax=p*j/F("2.80735")+3
    r=F(int(10**7*(j-s.up(nmax+514)-2)/nmax),10**7);ans=[]
    # finite proof uses earlier width-two/sparsity CF band tests, and one-site Gibbs.
    for z in (1,2,3):
        cand=[]
        for i in ([94,95,96,97,195,198,200,202] if p<70 else [365,400,440,745,820,895]):
            t=F(1,i);p0,seam=part(z,t)
            A=(r-p0)/s.up(1/t)
            cand.append((A,t,p0,seam))
        a,t,p0,seam=max(cand);a=F(int(a*10**8),10**8)
        assert p0+s.up(1/t)*a<r and seam<1
        assert s.up(1+z*t)+s.up(1/t)*a<F(1,5) and F('1.45')+2*(2**z-1)*a<16
        ans.append((z,a,t))
    fac=F('1.00136');assert fac**512>2
    mean=[]
    for a in ([F(19,4),F(77,16),F(39,8),F(79,16),F(5),F(41,8)] if p<70 else [F(7),F(27,4),F(53,8)]):
        c=norm(a);A=F(int((r-c)/(a*fac)*10**8),10**8);B=F(int(r/(a*fac)*10**8),10**8)
        assert c+a*fac*A<r and a*fac*B<r
        assert F('1.45')+A+300*B<16 and 7*max(A,B)+s.up(F(1)+F(1,128)+F(1,128)**3/(1-F(1,128)**4))<F('.2')
        assert F('1.45')+A+300*B<2**37 and B<F('.69')*2**37/8
        mean.append((a,A,B))
    if display:print('height',p,'budget',r,'occupancy',ans,'mean',mean,flush=True)
    return ans,mean
