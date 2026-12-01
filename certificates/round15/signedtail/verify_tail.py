"""Signed transfer and sharp occupancy checks. --prices regenerates the fourth-order prices."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import sys
import group_prices
from tail_constants import log2
from pressure import average_pressure, checked_rot, weights, S, logup

def validate_occupancy():
    # Mark count partition on three states, with no span-eligibility restrictions.
    # The average is over all reference phases, represented by integer cuts.
    def rate(z,t,L):
        a,b=t.numerator,t.denominator
        m=10**10;c=4150374993
        cuts=sorted({0,m}|{(-j*c)%m for j in range(L)})
        den=b**L; acc=F(0)
        for A,B in zip(cuts,cuts[1:]):
            n=A;v=[b]+[a]*z
            for _ in range(L-1):
                n+=c; d=1 if n>=m else 2
                n%=m
                v=[(b if u==0 else a)*sum(v[:u+d]) for u in range(z+1)]
            acc+=(B-A)*logup(F(sum(v),den))
        seam=logup(1/(1-z*t))
        # A switch of clock is possible only near the wrap boundaries of its two endpoints.
        return acc/(L*m)+4*(F(1,16384)+(L+1)*F(2,10**9))*seam,seam
    for z,t,A in [(1,F(9,80),F('.0687')),(2,F(21,200),F('.06745'))]:
        L=512
        c,s=rate(z,t,L)
        # Exact disjoint clock-one pair expression at z=1, including its single seam.
        if z==1:
            q=F(4150374993,10**10)-F(2,10**9)
            v=log2((1+t)**2/(1+t+t*t))[0]
            c=log2(1+t)[1]-q*v;s=F(1)
        u=c+A*log2(1/t)[1]
        assert s<=1
        print('occupancy',z,'alpha',A,'upper rate per million',int(-(-u*10**6//1)),'available 313530')
        assert u<F('.31353')
    # independent short partition recursion
    cnt=0
    for d in product([1,2],repeat=5):
        for z,t in ((1,F(9,80)),(2,F(21,200))):
            D=[1]+[t]*z
            for dd in d:D=[sum(D[:r+dd])*(t if r else 1) for r in range(z+1)]
            brute=sum(t**sum(x>0 for x in path) for path in product(range(z+1),repeat=6)
                      if all(dd+v-u>=1 for u,v,dd in zip(path,path[1:],d)))
            assert sum(D)==brute;cnt+=1
    print('all finite partition comparisons',cnt)

def validate_tail():
    th=F('1.5849625');mue=F('4.054323765')
    assert log2(3)[0]>th and 2*(F(1,7))>F(1,4) # ln(4/3)>2/7
    assert F(4,2)/(F(2,7))<8
    assert 1+mue+F(3,2**25)<F('5.054325')
    assert 1+mue+F(3,2**18)<F('5.05434')
    j=2**18;p=F('5.05434');n=p*(j+1)/th+3
    assert n+16386<4*j
    rate=F('.31353')
    gap=j-20-F('.8')-n*rate-1
    assert gap>21
    checked_rot();pr=average_pressure();w=weights()[0]
    assert pr<F('.100970') and logup(F(S,S-sum(w[1:])))<F('.291')
    H=log2(3)[0];assert H>F(3,2)
    for A,B in [(F('.08501'),F('.12388')),(F('.08428'),F('.12423'))]:
        assert F('1.45')+A+10*B<3
        assert mue+(1+5)/14<10 and B<F('.69')*16
        for r,fac,v in [(rate,F('1.000043'),[0,10]),(F('.314'),F('1.011'),[F('2.1'),10]),
                        (F('.32'),F('1.011'),[0,F('2.1')])]:
            for x in v:
                assert r*(1+x)>pr+F('2.5')*fac*(A+B*x)
        assert F('1.45')+A+F('2.1')*B<F('1.8')
    print('height exponents 5.054325 and 5.05434, entropy budget bits',int(gap),
          'pressure ceiling per million',int(-(-pr*10**6//1)))
    if '--prices' in sys.argv:
        for width,ell,minimum in [('0.43555',384,15595),('0.435618',768,369)]:
            group_prices.L=ell
            x=group_prices.rows(F(width),F('5.054325'),join=ell==768)
            assert x.__floor__()==minimum
def validate_signed_groups():
    # q^ell is odd. Work backwards with common clocks for two sign conventions
    # and verify all 4-bit examples, including the signed 3-term mark.
    tests=0
    for ds in product((1,2),repeat=4):
        for marks in product((-1,0,1,2),repeat=4):
            den=1;tot=0
            for d,t in zip(ds,marks):
                tot=3*tot+den*(1+t);den*=2**d
            residues=[]
            for sign in (-1,1):
                v=19
                for d,t in zip(ds,marks):v=(3*v+sign*(1+t))*pow(2**d,-1,81)%81
                assert v==sign*tot*pow(den,-1,81)%81
                residues.append(v)
            assert sum(residues)%81==0
            tests+=1
    print('opposite-sign four-time residue checks',tests)
if __name__=='__main__':
    validate_tail()
    validate_occupancy()
    validate_signed_groups()
