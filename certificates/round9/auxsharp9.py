"""Refined short symmetric integral constants, using the supplementary psi sieve."""
from fractions import Fraction as Q
from math import prod
from aux9 import roots


def critical(t):
    # derivative numerator of (t^3-74t^2+1225t)/(1225-t)^2
    return (3*t*t-148*t+1225)*(1225-t)+2*t*(t-25)*(t-49)

def test():
    # Isolate one critical modulus maximum per component directly with Sturm
    # monotonicity supplied by the independent prime9 certificate; the cubic
    # has opposite signs at three disjoint pairs of endpoints, exhausting its roots.
    base=[(Q(10),Q(11)),(Q(38),Q(40)),(Q(3000),Q(4000))]
    edge=Q(397448,10**8)
    for lo,hi in base:
        assert critical(lo)*critical(hi)<0
        left=lo
        for _ in range(40):
            mid=(lo+hi)/2
            if critical(mid)*critical(lo)<0:
                hi=mid
            else:
                lo=mid
        if left>=49:continue
        upper=hi*max(abs(lo-25),abs(hi-25))*max(abs(lo-49),abs(hi-49))/(1225-hi)**2
        assert upper<edge
    low=Q(397447,10**8)
    # positive integrand lower bound over interval of length 1/100000
    left=Q(3826110,100000)
    for a in range(32):
        x=left+Q(a,3200000); z=x+Q(1,3200000)
        s,t=(x-35)**2,(z-35)**2
        assert s*(25-t)*(49-t)/(1225-s)**2>low
    R=Q(126,5)
    bc=prod(R+v for v in roots)/(R*(70+R))**2
    assert bc<8102 and 70-R>44 and 70/(70-R)<2
    assert Q(44,8*10**5*1225)>Q(1,2**25)
    cap=Q(7415,1000)
    h,j,s=map(lambda n:Q(n,10000),[40845,168746,209591])
    assert (2*cap*edge)**10000 * 2**40845 < 1
    assert (2*cap*8102)**10000 < 2**168746
    assert (8102/low)**10000 < 2**209591
    assert 2+2*j+j/h<40 and 25+2*s+s/h<73
    mu=max(j/h,s/h-1)
    assert 1+mu+Q(74,262144)<Q(5132,1000)
    print('R, Cauchy base ceiling:',R,8102)
    print('archimedean end ratios:',low,edge)
    print('h,j,s:',h,j,s,'exponents',j/h,s/h-1)
    print('Using L_(2n)<7.415^n: homogeneous exponent',mu,'binary prefactor 73')
    print('All m>=2^262144: X<m^(5132/1000).')
if __name__=='__main__':test()
