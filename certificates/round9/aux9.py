"""Exact constants for the short symmetric integral. Standard-library Python."""
from fractions import Fraction as Q
from math import prod

roots = (28, 42, 30, 40, 35, 35)
def valuation(i,p):
    count=0
    while i and i%p==0:
        count+=1
        i//=p
    return count

def log_low(x):
    z=(x-1)/(x+1)
    return sum(2*z**(2*j+1)/(2*j+1) for j in range(70))

def main():
    assert 7*3**16>8*2**25
    slope=Q(4077,1000)
    qex=Q(16882,1000)
    sex=Q(20961,1000)
    measure=sex/slope-1
    for p,step,targ in [(2,3,7),(3,1,2),(5,1,4),(7,1,4)]:
        val=sum(min(step,valuation(u,p)) for u in roots)
        assert val==targ
        print(f"v_{p}(content F({p**step}x)) = {val}")
    assert (2*25-3*16)*8==16 and 3**16>2**25
    # n >= 64000 in all applications, by the definition of its minimum
    assert 64000*slope < 262144
    # sqrt(2n) >= 357; ln L/n <= 2(1+1.93378e-8+1.42620/357)
    z=2*(1+Q(193378,10**13)+Q(142620,10**5*357))
    assert 357**2<2*64000 and z < log_low(Q(149,20))
    R=25
    # Cauchy's estimate at the pole x=0. For any two of the 6 factors,
    # |(x-v)/(70-x)| on |x|=R has maximum at -R when R^2<70v.
    assert all(R*R<70*v and v<70 for v in roots)
    b=Q(prod(R+v for v in roots),R**2*(70+R)**2)
    assert b < 8103
    print("Cauchy growth base, R=25:", b, "< 8103")
    edge=Q(3975,10**6)
    low=Q(397,100000)
    assert (Q(149,10)*edge)**1000 * 2**4077 < 1
    assert (Q(149,10)*8103)**1000 < 2**16882
    assert (8103/low)**1000 < 2**20961
    # Direct subinterval check: split so its crude factorwise bound suffices.
    left,right=Q(153,4),Q(1913,50)
    assert right-left==Q(1,100)
    for j in range(128):
        a=left+(right-left)*j/128
        b=a+(right-left)/128
        s,t=(a-35)**2,(b-35)**2
        lower=s*(25-t)*(49-t)/(1225-s)**2
        assert lower>low
    print("checked lower integrand bound",low,"on",left,"to",right)
    # Absolute maximum is verified separately by Sturm, also independent cover here.
    stack=[(Q(0),Q(49))]
    cnt=0
    while stack:
        s,t=stack.pop()
        bound=t*max(abs(25-s),abs(25-t))*max(abs(49-s),abs(49-t))/(1225-t)**2
        if bound<edge:
            cnt+=1
        else:
            assert t-s>Q(1,2**30)
            x=(s+t)/2
            stack.extend([(s,x),(x,t)])
    print("factorwise interval verification of maximum below",edge,":",cnt,"leaves")
    assert Q(350,1176)<1 and Q(70,45)<2
    assert Q(45,8*100*1225)>Q(1,2**15)
    assert 2+2*qex+qex/slope<40
    assert 15+2*sex+sex/slope<63
    assert qex/slope<measure and measure==Q(1876,453)
    assert 1+measure+Q(64,262144)<Q(5142,1000)
    print("Unconditional for m>=2^262144 and arbitrary integer k:")
    print("|k ln(2) - m ln(3)| > 2^-63 m^(-1876/453); X < m^(5142/1000).")

if __name__=="__main__":
    main()
