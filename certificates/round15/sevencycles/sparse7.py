"""Return explicit sparse/mean constants at a certified tail height Xbar < m^p.
An output row becomes unconditional only after supplying that height at the specified onset.
The short certificate inputs are the covered factor-count checks in seven.py."""
from fractions import Fraction as Q
from math import ceil,factorial
from itertools import product
from functools import lru_cache
from seven import S,lo,hi
import sys
@lru_cache(None)
def lg(q):
    q=Q(q);b=q.numerator.bit_length()-q.denominator.bit_length()
    v=q/Q(2)**b
    if v<1:b-=1;v*=2
    u=(v-1)/(v+1)
    def pair(x):
        t=2*sum(x**(2*i+1)/(2*i+1) for i in range(12))
        return t,t+2*x**25/(25*(1-x*x))
    l,u=pair(u);l2,u2=pair(Q(1,3));return b+l/u2,b+u/l2
def up(q):
    # Pre-round mantissa of large transfer-polynomial values outward.
    z=Q(q);b=z.numerator.bit_length()-z.denominator.bit_length()
    return ceil(lg(Q(ceil(z*Q(2)**(26-b)),1)*Q(2)**(b-26))[1]*(1<<40))/Q(1<<40)
def power2low(a):
    return sum((a*Q(693147,10**6))**i/factorial(i) for i in range(9))
def normalization():
    # Monotonically decreasing log partition. Left Riemann sum over 256 bins.
    z=Q(0)
    for i in range(256):
        a=7*power2low(Q(i,256));b=a.__floor__()
        t=1/(2**b*power2low(a-b))
        z+=up(1+t+t**3/(1-t**4))
    return z/256
def partition_degree(z,L,t):
    den=10**17
    c=3*den-ceil(Q(hi*den,S))
    assert Q(c,den)<=3-Q(hi,S)<3-Q(lo,S)<=Q(c+2,den)
    if z==1:return up(1+t),Q(0)
    cuts=sorted({0,den}|{(-i*c)%den for i in range(L)})
    a,b=t.numerator,t.denominator;acc=0
    for left,right in zip(cuts,cuts[1:]):
        v=[b]+[a]*z;i=left
        for _ in range(1,L):
            i+=c;d=2 if i>=den else 3;i%=den
            v=[(a if y else b)*sum(v[:y+d]) for y in range(z+1)]
        acc+=(right-left)*up(Q(sum(v),b**L))
    seam=up(1/(1-z*t))
    # For m>2^64, hbar<=16, |k/m-theta|<4/m. Each wrap uses two boundaries.
    return acc/(L*den)+4*(Q(1,2**64)+L*(Q(4,2**64)+Q(2,den)))*seam,seam
def budget(p,J=2**22):
    # W=2*7^ell > 14*xbar, where xbar <= m^p; H(quotient) <1 at these windows.
    # j=log2(m) need not be integral in this bound.
    q=Q('2.80735');j=J
    nmax=p*j/q+3
    r=(j-up(nmax+258)-2)/nmax  # room for a further single boundary bit
    return (r*10**7).__floor__()/Q(10**7)
def brute_audit():
    # Direct enumeration on each clock word (even the ones no cycle realizes).
    count=0
    for clocks in product((2,3),repeat=3):
        for z in (1,2,3):
            t=Q(1,16)
            w=[1]+[t]*z
            for d in clocks:w=[(t if u else 1)*sum(w[:u+d]) for u in range(z+1)]
            def Z(ds):
                return sum(t**sum(u>0 for u in seq) for seq in product(range(z+1),repeat=len(ds)+1)
                           if all(d+v-u>=1 for d,u,v in zip(ds,seq,seq[1:])))
            whole=Z(clocks)
            assert whole==sum(w)
            for i in range(3):
                parts=Z(clocks[:i])*Z(clocks[i+1:])
                assert (1-z*t)*parts<=whole<=parts
            count+=1
    print('direct short-window partition and seam checks',count)
def main(p):
    j=1<<22;r=budget(p,j)
    brute_audit()
    mu=Q('116.847110')
    assert p>=1+mu+(206737+2*mu+2)/j, 'height exponent requires a sharper external certificate'
    # H(quotient)<1 throughout the finite bridge for hbar<=16:
    # cap>=7*m/(k-m*theta), W>2cap; expected quotient< 16/(98 ln 2).
    s=Q(16,98)/Q('.69')
    assert up(1+s)+s*up(1+1/s)<1
    assert 0<r<Q('.15') and 65<p<=256
    # seam + extra phase cells need not be charged in the finite argument:
    # use independent single-site Gibbs cost < .2.
    ans=[]
    for z in (1,2,3):
        cand=[]
        for ex in [8,9,10,11]:
            t=Q(1,2**ex)
            pressure,seam=partition_degree(z,128,t)
            a=(r-pressure)/ex
            assert seam<1
            cand.append((a,ex,pressure))
        value,ex,pressure=max(cand)
        A=(value*10**6).__floor__()/Q(10**6)
        t=Q(1,2**ex)
        assert pressure+ex*A<r
        assert up(1+z*t)+ex*A<Q('.2') and Q('1.45')+2*(2**z-1)*A<16
        ans.append((z,int(A*10**6),ex))
    c=normalization()+Q(1,2**32)
    # For m>=2^64, discretization of bins adds at most 256/m because each log partition <1.
    assert Q(256,2**64)<Q(1,2**32)
    fac=Q('1.00272');assert fac**256>2
    A=((r-c)/(7*fac)*10**6).__floor__()/Q(10**6)
    assert c+7*fac*A<r and up(1+Q(1,128)+Q(1,128)**3/(1-Q(1,128)**4))+7*A<Q('.2')
    B=((r/(7*fac))*10**6).__floor__()/Q(10**6)
    assert 7*fac*B<r and 7*B<Q('.2') and Q('1.45')+A+300*B<16
    assert A+Q('1.45')+300*B<2**37 and B<Q('.69')*2**37/8
    assert 255+Q(300,8)<300 and all(2*7**m<m**100 for m in range(2,128))
    print('unrestricted affine slope /1e6',int(B*10**6))
    print('height cap p',str(p),'price budget /1e7',int(r*10**7),'(max e,alpha lower /1e6,log_2 1/t)',ans,'mean excess lower /1e6',int(A*10**6),flush=True)
if __name__=='__main__':
    main(Q(sys.argv[1]) if len(sys.argv)>1 else Q('117.897'))
