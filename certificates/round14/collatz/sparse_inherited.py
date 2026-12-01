"""One-symbol costs for q=5. All logarithms have outward rational bounds."""
from fractions import Fraction as F
from math import ceil,gcd
from functools import lru_cache
J=2**22
@lru_cache(None)
def logtail(t):
    n=35
    t=F(t);a=2*sum(t**(2*j+1)/(2*j+1) for j in range(n))
    return a,a+2*t**(2*n+1)/((2*n+1)*(1-t*t))
def log2(x):
    x=F(x);j=x.numerator.bit_length()-x.denominator.bit_length()
    if x<F(2)**j:j-=1
    v=x/F(2)**j;a,b=logtail((v-1)/(v+1));c,d=logtail(F(1,3))
    return j+a/d,j+b/c
def h_rate(m,a):
    t=a/(m*(1-a))
    return log2(1+m*t)[1]+a*log2(1/t)[1]
def exp_lo(i,n):
    lo=0;hi=8193
    while hi-lo>1:
        mid=(hi+lo)//2
        if mid**n<=4096**n<<i:lo=mid
        else:hi=mid
    return lo
def s_upper(q):
    div=1024;z=2**26
    a,b=0,z
    while a+1<b:
        s=(a+b)//2
        if s**div *2**q>=z**div:b=s
        else:a=s
    return F(b,z)
def sparse():
    P=F('15.5943'); assert 1+F('14.5902')+F(16791+3,J)<P
    a2=F('.02133');a3=F('.01811');delta=F('.02854')
    num=1024; Z=F(0)
    for i in range(num):
        q=exp_lo(i,num);s=s_upper(q)
        # cumulative sum at upward 2^-64 rounding
        upper=log2(1+s+s**3/(1-s**4))[1]
        Z+=F(ceil(upper*2**64),2**64)
    rate=max(h_rate(1,a2),h_rate(2,a3),Z/num+F(1,8*65536)+4*delta)
    sparse_bits=J-(P*(J+1)/F('2.32192')+2)*rate-(8*J).bit_length()-13
    assert sparse_bits>100
    s=F(1,32);assert log2(1+s+s**3/(1-s**4))[1]+5*delta<F(1,5)
    print('unlimited period q=5: alpha2 alpha3 Delta lower bounds',a2,a3,delta,'tail bits',sparse_bits.__floor__())
def controls():
    for x,word,w in [(1,(1,4),F(3,2)),(17,(1,3,3),F(4,3)),(13,(1,1,5),F(8,3))]:
        p=x;seen=set()
        for v in word:
            assert p not in seen;seen.add(p)
            n=5*p+1;assert n&-n==1<<v;p=n>>v
        k,m=sum(word),len(word);assert p==x and gcd(k,m)==1
        h=[0]
        for v in word: h.append(h[-1]+m*v-k)
        assert F(max(h)-min(h),m)==w
        print('q=5 control',x,word,w)
if __name__=='__main__':controls();sparse()
