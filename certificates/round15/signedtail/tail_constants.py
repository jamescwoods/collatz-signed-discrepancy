from fractions import Fraction as F
from itertools import product
from math import ceil,prod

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

J=2**25; D=2**15; G=2**17; eta=1-F(1,2**30); W=4*D
beta=F(43,100); th=F('1.5849625')
def lu(x):
    return log2(F(ceil(F(x)*2**80),2**80))[1]
