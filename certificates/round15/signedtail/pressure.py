"""Upper bound on an infinite-alphabet transfer pressure. All decisions are rational."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
from tail_constants import log2 as log2_bounds

G=2048
F=1<<13   # grid for actual factor 2^phase
S=1<<44   # partition weights
L=128
LAMBDA=Q(5,2)
ROT=Q(4150374993,10**10)
ERR=Q(2,10**9)
def ceiling(a,b): return -(-a//b)
def checked_rot():
    th,_=log2_bounds(Q(3))
    l,u=log2_bounds(Q(3))
    gap=Q(1,3*10**9-1)/Q('.69')
    assert max(abs(ROT-(2-l)),abs(ROT-(2-u)))+gap < ERR
    assert 2**15>16384
def powers(n,scale):
    """[floor(scale*2^(a/n)) lower enclosures for 0<=a<n]."""
    B=1<<90
    a,b=B,2*B
    target=2*B**n
    # Floating point only seeds an integer inequality; certify it by binary search.
    c=int(float(B)*(2**(1/n)))
    a,b=max(B,c-(1<<43)),min(2*B,c+(1<<43))
    assert a**n<=target<b**n
    while b-a>1:
        j=(a+b)//2
        if j**n<=target:a=j
        else:b=j
    y=B;tbl=[]
    for i in range(n):
        tbl.append(y*scale//B);y=(y*a)//B
    return tbl

@lru_cache(None)
def weights():
    vals=powers(G,F);base=powers(2*F,1<<56)
    a=[]
    for i,h in enumerate(vals):
        w=[S]
        for v in [1,3]:
            whole,frac=divmod(5*h*v,2*F)
            # exponent is 5*h*v/(2F); the table gives a lower denominator
            w.append(ceiling(S*(1<<56),base[frac]<<whole))
        # states 2 and higher combined; geometric upper bound (min jump exponent 4*5/2)
        w[2]=ceiling(1024*w[2],1023)
        a.append(w)
    return a

@lru_cache(None)
def logup(x):
    """2^-14 bits proven upwards, using a mantissa snapped to a 14-bit grid."""
    a,b=x.numerator,x.denominator
    d=a.bit_length()-b.bit_length()
    if d>=0:b<<=d
    else:a<<=-d
    if a<b: a*=2;d-=1
    idx=ceiling(a*(1<<14),b)
    return d+tablog(idx)
@lru_cache(None)
def tablog(idx):
    return Q((idx**4096).bit_length(),4096)-14

def average_pressure(G0=G,length=L):
    assert G%G0==0
    W=weights()
    # At time t the actual lifted continuous phase is in
    # [bin/G0 + t*ROT - E, (bin+1)/G0 + t*ROT + E].
    E=Q(1,16384)+length*ERR
    lo=[((t*ROT-E)*G).__floor__() for t in range(length+1)]
    hi=[((t*ROT+E)*G).__ceil__() for t in range(length+1)]
    stride=G//G0
    # zero source (value S) allows every first mark
    total=Q(0)
    for j in range(G0):
        Z=[S,0,0];b=j*stride
        for t in range(length):
            M=sum(Z);lower=b+lo[t];upper=b+stride+hi[t]
            bin_phase=lower%G if lower//G==upper//G else 0
            allow_drop=(t==0 or (b+stride+hi[t-1])//G >=lower//G)
            # if clock wraps, d=1 and predecessor excess cannot exceed current excess
            u0=Z[0]+(Z[1] if allow_drop else 0)
            u1=M if allow_drop else Z[0]+Z[1]
            _,w1,w2=W[bin_phase]
            Z=[u0,ceiling(u1*w1,S),ceiling(M*w2,S)]
        total+=logup(Q(sum(Z),S))
    return total/(G0*length)

