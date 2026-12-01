"""Independent stationary-point and explicit integration-coefficient audit."""
from fractions import Fraction as Q
from math import lcm, prod
from functools import reduce

factors = [(-2,1),(-3,1),(-4,1),(-12,5),(144,-102,17),(144,-108,19)]
mult = [553,705,448,108,38,56]
scale = Q(2727,1000)
def conv(x,y):
    out=[0]*(len(x)+len(y)-1)
    for j,t in enumerate(y):
        for i,s in enumerate(x):
            out[i+j]+=t*s
    return out
def at(coeff,x):
    value=0
    for a in reversed(coeff):
        value=value*x+a
    return value
def d(f): return [i*f[i] for i in range(1,len(f))]
def audit_extrema():
    p=reduce(conv,factors,[1])
    stationary=[-1000*x for x in p]
    for i,(a,f) in enumerate(zip(mult,factors)):
        term=reduce(conv,[g for j,g in enumerate(factors) if j!=i],d(f))
        for j,x in enumerate(term): stationary[j+1]+=a*x
    # Certified disjoint isolating brackets include a negative root and
    # seven positive roots in (2,4). A degree-eight polynomial has no others.
    xs=[Q(-10)+Q(i,32) for i in range(16*32+1)]
    isol=[]
    prev=at(stationary,xs[0])
    for a,b in zip(xs,xs[1:]):
        curr=at(stationary,b)
        assert curr and prev
        if prev*curr<0:
            lo,hi=a,b
            for _ in range(22):
                mid=(lo+hi)/2
                dx=at(stationary,mid)
                assert dx
                if dx*prev<0: hi=mid
                else: lo=mid
            isol.append((lo,hi))
        prev=curr
    assert len(stationary)==9 and len(isol)==8 and isol[0][1]<0
    for lo,hi in isol[1:]:
        assert 2<lo<hi<4
        # Interval arithmetic by Horner evaluation; positive arguments.
        def absolute_max(f):
            a=b=0
            for v in reversed(f):
                products=(a*lo,a*hi,b*lo,b*hi)
                a=v+min(products); b=v+max(products)
            return max(abs(a),abs(b))
        vals=[absolute_max(f) for f in factors]
        assert scale**1002*prod(v**a for v,a in zip(vals,mult)) * 2**725 <lo**1000
    print("Stationary-point audit: all seven critical points in (2,4) isolated and bounded.")
def audit_integer_coeffs():
    base=[1]
    for f,a in zip(factors,mult):
        for _ in range(a):base=conv(base,f)
    L=lcm(*range(1,1004))
    for offset in (0,1):
        p=conv(base,(-2,1)) if offset else base
        assert len(p)-1==2002+offset
        assert all(v and (v>0)==( (i-offset)%2==0 ) for i,v in enumerate(p))
        # Check both endpoint denominators directly for the whole n=1 row.
        for i,v in enumerate(p[:1000]):
            s=1000-i
            assert v%4**s==v%3**s==0 and L%s==0
        # Build the two exact integer constants from the integral.
        residues=[]
        for a,b in ((2,3),(3,4)):
            J=0
            for i,v in enumerate(p):
                h=i-1000
                if h>0: J+=(L//h)*v*(b**h-a**h)
                if h<0: J+=(L//(-h))*(v//a**(-h)-v//b**(-h))
            residues.append(J)
        # log(3/2)=2 atanh(1/5); log(4/3)=2 atanh(1/7).
        # For an independent sign check of vJ_2-uJ_1, choose u,v giving
        # each sign of Lambda, using e.g. (m,k)=(3,5) or (7,11).
        m,k = ((3,5) if offset else (7,11))
        A,B = residues
        assert (k-m)*B-(2*m-k)*A>0
    print("Direct n=1 coefficient audit: both degree choices, both integrals, both signs passed.")
if __name__=='__main__':
    audit_extrema()
    audit_integer_coeffs()
