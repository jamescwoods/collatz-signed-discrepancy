"""Exact check of a six-polynomial integral bound. Standard library only."""
from fractions import Fraction as F
from math import prod

polys = [(-2,1,0),(-3,1,0),(-4,1,0),(-12,5,0),(144,-102,17),(144,-108,19)]
exps = [553,705,448,108,38,56]
c = F(2727,1000)
degree = 2002
k,h,j = 1000,725,5615

def value(P,x):
    a,b,d=P
    return a+x*(b+d*x)

def bound(P,lo,hi):
    a,b,d=P
    vals=[abs(value(P,lo)),abs(value(P,hi))]
    if d:
        v = F(-b,2*d)
        if lo<v<hi: vals.append(abs(value(P,v)))
    return max(vals)

def valuation(z,p):
    if not z: return 10000
    count = 0
    while z%p==0:
        z//=p
        count+=1
    return count

def run():
    assert sum((2 if p[-1] else 1)*a for p,a in zip(polys,exps))==degree
    for prime,scale,target in [(2,4,2*k),(3,3,k)]:
        valuations = [min(valuation(co*scale**i,prime) for i,co in enumerate(p)) for p in polys]
        tot = sum(a*v for a,v in zip(exps,valuations))
        print(f"divisibility at prime {prime}: {valuations} gives {tot} >= {target}")
        assert tot>=target
    for a,b,d in polys:
        if d: assert b<0 and a>0 and b*b>4*a*d
        else: assert a<0 and b>0
    assert exps[1]%2 and all(a%2==0 for a in exps[2:])
    # log(c)>1+1.93378e-8+1.42620/500. Use log c=2 atanh((c-1)/(c+1)).
    z=(c-1)/(c+1)
    low=sum(2*z**(2*i+1)/(2*i+1) for i in range(15))
    assert low>1+F(193378,10**13)+F(142620,10**5*500)
    # Adaptive cover by closed dyadic intervals. Arithmetic entirely exact.
    L=degree-k
    threshold = F(1,2**h*c**L)
    stack=[(F(2),F(4),0)]
    lengths={}
    while stack:
        lo,hi,depth=stack.pop()
        tops=[bound(p,lo,hi) for p in polys]
        # Compare rational products by cross-multiplication
        lhs=threshold.denominator*lo.denominator**k*prod(t.numerator**a for t,a in zip(tops,exps))
        rhs=threshold.numerator*lo.numerator**k*prod(t.denominator**a for t,a in zip(tops,exps))
        if lhs<rhs:
            lengths[depth]=lengths.get(depth,0)+1
        else:
            assert depth<30
            mid=(lo+hi)/2
            stack.extend([(lo,mid,depth+1),(mid,hi,depth+1)])
    assert sum(F(t,2**d) for d,t in lengths.items())==1
    print("interval subdivision depth -> number of certified leaves:",sorted(lengths.items()))
    R=F(14,5)
    cap=c**L*prod(abs(value(p,-R))**a for p,a in zip(polys,exps))/R**k
    assert cap < 2**j and c*(R+2)<16 and 2*c>0
    assert c<3
    assert (262144//h)*L > 250000
    # Choose least odd n with 2^(h*n)>=6M. 2|Q|<32*2^(j*n).
    # Since n < log2(6M)/h+2 and log2 6<3, the constant costs < 11259 bits.
    B=5+2*j+((3*j+h-1)//h)
    print(f"h={h}, j={j}, j/h={F(j,h)}, prefactor bits={B}")
    assert B==11259
    print(f"For M >= 2^262144, |K log 2 - M log 3| > 2^(-{B}) M^(-{F(j,h)}).")
    # height X <= (4/3) M / Lambda on the relevant width strip
    assert 1 + F(j,h)+F(B+1,262144)<F(879,100)

if __name__=='__main__': run()
