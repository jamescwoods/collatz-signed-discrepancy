"""Clock-only centering of total variation. Directed analytic constants and path tests."""
from fractions import Fraction as Q
from pathlib import Path
from math import gcd
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round9'))
sys.path.insert(0,str(ROOT/'round10'))
from entropy9 import log2_bounds
from controls10 import word_from_start,dyadic,Q as dyad
def constants():
    q=15601;p=24727
    lo,hi=log2_bounds(Q(3));cstar=Q(p,q)
    assert gcd(p,q)==1
    xr=285820186
    u=max(abs(lo-cstar),abs(hi-cstar))+Q(100,3*69*xr)
    assert u<Q(4,10**9)
    # Inside a block, nonuniform geometric weights differ relatively by at most
    # exp(q/(3*xr))-1 <= 2q/(3*xr), by convexity on [0,1].
    eps=q*u
    err=Q(3,q)+Q(17,5)*eps+Q(2*q,3*xr)+Q(1,16384)
    assert err<Q(47,100000)
    # atanh positive Taylor sum for ln2 for integral constant
    n=20; l=sum((Q(2,3)**1*Q(1,9)**j/(2*j+1) for j in range(n)),Q(0))
    r=l+Q(2,3)*Q(1,9)**n/(2*n+1)/(1-Q(1,9))
    a,b=1/r,1/l
    tl=log2_bounds(a)[0];th=log2_bounds(b)[1]
    bot=2*(a*tl-b*(b-1));top=2*(b*th-a*(a-1))
    assert Q('.24834936')<bot<=top<Q('.24834938')
    assert bot-err>Q('.24785') and top+err<Q('.24885')
    # Tilted mantissa loss, rounding any positive scale both up and down.
    t=Q(1,9); crossing=4/(3-t)
    J=1+t-2*log2_bounds(crossing)[1]
    assert max((1-t)*crossing,1+t)*Q(7,10)<1
    lower=(J-Q(1,4*q)-(q-1)*u/2)/(1+(1+t)*Q(q-1,6*xr))
    assert lower>Q('.172096')
    def tilted_loss(d):return abs(d)-t*d
    ng=0
    for numerator in range(32,65):
        mant=Q(numerator,32)
        pointwise=min((1-t)*(mant-1),(1+t)*(1-mant/2))
        grid=[tilted_loss(mant*Q(2)**j-1) for j in range(-8,9)]
        assert min(grid)==pointwise
        ng+=1
    print('integer TV lower ratio, millionths',int(lower*10**6),'tilted grid tests',ng)
    # Numerical sanity for both signs of a slope error, on the 15601-term base block.
    checks=0
    m=10**9+1;k=(m*lo).__ceil__()
    assert (lo*m).__ceil__()==(hi*m).__ceil__()
    for step in [k-1,k,k+1]:
        assert abs(Q(step,m)-cstar)<=Q(4,10**9)
        for i in [0,1,55031,m//2,m-7, m-1]:
            crossings=0
            for j in range(q):
                # compare phases i/m + j step/m and i/m+j p/q in universal cover
                n1=i+j*step;n2=i*q+j*p*m
                crossings+=(n1//m!=n2//(m*q))
                assert abs(n1*q-n2)*10**9<=4*j*m*q
            assert crossings<=2*q*Q(4*q,10**9)+2
            checks+=1
    print('limiting clock variation interval in billionths',int(bot*10**9),(top*10**9).__ceil__(),
          'uniform integer error, millionths',(err*10**6).__ceil__(),'phase block tests',checks)

def orbits():
    tests=0
    for q,starts in [(3,(-1,-5,-17,Q(1,5),Q(19,5),Q(23,5),Q(2471,295),Q(233,101),Q(3293,1201),Q(187,5))),(5,(1,13,17))]:
        for v in starts:
            x=Q(v);word=word_from_start(q,x);M=len(word);g=gcd(sum(word),M);m=M//g;k=sum(word)//g
            hs=[0]
            for t in word:hs.append(hs[-1]+m*t-k)
            hs=[h-min(hs) for h in hs[:-1]]
            elow=base=0; zs=[]
            for h,t in zip(hs,word):
                e,i=divmod(h,m);l,u=dyadic(i,m)
                base+=l
                elow+=l*((1<<e)-1)
                y=x*2**e
                zs.append(tuple(sorted((y*l,y*u))))
                x=(q*x+1)/2**t
            up=0
            for z,w in zip(zs,zs[1:]+zs[:1]):
                up+=max(abs(z[0]-w[1]),abs(z[1]-w[0]))
            # R * M * dyad <= this quantity. sqrt(2) is bounded from above.
            assert Q(141421357,10**8)**2>2
            assert up*dyadic(k,m)[1]/dyad < 2*elow+2*base*(3-2*Q(141421357,10**8))
            tests+=1
    print('signed and rational exact path upper variation tests',tests)
if __name__=='__main__':constants();orbits()
