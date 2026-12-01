"""Finite arbitrary-gcd denominator certificate: integers and directed rationals only."""
from fractions import Fraction as Q
from pathlib import Path
import sys
BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/'round9'))
from entropy9 import log2_bounds

D=R=B=1<<15
J=1<<90
G=Q(27,20)
TH=Q('1.5849625')
H=(None,Q(1),Q('1.812'),Q('2.449'),Q('2.898'))
CAP=Q('5.132')

def clip(poly,a,b,c):
    result=[]
    for v,w in zip(poly,poly[1:]+poly[:1]):
        t=a*v[0]+b*v[1]-c;u=a*w[0]+b*w[1]-c
        if t<=0:result.append(v)
        if t*u<0:result.append(tuple((t*j-u*i)/(t-u) for i,j in zip(v,w)))
    return result

def proof_constants():
    assert log2_bounds(Q(3))[0]>TH and log2_bounds(Q(3))[1]<Q(8,5)
    # Log input all m, maximum z including reference-lap choice.
    assert 1+Q(168746,40845)+Q(78,J)<CAP
    # Bulk capping when m is below threshold, or full period is at least m^2.
    assert (G+Q(514,3200)+Q(1,1000))/TH+Q(1,100)<1
    assert (G+CAP/2+Q(1,1000))*Q(334,1000)/TH+Q(1,100)<1
    # The logarithm of 64j/j decreases for j>=J. Two harmless spare bits.
    assert 4*(J.bit_length()+6)+50000<Q(1,10**8)*J
    # Drop at most 2^60 j sqrt(m)+2^60 m^(1-1/30) ranks.
    assert 60+J.bit_length()+30+1 < J//2 and 60+30+1 < J//30
    assert (Q(1,3)+Q(1,1<<60))/(1-Q(1,1<<30))<Q(1,3)+Q(1,10**8)
    # Expected losses for all prime powers, in bits per log_2 m.
    assert 1/((1-Q(1,R))*(1-Q(3,D)))<2
    lost=Q(6*D*B**4,J)+6*(Q(1,B)+Q(1,R))*2*G
    total=Q(8,5)*(lost+Q(1,10**8)) + (CAP+2*G)*H[4]*Q(1,10**8)+Q(30,J)
    assert total<Q(2,1000)
    bound=Q(1)+2*Q(D,D-1)+4*Q(D,D-1)**2 # overwritten using actual counts below
    costs=[Q(1),2*Q(D,D-1),4*Q(D,D-1)**2,max(Q(6*D*D,(D-1)*(D-2)),Q(6*D,D-3))]
    for r,n,t in [(2,3,Q('.87169')),(3,7,Q('.93265')),(4,13,Q('.96232'))]:
        Z=2*sum(t**(x*x) for x in range(1,n+1,2))
        h=log2_bounds(Z)[1]+sum(costs[:r])*log2_bounds(1/t)[1]
        assert h<H[r]
    print('height',CAP,'Gibbs',*[str(x) for x in H[1:]],'normalized total error < 2/1000')

def solve(l,u,slack):
    poly=[(l,Q(0)),(u,Q(0)),(u,Q(1)),(l,Q(1))]
    for r in range(1,5):
        if l<r:continue
        lines=[(r,0,1)] if r==1 or l>=r+1 else [(-1,1,1)]
        if r==4 and l==Q(17,4):lines.append((Q(2,3),Q(2,3),Q(1,3)))
        for c,a,v in lines:
            j=H[r]/3
            poly=clip(poly,TH*a-j,TH*v-G*j,G*j-TH*c+slack)
    return bool(poly)

if __name__=='__main__':
    proof_constants()
    cuts=list(map(Q,[1,2,3,4]))+[Q(17,4),Q('4.9'),Q(5),CAP]
    for l,u in zip(cuts,cuts[1:]):
        low,high=0,10**6
        while low+1<high:
            j=(low+high)//2
            if solve(l,u,Q(j,10**6)): high=j
            else: low=j
        assert low>=8000
        print('p',l,'to',u,'raw separation, millionths >=',low)
    print('gamma=27/20; M>=2^(2^95) implies b>M^gamma; every M satisfies b>2^(-2^96)*M^gamma')
    G=Q(1353,1000)
    proof_constants()
    margins=[]
    for l,u in zip(cuts,cuts[1:]):
        low,high=0,10**6
        while low+1<high:
            mid=(low+high)//2
            if solve(l,u,Q(mid,10**6)):high=mid
            else:low=mid
        margins.append(low)
    assert min(margins)>4000
    print('additional G=1.353; raw surpluses in millionths',margins,'; common cost <2000 millionths')
