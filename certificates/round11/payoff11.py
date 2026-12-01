"""Effective span and reduced-denominator consequences. All decisions use rationals."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys
BASE=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(BASE/'round9'),str(BASE/'round10')]
import den10, pairslab9 as paired, slab9
from entropy9 import log2_bounds

J=2**25
CAP=Q('5.11450')
TH=Q('1.5849625')
MU=Q('4.114251')
LOSS=8262

def integer(beta):
    paired.J=J
    assert 1+MU+Q(LOSS+3,J)<CAP
    a=paired.prices(beta)
    ds=paired.model()[3]
    # All pairs of endpoints in a partial slab are interpolated together.
    rows=[(1,0,Q('2.5'),0,False),
          (2,Q('2.5'),Q('2.5'),6,True),(2,3,3,6,True),
          (2,3,Q('3.8'),6,True),
          (3,Q('3.8'),Q('3.8'),8,True),(3,4,4,8,True),
          (3,4,Q('4.25'),8,True),
          (4,Q('4.9'),Q('4.9'),10,True),(4,5,5,10,True),
          (4,5,CAP,10,True)]
    ordinary=[paired.gap(r,Q(p),Q(u),c,part,a,ds) for r,p,u,c,part in rows]
    # Mixed short-vector local row: no temporal sheet loss at b=g=1.
    # R10 den10.md, same D and same constants. Normalized costs are affine in p.
    assert 60+J.bit_length()+31<J//2 and 60+31<J//30
    assert 4*(J.bit_length()+7)+50000<Q(J,300)
    # eligibility beta and retention 1-2^-30. Four extra Gibbs bits per word cover ceiling.
    # use j=floor(log_2 m); write v=log_2 m in formulas below. Each constant/v decreases.
    mixed=[]
    for p in (Q('4.25'),Q('4.9')):
        ell=(p*(J+1)+7)/TH+1
        assert 4*(ell+1)<64*J
        rank=(2*p+2)*J/3-50000-4*(J.bit_length()+7)
        mixed.append(rank-ell*Q('2.898')*beta/slab9.RETAIN)
    assert min(ordinary+mixed)>0
    print('integer beta',beta,'ordinary slab margins, then mixed margins, bits:',
          *(v.__floor__() for v in ordinary+mixed))
    return min(ordinary+mixed)

R=B=2**21
D=2**15
JR=2**140

def rational(gamma):
    # Trimming, common phase partition and entropy losses, in units log_2 m.
    # See proof notes for the bit budgets after enlarging R and B.
    assert 110+JR.bit_length()+31<JR//2 and 110+31<JR//30
    assert (4*(JR.bit_length()+8)+200000)<Q(1,10**8)*JR
    primeloss=Q(6*D*B**4,JR)+6*(Q(1,B)+Q(1,R))*2*gamma
    assert 1/((1-Q(1,R))*(1-Q(3,D)))<2
    h=list(slab9.costs()[:5])
    # Complete estimate for the slightly larger mixed cubic second moment.
    t=Q('.96232'); k=1+Q(2*D,D-1)+Q(4*D**2,(D-1)**2)+Q(6*D,D-3)
    z=2*sum(t**(i*i) for i in range(1,14,2))
    assert log2_bounds(z)[1]+k*log2_bounds(1/t)[1] < h[4]+Q(1,10**5)
    h[4]+=Q(1,10**5)
    # At height p>=4 positive word forces k/m=theta+O(1/m^4).
    # Lag-2 rate >0.162, including all rank/time boundary losses except two final times.
    _,thi=log2_bounds(Q(3))
    assert Q(1,3)-(2*thi-3)-Q(1,10**6)>Q('.162')
    discount=paired.model()[3][3][1]
    h[4]-=3*Q('.162')*discount
    residual=(Q(8,5)*(primeloss+Q(1,10**8))+(CAP+2*gamma)*Q(29,10)*Q(1,10**8)+Q(40,JR))
    assert residual<Q(28,10**6)
    assert (gamma+Q(514,3200)+Q(1,1000))/TH+Q(1,100)<1
    assert (gamma+CAP/2+Q(1,1000))*Q(334,1000)/TH+Q(1,100)<1
    assert 1+MU+Q(LOSS+4,JR)<CAP
    den10.H=h
    den10.G=gamma
    cuts=list(map(Q,[1,2,3,4]))+[Q('4.25'),Q('4.9'),Q(5),CAP]
    margins=[]
    for l,u in zip(cuts,cuts[1:]):
        low,high=0,10**6
        while low+1<high:
            c=(low+high)//2
            if den10.solve(l,u,Q(c,10**6)):high=c
            else:low=c
        margins.append(low)
    assert min(margins)>residual*10**6
    print('effective b exponent',gamma,'raw millionths per seven slabs',*margins,
          'loss millionths <=',(residual*10**6).__ceil__(),'onset log2 M',32*JR)
    return min(margins)
def main():
    for b in ('.4285','.4290','.4291','.42917','.42918'):
        integer(Q(b))
    global LOSS,MU,CAP
    LOSS,MU,CAP=9463,Q('4.114077271'),Q('5.11436')
    print('secondary loglll11 cap',CAP)
    for b in ('.42919','.429195'):
        integer(Q(b))
    LOSS,MU,CAP=2,Q('4.11418'),Q('5.114181')
    # ln(4/3)>1/4 by the first atanh term 2/7.
    assert Q(2,7)>Q(1,4)
    print('strong-prefactor cap',CAP)
    for b in ('.4292','.42921','.429212'):
        integer(Q(b))
    for g in ('1.359','1.3595','1.35957','1.3596','1.35962'):
        rational(Q(g))
if __name__=='__main__':main()
