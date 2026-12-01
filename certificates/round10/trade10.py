"""Effective rank-dependent density bounds; rational arithmetic and integer interval logs."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round9'))
import slab9
from entropy9 import log2_bounds

@lru_cache(None)
def logup(q):
    q=Q(q)
    if q==1:return Q(0)
    # Exact finite table. Round a normalized positive mantissa up to a 14-bit
    # grid and use 2^-14 binary exponent increments for its upper logarithm.
    d=q.numerator.bit_length()-q.denominator.bit_length()
    u=q/Q(2)**d
    if u<1: u*=2;d-=1
    idx=(u*16384).__ceil__()
    return d+table(idx)

@lru_cache(None)
def table(idx):
    # bitlength(idx^4096) / 4096 bounds log_2(idx) from above.
    return Q(pow(idx,4096).bit_length(),4096)-14

def expected(S,t,L,c=Q('0.4150374993')):
    # all normalized phases are integrated with their exact interval lengths
    cuts={Q(0),Q(1)}
    for j in range(L):
        cuts.add((-j*c)%1)
        cuts.add((S-int(S)-j*c)%1)
    cuts=sorted(cuts); acc=Q(0)
    a,b=t.numerator,t.denominator
    for x,y in zip(cuts,cuts[1:]):
        v=(x+y)/2
        z=[b, a*int(1+v<=S),a*int(2+v<=S)]
        for j in range(1,L):
            d=2-int(v+c>=1); v=(v+c)%1
            u1=sum(z) if d==2 else z[0]+z[1]
            u0=(z[0]+z[1]) if d==2 else z[0]
            z=[b*u0,a*u1*int(v+1<=S),a*sum(z)*int(v+2<=S)]
        acc+=(y-x)*logup(Q(sum(z),b**L))
    return acc/L

def ternary(S,T,A,L=128):
    a=Q(A); t=Q(T)
    c=Q('0.4150374993'); err=Q(2,10**9)
    l,u=log2_bounds(Q(3))
    assert max(abs(2-u-c),abs(2-l-c))+1/(3*285820186*Q(69,100))<err
    # lambda error is one-sided: k/m>theta and delta<1/(3 xmin ln 2).
    assert 1/(3*285820186*Q(69,100))<err
    seam=logup(1/(1-2*t))
    assert seam<Q(1,2)
    # An extra 4*err absorbs the moving clock boundary separately.
    discrepancy=seam*(6*(Q(1,2**14)+L*err)+4*err)
    cost=expected(Q(S),t,L,c)+discrepancy+a*logup(1/t)
    assert cost<Q('0.3086'),(S,T,A,float(cost))
    return cost,seam

def levels(B,A):
    p=A/B
    assert p<=Q(1,2)
    # Choose trials using numerical searches only for discovery; bound every
    # candidate dual with rigorous directed logs here.
    # For the one-level finite bridge use exact Gibbs Bernoulli trial.
    h=B*logup(1/(1-p))+A*logup((1-p)/p)
    eta=slab9.RETAIN
    ret=[None,h]; D=slab9.D
    ks=[1,2*Q(D,D-1),4*Q(D,D-1)**2,6*Q(D**2,(D-1)*(D-2))]
    knobs={
        43:[(86,85),(93,93),(96,97)], 44:[(84,75),(92,89),(96,95)],
        45:[(83,69),(91,85),(95,91)], 46:[(80,61),(91,81),(95,89)],
        48:[(77,51),(89,75),(94,85)], 50:[(74,43),(88,71),(93,83)],
        53:[(71,37),(86,65),(92,79)]}
    for r,n in [(2,3),(3,7),(4,13)]:
        k=sum(ks[:r]); var=(k-1)*A*(1-p)
        t,s=(Q(j,100) for j in knobs[B*100][r-2])
        z=sum(t**(4*w*(w-1))*s**w for w in range((1-n)//2,(1+n)//2+1))
        assert z>=1
        ret.append((B*logup(z)+4*var*logup(1/t)+A*logup(1/s))/eta)
    return ret

def hierarchy(B,A):
    B,A=Q(B),Q(A)
    hs=levels(B,A); J=slab9.J0;w=slab9.W;theta=slab9.THETA
    assert B/A<16 and hs[1]+Q(4,2**14)<Q(43,100) and 2**((1+B).numerator)<3**((1+B).denominator)
    # Finite factors use the original span-1.43 table; the actual height
    # bound uses 2^(1+B)<3 and the entropy rate upper bound 0.43.
    def verify_box(lo,hi,r):
        ell=(hi*(J+1)+r+3)/theta+1
        t=(32*J-1).bit_length()
        assert 4*(ell+1)<32*J
        if r==1:return J-t-(ell+1)*hs[1]
        if lo<r or (lo-r)*J<2*r-1: return -J
        fam=1
        for a in range(r-1): fam*=1+2**(a+6)*w**(a+1)
        # Partial rank recovery, capped once the top coordinate is unique.
        loss=2*r+1+(r+1-min(r+1,lo))*(J+1)
        return r*(J-1-t)-(fam-1).bit_length()-loss-ell*hs[r]
    # The left endpoint 0 represents X<=m; the ternary precision uses X+m/2.
    cuts=[0]+[Q(i,200) for i in range(200,1027)]+[Q('5.132')]
    worst=min(max(verify_box(l,u,r) for r in range(1,5)) for l,u in zip(cuts,cuts[1:]))
    assert worst>20
    return hs[1],worst

def test_transfers():
    # Compare transfer-matrix partition to explicit path enumeration and the
    # bounded seam factor; all patterns, slopes taken from finite test grids.
    samples=0
    for m,k,S in product((7,13,19),(3,5),[Q('1.6'),Q('2.3'),Q(3)]):
        t=Q(1,10)
        for i in range(m):
            r=[(i+j*k)%m for j in range(5)]
            caps=[min(2,int(S-Q(u,m))) for u in r]
            ds=[2-int(r[j]+k>=m) for j in range(4)]
            def z(caps,ds):
                opts=[range(cp+1) for cp in caps]
                return sum((t**sum(a>0 for a in row) for row in product(*opts)
                            if all(d+v-u>=1 for d,u,v in zip(ds,row,row[1:]))),Q(0))
            whole=z(caps,ds); left=z(caps[:3],ds[:2]); right=z(caps[3:],ds[3:])
            dp=[1]+[t*int(a<=caps[0]) for a in (1,2)]
            for d,cp in zip(ds,caps[1:]):
                dp=[(t if v else 1)*int(v<=cp)*sum(q for u,q in enumerate(dp) if d+v-u>=1)
                    for v in range(3)]
            assert sum(dp)==whole and (1-2*t)*left*right<=whole<=left*right
            samples+=1
    # Signed stencil coefficients have sum one, including coincident ranks.
    for weights in ((1,), (1,1,-1), (1,1,-1,1,-1,-1,1)):
        for bits in product((0,1),repeat=len(weights)):
            W=sum(c*v for c,v in zip(weights,bits))
            assert sum(c*(1-v) for c,v in zip(weights,bits))==1-W
    print('short exact Gibbs path and seam comparisons',samples)

if __name__=='__main__':
    test_transfers()
    print('S   activity  alpha   ceil(1e6 cost)   ceil(1e6 boundary bits)')
    for S,a in [('2.05','.0664'),('2.1','.0662'),('2.25','.0659'),('2.5','.0657'),('2.75','.0655'),('3','.0654')]:
        cost,seam=ternary(S,'0.10',a)
        print(S,'0.10',a,(cost*10**6).__ceil__(),(seam*10**6).__ceil__())
    print('binary S  alpha  upper intermediate bits/step (millionths)  tail margin (bits)')
    for s,a in [('1.43','.168'),('1.44','.140'),('1.45','.122'),('1.46','.108'),('1.48','.092'),('1.5','.080'),('1.53','.072')]:
        h,margin=hierarchy(Q(s)-1,a)
        print(s,a,(h*10**6).__ceil__(),margin.__floor__())
