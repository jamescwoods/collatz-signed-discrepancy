"""Fixed rational checks for an optional homogeneous logarithmic-form bound."""
from fractions import Fraction as F
from math import lcm,factorial
from itertools import accumulate

def log_rat(x,terms):
    z=(x-1)/(x+1); zz=z*z;t=z;s=F(0)
    for j in range(terms):
        s+=t/(2*j+1);t*=zz
    return 2*s,2*(s+t/((2*terms+1)*(1-zz)))

def polys(n,d):
    cs=[1]
    for h in [2]*(6*n+d)+[3]*(7*n)+[4]*(4*n):
        nxt=[0]*(len(cs)+1)
        for i,v in enumerate(cs):nxt[i]-=h*v;nxt[i+1]+=v
        cs=nxt
    L=lcm(*range(1,10*n+2))
    def anti(x):
        return sum(F(L*c,i-7*n)*F(x)**(i-7*n) for i,c in enumerate(cs) if i!=7*n)
    Q=cs[7*n]*L
    J1=anti(3)-anti(2);J2=anti(4)-anti(3)
    assert J1.denominator==J2.denominator==1
    return Q,J1,J2

def main():
    ex=F(103883,100000)
    lo,hi=log_rat(F(17,6),8);assert ex<lo
    W=10000
    high=0
    for j in range(2*W,4*W):
        x=F(j,W);y=x+F(1,W)
        high=max(high, (y-2)**6*max(abs(y-3),abs(x-3))**7*(4-x)**4/x**7)
    assert F(17,6)**10*high < F(1,17)
    assert F(17,6)**10*4**6*5**7*6**4/2**7 < 2**47
    assert 2**94 <17**23 and 6**23 <2**60
    assert 24<32
    # BKLNW Cor.2.1 and Rosser--Schoenfeld Thm.13 imply this sharper
    # upper bound for psi(x)/x from x >= 250000 onwards.
    xbase=F(2727,1000)
    assert 1+F(193378,10**13)+F(142620,100000*500) < log_rat(xbase,8)[0]
    assert 25**25000 < (6<<131072)
    assert xbase**10*high < F(1,25)
    assert xbase**10*4**6*5**7*6**4/2**7 < 25**10
    assert 24*6**10*25**20 < 2**124
    print('Tail M >= 2^131072: prime-sum onset, coefficient, error, and exponent-10 constants passed.')
    logs=[log_rat(F(i+1,i),600) for i in [2,3]]
    count=0
    for n in [1,3,5,7,9]:
        for d in [0,1]:
            Q,J1,J2=polys(n,d)
            assert (Q<0)==bool(d)
            for (low,upp),cc,sg in zip(logs,[J1,J2],[-1,1]):
                vv=sorted([Q*low+cc,Q*upp+cc])
                assert vv[0]*sg*vv[1]*sg>0 and vv[0]*sg>0
                assert max(abs(i) for i in vv) < F(3,17**n)
            for M in range(2,101):
                for K in range(M+1,2*M):
                    if bool(d)!=((1<<K)>3**M):continue
                    # Combined rational part cannot be zero since Q*Lambda <0.
                    assert (K-M)*J2-(2*M-K)*J1!=0
                    count+=1
    print('20000 rigorous subinterval suprema; denominator and exponent constants passed')
    print('10 simultaneous pairs computed with exact rational primitives; sign/nonzero tests:',count)

if __name__=='__main__':main()
