"""Unrestricted span 4/3 for arbitrary gcd, under a certified reduced-period height cap.
Integer/rational comparisons only. This verifies the tail m>=2^262144.
"""
from fractions import Fraction as F
from math import factorial, prod

D=32768
J=16384
WIDTH=4*D
J0=262144
THETA=F(792481,500000)
ETA=1-F(1,2**20)
# Upper density of possibly raised ranks in each past slice, including rank zero.
BETA=F(1,3)+F(1,2**40)
PI_E_TWICE=2*F(355,113)*F(271829,100000)

def ceil(x):
    return -(-x.numerator//x.denominator)

def logup(x):
    return (x-1).bit_length()

def constants():
    def arctan(x,n):
        return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
    assert 4*(4*arctan(F(1,5),9)-arctan(F(1,239),4))<F(355,113)
    assert sum(F(1,factorial(i)) for i in range(13))+F(14,13*factorial(13))<F(271829,100000)
    assert 3**THETA.denominator>2**THETA.numerator
    assert 12*(D+11)<13*D and D>=512
    assert 40<J0 and (1+J)*7*WIDTH*(40*J0)*2**20 < 2**J0
    assert WIDTH*2<2**J0
    assert F(1,100)*J0>17

def weights():
    ordinary=[F(1)]
    for m in range(1,8):
        choices=[]
        for t in range(2,6):
            h=t*(t-1)//2
            if h<=m:
                choices.append(ordinary[m-h]*factorial(t)*D**t/prod(range(D-t+1,D+1)))
            if t*t<=m:
                choices.append(ordinary[m-t*t]*F(2**t*factorial(t)*D,D-t*t))
        ordinary.append(min(choices))
    return [v if m<6 else min(v,F(12*(D+11),D-6)*ordinary[m-6])
            for m,v in enumerate(ordinary)]

def entropy_cap(var):
    u=ceil(2**16*PI_E_TWICE*(var+F(1,12)))
    return F(logup(u**500)-8000,1000)

def row(r,lower,upper,c,partial,weights):
    ratio=(upper+(upper+c+r+2+THETA)/J0)/THETA
    assert 4*(ratio+F(1,J0))<40
    t=logup(40*J0)
    if r==1:
        return J0-t-BETA*(ratio*J0+1),None
    var=(1+(1+F(1,J))*sum(weights[1:r]))/4
    h=entropy_cap(var)
    fibre=prod(1+2**(m+6)*WIDTH**(m+1) for m in range(r-1))
    loss=logup(fibre)
    gap= r*(J0-1-t)-loss-BETA*ratio*J0*h/ETA
    if partial:
        # Top level order m=r-1. Error <=2^(r-2) m0, geometric gap
        # >= X/(2^(r+1) m0^r); twice the error divided by gap.
        assert r<=lower<=r+1 and (lower-r)*J0>=2*(r-1)+1
        gap-=2*r+1+(r+1-lower)*(J0+1)
    return gap,h

def initial():
    rows=[(r,0,F(r+2),2*r+3,False) for r in range(1,6)]
    # r=6 starts at C6*m^7, r=7 at height m^7.4 (partial).
    rows.append((6,0,F(740,100),0,False))
    for i in range(740,800):
        r=7
        rows.append((r,F(i,100),F(i+1,100),2*r+1 if i==799 else 0,True))
    # This full r=7 row starts at C7*m^8; after it begin the partial r=8 rows.
    rows.append((7,0,F(852,100),0,False))
    for i in range(852,900):
        r=8
        rows.append((r,F(i,100),F(i+1,100),2*r+1 if i==899 else 0,True))
    return rows

def main():
    constants(); w=weights()
    rows=initial()+[(8,0,F(916,100),1024,False)]
    print('r,partial start exponent,upper exponent,log2 height constant,conditional bit margin at j0 (floor)')
    record=None
    for args in rows:
        gap,_=row(*args,w)
        assert gap>0,(args,gap)
        print(args[0],args[1],args[2],args[3],gap.__floor__())
        record=gap if record is None else min(record,gap)
    print('All',len(rows),'height rows passed. Minimum entropy margin:',record.__floor__(),'bits')
    # If using a sharper power M^8.70 (rather than M^9.16), it may carry
    # a much larger multiplier. Verify an independent final subslab cutoff:
    u=870
    # These full r8 estimates are only needed in the case X already >= C8*m^9.
    # Below that threshold the unconditional rows above apply.
    lo=0;hi=1<<18
    while hi-lo>1:
        t=(lo+hi)//2
        if row(8,0,F(u,100),t,False,w)[0]>0:lo=t
        else:hi=t
    print('At cap X<=2^c m^(87/10), full r8 final row also certifies integer c<=',lo)
    assert lo>=100000 and row(8,0,F(u,100),lo,False,w)[0]>0
if __name__=='__main__':main()
