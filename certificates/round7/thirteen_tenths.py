"""Numerical all-period span 13/10 using the homogeneous two-log estimate.
This table uses the weaker 2^125 prefactor for the independently established M^11 cap.
"""
from fractions import Fraction as F
from math import prod
from effective7 import THETA, ent_upper, log2up, verify_constants, vandermonde_values

def weights(D):
    # The first two block families' best costs are generated in effective7.
    orig,_ = vandermonde_values(D, 9, "signed")
    # With m<=9 at most one order-six G2 block can occur.
    g2 = F(12*(D+11),D-6)
    return [v if m<6 else min(v,g2*orig[m-6]) for m,v in enumerate(orig)]

def run():
    verify_constants()
    D,J,j0 = 32768,16384,262144
    width,beta = 4*D,F(3,10)
    w=weights(D)
    eta = 1-F(1,2**20); t=log2up(40*j0)
    assert j0>=131072 and (1+J)*9*width*40*j0*2**20 < 2**j0
    # Strict levels through 8 hold at every partial-row lower endpoint.
    assert F(47,100)*j0>19 and width*2<2**j0
    # Round a ratio of finite positive integers up to a whole number of bits.
    def row(r,lower,upper,c,partial):
        ratio=(upper+(upper+c+r+2+THETA)/j0)/THETA
        assert 4*(ratio+F(1,j0))<40
        if r==1:
            return j0-t-beta*(ratio*j0+1)
        h=ent_upper((1+(1+F(1,J))*sum(w[1:r]))/4)
        fiber=prod(1+2**(m+6)*width**(m+1) for m in range(r-1))
        gap=r*(j0-1-t)-log2up(fiber)-beta*ratio*j0*h/eta
        if partial:
            assert r==10 and lower<=11
            gap-=21+(11-lower)*(j0+1)
        return gap
    rows=[(i,0,F(i+2),2*i+3,False) for i in range(1,9)]
    rows.append((9,0,F(1047,100),0,False))
    for u in range(1047,1100):
        rows.append((10,F(u,100),F(u+1,100),125 if u==1099 else 0,True))
    margins=[]
    print("r, lower power if partial, upper power, upper multiplicative constant in bits, margin in bits (rounded down)")
    for args in rows:
        gap=row(*args)
        assert gap>0,(args,gap)
        r,l,u,c,_=args
        margins.append(gap)
        print(r,l,u,c,gap.__floor__())
    print("All",len(rows),"slabs passed; smallest entropy margin at 262144 bits:",min(margins).__floor__())
if __name__=="__main__": run()
