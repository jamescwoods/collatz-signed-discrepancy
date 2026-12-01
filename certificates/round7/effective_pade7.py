"""Optional certification using the independently justified height in pade7.md."""
from fractions import Fraction as F
from effective7 import verify_constants,run

if __name__=='__main__':
    verify_constants()
    p=F(25,2);j0=262144
    print("Extra Pade height 0<X<2^130 M^12.5; beta=267/1000")
    m=run('signed',F(267,1000),j0,32768,height=(11,p,130))
    print("minimum gap at j0 =",m.__floor__(),"bits or greater")

if __name__=='__main__':
    # Stronger optional Padé result on the explicit large-height range.
    # Up to C_9 M^10 the ordinary eight slabs apply; the last full order
    # covers the entire remaining range X<2^125 M^11.
    from quarter7 import costs
    from effective7 import ent_upper,THETA,log2up
    from math import prod
    D=32768;J=16384;eta=F((1<<20)-1,1<<20);beta=F(7,25)
    assert (1+J)*12*(4*D)*40*j0*2**20<=1<<j0 and j0>=131072
    w,_=costs(D)
    print('Sharper optional Pade cap X<2^125 M^11; beta=7/25')
    print('r height-power entropy-cap gap >=bits')
    for r in range(1,10):
        p,c=(r+2,2*r+3) if r<9 else (11,125)
        E=(p+F(p+c+r+2+THETA,j0))/THETA
        assert 4*(E+F(1,j0))<40
        tbits=log2up(40*j0)
        if r==1:
            h=F(1)
            gap=1-F(tbits,j0)-beta*(E+F(1,j0))
        else:
            h=ent_upper((1+(1+F(1,J))*sum(w[1:r]))/4)
            f=log2up(prod(1+2**(m+6)*(4*D)**(m+1) for m in range(r-1)))
            gap=r-F(r*(1+tbits)+f,j0)-beta*E*h/eta
        assert gap>0
        print(r,p,h,(j0*gap).__floor__())
