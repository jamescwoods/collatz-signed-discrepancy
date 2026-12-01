"""Exact effective large-period slab certificates. Python standard library."""
from fractions import Fraction as F
from math import factorial, prod


def ceil(x):
    return -(-x.numerator // x.denominator)


def log2up(x):
    """Least integer >= log2(x) for a positive integer x."""
    return (x - 1).bit_length()


def angle_upper(x, terms):
    """An odd number of Taylor terms gives an upper atan bound."""
    return sum((-1)**k * x**(2*k+1)/(2*k+1) for k in range(terms))


def verify_constants():
    # Machin: pi/4=4 atan(1/5)-atan(1/239), by addition of angles.
    assert 4*(4*angle_upper(F(1,5),9)-angle_upper(F(1,239),4)) < F(355,113)
    # exp(1) tail after 12! is less than 14/(13*13!).
    assert sum(F(1,factorial(k)) for k in range(13)) + F(14,13*factorial(13)) < F(271829,100000)
    assert 3**500000 > 2**792481   # theta > 1.584962
    assert 3*3 > 2**3


THETA = F(792481,500000)
PIE2 = 2*F(355,113)*F(271829,100000)


def vandermonde_values(D, max_level, mode):
    """Squared Fourier multiplier bounds at degree m, rational throughout."""
    weights, blocks = [F(1)], [()]
    for m in range(1,max_level+1):
        options=[]
        for t in range(2,m+3):
            v=t*(t-1)//2
            if v>m:
                break
            if mode=='pairs' and t!=2:
                continue
            if mode=='triples' and t>3:
                continue
            weight=F(factorial(t)*D**t,prod(D-i for i in range(t)))
            options.append((weight*weights[m-v],blocks[m-v]+(t,)))
        if mode=='signed':
            for t in range(2,m+1):
                v=t*t
                if v>m:
                    break
                # A symplectic alternant: nonzero/distinct absolute
                # differences have conditional probability >= 1-t^2/D.
                weight=F(2**t*factorial(t)*D,D-t*t)
                options.append((weight*weights[m-v],blocks[m-v]+(-t,)))
        w,c=min(options)
        weights.append(w)
        blocks.append(c)
    return weights,blocks


def ent_upper(v):
    """Upper bound in 1/1000 bits, with an integer power test."""
    E=PIE2*(v+F(1,12))
    denom=65536
    bound=ceil(E*denom)
    # (upper E)^500 <= 2^h iff 0.5 log2(E) <= h/1000.
    power=bound**500
    offset=16*500
    h=power.bit_length()-1-offset
    if power != 1<<(offset+h):
        h+=1
    assert power<=1<<(offset+h)
    return F(h,1000)


def run(mode,beta,j0,D=16384,J=16384,show=True,height=(13,F(143,10),14)):
    last_level, last_power, last_constant = height
    weights,blocks=vandermonde_values(D,12,mode)
    # Guard optional, included here for a direct per-cell variance bound:
    # discard cells n<(J+1)L, trim trailing L=(r-1)D ranks otherwise.
    # Then n/(n-L)<=1+1/J, loss <=(J+1)LT over all cells.
    eta=F(2**20-1,2**20)
    tbits=log2up(40*j0)
    width=2*D if mode=='signed' else D
    assert 40*j0>3 and (1+J)*12*width*40*j0*2**20<=1<<j0
    # (1+1/j0)^j0 < e < 3, and (j+1)/j<=2, extend both checks to j>=j0.
    margins=[]
    for r in range(1,last_level+1):
        Xpower=F(r+2) if r<last_level else last_power
        # X upper 2^(2r+3) M^(r+2) if r<13 (C_{r+1}), 2^14 M^14.3 if r=13.
        cX=2*r+3 if r<last_level else last_constant
        # Need 3^ell > 2^(r+1)(X+M/2); using j=floor(log2 M).
        ellratio=(Xpower+(Xpower+cX+r+2+THETA)/j0)/THETA
        assert 4*(ellratio+F(1,j0))<=40
        # Absolute fiber estimate for fixed shifts. Strict monotonicity at
        # the top level makes its factor exactly one.
        fiber=prod(1+2**(m+6)*width**(m+1) for m in range(r-1))
        fbits=log2up(fiber)
        if mode!='signed':
            fbits=min(fbits,sum(7+4*m+log2up(D) for m in range(r-1)))
        # binary first level for all X<C2 M^3 uses word entropy (R6 eq.3).
        if r==1:
            entropy=F(1)
            ans=1-F(tbits,j0)-(ellratio+F(1,j0))*beta
        else:
            var=(1+(1+F(1,J))*sum(weights[1:r]))/4
            entropy=ent_upper(var)
            # N>=eta M>=M/2; log2 N>=j-1 and M/N<=1/eta.
            ans=r-F(r*(1+tbits)+fbits,j0)-beta*ellratio*entropy/eta
        assert ans>0,(mode,beta,j0,r,ans)
        margins.append(ans)
        if show:
            print(r,2**(2*r+1) if r>1 else 0, D if r>1 else 0,
                  str(entropy),fbits, (ans*j0*1000).__floor__()/1000)
    if show:
        print('weights partition at m=0..12:',','.join('x'.join(map(str,row)) or '1' for row in blocks))
    return min(margins)*j0


if __name__=='__main__':
    verify_constants()
    print('r, lower height constant C_r, shift width D, entropy upper (bits), mean log2 fiber upper, entropy margin at base j (bits, rounded DOWN)')
    for mode,beta,j0,width in [('pairs',F(477,2500),262144,16384),
                                ('vandermonde',F(2337,10000),262144,16384),
                                ('signed',F(2449,10000),262144,32768)]:
        print('kernel',mode,'beta',beta,'j0',j0)
        margin=run(mode,beta,j0,width)
        print('minimum gap >=',margin.__floor__(),'bits')
    for mode,beta,j0,width in [('pairs',F(19,100),32768,8192),
                                ('pairs',F(381,2000),65536,8192),
                                ('vandermonde',F(1,5),32768,8192),
                                ('vandermonde',F(233,1000),65536,8192)]:
        m=run(mode,beta,j0,width,show=False)
        print('intermediate',mode,beta,j0,'minimum gap >=',m.__floor__(),'bits')
