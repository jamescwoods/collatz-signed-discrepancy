"""Three-time Gibbs certificate for classical span > 143/100."""
from fractions import Fraction as F
from itertools import product
from math import ceil,prod
from sparse12 import log2
J=2**25; D=2**15; G=2**17; eta=1-F(1,2**30); W=4*D
beta=F(43,100); th=F('1.5849625')
def lu(x):
    return log2(F(ceil(F(x)*2**80),2**80))[1]
def hbound(n,ks,weights,ticks):
    t=[F(int(s),10**6) for s in ticks]
    box=list(range((1-n)//2, (n+1)//2+1))
    tab=[{w:s**((2*w-1)**2) for w in box} for s in t]
    cum={}
    for points in product(box,repeat=len(t)):
        v=sum(a*b for a,b in zip(weights,points));x=prod(tbl[w] for tbl,w in zip(tab,points))
        if x>cum.get(v,0):cum[v]=x
    return F(ceil(10**8*(lu(sum(cum.values()))+ks*sum(lu(1/s) for s in t))),10**8)
def main():
    assert 2**th.numerator<3**th.denominator
    P=F('5.110721');assert 1+F('4.11072')+F(4,J)<P
    var=[F(2*D,D-1),F(4*D*D,(D-1)**2),F(6*D*D,(D-1)*(D-2))]
    h2=hbound(3,1+(1+F(1,G))*sum(var[:1]),[1],[871690])
    h3=hbound(7,1+(1+F(1,G))*sum(var[:2]),[1],[932650])
    k=1+(1+F(1,G))*sum(var)
    h=hbound(13,k,[1],[962320])
    pair=hbound(13,k,[9,8],[962492,962492])
    triple=hbound(13,k,[27,24,32],[964922,976147,973532])
    disc=2*h-pair; gain=3*h-triple
    # Clock error at p>=4 is <2^-60. Declare all marks at 0<i<=beta m eligible.
    lo,hi=log2(3);err=(1-eta)+F(1,2**60)
    f=beta-(2-lo)-err;f2=(2*lo-3)-(beta-(2-hi))-err
    assert .32<float(gain) and min(gain,disc,f,f2)>0
    charges=[0,beta/eta,beta*h2/eta,beta*h3/eta,beta*h/eta-f*gain-f2*disc]
    tb=(128*J-1).bit_length()+1
    # Inherited finite CF & minimum sieve assert width<=1.43 below J;
    # thin-cell loss and partial-peeling pay for every remaining period.
    assert 20*(6*J+1)*(G+1)*4*W*2**30<2**J
    def margin(r,p,u):
        if r==1:return J-tb-(u*(J+1)/th+2)*charges[1]
        # At p=r+1 permit partial top-rank loss plus constant.
        k0=2*r+2; ff=prod(1+2**(a+6)*W**(a+1) for a in range(r-1))
        ell=(u*(J+1)+k0+r+2)/th+1
        assert (p-r)*J>2*r+2 and 20*(ell+1)<128*J
        dim=min(F(r),p-1)
        return dim*J-r*(2+tb)-(ff-1).bit_length()-2*r-4-charges[r]*ell-3*gain-2*disc
    ds=[(1,0,F('2.5')),(2,F('2.5'),F('2.5')),(2,3,3),(2,3,F('3.8')),(3,F('3.8'),F('3.8')),(3,4,4),(3,4,F('4.25')),(4,F('4.9'),F('4.9')),(4,5,5),(4,5,P)]
    gap=[margin(r,p,u) for r,p,u in ds]
    # R10 mixed cubic remains identical throughout [4.25,4.9].
    for p in map(F,['4.25','4.9']):
        gap.append((2*p+2)*J/3-50000-4*(J.bit_length()+7)-(p*(J+1)/th+7/th+1)*F('2.898')*beta/eta)
    print('q3 upper costs in 1e-8 units ordinary, pair, triple:',*[ceil(10**8*a) for a in (h2,h3,h,pair,triple)])
    print('q3 span 1.4300 guarded margins:',*[v.__floor__() for v in gap])
    assert min(gap)>500
if __name__=='__main__':main()
