"""Grouped Gibbs prices on each interval of a classical rotation partition."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,prod
from itertools import product
from collections import Counter
import three_inherited as t
J=t.J; L=384; DEN=10**18; C=415037499278843818 # forward rotation 2-log_2(3)
grid=10**7; qbits=96
@lru_cache(None)
def price(n,ws):
    # Same rational Gibbs parameter in all positions. We keep a lower energy
    # representative for each symbol; independent samples across times are unnecessary.
    ks=1+(1+F(1,t.G))*sum([F(2*t.D,t.D-1),F(4*t.D**2,(t.D-1)**2),F(6*t.D**2,(t.D-1)*(t.D-2))][:{1:0,3:1,7:2,13:3}[n]])
    if n==1 and len(ws)==1:return grid
    hist={0:0}
    for a in ws:
        nu={}
        for j in range((1-n)//2,(n+1)//2+1):
            d=(2*j-1)**2
            for k,l in hist.items():
                key=k+a*j;z=d+l
                if z<nu.get(key,10**9):nu[key]=z
        hist=nu
    cnt=Counter(hist.values()); opt=10**20
    tau={1:None,3:F(871690,10**6),7:F(932650,10**6),13:F(962320,10**6)}[n]
    if n==1:return ceil(grid*t.lu(len(hist)))
    for delta in (0,3,7,11,16):
        u=tau+F(delta,1000); 
        # Round each positive Gibbs weight upwards.
        z=sum(k*ceil(xx*(1<<qbits)) for xx,k in ((u**d,c) for d,c in cnt.items()))
        ph=ceil(grid*(t.lu(F(z,1<<qbits))+len(ws)*ks*t.lu(1/u)))
        opt=min(ph,opt)
    fixed={(1,): (962325,), (3, 4): (975628, 972954), (9, 8): (962499, 962494), (27, 32): (962324, 962328), (27, 24, 32): (964917, 976141, 973525), (27, 36, 32): (975851, 973203, 963277), (81, 72, 64): (962650, 962658, 962657), (243, 216, 256): (962490, 962492, 962324), (243, 288, 256): (962324, 962490, 962492), (243, 216, 192, 256): (964863, 965094, 976655, 974095), (243, 216, 288, 256): (965003, 976366, 973774, 963457), (243, 324, 288, 256): (976054, 973427, 963464, 963356), (2187, 1944, 1728, 2048): (962655, 962661, 962666, 962325), (2187, 1944, 2304, 2048): (962493, 962497, 962495, 962490), (2187, 2592, 2304, 2048): (962325, 962655, 962661, 962666), (6561, 7776, 6912, 8192): (962322, 962493, 962489, 962320)}
    if n==13 and ws in fixed:
        ts=[F(i,10**6) for i in fixed[ws]]
        tables=[[ceil(u**((2*j-1)**2)*(1<<qbits)) for j in range(-6,8)] for u in ts]
        cache={0:1}
        for a,tab in zip(ws,tables):
            ne={}
            for key,wgt in cache.items():
                for j,v in enumerate(tab,-6):
                    q0=key+j*a;val=wgt*v
                    if val>ne.get(q0,0):ne[q0]=val
            cache=ne
        val=t.lu(F(sum(cache.values()),1<<(qbits*len(ts))))+ks*sum(t.lu(1/u) for u in ts)
        opt=min(opt,ceil(grid*val))
    return opt

def mean(beta,n):
    thlo,thhi=t.log2(3)
    assert F(C,DEN)<2-thhi<=2-thlo<F(C+1,DEN)
    B=beta*DEN;assert B.denominator==1;B=int(B)
    cuts=sorted({(a-u*C)%DEN for a in (0,B) for u in range(L+1)}|{DEN})
    charge=0;unit=price(n,(1,))
    for lo,hi in zip(cuts,cuts[1:]):
        xs=[(lo+hi+2*u*C)%(2*DEN) for u in range(L)]
        ds=[2-int(x>=2*(DEN-C)) for x in xs]
        act=[j for j,x in enumerate(xs) if x<2*B];dp=[0]
        for h,j in enumerate(act):
            best=unit+dp[-1]
            for a in range(h-1,max(-1,h-4),-1):
                i=act[a]
                if j-i>8:break
                ws=tuple(3**(j-v)*2**sum(ds[i:v]) for v in act[a:h+1])
                best=min(best,dp[a]+price(n,ws))
            dp.append(best)
        charge+=(hi-lo)*dp[-1]
    eps=F(12*L*(L+1),DEN)
    return (F(charge,DEN*L*grid)+eps*F(unit,grid))/t.eta
def rows(beta,cap,verbose=True,join=False):
    global L
    hh=mean(beta,13)
    if join:
        assert L*(L-1)<4*J//2
        L-=1
        try:other=mean(beta,13)
        finally:L+=1
        hh=max(hh,other)
    hs=[None,None,None,None,hh]
    eta=t.eta;th=t.th;W=t.W; tb=(128*J-1).bit_length()+1
    # Apply clock coupling only for p>=4. At lower levels use the banked
    # individual-symbol price and exact rotation average over ranks.
    def margin(r,p,u,group):
        charge=hs[r] if group else beta/t.eta*F(price((0,1,3,7,13)[r],(1,)),grid)
        if r==1:return J-tb-(u*(J+1)/th+2)*charge
        k0=2*r+2; ff=prod(1+2**(a+6)*W**(a+1) for a in range(r-1))
        ell=(u*(J+1)+k0+r+2)/th+1
        assert (p-r)*J>2*r+2 and 20*(ell+1)<128*J
        return min(r,p-1)*J-r*(2+tb)-(ff-1).bit_length()-2*r-4-charge*ell-(0 if join and group else L*5)
    ds=[(1,0,F('2.5'),False),(2,F('2.5'),F('2.5'),False),(2,3,3,False),(2,3,F('3.8'),False),(3,F('3.8'),F('3.8'),False),(3,4,4,False),(3,4,F('4.25'),False),(4,F('4.9'),F('4.9'),True),(4,5,5,True),(4,5,cap,True)]
    res=[margin(*d) for d in ds]
    # Mixed cubic certificate uses a partially sampled fourth base; 
    # same uniform second-moment ceiling <= 13.002, as in inherited proof?
    # Keep banked *single*-mark bound for this row.
    for p in map(F,['4.25','4.9']):
        res.append((2*p+2)*J/3-50000-4*(J.bit_length()+7)-(p*(J+1)/th+7/th+1)*F('2.898')*beta/eta)
    if verbose:print('classical',beta,cap,'costs/1e7',[ceil(hh*grid)],'bits by row',[x.__floor__() for x in res],flush=True)
    return min(res)
if __name__=='__main__':
    import sys
    for b in sys.argv[1:] or ['.43555','.43560']:
        assert rows(F(b),F('5.054325'))>0
