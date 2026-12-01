"""Exact finite prices for random dilations and grouped 5-adic symbols."""
from fractions import Fraction as F
from functools import lru_cache
from bisect import bisect_left
from math import prod,ceil
import os,sys
DATA=[(),(1,), (1,2),(1,2,3),(1,2,3,5),(1,2,3,5,7),(1,2,3,4,5,7),(1,2,3,4,5,7,11),(1,2,3,5,7,8,11,13),(1,2,3,4,5,7,9,11,13),(1,2,3,4,5,7,9,11,13,17),(1,2,3,5,7,8,9,11,13,17,19),(1,2,3,5,6,7,8,9,11,13,17,19),(1,2,3,4,5,7,9,11,13,16,17,19,23),(1,2,5,6,7,8,9,11,13,15,17,19,20,25)]
def ceil_div(a,b):return -(-a//b)
def powceil(a):return (a-1).bit_length()
T=55; D=32768; G=32768; eta=1-F(1,2**20)
L=160; maxgroup=64; grid=1024;Q=1<<40
# Machin's identity (double-angle twice), alternating atan, exp(1) series.
import math
pi_up=16*(F(1,5)-F(1,3*5**3)+F(1,5*5**5)) - 4*(F(1,239)-F(1,3*239**3))
exp_up=sum(F(1,math.factorial(i)) for i in range(12))+F(13,12*math.factorial(12))
assert 2*pi_up*exp_up<F(1708,100)
@lru_cache(None)
def thresholds():
    # ceil log2(x)*1024 uses fixed-point downward enclosures of all grid powers.
    res=[]
    for r in range(grid+1):
        low,high=Q,2*Q+1
        while high-low>1:
            s=(low+high)//2
            if s**grid<=1<<(40*grid+r):low=s
            else:high=s
        res.append(low)
    return res
@lru_cache(None)
def up(n):
    """Upper dyadic log of a positive integer, in units of 1/grid."""
    e=n.bit_length()-1
    return grid*e+bisect_left(thresholds(),ceil_div(n*Q,1<<e))
def upper_log(x):
    # high-resolution rigorous log bound for rational x>1.
    n=ceil_div(x.numerator*Q,x.denominator)
    return F(up(n)-40*grid,grid)
def stencils():
    widths=[1]; vals=[F(1)]; l2=[1]
    for order,factors in enumerate(DATA[1:],1):
        assert len(factors)==order
        arr=[1]
        for d in factors:
            arr=[a-b for a,b in zip(arr+[0]*d,[0]*d+arr)]
        ac=[sum(a*b for a,b in zip(arr,arr[d:])) for d in range(len(arr))]
        pos=sum(max(a,0) for a in ac[1:]); neg=sum(max(-a,0) for a in ac[1:])
        assert sum(arr)==0 and 2*(neg-pos)==ac[0]
        err=F(pos**(T+1)*(neg-pos),neg**(T+1)-pos**(T+1))
        vals.append((ac[0]+2*err)*F(D,D-1));l2.append(ac[0])
        widths.append(D*(len(arr)-1)**(T+1))
    return widths,vals,l2

def log_ratio():
    # ln(x) = 2 sum t^(2k+1)/(2k+1) + positive tail
    def ln(x):
        t=F(x-1,x+1);a=sum(2*t**(2*i+1)/(2*i+1) for i in range(100))
        return a,a+2*t**201/(201*(1-t*t))
    a,b=ln(2);c,d=ln(5)
    return c/b,d/a
DEN=10**12
C=321928094887
assert F(C,DEN)<log_ratio()[0]-2<log_ratio()[1]-2<F(C+1,DEN)
@lru_cache(None)
def groups(beta):
    B=beta*DEN;assert B.denominator==1
    b=int(B); cuts=sorted({(c+t*C)%DEN for t in range(L+1) for c in (0,b)}|{DEN})
    terms=[]
    for lo,hi in zip(cuts,cuts[1:]):
        x=lo+hi
        inds=[(x-2*t*C)%(2*DEN) for t in range(L)]
        ok=[v<2*b for v in inds]; ds=[2+(v<2*C) for v in inds]
        options=[]
        for t in range(L):
            row=[]
            if ok[t]:
                n=1
                for u in range(t-1,max(-1,t-maxgroup),-1):
                    n=(n<<ds[u])+int(ok[u])*5**(t-u)
                    if ok[u]:row.append((u,up(n)))
            options.append((ok[t],row))
        terms.append((hi-lo,options))
    return terms
def prices(beta):
    widths,costs,l2=stencils()
    result=[None,beta/eta]; hs=[None,F(1)]
    # Directed grid entropy of signed symbol, conditional on arbitrary retained cell
    for r in range(2,16):
        var=(1+(1+F(1,G))*sum(costs[1:r]))/4
        hh=ceil(upper_log(F(1708,100)*(var+F(1,12)))*grid/2)
        charge=0
        for length,opts in groups(beta):
            dp=[0]
            for ok,others in opts:
                dp.append(min([dp[-1]+hh]+[dp[u]+hh+c for u,c in others]) if ok else dp[-1])
            charge+=length*dp[-1]
        h=F(hh,grid); hs.append(h)
        # Mass of bad cells from perturbing the rational rotation by <= 2/DEN.
        # Embed uniform discrete ranks into a partition of [0,1) of mesh 1/m.
        # For each of L+1 rotations, two cuts; both directions allowed.
        eps=F(12*L*(L+1),DEN)
        result.append((F(charge,DEN*grid*L)+eps*h)/eta)
    return hs,result,widths,l2
J=1<<22
TH=F('2.32192')
def margins(beta,printing=True,cap=F('15.65501')):
    hs,cs,ws,l2=prices(beta)
    # log_2(m) >= J; X<= 4m/(5 Lambda)<4m^15.655.
    assert 1+F('14.655')+F(2,J)<cap
    maxw=max(ws)
    assert ((maxw*(G+1)*128*J)<<20)<1<<J
    slopes=[]
    for r in range(1,16):
        # Retained ranks/cell entropy and deterministic fiber bounds. Largest
        # next-level width suffices; use the original coarse r-level price.
        W=max(ws[:r]); f=prod(1+2**(a+6)*W**(a+1) for a in range(r-1))
        cost=r*(2+powceil(128*J))+powceil(f)+8*r+1000
        slopes.append((r,cost))
    def bound(r,p):
        # r>=2 partial recovery of top rank requires lower levels in full regime.
        if r>1 and (p-r)*J<2*r+4:return F(-100*J)
        ell=(max(p,1)*(J+1)+4*r+10)/TH+1
        assert 4*(ell+1)<128*J
        dim=1 if r==1 else min(F(r),p-1)
        return dim*J-slopes[r-1][1]-ell*cs[r]-L*hs[r]
    # Use a mesh in p, lower rank dimension at left and higher entropy at
    # right, avoiding any assumption that the max of affine bounds is concave.
    p0=F(0); worst=10**20; which=None
    while p0<cap:
        p1=min(p0+F(1,200),cap)
        arr=[bound(r,p0)-(p1-p0)*(J+1)*cs[r]/TH for r in range(1,16)]
        q=max(arr)
        if q<worst:worst=q;which=(p0,1+arr.index(q))
        p0=p1
    if printing:
        print('beta',float(beta),'cap',float(cap),'minimum guarded entropy margin',worst.__floor__(),'height,level',which)
        print('costs per step, upper in 1/100000:',[ceil(c*100000) for c in cs[1:]])
        print('l2 masses',l2)
    return worst
if __name__=='__main__':
    for s in sys.argv[1:] or ['.520','.525']:
        answer=margins(F(s))
        if s in ('.520','.525'):assert answer>2000
