"""Effective single-time entropy certificate under a numerical height cap.

Run from any directory with Round 7/8 verification inputs in sibling directories.
Every decision (including every logarithmic comparison) uses integer/rational bounds.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import gcd, prod
import sys
BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/'round7'))
from asym7 import log2_bounds
from functools import lru_cache

J0=262144
D=32768
W=4*D
THETA=Q(792481,500000)
RETAIN=1-Q(1,2**30)
CFCUT=20
@lru_cache(None)
def costs():
    kappas=[Q(1),Q(2*D,D-1),Q(4*D**2,(D-1)**2),
            Q(6*D**2,(D-1)*(D-2)),Q(8*D,D-4)]
    trials=[0,50000,87169,93265,96232,97647]
    ns=[0,1,3,7,13,21]
    ret=[None,Q(1)]
    for r in range(2,6):
        t=Q(trials[r],100000)
        n=ns[r]
        # Round 7 asym7.md: after averaging over eligible cells use untrimmed
        # masses. The |C|/|C'| cost disappears exactly in this version.
        k=sum(kappas[:r])
        z=2*sum(t**(i*i) for i in range(1,n+1,2))
        # Round both positive logarithms outward before multiplying.
        def upper_rational(x):
            u=log2_bounds(x)[1]
            return Q(-(-u.numerator*10**9//u.denominator),10**9)
        bound=upper_rational(z)+k*upper_rational(1/t)
        h=Q(-(-bound.numerator*10**6//bound.denominator),10**6)
        ret.append(h)
    return tuple(ret)

def constants():
    assert 3**THETA.denominator>2**THETA.numerator
    # There are fewer than 32j cells. Drop at most 4W places per cell
    # (also covering cells with no retained ranks).
    assert 32*J0*4*W*2**30<2**J0
    assert J0>8 and 2**J0>2*W

def margin(beta,r,low,high,cost,partial):
    # X between m^low (partial rows) and 2^cost*m^high, with
    # p=min(r+1,log_m X) interpolated across the partial interval.
    j=J0
    ell=(high*(j+1)+cost+r+2)/THETA+1
    assert 4*(ell+1)<32*j
    # Cap T <= 32j. For any larger j, log2 T / j is no larger.
    t=(32*j-1).bit_length()
    if r==1: return j-t-beta*(ell+1)
    f=prod(1+2**(a+6)*W**(a+1) for a in range(r-1))
    gap=r*(j-1-t)-(f-1).bit_length()-beta*ell*costs()[r]/RETAIN
    if partial:
        assert r<=low<=r+1 and (low-r)*j>=2*r-1
        gap-=2*r+1+(r+1-low)*(j+1)
    return gap

def segments(cap):
    hs=costs()
    thresholds=[0]+[1+r*hs[r+1]/hs[r] for r in range(1,5)]
    # Each switch is a fixed rational.  At p<=r+1 the top coordinate
    # is partially peeled; in [m^(r+1),C_r m^(r+1)] use p=r+1,
    # with the indicated positive height prefactor. Full rows resume at C_r.
    rows=[]
    for r in range(1,6):
        if r>1 and cap<thresholds[r-1]: break
        high=(min(cap,thresholds[r]) if r<5 else cap)
        if r==1:
            rows.append((r,0,high,0,False))
        else:
            start=thresholds[r-1];stop=min(high,Q(r+1))
            if stop>=start:
                rows.extend((r,p,p,2*r+1,True) for p in [start,stop])
            if high>=r+1: rows.append((r,0,high,0,False))
        if high==cap:break
    return rows

def sweep(beta,cap,verbose=False):
    # New integer theorem invokes gcd=1; the banked order theorem then gives
    # e_0=0. Thus eligible fraction <=floor(beta*m)/m<=beta in this case.
    out=[]
    for r,low,high,c,part in segments(cap):
        val=margin(beta,r,low,high,c,part)
        out.append(val)
        if verbose: print(r,'partial' if part else 'full',round(float(high),7),val.__floor__())
    return min(out)

def small_periods():
    # Numerical approximation only used to compute a certified theta enclosure first.
    theta_lo,theta_hi=log2_bounds(Q(3))
    scale=1<<70
    lower=theta_lo.numerator*scale//theta_lo.denominator
    upper=-(-theta_hi.numerator*scale//theta_hi.denominator)
    assert upper-lower<=2
    # ln 2 > 69/100 by the atanh((2-1)/(2+1)) series.
    assert 2*(Q(1,3)+Q(1,81))>Q(69,100)
    b=Q(43,100)
    candidates=0; record=None
    for m in range(1<<14,1<<CFCUT):
        k=1+m*lower//scale
        assert (k-1)*scale<=m*lower and m*upper<k*scale
        # All larger k have k-m*theta>1, hence force x_min < m.
        if gcd(k,m)!=1:continue
        gap_times_scale=k*scale-m*upper
        # x_min <= m/(3*ln(2)*(k-m*theta)).
        if 100*m*scale <=285820186*207*gap_times_scale:continue
        candidates+=1
        # 2^(1+beta)<3 for beta<=.43. Thus x_max< 100*m*scale/(69*gap).
        ell=0;expr=2*69*gap_times_scale
        while expr<=100*m*scale:expr*=3;ell+=1
        # Even if rank zero is allowed, excess <=1/m; pay ≤1/16 bit.
        assert 16*(ell+1)<m
        # 2(ell+1) boundaries: clock wrap endpoints are cyclic 0 and shifted
        # 0; the possibly eligible arc includes 0 and ends floor(beta*m)+1.
        # Integer comparison with +1/16 rounding.
        assert (2*(ell+1))**400<< (172*(ell+1)+25) < m**400
        if record is None or ell>record[0]: record=(ell,m,k)
    print('Individual m from',1<<14,'to',(1<<CFCUT)-1,'residual slopes',candidates,'largest window',record)
    assert 2**143 < 3**100 # height bound 2^(1+.43)<3
    # For j>=20 the published table already gives beta=.43, independently of the preceding test.
    path=BASE/'round7'/'cf7.out'
    cnt=0; last=CFCUT
    for line in path.read_text().splitlines():
        if not line[:1].isdigit():continue
        j,u,_,ell,_=line.split(',');j,u,ell=map(int,(j,u,ell))
        if j<CFCUT:continue
        assert j==last
        if j<36:a,bb=43,100
        else:a,bb=7,16
        assert 16*(ell+1)<1<<j
        assert (2*(ell+1))**(16*bb) << (16*a*(ell+1)+bb) < 1<<(16*bb*j)
        last=u;cnt+=1
    assert last==262144
    print('Inherited CF bands at width <=1.43, counting possible rank zero:',cnt)

def main():
    constants();small_periods()
    print('Guarded Gibbs ceilings',*[float(x) for x in costs()[1:]])
    for cap in map(Q,['5.10','5.13','5.14','5.142','5.15','5.16','5.5','5.6','5.75','5.9','6.0','6.4']):
        best=0
        for bp in range(3500,4401): # mesh 10^-4 for potential stated fractions
            beta=Q(bp,10000)
            if sweep(beta,cap)>0: best=bp
            else:break
        print('height cap',cap,'width 1 +',Q(best,10000),'margin',sweep(Q(best,10000),cap).__floor__())
    for cap,beta in [('5.142','.4253'),('5.16','.423'),('5.14','.425'),('5.9','.397')]:
        print('Complete tail for',cap,beta)
        assert sweep(Q(beta),Q(cap),True)>0
if __name__=='__main__':main()
