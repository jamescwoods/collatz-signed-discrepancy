"""Conditional entropy implications of a uniform two-fold spacing bound, via exact halfplanes."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from collections import Counter
from random import Random
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'round9'))
from entropy9 import log2_bounds
from geometry9 import TH, H, PM, gains, restrict
from combined9 import charges

SPECS={5:(F('.91054'),F('2.198895')),10:(F('.95151'), F('2.707463')),11:(F('.95572'),F('2.776461'))}

@lru_cache(None)
def costs(n):
    t,cap=SPECS[n]
    marks=range(0,n+1) # translation to [0,n] preserves fiber weights
    w={j:t**((2*j-n)**2) for j in marks}; z=sum(w.values())
    assert log2_bounds(z/t**n)[1]<cap
    ds=[]
    for a,b in [(3,4),(9,8)]:
        zz={}
        for i,j in product(marks,repeat=2):
            val=w[i]*w[j]; x=a*i+b*j
            zz[x]=max(val,zz.get(x,0))
        ds.append(max(F(0), (log2_bounds(z*z/sum(zz.values()))[0]*10**7).__floor__()/F(10**7)))
    return cap, *ds

def make_charges(B):
    ret=charges(B)
    l,u=log2_bounds(F(3)); c,C=2-u,2-l; a,A=2*l-3,2*u-3
    if B>C:
        assert 0<B-c<a and 2*A<min(B,c)
        f1=B-C;f2=a-B+c
    else:
        assert A<B<min(c,2*a)
        f1=F(0);f2=B-A
    for n in SPECS:
        h,x,y=costs(n); ret[n]=B*h-f1*x-f2*y
    # All hybrid mark budgets keyed by tuple to avoid equality of F(1),F(2) etc.
    ret['pure']=F(3,2)*B
    return ret

def test(beta,gamma,c=F(0),integer=False,verbose=False,slack=F(1,100000), penalty=F(0)):
    C=make_charges(beta)
    base=[1,2,3,4,F(17,4),5,PM]
    # Partial/full saturation of the order-1 or order-2 paired tails
    powers=sorted(set(F(t) for t in base+[3-c,4-c,5-c] if 1<=t<=PM))
    for l,u in zip(powers,powers[1:]):
        # Contrary inequality theta*(a + b*p + vcoef*v) <= cost*(p+gamma*(1+v)).
        def clip(poly,line):
            a,b,vcoef,k=line
            # In the almost-every-period bound m^penalty multiplies the volume
            # term as well. Charge this for each independent energy.
            if k in (5,11,'pure'):a-=penalty
            if k==10:a-=2*penalty
            cost=C[k]
            return restrict(poly,TH*b-cost, TH*vcoef-cost*gamma,cost*gamma-TH*a+slack)
        poly=[(l,F(0)),(u,F(0)),(u,F(1)),(l,F(1))]
        if integer:poly=restrict(poly,0,1,0)
        orig=list(gains(l,u))
        if 4<=l<5: orig.append((F(2,3),F(2,3),F(1,3) if l>=F(17,4) else 0,H[4]))
        # Pure one-lap head pair: L = min(2-c,p-1).
        if l>=3-c:orig.append((2-c,0,0,'pure'))
        else:orig.append((-1,1,0,'pure'))
        if l>=2:
            L=(3-c,0) if l>=4-c else (-1,1) # 1+min(2-c,p-2)
            orig.append((*L,1,5))
        if l>=3:
            a,b=(2-c,0) if l>=5-c else (-3,1)
            orig.extend([(2-c+a,b,1,10),(2+a,b,1,11)])
        for line in orig:poly=clip(poly,line)
        # Lifted pure head pair. Geometric error O(M), i.e. physical tolerance
        # m^{1+v-p}; residue-selected top lap recovers all g. Thus
        # L+v=min(2-c+v,p-1), a union of two halfplanes in the contrary problem.
        residual=[clip(poly,line) for line in [(2-c,0,1,'pure'),(-1,1,0,'pure')]]
        if verbose: print('p',l,u,'surviving pieces',sum(bool(y) for y in residual))
        if any(residual):return False
    if gamma:
        assert gamma<2 and gamma<3*TH-PM/2 # bounded m / k>=2m and M >= m² one-factor
    return True

def limit(integer=False,c=F(0),penalty=F(0)):
    a,b=(429000,500000) if integer else (1350000,2000000)
    # For bounded reduced period, use a dyadic refinement as needed; for the
    # default full-period claim we explicitly handle it separately in the notes.
    while b-a>1:
        v=(a+b)//2
        if (test(F(v,10**6),0,c,True,penalty=penalty) if integer else test(F(1,3),F(v,10**6),c,penalty=penalty)):
            a=v
        else:b=v
    return a

def direct_checks():
    rng=Random(24103)
    total=0
    for n in range(4,13):
        for repeat in range(4):
            # Arbitrary integer stencils (including repeated/conflicting ranks).
            P=[rng.randrange(-20,21) for _ in range(n)]
            Q=[rng.randrange(-20,21) for _ in range(n)]
            bp=Counter(x+y for x in P for y in Q)
            ep=Counter(x-y for x in P for y in P)
            eq=Counter(x-y for x in Q for y in Q)
            e0=sum(s*s for s in bp.values())
            assert e0==sum(s*eq[-t] for t,s in ep.items())
            assert e0**2<=sum(s*s for s in ep.values())*sum(s*s for s in eq.values())
            for sh in range(-7,8):
                shifted=sum(s*bp[t-sh] for t,s in bp.items())
                assert shifted<=e0
                for eta in (1,2,4):
                    # Quantize independently, respecting the sign when the integer is negative.
                    a=Counter(x//eta for x in P); b=Counter(x//eta for x in Q)
                    ra=Counter(); rb=Counter()
                    for x,z in product(a,a):ra[x-z]+=a[x]*a[z]
                    for x,z in product(b,b):rb[x-z]+=b[x]*b[z]
                    ea=sum(s*s for s in ra.values()); eb=sum(s*s for s in rb.values())
                    got=sum(s*bp[z] for t,s in bp.items() for z in range(t-sh-eta,t-sh+eta+1))
                    # Difference of two same-bin floor errors has size < 2*eta;
                    # six or seven possible neighboring offsets cover arbitrary sh.
                    assert got**2<=49*ea*eb
                    for arr,e in ((P,ea),(Q,eb)):
                        ds=Counter(x-y for x in arr for y in arr)
                        assert e<=sum(s*ds.get(t,0) for z,s in ds.items() for t in range(z-2*eta,z+2*eta+1))
                    total+=1
    # The m=1 exception. When ell=ceil(log2(8b+1)/k), 2^ell<=2*(8b+1)^(1/k).
    for b in (1,5,7,13,101,295,1201):
        for k in range(2,12):
            ell=0
            while (1<<(k*ell))<8*b+1:ell+=1
            assert 1<<(k*ell) < (1<<k)*(8*b+1)
    print('conditional-energy CS, binning and mixed-kernel checks',total)
if __name__=='__main__':
    print('finite Gibbs upper and directed discounts')
    for n in SPECS: print(n,*costs(n))
    hbase=H[4]
    for n,b in [(10,2-2*SPECS[10][1]/hbase),(11,4-4*SPECS[11][1]/hbase)]:
        print(n,'single-time high-power break-even c lower bound',b,(b*10**6).__floor__())
    print('conditional integer c=0 beta in millionths',limit(True))

    print('conditional full denominator gamma in millionths',limit(False))
    for B,G,inte,margin in [(F('0.46'),0,True,F(8,1000)),
                             (F(1,3),F('1.79'),False,F(27,10000)),
                             (F('0.430'),0,True,F(1,100000))]:
        c=F('0.15') if B==F('0.430') else F(0)
        print('profile',B,G,'uniform excess c',c,'normalized margin',margin)
        assert test(B,G,c,inte,True,margin)
    # Huang's exceptional-period estimates multiply the volume term by
    # m^eta too. Every energy (two in the 10-term row) pays for this loss.
    for eta,B,G,slack0,slack1 in [
        (F(1,2000),F('.460'),F('1.790'),F('.006'),F('.001')),
        (F(1,100),F('.457'),F('1.76'),F('.0001'),F('.0001')),
        (F(1,20),F('.448'),F('1.64'),F('.0001'),F('.0001')),
        (F(1,10),F('.436'),F('1.51'),F('.0001'),F('.0001')),
    ]:
        assert test(B,0,integer=True,slack=slack0,penalty=eta)
        assert test(F(1,3),G,slack=slack1,penalty=eta)
        print('periodwise dyadic exception: eta, beta, gamma, margins:', eta,B,G,slack0,slack1)
    assert 3*TH-F('1.79')>F('2.96') and (3*TH-F('1.79'))/PM>F('.57')
    direct_checks()
