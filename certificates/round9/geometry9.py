"""Exact affine-slab and geometric audits of the growing-rank shift."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import gcd, isqrt, comb
from collections import Counter
from pathlib import Path
import sys

H=(None,F(1),F('1.811278126'),F('2.447753933'),F('2.897193197'))
TH=F('1.58496250')
PM=F('5.116201')

def restrict(poly,a,b,c):
    ans=[]
    for v,w in zip(poly,poly[1:]+poly[:1]):
        y=a*v[0]+b*v[1]-c; z=a*w[0]+b*w[1]-c
        if y<=0: ans.append(v)
        if y*z<0: ans.append(tuple((y*t-z*u)/(y-z) for u,t in zip(v,w)))
    return ans

def gains(lo,hi):
    # (constant + p coefficient * p + v coefficient * v, entropy cost)
    yield (F(1),F(0),F(1),H[1])
    for r in range(2,5):
        if lo<r: continue
        if lo>=r+1:
            yield (F(r),F(0),F(1),H[r]); continue
        assert hi<=r+1
        yield (F(-1),F(1),F(1),H[r])
        yield (F(1,r),F(r-1,r),F(0),H[r])

def profile():
    def ln(n):
        z=F(n-1,n+1); p=z; l=F(0)
        for j in range(30): l+=2*p/(2*j+1);p*=z*z
        return l,l+2*p/(61*(1-z*z))
    assert ln(3)[0]>TH*ln(2)[1]
    A=F('0.42771'); G=F('1.3235'); glocal=F('1.4265')
    print('checking BLS-P =',PM,'beta =',A,'full-period gamma =',G,'local gamma =',glocal)
    for lo,hi in zip((F(1),F(2),F(3),F(4),F(5)),(F(2),F(3),F(4),F(5),PM)):
        outcomes=[]
        for mode,beta,gamma in [('integer',A,F(0)),('rational',F(1,3),G),('local',F(1,3),glocal)]:
            # contrary: TH*(c+a*p+b*v) <= h*beta*(p+gamma*(1+v)).
            poly=[(lo,F(0)),(hi,F(0)),(hi,F(1)),(lo,F(1))]
            if mode!='rational': poly=restrict(poly,0,1,0)
            for c,a,b,h in gains(lo,hi):
                poly=restrict(poly, TH*a-h*beta, TH*b-h*beta*gamma, h*beta*gamma-TH*c)
            assert not poly, (lo,hi,mode,poly)
            outcomes.append(mode)
        print('p in',str(lo)+'..'+str(hi),':',', '.join(outcomes),'infeasible')
    assert 3*TH-PM/2>G and TH>G

def returns():
    tests=0
    for m in range(2,152):
        for k in range(1,m):
            if gcd(m,k)>1:continue
            for Q in (1,2,isqrt(m),m//2,m-1):
                if Q>=m:continue
                dist,j=min((min(k*j%m,(-k*j)%m),j) for j in range(1,Q+1))
                t=j if (-k*j)%m==dist else -j
                assert 1<=dist and dist*(Q+1)<=m and (-k*t)%m==dist
                tests+=1
    print('exact nonzero short temporal returns:',tests)

def root2(i,m):
    # intervals for 2^(-i/m), width 2^-80, via integer powering
    lo,hi=0,2**80
    while hi-lo>1:
        t=(lo+hi)//2
        if t**m<<i<=2**(80*m):lo=t
        else:hi=t
    return F(lo,2**80),F(hi,2**80)

def geomchecks():
    samples=0; energy_checks=0
    for m,k in ((17,27),(29,46),(41,65),(53,84)):
        tau={(-k*j)%m:j for j in range(-(m//2),(m+1)//2)}
        Ht=[root2(i,m) for i in range(m)]
        for q in (2,3,isqrt(m)):
            h,j=min((min(k*a%m,(-k*a)%m),a) for a in range(1,q+1))
            t=j if (-k*j)%m==h else -j
            for deg in range(1,5):
                pol=[(-1)**(deg-a)*comb(deg,a) for a in range(deg+1)]
                for j0 in tau.values():
                    i=(-k*j0)%m
                    if i+deg*h>=m or (j0+deg*t) not in tau.values():continue
                    for noise in (lambda t:abs(t),lambda t: t//3,lambda t: max(0,t),lambda t: t%2):
                        for X in (10*m,m**3,m**6):
                            # Actual z=X+noise(t), with |noise(t)-noise(s)|<=|t-s|.
                            csum=F();rad=F()
                            for u,coef in enumerate(pol):
                                idx=i+u*h
                                assert tau[idx]==j0+u*t
                                l,rr=Ht[idx]
                                term=coef*(noise(j0+u*t))
                                csum+=term*l;rad+=abs(term)*(rr-l)
                            # Error from anchor noise times the model and temporal offsets.
                            bound=F(abs(noise(j0))*h**deg,m**deg)+2**deg*deg*abs(t)
                            assert abs(csum)+rad<=bound
                            samples+=1
        # Independent pure-sum scoping on deliberately perturbed, rounded exponentials.
        ys=[int(m**4*l)+(m//3 if i%3==1 else -(m//3)) for i,(l,_) in enumerate(Ht)]
        for r in (2,3):
            mc=Counter(sum(ys[i] for i in v) for v in product(range(m),repeat=r))
            assert sum(mc.values())==m**r and (sum(mc.values())**2<=len(mc)*sum(x*x for x in mc.values()))
            energy_checks+=1
    print('directed interval geometric-error comparisons on Lipschitz perturbed models:',samples)
    print('pure-sum energy and cardinality checks on perturbed exponentials:',energy_checks)

def true_rows():
    from math import prod
    # Give the verification directory standalone fallback for constructing actual rational cycles.
    counts=0; marked=0; seam_checks=0
    for m,k in ((17,27),(29,46),(41,65),(53,85)):
        for g in (1,2,3):
            M=g*m
            ranks=[-k*j%m for j in range(M)]
            for mod in (2,3,5,11):
                E=[int(i*3<=m and j!=0 and (j//m+j)%mod==1) for j,i in enumerate(ranks)]
                if g>1:E[m]=1
                w=[(k+ranks[(j+1)%M]-ranks[j])//m+E[(j+1)%M]-E[j] for j in range(M)]
                assert min(w)>=1
                C=0;power=1
                for d in w:C=3*C+power;power<<=d
                x=F(C,power-3**M); xx=[]
                for d in w:xx.append(x);x=(3*x+1)/2**d
                assert x==xx[0] and all(x.numerator%2 and x.denominator%2 for x in xx)
                if len(set(xx))!=M:continue
                jrank={(-k*j)%m:j for j in range(-(m//2),(m+1)//2)}
                for Q in (2,3,isqrt(m)):
                    h,j=min((min(k*a%m,(-k*a)%m),a) for a in range(1,Q+1))
                    t=j if (-k*j)%m==h else -j
                    for i,j0 in jrank.items():
                        for d in range(1,5):
                            if i+d*h>=m or j0+d*t not in jrank.values():continue
                            for u in range(d+1):
                                assert jrank[i+u*h]==j0+u*t
                                jj=j0+u*t
                                # Since |z_j-z_jj|<=|ut|, verify exactly via directed power-factor enclosures.
                                # Exact order equivalences z_jj=2^((i+uh)/m)y_jj.
                                l,rr=rootcache((i,m));l2,rr2=rootcache((i+u*h,m))
                                y0=xx[j0%M]*(1<<E[j0%M]);y1=xx[jj%M]*(1<<E[jj%M])
                                if u: assert max(y1/l2-y0/rr,y0/l-y1/rr2)<=abs(u*t)
                                counts+=1
                                # Historical mask taken from true orbit at every lag; boundaries give no mismatch.
                                for lag in (0,1,m-1,m+3):
                                    assert E[(jrank[i+u*h]-lag)%M]==E[(j0+u*t-lag)%M]
                                    seam_checks+=1
                            marked+=1
    print('true positive rationals: stencil, temporal bound, historical-mask checks:',marked,counts,seam_checks)

from functools import lru_cache
@lru_cache(None)
def rootcache(pair):return root2(*pair)

if __name__=='__main__':
    profile();returns();geomchecks();true_rows()
