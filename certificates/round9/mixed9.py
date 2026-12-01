"""An order-three Vandermonde using one long return and one bounded rank shift."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import gcd
from geometry9 import restrict,gains,TH,H,PM

def mixed_gains(lo,hi):
    for c,a,b,h in gains(lo,hi):
        if lo==4 and hi==5 and h==H[4] and b==0:
            # L=p-1+(5-p)/3 = (2p+2)/3
            yield F(2,3),F(2,3),b,h
        else: yield c,a,b,h

def profile(beta,gamma,integer):
    for l,u in zip(map(F,[1,2,3,4,5]),map(F,[2,3,4,5,PM])):
        poly=[(l,F(0)),(u,F(0)),(u,F(1)),(l,F(1))]
        if integer:poly=restrict(poly,0,1,0)
        for c,a,b,h in mixed_gains(l,u):
            poly=restrict(poly,TH*a-h*beta,TH*b-h*beta*gamma,h*beta*gamma-TH*c)
        if poly:return True
    return False

def spec():
    # Exact cosine table gives finite cyclic frequencies of orders 1,2,3,4,6.
    roots={1:[1],2:[1,-1],3:[1,F(-1,2),F(-1,2)],4:[1,0,-1,0],6:[1,F(1,2),F(-1,2),-1,F(-1,2),F(1,2)]}
    total=0
    for N,c in roots.items():
        for h,D in product(range(1,8),range(2,10)):
            base=Counter(i-j for i in range(D) for j in range(D))
            den=D**2
            power=lambda j: sum(w*c[(j*u)%N] for u,w in base.items())/F(den)
            a1,a2,b1,b2=power(h),power(2*h),power(1),power(2)
            assert min(a1,a2,b1,b2)>=0
            want=6-4*a1*(1-b2)-4*b1*(1-a2)-2*(a2+b2+a2*b2)
            got=sum(w*k*(2-2*c[(h*u)%N])*(2-2*c[v%N])*(2-2*c[(h*u-v)%N])
                    for u,w in base.items() for v,k in base.items())/F(den**2)
            assert got==want<=6
            total+=1
    return total

def fields():
    from random import Random
    from geometry9 import rootcache
    rng=Random(9)
    samples=0
    for m,k in ((17,27),(29,46),(41,65),(53,84),(71,113)):
        slots={-k*j%m:j for j in range(-(m//2),(m+1)//2)}
        for Q in (3,5,7):
            h,j=min((min(k*a%m,-k*a%m),a) for a in range(1,Q+1))
            T=j if -k*j%m==h else -j
            for U,V in product((-2,-1,1,2),repeat=2):
                if h*U==V:continue
                # The polynomial is (x−1) times the four monomials of (y−1)(x−y).
                # Accumulate, do not overwrite, if exponents coincide.
                pre=Counter()
                for j0,s0 in ((V+h*U,1),(2*V,-1),(h*U,-1),(V,1)):pre[j0]+=s0
                L=-min(t+q for t in pre for q in (0,h*U))
                c=Counter()
                for t,w in pre.items():c[L+t+h*U]+=w;c[L+t]-=w
                assert sum(c.values())==0 and sum(abs(x) for x in c.values())<=6
                for i in range(m-max(c)):
                    if any(slots[i+L+t]+U*T!=slots[i+L+t+h*U] for t in pre):continue
                    for z in (lambda t:abs(t),lambda t:t//2,lambda t:(t%4==1)):
                        # Outward enclosure of actual minus geometric top on normalized Lip perturbations.
                        true=F(); rad=F()
                        for off,w in c.items():
                            iz=i+off; lo,hi=rootcache((iz,m));val=w*z(slots[iz])
                            true+=val*lo;rad+=abs(val)*(hi-lo)
                        assert abs(true)+rad<=4*(abs(U*T)+2*abs(U*h))
                        samples+=1
    # Centered energy on finite interval with all shifts retained. Use four prescribed masks.
    checks=0
    for h,D in ((1,3),(2,3),(3,4),(5,5)):
        N=384;W=3*D*(h+1)
        raw=[(j,w) for j,w in Counter(a-b for a in range(D) for b in range(D)).items()]
        for mask in [([0,1]*192),([0,0,1,0,1,1]*64),([0,1,1]*128),([0]*192+[1]*192),[rng.randrange(2) for j in range(N)]]:
            assert N>2*W
            vol=0
            for U,p in raw:
                for V,w in raw:
                    if U==0 or V==0 or h*U==V:continue
                    c=Counter()
                    for i,s in ((h*U,1),(0,-1)):
                        for j,t in ((V,1),(0,-1)):
                            for k,b in ((h*U,1),(V,-1)):c[i+j+k+W]+=s*t*b
                    # Only centers at which all sampled offsets stay inside the mask.
                    for i in range(0,max(0,N-2*W)):
                        val=sum(v*mask[i+off] for off,v in c.items() if v)
                        vol+=p*w*val*val
            assert 4*vol<=6*D**4*N
            checks+=1
    return samples,checks

if __name__=='__main__':
    for g in ['1.3235','1.33','1.334','1.335','1.336','1.337','1.338','1.34']:
        print(g,not profile(F(1,3),F(g),False))
    print('exact independent-frequency Vandermonde checks',spec())
    print('mixed-cubic directional / adversarial finite mask checks:', fields())
