"""Mixed-spacing estimates in the rank/time hierarchy. All headline checks rational."""
from fractions import Fraction as F
from geometry9 import PM,TH,H,gains,restrict
from combined9 import charges
from itertools import product
from collections import Counter
from functools import lru_cache
import math

@lru_cache(None)
def check(beta,gamma,integer=False,temporal=True):
    if temporal: costs=charges(beta)
    else: costs={h:beta*h for h in H[1:]}
    h5=F('3.369023441');costs[h5]=beta*h5
    for lo,hi in zip(map(F,[1,2,3,4,5]),map(F,[2,3,4,5,PM])):
        poly=[(lo,F(0)),(hi,F(0)),(hi,F(1)),(lo,F(1))]
        if integer:poly=restrict(poly,0,1,0)
        aff=list(gains(lo,hi))
        if lo>=2:
            r=int(lo)
            ell={2:1,3:1,4:2,5:1}[r]
            # L=r - ell (r+1-p)/(ell+1).
            aff.append((F(r-ell,ell+1),F(ell,ell+1),0,(H[r] if r<5 else h5)))
        for c,a,b,h in aff:
            cost=costs[h]
            poly=restrict(poly,TH*a-cost, TH*b-cost*gamma,cost*gamma-TH*c)
        if poly:return False
    return True

def bsearch(integer,temporal):
    l,r=(427000,440000) if integer else (1300000,1500000)
    while l+1<r:
        mid=(l+r)//2
        ok=check(F(mid,10**6),0,True,temporal) if integer else check(F(1,3),F(mid,10**6),False,temporal)
        if ok:l=mid
        else:r=mid
    return l

def spectral():
    # Check the Fourier identity as an exact Laurent polynomial for sampled A,B.
    def product_poly(f,g):
        out=Counter()
        for a,x in f.items():
            for b,y in g.items():out[a+b]+=x*y
        return out
    S=Counter({0:1})
    def add(out,poly,c):
        for i,a in poly.items():out[i]+=c*a
    def inv(P): return {(-k):v for k,v in P.items()}
    cases=0
    for D,h in product(range(2,7),(1,2,5,11)):
        U=Counter(a-b for a in range(D) for b in range(D))
        U={a:F(b,D*D) for a,b in U.items()}
        V={h*a:b for a,b in U.items()}
        A=U; B={2*a:b for a,b in U.items()}; C=V; E={2*a:b for a,b in V.items()}
        actual=Counter()
        for u,p in U.items():
            for v,q in V.items():
                d1=Counter();add(d1,S,1);add(d1,{u:1},-1)
                d2=Counter();add(d2,S,1);add(d2,{v:1},-1)
                d3=Counter();add(d3,{u:1},1);add(d3,{v:1},-1)
                pol=product_poly(product_poly(d1,d2),d3)
                add(actual,product_poly(pol,inv(pol)),p*q)
        expect=Counter();add(expect,S,6);add(expect,A,-4);add(expect,product_poly(A,E),4)
        add(expect,C,-4);add(expect,product_poly(C,B),4);add(expect,product_poly(B,E),-2)
        add(expect,B,-2);add(expect,E,-2)
        assert all(actual[k]==expect[k] for k in set(actual)|set(expect))
        cases+=1
    print('unequal-law Vandermonde: exact Laurent identities',cases)

def six_terms():
    tests=0
    for a,b,c in product(product(range(3),repeat=3),repeat=3):
        # Three matched pairs give divisibility by Y-1 automatically.
        moments=[sum(y**j-z**j for y,z in zip(b,c)) for j in (1,2,3)]
        moments.extend(sum(x*(y**j-z**j) for x,y,z in zip(a,b,c)) for j in (1,2))
        if any(moments):continue
        assert Counter(zip(a,b))==Counter(zip(a,c))
        tests+=1
    print('three-pair cubic obstruction exact vanishing examples:',tests)

def actual_mixed():
    from geometry9 import rootcache
    seen=0
    geom=0
    for m,k in ((29,46),(41,65),(53,85),(131,208)):
        for g in (1,2,3):
            MM=g*m; rank=[(-k*j)%m for j in range(MM)]
            ep=[int(i*3<=m and j and (j//m+j)%3==1) for j,i in enumerate(rank)]
            if g>1:ep[m]=1
            w=[(k+rank[(j+1)%MM]-rank[j])//m+ep[(j+1)%MM]-ep[j] for j in range(MM)]
            assert min(w)>0
            C,K=0,0
            for d in w:C=3*C+2**K;K+=d
            x=F(C,2**K-3**MM);xs=[]
            for d in w:xs.append(x);x=(3*x+1)/2**d
            assert x==xs[0]
            if len(set(xs))!=MM:continue
            y=[xx*2**b for xx,b in zip(xs,ep)]
            lap=range(-(m//2),(m+1)//2)
            rep={i:j for j in lap for i in [(-k*j)%m]}
            for Q in (math.isqrt(m),m//4):
                h,t=min((min(j*k%m,-j*k%m),j) for j in range(1,Q+1))
                if -k*t%m!=h:t=-t
                for U,V in product((-2,-1,1,2),repeat=2):
                    if U==h*V:continue
                    for idx in range(m):
                        # Vandermonde = (1-Z^U) (Z^U-Z^hV) (1-Z^hV).
                        rem={ (U,0):1, (0,V):-1, (2*U,0):-1, (U,V):1}
                        try:
                            for d,v in rem:
                                for v2 in (v,v+V):
                                    if rep[idx+d]+v2*t not in lap or rep[idx+d+v2*h]!=rep[idx+d]+v2*t:
                                        raise KeyError()
                        except KeyError:continue
                        for d,v in rem:
                            i,j=idx+d+v*h,idx+d+(v+V)*h
                            ell,ee=rootcache((i,m));ll,rr=rootcache((j,m))
                            for X,f1,f2 in ((xs[0],y[rep[i]%MM],y[rep[j]%MM]),):
                                EL=f1-X*ee;EU=f1-X*ell;FL=f2-X*rr;FU=f2-X*ll
                                # True geometric error <= |V|(|t|+h) since |z-X|<=m.
                                assert max(EU-FL,FU-EL)<=(abs(V)*(abs(t)+h))
                            for noise in (lambda x: abs(x),lambda x:x%2,lambda x:x//3):
                                ei=noise(rep[i]);ej=noise(rep[j]);bounds=[a*ei-b*ej for a in (ell,ee) for b in (ll,rr)]
                                assert max(map(abs,bounds))<=abs(V)*(abs(t)+h)
                                geom+=1
                            seen+=1
    print('centered mixed actual-orbit edge taps checked:',seen,'directed enclosure perturbation checks:',geom)

if __name__=='__main__':
    spectral();six_terms();actual_mixed()
    for temporal in (False,True):
        for integer in (True,False):
            print('with two-time coding' if temporal else 'one time', 'beta' if integer else 'full-period gamma',bsearch(integer,temporal)/10**6)
