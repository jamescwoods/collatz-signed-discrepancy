"""Highest-order random temporal lift. Exact arithmetic; Python standard library."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd, factorial
from random import Random
from lap8 import cycle, normalize, primitive
from den8 import theta,P,h

def profile():
    # theta is a rigorous lower bound: den8.slabs() verifies it by log intervals.
    hs={1:F(1),**h}
    target=F('1.2768')
    assert 3*theta-P/2>target
    assert min(3*theta/x for x in hs.values())>target
    def value(p,r):
        L=F(1) if r==1 else min(F(r),p-1)
        return 3*theta*L/hs[r]-p
    pts={F(1),F(2),F(3),F(4),F(5),P}
    # On each slope slab every (level) lower bound is affine in p.
    # Check all intersections AND endpoints, not only expected bottlenecks.
    grid=sorted(pts)
    for a,c in zip(grid,grid[1:]):
        for r,j in combinations(hs,2):
            v=value(a,r)-value(a,j); w=value(c,r)-value(c,j)
            if v*w<0: pts.add((v*c-w*a)/(v-w))
    gap=min(max(value(p,r) for r in hs) for p in pts)
    assert gap>target
    assert 3*theta-max(hs.values())*target>0
    print('all-piece envelope: breakpoints',len(pts),'minimum',float(gap),'least log(g) coefficient',float(3*theta/max(hs.values())))

def polys():
    # Round 7 orders one, two, three. Vandermonde order three also has sign/monomial.
    for hs in [(1,),(2,),(1,1),(1,2),(1,1,2),(1,2,3)]:
        p={0:1}
        for h in hs:
            q={}
            for i,c in p.items():
                q[i+h]=q.get(i+h,0)+c
                q[i]=q.get(i,0)-c
            p={i:c for i,c in q.items() if c}
        yield hs,p

def power(q,a,b):
    return pow(q,a,b) if b>1 else 0

def synth(m,k,g,seed):
    # A binary excess on eligible ranks, with at least one unlifted rank-zero visit.
    r=[-k*j%m for j in range(m*g)]
    rng=Random(seed)
    e=[rng.randrange(2) if 3*i<=m and j else 0 for j,i in enumerate(r)]
    w=tuple((k+r[(j+1)%len(r)]-r[j])//m+e[(j+1)%len(r)]-e[j] for j in range(len(r)))
    assert min(w)>0
    return w,e,r

def modulo_tests():
    synths=polybases=identities=0
    heightchecks=0; total_fibers=nonunit=nonunique=0
    # subfamilies include two- and three-level top differences with repeated shifts
    for m,k in [(7,12),(8,13),(9,16),(11,18),(13,21)]:
        for g in (2,3,5):
            for seed in range(3):
                w,e,rank=synth(m,k,g,seed)
                if not primitive(w):continue
                b,numer=cycle(3,w); M=len(w)
                assert b>1
                Y=[(x<<a) for x,a in zip(numer,e)]
                jmax=max(range(M),key=lambda j:(Y[j]**m<<rank[j]))
                dist=lambda a,c:min((a-c)%M,(c-a)%M)
                X=Y[min((j for j in range(M) if rank[j]==0),key=lambda j:dist(j,jmax))]
                lam=power(3,m,b)*power(2,-k,b)%b
                tau=(-pow(k,-1,m))%m; d=(tau*k+1)//m
                assert (tau*k+1)%m==0
                for L in (0,1,2,3):
                    A=tau+L*m; v=power(3,A,b)*power(2,-(d+k*L),b)%b
                    assert pow(v,m,b)*2%b==pow(lam,A,b)
                    for spac,Pc in polys():
                        support=max(Pc)
                        if support>=m:continue
                        coef=sum(c*pow(v,j,b) for j,c in Pc.items())%b
                        fact=1
                        for h1 in spac: fact=fact*(pow(v,h1,b)-1)%b
                        assert coef==fact
                        gg=gcd(coef,b); nonunit+=gg>1
                        for i in range(m-support):
                            fiber={}
                            for j in (z for z in range(M) if rank[z]==i):
                                assert all(rank[(j+A*u)%M]==i+u for u in Pc)
                                Z=sum(c*Y[(j+A*u)%M] for u,c in Pc.items())
                                assert Z%b==Y[j]*coef%b
                                fiber[Z%b]=fiber.get(Z%b,0)+1
                                identities+=1
                                # All times in this stencil are <= A*support steps
                                # from base j, checking actual local error exactly.
                                for u in Pc:
                                    zz=Y[(j+A*u)%M]
                                    rad=b*A*u
                                    assert ((zz+rad)**m<<(i+u))>=(Y[j]**m<<i)
                                    assert zz<=rad or ((zz-rad)**m<<(i+u))<=(Y[j]**m<<i)
                                    heightchecks+=1
                            assert max(fiber.values())<=gg
                            total_fibers+=1; nonunique+=len(fiber)!=g
                        polybases+=1
                synths+=1
    print('primitive positive synthetic cycles, stencil/shear combinations, modular endpoint identities, local height checks:',synths,polybases,identities,heightchecks)
    print('nonunit stencil coefficients, tested sheet fibers, genuine modular ambiguity:',nonunit,total_fibers,nonunique)

def primepowers():
    # Exhaust all units U and all coherent unit V with 2*V^m=U^tau,
    # then all h<=3, in a collection of small odd prime-power rings.
    count=large=0
    for b in [5,7,11,13,17,19,23,25,29,31,41,43,49,59,67,73,79,83,89,97,121,125,169]:
        units=[a for a in range(1,b) if gcd(a,b)==1]
        for m,k in [(1,2),(3,5),(5,8),(7,12),(8,13)]:
            tau=(-pow(k,-1,m))%m if m>1 else 0
            lam=power(3,m,b)*power(2,-k,b)%b
            for v in units:
                if 2*pow(v,m,b)%b!=pow(lam,tau,b):continue
                for h1,T in product(range(1,4),range(2,6)):
                    ordh=next(d for d in range(1,b+1) if pow(lam,h1*d,b)==1)
                    hit=[s for s in range(T) if pow(v*pow(lam,s,b)%b,h1,b)==1]
                    if hit:assert pow(2,h1*ordh,b)==1
                    if b>2**(h1*T):
                        assert len(hit)<=1
                        large+=1
                    count+=1
    print('prime-power root-hit checks / checks in the large-prime-power regime:',count,large)

def mask_tests():
    # Directly enumerate original shifts (no Fourier formula used for the LHS).
    from collections import Counter
    m,k,g,D=23,37,3,4
    tau=(-pow(k,-1,m))%m; M=m*g; rr=[-k*j%m for j in range(M)]
    rng=Random(20261130)
    w,e,rv=synth(m,k,g,7)
    patterns=[e,[j%2 for j in range(M)],[int(j%3==0) for j in range(M)],
              [int(j<M//2) for j in range(M)],[rng.randrange(2) for _ in range(M)]]
    shifts=list(permutations(range(D),2))
    def pp(offsets):
        d={0:1}
        for v,u in offsets:
            nd=Counter()
            for i,c in d.items(): nd[i+u]+=c; nd[i+v]-=c
            d=nd
        return list((i,c) for i,c in d.items() if c)
    fam2=[pp([s]) for s in shifts]
    fam3=[pp((a,b)) for a,b in product(shifts,repeat=2)]
    fam4=[]
    sg=lambda x:(-1)**sum(x[i]>x[j] for i in range(len(x)) for j in range(i+1,len(x)))
    for us in permutations(range(D),3):
        co=Counter()
        for perm in permutations(range(3)):co[sum(u*j for u,j in zip(us,perm))]+=sg(perm)
        fam4.append(list((i,c) for i,c in co.items() if c))
    cases=0
    for fam,cost in [(fam2,F(2*D,D-1)),(fam3,F(2*D,D-1)**2),
                     (fam4,F(6*D**3,D*(D-1)*(D-2)))]:
        support=max(i for f in fam for i,c in f)
        for bits in patterns:
            for L in (0,1,2,5):
                A=tau+L*m
                for low,high in [(0,m),(3,18)]:
                    Csize=high-low; trim=high-support
                    js=[j for j,i in enumerate(rr) if low<=i<trim]
                    assert len(js)==g*(Csize-support)>0
                    sq=0; signed=0
                    for j,f in product(js,fam):
                        zsum=sum(c*bits[(j+i*A)%M] for i,c in f)
                        sq+=zsum*zsum
                        signed+=zsum
                    assert signed==0
                    assert 4*sq <= cost*g*Csize*len(fam)
                    cases+=1
    print('actual and adversarial helical signed-mean/zero-extension energy checks:',cases)

if __name__=='__main__':
    profile();modulo_tests();primepowers();mask_tests()
