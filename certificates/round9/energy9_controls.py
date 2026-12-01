"""Exact stress tests for the sumset and individual-level entropy calculations."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, factorial, comb
from random import Random
from energy9 import convolve, vertices, trial, log2_upper

def control(q,x0):
    x=x0
    vals=[];word=[]
    while x not in vals:
        assert len(vals)<200
        vals.append(x)
        t=q*x+1
        p=t.numerator
        delta=(abs(p)&-abs(p)).bit_length()-1
        assert delta>=1
        word.append(delta)
        x=t/2**delta
    assert x==x0 and len(set(vals))==len(vals)
    M=len(vals);K=sum(word);g=gcd(K,M);m=M//g;k=K//g
    heights=[m*sum(word[:j])-k*j for j in range(M)]
    origin=min(heights)
    e=[(h-origin)//m for h in heights]; i=[(h-origin)%m for h in heights]
    b=x0.denominator
    Y=[v.numerator*2**ej for v,ej in zip(vals,e)]
    for j in range(M):
        jp=(j+1)%M
        assert vals[j].denominator==b
        assert 2**((k+i[jp]-i[j])//m)*Y[jp]==q*Y[j]+b*(2**e[j])
    order=1;u=pow(q,m,b)*pow(pow(2,k,b),-1,b)%b if b!=1 else 0
    while pow(u,order,b)!=1%b:order+=1
    if 2**max(e)-1<=q:assert order==g
    energies=[]
    for r in (2,3,4):
        sums=Counter(map(sum,product(Y,repeat=r)))
        ener=sum(c*c for c in sums.values())
        assert sum(sums.values())==M**r and ener*len(sums)>=M**(2*r)
        energies.append(ener)
    span=F(max(heights)-origin,m)
    print(q,str(x0),'span',span,'g',g,'order',order,'E_2,E_3,E_4',*energies)
    return [v for _,v in sorted(zip(i,e))] if max(e)<=1 and g==1 else None

def signed_kernel(D):
    # Each distribution of shifts is independent. Enumerate coefficients for all
    # pairs, two independent pairs, and all ordered distinct Vandermonde triples.
    one=list(permutations(range(D),2))
    two=[(u+z,v+w,u+w,v+z) for (u,v),(w,z) in product(one,repeat=2)]
    three=[tuple(p[1]+2*p[2] for p in [(u,v,w),(v,w,u),(w,u,v),(v,u,w),(w,v,u),(u,w,v)]) for u,v,w in permutations(range(D),3)]
    return [one,two,three]

def stress():
    rng=Random(1919)
    controls=[(3,F(x)) for x in ['-1','-5','-17','1/5','19/5','23/5','2471/295','233/101','3293/1201','-2059/139']]+[(5,F(17)),(5,F(13))]
    masks=[x for q,n in controls if (x:=control(q,n)) is not None]
    N=80
    masks.extend([[0,0,1,0,1,1],[0,1],[0,0,1],[0]*40+[1]*40,[rng.randrange(2) for _ in range(N)]])
    sampled=0
    for mask in masks:
        a=[mask[i%len(mask)] for i in range(N)]
        for D in (3,4):
            kernels=signed_kernel(D);L=3*(D-1)
            trimmed=N-L
            laws=[]
            for j,pattern in enumerate(kernels):
                n=[2,4,6][j]; p=[0]*(n+1)
                for terms in pattern:
                    for i in range(trimmed):
                        w=sum(a[i+h] for h in terms[:n//2])-sum(a[i+h] for h in terms[n//2:])
                        p[w+n//2]+=1
                law=[F(c,sum(p)) for c in p];assert law==law[::-1]
                # The exact finite conditioned frequency costs from Round 7.
                cc=[2*F(D,D-1),4*F(D,D-1)**2,6*F(D*D,(D-1)*(D-2))][j]
                sigma=sum(prob*(k-n//2)**2 for k,prob in enumerate(law))
                cap=F(N,4*trimmed)*cc
                assert sigma<=cap
                laws.append(law)
            lead=[F(1,2)]*2; actual=lead[:]; finite=[lead]
            for j,z in enumerate(laws):
                actual=convolve(actual,z);n=[2,4,6][j]
                cc=[2*F(D,D-1),4*F(D,D-1)**2,6*F(D*D,(D-1)*(D-2))][j]
                finite=[convolve(x,y) for x in finite for y in vertices(n//2,F(N,4*trimmed)*cc)]
                if j<1:continue
                test=trial[j+2]
                logs=[log2_upper(F(2*sum(test),p)) for p in test];cost=logs+logs[::-1]
                assert sum(x*y for x,y in zip(actual,cost))<=max(sum(c*p for c,p in zip(cost,row)) for row in finite)
                sampled+=1
    # Deliberately quantize the exponential inside its permitted +/-m/2 envelope.
    for m in (8,12,16):
        X=m**5
        def root(N,k):
            lo=0;hi=X+1
            while hi-lo>1:
                mid=(lo+hi)//2
                if mid**k<=N:lo=mid
                else:hi=mid
            return lo
        base=[root(X**m//(1<<i),m) for i in range(m)]
        for a in [base,[m*((n+m//2)//m) for n in base],[n+(m//2-1)*(-1)**i for i,n in enumerate(base)]]:
            assert all((max(v-F(m,2),0)**m)*(1<<i)<=X**m<=((v+F(m,2))**m)*(1<<i) for i,v in enumerate(a))
            for r in (2,3,4):
                counts=Counter(map(sum,product(a,repeat=r)))
                E=sum(c*c for c in counts.values())
                assert E*len(counts)>=m**(2*r)
    print('finite polytope support-function comparisons',sampled,'perturbed geometric sumsets',27)
if __name__=='__main__':stress()
