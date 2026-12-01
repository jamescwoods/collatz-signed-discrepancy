"""Exact fractional-height fiber audit on the true model z=2^(-1/M) and adversarial integer perturbations."""
from fractions import Fraction as Q
from itertools import product,permutations
from collections import Counter,defaultdict
from random import Random

def nthroot(n,k):
    if n==0:return 0
    lo,hi=0,1<<((n.bit_length()+k-1)//k)
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**k<=n:lo=mid
        else:hi=mid
    return lo

def multiply(a,b):
    out=Counter()
    for i,v in a.items():
        for j,w in b.items():out[i+j]+=v*w
    return {i:v for i,v in out.items() if v}

def alternating(exponents):
    out=Counter()
    for pi in permutations(exponents):
        parity=sum(a>b for i,a in enumerate(pi) for b in pi[i+1:])
        out[sum(i*a for i,a in enumerate(pi))]+=(-1)**parity
    return {i:v for i,v in out.items() if v}

def eval_interval(P,lo,hi):
    a=sum(c*(lo if c>0 else hi)**k for k,c in P.items())
    b=sum(c*(hi if c>0 else lo)**k for k,c in P.items())
    assert a*b>0
    return min(abs(a),abs(b)),max(abs(a),abs(b))

def main():
    rng=Random(7104)
    M=32
    scale=1<<90
    zz=nthroot(scale**M//2,M)
    lo,hi=Q(zz,scale),Q(zz+1,scale)
    assert lo**M<=Q(1,2)<hi**M
    p1=alternating((1,2))
    polys=({0:1},p1,multiply(p1,alternating((1,3))),alternating((1,2,3)))
    # Shared placement in rank order; repeated powers in cubic determinant cancel.
    assert sum(abs(x) for x in polys[-1].values())==6
    radii=[eval_interval(P,lo,hi) for P in polys]
    width=M-max(k for P in polys for k in P)
    locations=range(width)
    cases=points=0; smalls=[]
    for p in range(1,7):
        X=M**p
        floors=[nthroot(X**M//2**i,M) for i in range(M)]
        for mode in ('alternating','random'):
            E=[(M//2-1)*(1 if i%2 else -1) if mode=='alternating' else rng.randrange(1-M//2,M//2) for i in range(M)]
            y=[t+err for t,err in zip(floors,E)] # |y-Xz^i|<=M/2 rigorously
            val=[[sum(c*y[j+k] for k,c in P.items()) for j in locations] for P in polys]
            tail={0}
            for m in reversed(range(len(polys))):
                poss=defaultdict(set)
                for j in locations:
                    for v in tail:poss[v+val[m][j]].add(j)
                Etotal=Q(M,2)*sum(abs(x) for P in polys[m:] for x in P.values())
                Etotal+=X*sum(radius[1] for radius in radii[m+1:])
                minstep=X*radii[m][0]*(1-hi)/2
                cap=1+int((2*Etotal)//minstep)
                peak=max(map(len,poss.values()))
                assert peak<=cap
                if cap<width:smalls.append((p,m,mode,cap,peak))
                points+=len(poss);cases+=1
                tail=set(poss)
    print('true-curve adversarial partial-fiber tests, distinct residuals:',cases,points)
    print('residual tests with nontrivial cap:',len(smalls))
    print('max observed fiber when certified unit fiber:',max((x[-1] for x in smalls if x[-2]==1),default=0))
if __name__=='__main__':main()
