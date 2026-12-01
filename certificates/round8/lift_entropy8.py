"""Exact arithmetic tests for random temporal lifts, modular recovery and spectral cost.
Run alongside Round 8's lap8.py. Uses only the Python standard library.
"""
from itertools import permutations, product
from math import factorial, gcd, isqrt, prod
from collections import Counter
from fractions import Fraction as Q
from random import Random
from lap8 import normalize,cycle


def shifts(pairs):
    out={0:1}
    for v,w in pairs:
        nxt=Counter()
        for h,c in out.items():
            nxt[h+v]+=c
            nxt[h+w]-=c
        out={h:c for h,c in nxt.items() if c}
    return out


def rows():
    ntest=0
    for m,k in ((7,12),(8,13),(11,18),(13,21)):
        for g in (2,3,4):
            N=m*g
            ix=[-(-j*k//m)+int(j==m) for j in range(N+1)]
            word=tuple(t-v for v,t in zip(ix,ix[1:]))
            word,H,mm,kk,gg=normalize(word)
            assert (m,k,g)==(mm,kk,gg)
            b,x=cycle(3,word)
            assert b>1
            Y=[a*(1<<(h//m)) for a,h in zip(x,H)]
            u=pow(3,m,b)*pow(2,-k,b)%b
            tau=(-pow(k,-1,m))%m
            v=pow(3,tau,b)*pow(2,-((k*tau+1)//m),b)%b
            assert (2*pow(v,m,b)-pow(u,tau,b))%b==0
            reps={(h%m):j for j,h in enumerate(H[:m])}
            for a in range(7):
                L=tau+m*a
                w=v*pow(u,a,b)%b
                for pairs in [((0,1),),((0,2),(1,2)),((0,1),(0,2),(1,2))]:
                    P=shifts(pairs)
                    tvalue=sum(c*pow(w,h,b) for h,c in P.items())%b
                    for J in range(m-max(P)):
                        j=reps[J]
                        obs=[]
                        for t in range(g):
                            S=sum(c*Y[(j+m*t+h*L)%N] for h,c in P.items())
                            assert (S-Y[j]*pow(u,t,b)*tvalue)%b==0
                            obs.append(S%b);ntest+=1
                        assert max(Counter(obs).values())<=gcd(b,tvalue)
    print('True-time modular identities on single raised-rank rational rows:',ntest)


def gcd_checks():
    checked=0
    for m in range(2,13):
        for k in range(m+1,2*m):
            if gcd(k,m)!=1:continue
            tau=(-pow(k,-1,m))%m
            for b in range(5,142,2):
                if b%3==0:continue
                u=pow(3,m,b)*pow(2,-k,b)%b
                v=pow(3,tau,b)*pow(2,-((k*tau+1)//m),b)%b
                for h,T,R in [(1,3,8),(2,5,13),(4,3,7),(6,7,9)]:
                    vals=[gcd(b,pow(v*pow(u,a,b),h,b)-1) for a in range(R)]
                    q=prod(2**(h*d)-1 for d in range(1,T))
                    # Integer exponentiation of sum_a log gcd <= R log Q+(Rh/T+1)log b.
                    assert prod(vals)**T <= q**(R*T)*b**(R*h+T)
                    for p in range(5,b+1,2):
                        if b%p or any(p%i==0 for i in range(2,1+isqrt(p))):continue
                        pj=p
                        while b%pj==0:
                            order=1; uj=u%pj
                            while uj!=1:
                                order+=1;uj=uj*u%pj
                            hits=sum(c%pj==0 for c in vals)
                            if hits and order<T: assert q%pj==0
                            if hits and order>=T: assert hits*T <= R*h+T
                            pj*=p
                    checked+=1
    print('Averaged gcd product bounds and underlying prime-power assertions:',checked)


def gram():
    rng=Random(1269);tests=0;D=3
    polys=[]
    for d in [1,2,3]:
        pairs=list(permutations(range(D),2))
        if d<3:
            seq=[shifts(x) for x in product(pairs,repeat=d)]
            kappa=Q(2*D,D-1)**d
        else:
            seq=[shifts(((i,j),(i,k),(j,k))) for i,j,k in permutations(range(D),3)]
            kappa=Q(factorial(3)*D**3,D*(D-1)*(D-2))
        polys.append((seq,kappa))
    for M,m in [(9,9),(12,6),(24,8),(32,16)]:
        for L in range(M):
            for mode in range(5):
                lo,hi=sorted(rng.sample(range(m+1),2))
                f=[0 if not lo<=j%m<hi else
                   1 if ((j%2==1) if mode==0 else (j*2<M) if mode==1 else
                         (j%3==0) if mode==2 else rng.randrange(2)) else -1 for j in range(M)]
                for seq,kappa in polys:
                    normsq=sum(z*z for z in f)
                    total=sum(sum(sum(c*f[(i+h*L)%M] for h,c in P.items())**2
                              for i in range(M)) for P in seq)
                    assert total<=len(seq)*kappa*normsq
                    tests+=1
    print('Exact finite cyclic Parseval-cost tests (all step orders, incl. nonunits):',tests)

if __name__=='__main__':
    rows();gcd_checks();gram()
