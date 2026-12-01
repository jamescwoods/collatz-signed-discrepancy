"""Finite-interval moment and entropy tests. Python standard library only.

Integer outcomes and moments are exact. Entropy intervals have directed
dyadic endpoints. Small D permits complete evaluation without Monte Carlo.
Run python variance7.py in the verification archive.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache, reduce
from itertools import combinations, product
from math import comb, gcd
from pathlib import Path
from random import Random


def convolve(x,y):
    z=Counter()
    for a,v in x.items():
        for b,w in y.items():
            z[a+b]+=v*w
    return z


def reduced_counts(z):
    g=reduce(gcd,z.values(),0)
    return {a:v//g for a,v in z.items() if v}


def polynomial(m,n2):
    # (X-1)^(m-n2) (X^2-1)^n2, in increasing order of exponent.
    a={0:1}
    for h in [1]*(m-n2)+[2]*n2:
        a=convolve(a,{0:-1,h:1})
    return {i:c for i,c in a.items() if c}


def differential_law(bits,d,m,trim):
    L=len(bits)-trim
    if not m:
        return dict(Counter(bits[:L]))
    hist=Counter()
    # Draw u,v independently from 1,...,d conditional on inequality.
    # For d=3, unordered choices (1,2),(1,3),(2,3). Types with gaps 1
    # and 2 give binomial factors. Independent orientations leave one fair sign.
    for n2 in range(m+1 if d==3 else 1):
        p=polynomial(m,n2)
        values=[sum(c*bits[i+h] for h,c in p.items())
                for i in range(len(bits)-(m+n2))]
        for nl in range(m-n2+1 if d==3 else 1):
            shift=m+nl
            ways=(2**(m-1))*comb(m,n2)*comb(m-n2,nl)
            for a in values[shift:shift+L]:
                hist[a]+=ways
                hist[-a]+=ways
    assert sum(hist.values())==L*(d*(d-1))**m
    assert sum(a*w for a,w in hist.items())==0
    return dict(hist)


def variance(h):
    count=sum(h.values())
    return F(sum(a*a*w for a,w in h.items()),count)-F(sum(a*w for a,w in h.items()),count)**2


def laurent_energy(bits,d,m,center):
    # Compute full integer-line norm using the averaged Laurent polynomial
    # sum_{u != v}|z^u-z^v|². Different implementation from differential_law.
    v=Counter({0:2*d*d})
    for u in range(d):
        for w in range(d):
            v[u-w]-=2
    h={0:1}
    for _ in range(m):
        h=convolve(h,v)
    centered=[b*center.denominator-center.numerator for b in bits]
    corr=lambda j:sum(a*b for a,b in zip(centered,centered[j:]))
    T=(d*(d-1))**m * center.denominator**2
    return F(sum(v*corr(abs(j)) for j,v in h.items()),T)


PREC=24
GRID=1024


@cache
def log_grid(j):
    # Bracket log2(j/GRID) on the unit interval using exact integer squaring.
    if j==2*GRID:
        return 1<<PREC,1<<PREC
    if j==GRID:
        return 0,0
    c=1<<128
    lo=hi=(j*c)//GRID
    tot=0
    for k in range(PREC):
        lo,hi=lo**2//c,(hi**2+c-1)//c
        tot*=2
        if lo>=2*c:
            tot+=1
            lo//=2; hi=(hi+1)//2
        else:
            assert hi<2*c
    return tot,tot+1


def log_interval(n):
    k=n.bit_length()-1
    j,rem=divmod(n*GRID,1<<k)
    return ((k<<PREC)+log_grid(j)[0],(k<<PREC)+log_grid(j+bool(rem))[1])


def h_interval(h):
    c=sum(h.values())
    l,u=log_interval(c)
    for n in h.values():
        x,y=log_interval(n)
        l-=F(n*y,c)
        u-=F(n*x,c)
    return l/(1<<PREC),u/(1<<PREC)


def l2_bounds(x):
    a,b=log_interval(x.numerator)
    c,d=log_interval(x.denominator)
    return F(a-d,1<<PREC),F(b-c,1<<PREC)


def print_lower(x):
    return int(x*1000)/1000


def print_upper(x):
    return -((-x*1000)//1)/1000


def direct(bits,d,m,trim):
    choices=[(u,v) for u in range(1,d+1) for v in range(1,d+1) if u!=v]
    c=Counter()
    for J in range(len(bits)-trim):
        for pairs in product(choices,repeat=m):
            val=0
            for word in product(range(2),repeat=m):
                pos=J+sum(p[i] for p,i in zip(pairs,word))
                val+=(-1)**sum(word)*bits[pos]
            c[val]+=1
    return dict(c)


def mask_from_word(w):
    M=len(w);K=sum(w);H=[0]
    for i in w[:-1]:
        H.append(H[-1]+M*i-K)
    H=[h-min(H) for h in H]
    e=[0]*M
    for h in H: e[h%M]=h//M
    assert max(e)<=1
    return e


def stress():
    rng=Random(13907)
    # These are the actual minimum-height rank masks of the listed words. Long
    # periodic repetitions test the interval inequality only, not orbit claims.
    masks={"alternating":[0,1],"period3":[0,1,0],"block":[0]*31+[1]*32,
           "random":[rng.randrange(2) for _ in range(83)],
           "19/5":mask_from_word((1,1,3)),"q5/17":mask_from_word((1,3,3)),
           "3293/1201":mask_from_word((3,2,1,2,2,2,1))}
    worst=[F(0)]*13; energy_checks=law_checks=agg_checks=0
    # All intervals can be tiny; per-cell n/(n−trim) can be large.
    for name,patt in masks.items():
        bits=(patt*90)[:83]
        for d in (2,3):
            n=len(bits);trim=12*d
            count=n-trim
            levels={}
            h=None;vv=F(0)
            for m in range(13):
                l=differential_law(bits,d,m,trim)
                if m<=2:
                    assert l==direct(bits,d,m,trim)
                wm=variance(l)
                kap=F(2*d,d-1)**m
                for center in (F(1,2),F(sum(bits),len(bits))):
                    E=laurent_energy(bits,d,m,center)
                    rhs=kap*sum((u-center)**2 for u in bits)
                    assert count*wm<=E<=rhs
                    energy_checks+=1
                z=reduced_counts(l)
                h=z if not m else reduced_counts(convolve(h,z))
                vv+=wm
                assert variance(h)==vv
                lo,hi=h_interval(h)
                # 2 pi e < 17.1. Use directed log bounds and a variable
                # tolerance for data with entropy close to the universal bound.
                lower_jitter,upper_jitter=l2_bounds(F(171,10)*(vv+F(1,12)))
                assert lo<=upper_jitter/2
                if hi<=lower_jitter/2:
                    law_checks+=1
                worst[m]=max(worst[m],hi)
                if m in (0,1,2) and name=="random" and d==3:
                    missing=n-count; B=n+9
                    extra=[(j%3)==0 for j in range(9)]
                    alpha=F(sum(bits)+sum(extra),B)
                    sum_var=count*vv
                    assert sum_var<=B*alpha*(1-alpha)*sum(F(2*d,d-1)**k for k in range(m+1))
                    agg_checks+=1
    exhaustive=0
    for n in range(3,9):
        for seq in product(range(2),repeat=n):
            for m in range(1,min(2,(n-1)//2)+1):
                for d in [2]:
                    for trim in {m*d,n-1}:
                        l=differential_law(seq,d,m,trim)
                        alpha=F(sum(seq),n)
                        E=laurent_energy(seq,d,m,alpha)
                        assert (n-trim)*variance(l)<=E<=n*alpha*(1-alpha)*F(2*d,d-1)**m
                        exhaustive+=1
    print("Laurent total-energy and trimmed exact-moment comparisons:",energy_checks)
    print("Exact adversarial entropy laws certified below jitter with 2pi e < 17.1:",law_checks,"/ 182")
    print("Short binary cell tests including a single retained position:",exhaustive)
    print("Eligible-density padded cells stress comparisons:",agg_checks)
    print("Largest rigorous entropy upper endpoints across mask tests (D=2,3; trim=12D):")
    print(" ".join(f"{print_upper(U):.3f}" for U in worst))


def log_positive(x):
    # Fixed-point, outward squaring bounds on the logarithm of a rational.
    x=F(x); k=x.numerator.bit_length()-x.denominator.bit_length()
    if x<F(2)**k: k-=1
    q=x/F(2)**k
    typ=1<<140
    lo=q.numerator*typ//q.denominator
    hi=-((-q.numerator*typ)//q.denominator)
    tot=0
    for i in range(36):
        lo,hi=lo*lo//typ,(hi*hi+typ-1)//typ
        tot*=2
        if lo>=2*typ:
            lo//=2;hi=(hi+1)//2;tot+=1
        else:
            assert hi<2*typ
    return F(k)+F(tot,2**36),F(k)+F(tot+1,2**36)


def covariance_stress():
    """Arbitrary-D covariance recurrence, independent of Laurent expansion."""
    rng=Random(71);rows=0
    base=[[0,1],[0,0,1],[0]*40+[1]*37,[rng.randrange(2) for _ in range(97)],
          mask_from_word((1,1,3)),mask_from_word((3,2,1,2,2,2,1))]
    for D in (3,11,17):
        L=12*D; n=L+43; K=F(2*D,D-1)
        for patt in base:
            bits=(patt*n)[:n]
            s=sum(bits);ens=s*(n-s)
            v=[[a*b for a in bits] for b in bits];den=1
            for m in range(1,13):
                nprev=len(v);size=nprev-D
                summ=[[0]*(nprev+1) for _ in range(nprev+1)]
                diag=[[0]*(nprev+1) for _ in range(nprev+1)]
                for a,row in enumerate(v,1):
                    cur=0
                    for b,w in enumerate(row,1):
                        cur+=w
                        summ[a][b]=summ[a-1][b]+cur
                        diag[a][b]=diag[a-1][b-1]+w
                v=[]
                for a in range(1,size+1):
                    out=[]
                    for b in range(1,size+1):
                        ia,ib=a+D,b+D
                        square=summ[ia][ib]-summ[a][ib]-summ[ia][b]+summ[a][b]
                        diagonal=diag[ia][ib]-diag[a][b]
                        out.append(2*(D*diagonal-square))
                    v.append(out)
                den*=D*(D-1)
                bulk=F(sum(v[a][a] for a in range(n-L)),den)
                assert bulk<=K**m*F(ens,n)
                if D==3 and m<=4:
                    assert bulk==(n-L)*variance(differential_law(bits,D,m,L))
                rows+=1
    print("D=3,11,17 finite covariance recursions, centered-energy bounds:",rows)


def gaussian_duals():
    # Rational trial t; all three claims below are straight integer comparisons.
    bounds={2:(F(1,3),F(181129,100000)),3:(F(4,7),F(244777,100000)),4:(F(23,30),F(300053,100000))}
    for r,(t,h) in bounds.items():
        ksum=sum(2**i for i in range(1,r))
        weight=F(ksum,8)
        z=2*sum(t**(i*(i+1)//2) for i in range(2**(r-1)))
        assert log_positive(z)[1]-weight*log_positive(t)[0]<h
        print("paired limiting r",r,"H <",h)
    print("Entropy dual directed rational bounds passed.")


if __name__=="__main__":
    gaussian_duals()
    stress()
    covariance_stress()
