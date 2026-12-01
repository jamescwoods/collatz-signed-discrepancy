"""Two-time compression with maximum Gibbs weight on each summed-mark fiber.
Python 3.10+, standard library. No numerical logs decide any inequality.
"""
from collections import Counter
from fractions import Fraction as F
import csv
import gzip
from itertools import product
from math import gcd
from pathlib import Path
import random

def log2_bounds(x):
    """Log enclosure by powers of two and a positive atanh series."""
    e=x.numerator.bit_length()-x.denominator.bit_length()
    z=x/F(2)**e
    if z<1: z*=2;e-=1
    def log_range(q):
        y=(q-1)/(q+1)
        t=y
        val=0
        for k in range(24):
            val+=2*t/(2*k+1)
            t*=y*y
        return val,val+2*t/(49*(1-y*y))
    def ration(z):
        j=z*2**70
        return F(j.__floor__(),2**70),F(j.__ceil__(),2**70)
    l,u=ration(z)
    a,b=log_range(l)[0],log_range(u)[1]
    c,d=log_range(F(2))
    return e+a/d,e+b/c

def costs(n,t,A,B):
    # Finite q=1 centered bit-sum support, signed summands counted with multiplicity.
    weights={w:t**((2*w-1)**2) for w in range((1-n)//2,(1+n)//2+1)}
    Z=sum(weights.values()); weights2={}
    for x,px in weights.items():
        for y,py in weights.items():
            z=A*x+B*y
            weights2[z]=max(weights2.get(z,0),px*py)
    U=sum(weights2.values())
    gain=log2_bounds(Z**2/U)[0];cost=log2_bounds(Z/(t**n))[1]
    return cost,gain

def exact_profile():
    h=(F(1),F('1.811278126'),F('2.447753933'),F('2.897193197'))
    gains1=[0,0]; gains2=[0,0]
    for r,n,t in [(3,7,F('0.93265')),(4,13,F('0.96232'))]:
        h0,delta1=costs(n,t,3,4)
        _,delta2=costs(n,t,9,8)
        assert h0<h[r-1]
        gains1.append(F((delta1*10**7).__floor__(),10**7))
        gains2.append(max(F(0),F((delta2*10**7).__floor__(),10**7)))
    print("r=3,4 certified discounts (3,4):",*[str(g) for g in gains1[2:]])
    print("r=3,4 certified discounts (9,8):",*[str(g) for g in gains2[2:]])
    L,U=log2_bounds(F(3)); pmax=F('5.116201')
    for beta,gamma in [(F('0.4279'),F(0)),(F(1,3),F('1.2774'))]:
        c1,c2=2-U,2-L
        a1,a2=2*L-3,2*U-3
        if beta>c2:
            f1=beta-c2; f2=a1-(beta-c1)
            assert 0<beta-c1<a1 and 2*a2<c1 and 2*a2<beta
        else:
            f1=0; f2=beta-a2
            assert a2<beta<2*a1
        C=[beta*hi-f1*v1-f2*v2 for hi,v1,v2 in zip(h,gains1,gains2)]
        lines=[]
        for j in (1,2,3):
            cross=1+j*C[j]/C[j-1]
            assert j+1<=cross<=j+2
            lines.append(L*j/C[j-1]-cross)
        lines.append(4*L/C[3]-pmax)
        assert min(lines)>gamma and min(L/x for x in C)>gamma
        print("beta",beta,"minimum intercept >",F((min(lines)*10**8).__floor__(),10**8),
              "minimum sheet slope >",F((min(L/x for x in C)*10**6).__floor__(),10**6))
    return h

def row(word):
    m=len(word); k=sum(word);H=[0]
    for d in word:H.append(H[-1]+m*d-k)
    assert gcd(m,k)==1
    low=min(H)
    bits=[(h-low)//m for h in H[:-1]]
    ranks=[(h-low)%m for h in H[:-1]]
    return k,ranks,bits

def match(m,k,beta):
    # Eligibility is the open interval [0,B) in this diagnostic; endpoints
    # can be left unpaired at a cost O(1/m). Strict at every internal cut.
    C=2*m-k; A=2*k-3*m; B=beta*m
    if C<=B and 0 < B-C<A and 2*A<min(C,B):
        return [(F(0),B-C,1),(A+B-C,2*A,2)]
    if 0<A<B<2*A and B<C:
        return [(A,B,2)]
    return []

def verify_clock(m,k,beta):
    ranges=match(m,k,beta)
    if not ranges:return False
    ranks=[(-k*j)%m for j in range(m)]
    ds=[(k+ranks[(j+1)%m]-ranks[j])//m for j in range(m)]
    pairs=[]
    for lo,hi,d in ranges:
        entries=[]
        for j,i in enumerate(ranks):
            if not lo<i<hi:continue
            n=(j+d)%m
            assert max(i,ranks[n])<=beta*m
            assert 2**sum(ds[(j+t)%m] for t in range(d))=={1:4,2:8}[d]
            pairs.append((j,n));entries.append(i)
        assert abs(len(entries)-(hi-lo))<=1
    assert len(set(x for p in pairs for x in p))==2*len(pairs)
    return True

def reduction(bits,d):
    c=0;V=0
    for i,w in enumerate(bits):
        c+=3**(len(bits)-1-i)*2**V*w
        V+=d[i]
    return c

def stress():
    # The local paired formula is an integer identity for *every* mark assignment.
    rng=random.Random(824655)
    num=0
    for m in range(5,101):
        for k in range((3*m)//2+1,(8*m)//5+1):
            if gcd(m,k)>1:continue
            for beta in (F('0.4279'),F(1,3)):
                num+=verify_clock(m,k,beta)
    m=53; k=84
    ranks=[(-j*k)%m for j in range(m)]
    d=[(k+ranks[(i+1)%m]-ranks[i])//m for i in range(m)]
    masks=[[int(c) for c in ('001011'*9)[:m]], [i%2 for i in range(m)],
        [int(i<m//2) for i in range(m)],[rng.randrange(2) for i in range(m)]]
    doc=Path(__file__).resolve().parent
    candidates=[doc.parent/'round7/census/all_necklaces.csv.gz',doc/'census/all_necklaces.csv.gz']
    cfile=next(p for p in candidates if p.exists())
    real=0
    with gzip.open(cfile,'rt') as f:
        for z in csv.DictReader(f):
            if z['q']!='3':continue
            word=tuple(map(int,z['valuation_word'].split('.')))
            _,ir,bt=row(word)
            if max(bt)>1:continue
            order=[0]*len(bt)
            for a,b in zip(ir,bt):order[a]=b
            masks.append(order)
            real+=1
            if real==16:break
    cases=0
    for pattern in masks:
        field=[pattern[i%len(pattern)] for i in range(m)]
        for beta in (F('0.4279'),F(1,3)):
            for stencil in ([(0,1)],[(0,-1),(1,1),(2,1)],
                     [(0,1),(1,-1),(2,1),(3,1),(5,-1),(6,-1),(7,1)]):
                ms=[sum(coeff*field[(rk+j)%m] for j,coeff in stencil) if rk<=beta*m else 0 for rk in ranks]
                size=17
                for start in range(m-size):
                    seen=set(); total=0
                    for lo,hi,ell in match(m,k,beta):
                        for j in range(start,start+size-ell):
                            if not lo<ranks[j]<hi:continue
                            assert not {j,j+ell}&seen
                            seen.update((j,j+ell))
                            W=3**ell*ms[j]+2**sum(d[j:j+ell])*ms[j+ell]
                            total+=3**(start+size-1-j-ell)*2**sum(d[start:j])*W
                    total+=sum(3**(start+size-1-j)*2**sum(d[start:j])*ms[j]
                               for j in range(start,start+size) if j not in seen)
                    assert total==reduction(ms[start:start+size],d[start:start+size])
                    cases+=1
    print("finite rational clock/matching checks:",num,
          "signed integer compressions:",cases,"real census rank masks:",real)

if __name__=='__main__':
    exact_profile()
    stress()
