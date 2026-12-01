"""Exact algebraic-field checks for the span-free identities and controls."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path
import csv
import gzip
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round10'))
from controls10 import dyadic,word_from_start,Q

def vector_mul_root(v,k):
    m=len(v);w=[0]*m
    for i,value in enumerate(v):
        t,r=divmod(i+k,m)
        w[r]+=value<<t
    return w

def nonnegative(v):
    if all(x>=0 for x in v):return True
    bds=[dyadic(i,len(v)) for i in range(len(v))]
    lo=sum(x*bds[i][x<0] for i,x in enumerate(v))
    assert lo>=0,'unresolved algebraic sign'
    return True

def verify(q,w):
    M=len(w);K=sum(w);g=gcd(K,M);k=K//g;m=M//g
    H=[];s=C=0
    for j,delta in enumerate(w):
        H.append(m*s-k*j);C=q*C+2**s;s+=delta
    D=2**K-q**M;d=gcd(D,C);b=abs(D)//d
    x=C//d if D>0 else -(C//d);start=x; floor=min(H)
    h=[0]*m;z=[0]*m;tv=[0]*m;r0=[0]*m;errors=[0]*m;seen=set()
    for i,t in enumerate(H):
        e,r=divmod(t-floor,m);xnew,rem=divmod(q*x+b,2**w[i])
        assert rem==0 and xnew%2==1 and x not in seen
        seen.add(x);h[r]+=1<<e;z[r]+=x<<e;r0[r]+=1;errors[r]+=(1<<e)-1
        ee,rr=divmod(H[(i+1)%M]-floor,m)
        # dz has the sign of (q*x+b)-2^(k/m)*x, including for x<0.
        sign=(abs(q*x+b)**m>(abs(x)**m<<k))-(abs(q*x+b)**m<(abs(x)**m<<k))
        sign=sign if x>0 else -sign
        tv[rr]+=sign*xnew*2**ee;tv[r]-=sign*x*2**e
        x=xnew
    assert start==x and r0==[g]*m and all(h[i]-g==errors[i] for i in range(m))
    assert [u-q*v for u,v in zip(vector_mul_root(z,k),z)]==[b*v for v in h]
    if start>0:
        assert nonnegative([z[0]-sum(seen)]+z[1:])
    # TV <= 2*a/q * sum(h-1), valid on both signs. Here tv used numerator ordinates.
    diff=[2*b*y-t for y,t in zip(h,vector_mul_root(tv,k))];diff[0]-=2*b*M
    assert nonnegative(diff)
    # Stronger bound: multiply by (1-w_self), w_self >0, the diagonal of the cyclic filter.
    # For a=q/T^k, w_self=(1-a)a^(M-1)/(1-a^M)=q^(M-1)(T^k-q)/D.
    hminus=list(h);hminus[0]-=M
    right=[u-q*v for u,v in zip(vector_mul_root(hminus,k),hminus)]
    sgn=1 if D>0 else -1
    assert nonnegative([sgn*(D*v-2*b*q**(M-1)*u) for v,u in zip(diff,right)])
    return m,M,b,tuple(errors),M and Fraction(max(H)-floor,m)

def run():
    controls=[(3,Fraction(x)) for x in ('-1','-5','-17','1/5','19/5','23/5','2471/295','233/101','3293/1201','187/5','-2059/139')]+[(5,Fraction(x)) for x in (1,17,13)]
    for q,x in controls:
        m,M,b,A,S=verify(q,word_from_start(q,x))
        print(q,str(x),'m,M,span',m,M,str(S),'M times excess, ascending powers of 2^(1/m)',A)
    totals=Counter();checks=sha256()
    def add(tag,q,w):
        m,M,b,A,S=verify(q,w)
        checks.update(f'{tag};{q};{m};{M};{b};{A};{S}\n'.encode('ascii'))
        totals[tag,q]+=1
    with gzip.open(ROOT/'round7/census/all_necklaces.csv.gz','rt') as f:
        for row in csv.DictReader(f):
            q=int(row['q']);add('inherited',q,tuple(map(int,row['valuation_word'].split('.'))))
    for q in (3,5):
        for M in range(2,9):
            K0=(q**M).bit_length()
            for K in range(K0,K0+3):
                for split in combinations(range(1,K),M-1):
                    cut=(0,)+split+(K,)
                    w=tuple(y-x for x,y in zip(cut,cut[1:]))
                    if any(w[i:]+w[:i]<=w for i in range(1,M)):continue
                    H=[M*x-j*K for j,x in enumerate(cut[:-1])]
                    u=max(H)-min(H)
                    if 2*M<u<3*M:add('supplement',q,w)
                    if q==3 and 3*M<=u<=6*M:add('high',q,w)
    assert sum(totals['inherited',q] for q in (3,5))==96134
    assert sum(totals['supplement',q] for q in (3,5))==3840
    print('algebraic-vector counts', sorted(totals.items()))
    print('sha256 of the ordered exact discrepancy vectors and parameters',checks.hexdigest())
if __name__=='__main__':run()
