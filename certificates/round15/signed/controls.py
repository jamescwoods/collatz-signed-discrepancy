"""Exact algebraic verification in Q[2^(1/m)] of signed heights and variation, including arbitrary gcd."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd
from functools import lru_cache

@lru_cache(None)
def enclose(m):
    sc=1<<70
    a,b=sc,2*sc
    while b-a>1:
        h=(a+b)//2
        if h**m<=2*sc**m:a=h
        else:b=h
    assert a**m<=2*sc**m<=b**m
    return F(a,sc),F(b,sc)

def controls(word):
    M=len(word);K=sum(word);g=gcd(K,M);m=M//g;k=K//g
    order=sum(3**(M-i-1) *2**sum(word[:i]) for i in range(M))
    x0=F(order,3**M-2**K);assert x0>0
    xs=[];H=[];x=x0;Hj=0
    for a in word:
        xs.append(x);H.append(Hj);t=3*x-1
        assert t.numerator%(2**(a+1))==2**a
        x=t/2**a;Hj+=m*a-k
    assert x==x0 and Hj==0
    H=[t-min(H) for t in H]
    def mon(c,t):
        q,r=divmod(t,m)
        return [F(c)*F(2)**q if j==r else F(0) for j in range(m)]
    def add(*vv):return [sum(row) for row in zip(*vv)]
    def shift(v,c,t):
        return add(*(mon(c*x,t+j) for j,x in enumerate(v)))
    def sub(x,y):return [a-b for a,b in zip(x,y)]
    def scale(x,t):return [a*t for a in x]
    v = [mon(1,t) for t in H];z = [mon(a,t) for a,t in zip(xs,H)]
    zero=mon(0,0);TV=zero;hc=zero;c=F(3,2)
    def sign(v):
        if not any(v):return 0
        a,b=enclose(m);lo,hi=F(0),F(0)
        for i,t in enumerate(v):
            aa,bb=t*a**i,t*b**i
            lo+=min(aa,bb);hi+=max(aa,bb)
        if lo>0:return 1
        assert hi<0,(m,v,lo,hi)
        return -1
    assert sub(scale(add(*z),3),shift(add(*z),1,k))==add(*v)
    assert sum(t==0 for t in H)>=1
    for i in range(M):
        j=(i+1)%M;assert z[i]==add(shift(z[j],F(1,3),k),scale(v[i],F(1,3)))
        diff=sub(z[i],z[j]);TV=add(TV,scale(diff,sign(diff)))
        diff=sub(v[i],mon(c,0));hc=add(hc,scale(diff,sign(diff)))
    # P=(1-rho)*rho^(M-1)/(1-rho^M); multiply through by 1-rho^M.
    # 1-P=(1-rho^(M-1))/(1-rho^M).
    den=1-F(2**K,3**M)
    rhs=sub(hc,shift(hc,F(1,3**(M-1)),k*(M-1)))
    assert sign(sub(scale(rhs,F(2,3)),scale(TV,den)))>=0
    imin=xs.index(min(xs)); imax=xs.index(max(xs))
    assert sign(sub(mon(1,0),sub(mon(3*xs[imin],0),mon(xs[imin],k))))>=0
    assert sign(sub(mon(1,max(H)),sub(mon(3*xs[imax],0),mon(xs[imax],k))))>=0
    return x0,g,F(max(H),m),tuple(y//m for y in H)

def main():
    controls1=[((1,),1,'0'),((1,2),5,'1/2'),((1,1,1,2,1,1,4),17,'17/7')]
    for w,x,S in controls1:
        a,g,s,e=controls(w)
        assert (a,s)==(x,F(S))
        print('3x-1 start',x,'span',s,'e original origin',''.join(map(str,e)),'alpha',F(sum(u>0 for u in e),len(e)))
    c=0
    for M in range(2,7):
        for k in range(M+1,(3**M).bit_length()):
            for cuts in combinations(range(1,k),M-1):
                a=(0,*cuts,k);w=tuple(y-x for x,y in zip(a,a[1:]))
                controls(w);c+=1
    print('finite rational rows, exact mean, reverse recurrence, centered variation and extrema:',c)
if __name__=='__main__':main()
