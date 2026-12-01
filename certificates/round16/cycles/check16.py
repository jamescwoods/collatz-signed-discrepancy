"""Run Python check16.py, or --full to reprice the four selected block DPs with GMP."""
from fractions import Fraction as F
from itertools import product
from math import gcd,factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import sys,subprocess,os
import common as c, pair, sparse16 as s
R=Path(__file__).resolve().parent
P=F('33.366')
def controls():
    for x,word,wid,order in [(F(227,4661),(1,3,3,7),F(7,2),2),(F(1,463),(1,2,3,12),F(15,2),1)]:
        y=x;M=len(word);K=sum(word);g=gcd(K,M);m=M//g;k=K//g;heights=[];a=0
        for j,d in enumerate(word):
            heights.append(M*a-j*K);a+=d;y=7*y+1;assert (y.numerator & -y.numerator)==1<<d;y/=2**d
        assert y==x and g==2 and F(max(heights)-min(heights),M)==wid
        rot=7**m*pow(2**k,-1,x.denominator)%x.denominator
        assert (1 if rot==1 else 2)==order and pow(rot,order,x.denominator)==1
        print('rational 7-control',x,word,'span, g, order',wid,g,order)
def audit_dilation():
    # Verify the same *single* random dilation jointly for four stencils.
    times=[[],[1],[1,2],[1,2,3]]
    polys=[];corr=[0]*7
    for steps in times[1:]:
        poly=[1]
        for d in steps:poly=[a-b for a,b in zip(poly+[0]*d,[0]*d+poly)]
        polys.append(poly)
        for i in range(len(poly)):corr[i]+=sum(a*b for a,b in zip(poly,poly[i:]))
    from collections import Counter
    def mul(p,q):
        ans=Counter()
        for a,v in p.items():
            for b,w in q.items():ans[a*b]+=v*w
        return ans
    def power(p,t):
        q=Counter({1:1})
        for _ in range(t):q=mul(p,q)
        return q
    plus=Counter({i:a for i,a in enumerate(corr) if i and a>0})
    minus=Counter({i:-a for i,a in enumerate(corr) if i and a<0});v=corr[0]
    K=Counter();T=3
    for i in range(T+1):K+=mul(power(plus,i),power(minus,T-i))
    Z=sum(K.values());lim=F(4,3)*(v+F(2*sum(plus.values())**(T+1),Z))
    for mask in ((0,1)*4,(0,0,0,0,1,1,1,1),(0,0,1,0,1,1,0,1)):
        n=len(mask);mean=F(sum(mask),n);s2=sum((x-mean)**2 for x in mask)/n
        V=0
        for j in range(n):
            for M,w in K.items():
                for a,b in product(range(4),repeat=2):
                    if a==b:continue
                    for poly in polys:
                        V+=w*sum(k*mask[(j+i*M*abs(a-b))%n] for i,k in enumerate(poly))**2
        assert F(V,12*n*Z)<=s2*lim
    def atan(z,n):return sum((-1)**i*z**(2*i+1)/(2*i+1) for i in range(n))
    pi=16*atan(F(1,5),9)-4*atan(F(1,239),4)
    e=sum(F(1,factorial(i)) for i in range(14))+2*F(1,factorial(14))
    assert pi<F(355,113) and e<F(271829,100000) and 2*pi*e<F(1708,100)
    print('single-dilation exact Plancherel checks for three adversarial masks')
def finite_dp(exe,tab):
    # Independent exhaustive partition on eight slots and comparison with native prices.
    w=c.w;from bisect import bisect_left
    L=8;beta=F(11,20);hs=[a[0] for a in c.spectra(128)]
    ts={tuple(map(int,row.split()[:3])):int(row.split()[3]) for row in Path(tab).read_text().splitlines()}
    bb=int(w.DEN*beta);cuts=sorted({(z+t*w.C)%w.DEN for t in range(L+1) for z in (0,bb)}|{w.DEN})
    totals=[0]*len(hs)
    for l,u in zip(cuts,cuts[1:]):
        phase=[(l+u-2*j*w.C)%(2*w.DEN) for j in range(L)]
        d=[2+(z<2*w.C) for z in phase];on=[i for i,z in enumerate(phase) if z<2*bb]
        for r,h in enumerate(hs[1:],1):
            price=2**50
            for join in product((0,1),repeat=max(0,len(on)-1)):
                sets=[]
                for i,j in enumerate(on):
                    if not i or not join[i-1]:sets.append([])
                    sets[-1].append(j)
                cost=0
                for group in sets:
                    a,b=group[0],group[-1]
                    n=sum(7**(b-i)*2**sum(d[a:i]) for i in group)
                    co=pair.logup(n)
                    if len(group)==2:co=min(co,ts.get((b-a,sum(d[a:b]),r),co))
                    cost+=h+co
                price=min(price,cost)
            totals[r]+=(u-l)*price
    assert totals==w.cpp(beta,L,hs)
    print('all eight-step groupings checked, 128 levels')
def main():
    controls();audit_dilation();s.s.brute_audit()
    # ln(8/7)>1/8 by integration, so 16/(7 ln(8/7)) < 2^5,
    # and k is positive. For m>=2^(2^24) this suffices both for the
    # sparse height and for the smaller span-restricted height.
    assert P>1+F('32.365536663')+F(5,2**24)
    c.setup()
    for b,L in [(F('.55'),512),(F('.5588'),2048),(F('.559'),2048),(F('.5591'),4096)]:
        assert c.w.cover(b,P,L,T=128)>0
    sparse_p=P
    assert sparse_p>1+F('32.365536663')+F(5,2**24)
    a,mu=s.verify(sparse_p)
    assert [x[1] for x in a]==list(map(F,['.01050729','.00930751','.00929206']))
    assert (F(39,8),F('.01386814'),F('.01723559')) in mu
    assert (F(19,4),F('.01384852'),F('.01768916')) in mu
    if '--full' in sys.argv:
        with TemporaryDirectory() as path:
            exe=Path(path)/'groups';tab=Path(path)/'two-active.txt'
            subprocess.run(['g++','-std=c++17','-O3',R/'groups7.cpp','-lgmpxx','-lgmp','-o',exe],check=True)
            os.environ['GROUPS7']=str(exe)
            pair.table(128,tab);finite_dp(exe,tab)
            c.w.rates.cache_clear();sys.argv.append('--rebuild')
            for b,L in [(F('.55'),512),(F('.5588'),2048),(F('.559'),2048),(F('.5591'),4096)]:assert c.w.cover(b,P,L,T=128)>0
if __name__=='__main__':main()
