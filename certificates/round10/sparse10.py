"""Finite entropy threshold and disjoint constrained pairs at span at most two.

Round 9's full tables (regenerated in the top-level verification run) are
read to avoid rerunning its very large continued-fraction arithmetic twice.
All headline decisions and printed margins use rational/integer arithmetic.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
from math import gcd
import sys
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'round9'))
from entropy9 import log2_bounds
J0=262144
THETA=F('1.5849625')
MU=F(168746,40845)
BUDGET=F('0.3086')
CUT=285820186
ROUND=1000000000
def up(x, scale=ROUND):
    y=x*scale
    return F(-(-y.numerator//y.denominator),scale)
def down(x,scale=ROUND):
    y=x*scale
    return F(y.numerator//y.denominator,scale)
@lru_cache(None)
def log_interval(x):
    lo,hi=log2_bounds(F(x))
    return down(lo),up(hi)

def exact_geo_bridge():
    assert 4*F(1,3)*2**73<2**74 and F(8,3)*2**73<2**75
    assert 1+MU+F(75,J0)<F('5.132')
    assert 3**THETA.denominator>2**THETA.numerator
    n=F('5.132')*(J0+1)/THETA+2
    # Log2 2(N+1) <= log2(8j), j=floor(log2 m), and the ratio
    # log2(8j)/j declines for j>=J0 while n(j)/j declines too.
    assert 2*(n+1)<8*J0
    slack=J0-21-BUDGET*n-1
    assert slack>179
    print('archimedean theta lower',THETA,'tail rate',BUDGET,'boundary bit 1, large-j surplus >',down(slack,1000))
    records=[[],[]]
    for row in (ROOT/'round9'/'tables9.out').read_text().splitlines():
        if not row[0].isdigit():continue
        vals=row.split(',')
        if len(vals)==9:
            m,k,gap,_,_,l,_,_,_=vals
            m,k,l=int(m),int(k),int(l);logm=log_interval(m)[0]; index=m; group=0
        else:
            j,u,_,l,_,_,_,_=vals
            j,l=int(j),int(l);logm=F(j);index=j;group=1
        n=l+2
        margin=logm-log_interval(2*(n+1))[1]-BUDGET*n-1
        records[group].append((down(margin,1000),index,l,n))
    assert [len(x) for x in records]==[558,102]
    for group,rs in zip(['558 individual reduced slope candidates','102 contiguous CF bands'],records):
        v=min(rs)
        assert v[0]>1
        print(group,'minimum guarded bit margin, index, old ell, N:',*v)

def dimers(m,k,b):
    # E includes rank 0 to upper-bound the true rooted set. No lift2 can appear
    # at span exactly two since only one state has reduced rank 0.
    c=2*m-k
    ranks=[(-j*k)%m for j in range(m)]
    free=[i<=b for i in ranks]
    tight=[i>=m-c for i in ranks]
    pairs=[t for t in range(m) if free[t] and tight[t]]
    assert all(free[(t+1)%m] and not tight[(t+1)%m] for t in pairs)
    assert len(pairs)==max(0, min(m-1,b)-(m-c)+1)
    return free,tight,len(pairs)

def factor_audit():
    tests=0
    t=F(1,4)
    for m in range(3,19):
        for k in range(3*m//2+1,2*m):
            if gcd(k,m)!=1:continue
            for b in {min(m-1,2*m-k), min(m-1,(7*m)//10),m-1}:
                free,tight,dim=dimers(m,k,b)
                for loc in range(m):
                    for n in [1,3,6]:
                        exact=0
                        complement=0
                        s=sum(free[(loc+j)%m] for j in range(n))
                        for E in product((0,1), repeat=n):
                            if any(E[j] and not free[(loc+j)%m] for j in range(n)):continue
                            if any(E[j]>E[j+1] and tight[(loc+j)%m] for j in range(n-1)):continue
                            exact+=t**sum(E)
                            complement+=t**(s-sum(E))
                        u=sum(free[(loc+j)%m] and tight[(loc+j)%m] for j in range(n-1))
                        assert exact==complement==(1+t)**(s-2*u)*(1+t+t*t)**u; tests+=1
    print('binary exact finite-window partitions tested:',tests)

def repair_audit():
    # Independently enumerate all legal paths (not the matrix recursion).
    t=F(1,8); cases=0
    for n in range(2,5):
        def Z(cap,clock,zero_last=False):
            total=F(0)
            for e in product(*(range(j+1) for j in cap)):
                if zero_last and e[-1]:continue
                if all(d+y-x>=1 for d,x,y in zip(clock,e,e[1:])):
                    total+=t**sum(x>0 for x in e)
            return total
        for cap in product(range(3),repeat=n):
            for clock in product((1,2),repeat=n-1):
                whole=Z(cap,clock)
                for cut in range(1,n):
                    left=Z(cap[:cut],clock[:cut-1]);right=Z(cap[cut:],clock[cut:])
                    zero=Z(cap[:cut],clock[:cut-1],True)
                    assert (1-2*t)*left*right<=zero*right<=whole<=left*right
                    cases+=1
    print('exact nonuniform ternary cut, mass and repair comparisons:',cases)

def binary():
    # Certificate at fixed S; using each result as an upper-span hypothesis
    # also proves a rigorous staircase for every actual smaller span.
    # s<=B+1/m, u>=max(0,B-1+c)-1/m-2e-9. Charge a collective grid
    # error <2/m+2e-9. Min integer m>2^14 inherited.
    assert F(1,3*CUT)*F(3,2) < F(2,10**9)
    th_low,th_hi=log_interval(3)
    assert th_low>=THETA
    points=[('1.43','.2466','.0848'),('1.45','.2233','.0819'),
            ('1.48','.1956','.0783'),('1.50','.1805','.0762'),
            ('1.53','.1617','.0735'),('1.55','.1511','.0720'),
            ('1.58','.1375','.0699'),('1.60','.1343','.0694'),
            ('1.65','.1304','.0691'),('1.70','.1270','.0687'),
            ('1.75','.1238','.0684'),('1.80','.1209','.0681'),
            ('1.85','.1182','.0678'),('1.90','.1157','.0675'),
            ('1.95','.1133','.0672'),('2','.1112','.0670')]
    print('single-time binary pair pressure, S, t, density lower, rate upper, surplus millionths per site')
    for s,t,A in points:
        B,z,A=F(s)-1,F(t),F(A)
        left,right=log_interval(1+z)
        correction=2*left-log_interval(1+z+z*z)[1]
        u=max(F(0),B+1-th_hi)
        rate=B*right-u*correction+A*log_interval(1/z)[1]+F(2,16384)+F(2,10**9)
        assert rate<BUDGET and F(0)<correction<1
        print(B+1,z,A,up(rate,10**7),int((BUDGET-rate)*1000000))

if __name__=='__main__':
    exact_geo_bridge()
    factor_audit()
    repair_audit()
    binary()
