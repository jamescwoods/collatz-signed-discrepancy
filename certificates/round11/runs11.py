"""Rank-interval estimate for multiplier five. All finite inequalities are rational."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd

def count_cells(m,k,e,l):
    def d(r):
        s=(r-k)%m
        return (k+s-r)//m+e[s]-e[r]
    cuts=sum(e[r]!=e[(r-1)%m] for r in range(m))
    n=len({tuple(d((r-t*k)%m) for t in range(l)) for r in range(m)})
    assert n<=(cuts+1)*(l+1)
    return n

def run():
    J=262144
    # upper bound X<2^16791 * m^15.5902, for span<=2
    assert 2**2321 < 5**1000 and F(155902,10000)+F(16791,J)<F(15655,1000)
    assert F(15655,2321)+F(2,J)<F(6746,1000)
    # 1 < m/(13.6*j) * (13.6/6.746 - 2) once j>=J
    assert (1<<J)*(F(136,10)/F(6746,1000)-2)>F(136,10)*J
    counts=0
    for m in range(2,14):
        k=(5**m).bit_length()
        if gcd(k,m)!=1:continue
        for mask in range(1<<(m-1)):
            e=[0]+[(mask>>(i-1))&1 for i in range(1,m)]
            for l in (1,2,3,5):
                count_cells(m,k,e,l);counts+=1
    for word in ((1,4),(1,3,3)):
        m=len(word);k=sum(word);S=0;h=[]
        for j,v in enumerate(word):h.append(m*S-k*j);S+=v
        h=[v-min(h) for v in h]; e=[0]*m
        for v in h:e[v%m]=v//m
        assert e[0]==0 and sum(x>y for x,y in zip(e,e[-1:]+e[:-1]))==1
    print('q=5 bounds: height exponent <15.655; ell+1 <6.746 log2(m); run divisor 13.6')
    print('exact rotation/word-count comparisons',counts,'both survivor masks have one interval')
if __name__=='__main__':run()
