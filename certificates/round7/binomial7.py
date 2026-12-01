"""A trimmed finite-interval binary mask whose three-level mark entropy exceeds Bin(7,1/2)."""
from fractions import Fraction as Q
from math import comb
from collections import Counter
from itertools import product
from asym7 import log2_bounds

def entropy_bracket(counts):
    s=sum(counts)
    lo=hi=Q(0)
    for x in counts:
        if x:
            low,up=log2_bounds(Q(s,x));lo+=Q(x,s)*low;hi+=Q(x,s)*up
    return lo,hi
def law(D):
    mask=[0,0,1,0,1,1]
    # Each level uses its own independent base rank. Place the mask on
    # [0,2D+5999] and make each base rank uniform on [0,5999].
    # All sites looked up are in the finite interval. Period 6 is a property
    # of this particular input, not a torus convention in the variance proof.
    if D is None:
        lag=[1]*6
    else:
        assert D%6==0
        lag=[D//6-1]+[D//6]*5
    # After adding the base shifts to J, its residue is still independent and uniform.
    v0=Counter(mask);v1=Counter();v2=Counter()
    at=lambda x:mask[x%6]
    for j,a in product(range(6),repeat=2):
        v1[at(j+a)-at(j)]+=lag[a]
        for b in range(6):
            v2[at(j+a+b)-at(j+a)-at(j+b)+at(j)]+=lag[a]*lag[b]
    out=Counter()
    for (x,n),(y,m),(z,k) in product(v0.items(),v1.items(),v2.items()):
        out[x+y+z]+=n*m*k
    return [out[x] for x in range(-3,5)]
def main():
    independent=entropy_bracket([comb(7,k) for k in range(8)])
    assert independent[1]<Q("2.446640")
    for D in (6000,None):
        c=law(D);e=entropy_bracket(c)
        assert e[0]>Q("2.44772")
        print(D,'entropy',round(float(e[0]),9),'binomial upper 2.446640')
    inf=law(None)
    assert [Q(x,sum(inf)) for x in inf]==[Q(x,1728) for x in (17,91,273,483,483,273,91,17)]
    print('limit distribution over -3 through 4: (17,91,273,483,483,273,91,17)/1728')
if __name__=="__main__":main()
