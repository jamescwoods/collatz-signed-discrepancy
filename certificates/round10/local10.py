"""Check the two-sum separation bound on successive temporal ranks of a convergent."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'round9'))
from entropy9 import log2_bounds
from energy_counts import dyadic, SCALE

def safe_length(m):
    h=0
    while h+1<m and 3**(h+1)*(16*(h+1)+2)<m*m:
        h+=1
    return h

def run():
    lower,upper=log2_bounds(Fraction(3))
    for m in (*range(2,1100),15601):
        for k in range(int(lower*m),int(upper*m)+2):
            if gcd(m,k)>1 or max(abs(k-m*lower),abs(k-m*upper))*m>1:continue
            h=safe_length(m)
            if h<1:continue
            f=dyadic(m)
            pairs=list(combinations_with_replacement(range(h+1),2))
            min_gap=2*SCALE
            for start in range(m):
                ranks=[(start+t*k)%m for t in range(h+1)]
                ints=[(1<<((start+t*k)//m))*3**(h-t) for t in range(h+1)]
                model_sums={ints[i]+ints[j] for i,j in pairs}
                assert len(model_sums)==len(pairs)
                sums=sorted(f[ranks[i]]+f[ranks[j]] for i,j in pairs)
                gap=min(y-x for x,y in zip(sums,sums[1:]))-2
                assert gap*m*m>SCALE
                min_gap=min(gap,min_gap)
            print('m,k,h,starting ranks,minimum scaled gap (lower integer)',m,k,h,m,min_gap*m*m//SCALE)
            if m==15601:
                witness=(6071,14084,7707,11937)
                times=sorted(t*pow(k,-1,m)%m for t in witness)
                gaps=[(b-a)%m for a,b in zip(times,times[1:]+times[:1])]
                diameter=m-max(gaps)
                i,j,u,v=witness
                assert (abs(f[i]+f[j]-f[u]-f[v])+2)*m*m<SCALE and diameter>h
                print('m=15601 nonpermutation witness, shortest containing temporal arc',witness,diameter)
if __name__=='__main__':run()
