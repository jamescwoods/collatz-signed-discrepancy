"""Upward rational pair entropy charges. No numerical logs in the price certificate."""
from fractions import Fraction as F
from bisect import bisect_left
from functools import lru_cache
from pathlib import Path
import common as c
import os
def logup(z):
    z=F(z);e=z.numerator.bit_length()-z.denominator.bit_length()
    v=z/F(2)**e
    if v<1:e-=1;v*=2
    return 1024*e+bisect_left(c.w.thresholds(),c.ceil(v*(1<<40)))
def table(T,path):
    hh=[row[0] for row in c.spectra(T)]
    rho=[F(i,32) for i in range(32)]+[1-F(1,2**i) for i in range(6,16)]
    with open(path,'w') as out:
        for u in range(1,11):
            for d in range(2*u,3*u+1):
                a,b=7**u,2**d
                bounds=[((-(-logup(a*a+b*b+2*a*b*r)//2)),(-(-logup(1-r*r)//2))) for r in rho]
                for i,h in enumerate(hh[1:],1):
                    # Every nonzero order uses the covariance-derived singleton bound.
                    v=min(max(l,h+j) for l,j in bounds)
                    if v<min(h,logup(a+b)):out.write(f'{u} {d} {i} {v}\n')
    os.environ['PAIR7']=str(Path(path).resolve())
