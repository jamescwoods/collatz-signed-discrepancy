"""Exact integer autocorrelations by carry-free base-256 packing."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import math
def ceil(x):return -(-x.numerator//x.denominator)
def ac(P):
    a=max(map(abs,P));n=len(P)
    width=(int(4*n*a*a).bit_length()+7)//8
    def pack(V):return int.from_bytes(b''.join((x+a).to_bytes(width,'little') for x in V),'little')
    conv=(pack(P)*pack(P[::-1])).to_bytes(width*(2*n-1),'little')
    cs=[0]
    for v in P:cs.append(cs[-1]+v)
    return [int.from_bytes(conv[(n+i-1)*width:(n+i)*width],'little')-a*(cs[n-i]+cs[-1]-cs[i])-a*a*(n-i) for i in range(n)]
