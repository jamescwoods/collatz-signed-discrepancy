"""Complete the homogeneous linear form down to m=1 with the regenerated CF rows."""
from pathlib import Path
import sys
BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/'round7'))
from cf7 import Approximation
a=Approximation(110)
p,q=a.solve(14)
assert q.bit_length()+2<73
print('1 <= m < 2^14: p,q,qbits',p,q,q.bit_length())
last=14
slacks=[]
for row in (BASE/'round7'/'cf7.out').read_text().splitlines():
    if not row or not row[0].isdigit():continue
    j,u,bits,_,_=row.split(',');j,u,bits=map(int,(j,u,bits))
    assert j==last and u>j
    slack=73+4*j-bits-2
    assert slack>=1
    slacks.append(slack);last=u
assert last==262144
print('reused certified CF rows',len(slacks),'minimum binary slack',min(slacks))
