"""Check the scale-free, all-period homogeneous form using existing CF certificates."""
import csv
from fractions import Fraction as F
from pathlib import Path

base=F(2727,1000)
qbound=base**10*4**6*5**7*6**4/2**7
assert qbound**20 < 25**199
assert 24*6**10*25**20 < 2**124 and 124*20 < 131072
p=3
for m in range(2,1<<14):
    p*=3
    for k in [p.bit_length()-1,p.bit_length()]:
        assert m**10*abs((1<<k)-p)>max(1<<k,p)
root=Path(__file__).resolve().parent
rows=list(csv.reader((root/'cf7.out').open()))[1:-1]
jprev=14
for j,u,qbits,_,_ in rows:
    j,u,qbits=map(int,(j,u,qbits));assert j==jprev and qbits+2<=10*j;jprev=u
assert jprev>=131072
print('All 16382 small periods and',len(rows),'exact CF slabs certify |K ln2−M ln3|>M^(−10), both signs.')
print('Tail exponent 199/20 with constant 2^(-124) absorbs to exponent 10 at 2^131072.')
