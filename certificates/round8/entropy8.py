"""Exact upper-width bonus using the effective homogeneous height cap 8.79.
Run beside height_slab8.py, with round7/cf7.out in the sibling directory.
"""
from fractions import Fraction as F
from pathlib import Path
import height_slab8 as bounds


def run():
    bounds.BETA = F(337,1000) + F(1,2**40)
    bounds.constants()
    weights = bounds.weights()
    rows = [(r,0,F(r+2),2*r+3,False) for r in range(1,6)]
    rows.append((6,0,F('7.40'),0,False))
    rows.extend((7,p,p,15,True) for p in (F('7.40'),F(8)))
    rows.append((7,0,F('8.52'),0,False))
    rows.extend((8,p,p,0,True) for p in (F('8.52'),F('8.79')))
    print("level, partial lower power, upper power, prefactor bits, partial?, margin bits")
    margins=[]
    for r,low,high,c,partial in rows:
        margin,unused=bounds.row(r,low,high,c,partial,weights)
        assert margin>0
        print(r,low,high,c,partial,margin.__floor__())
        margins.append(margin)
    assert min(margins)>=1341
    # Extra eligible rank zero is included for every arbitrary-gcd lap.
    # Round 7 finite CF certificate is used only for its approximation bounds.
    path = Path(__file__).resolve().parent.parent/'round7'/'cf7.out'
    if not path.exists(): # flattened zip distribution
        path = Path(__file__).resolve().parent/'cf7.out'
    count=0
    for s in path.read_text().splitlines():
        if not s[:1].isdigit():continue
        j,u,qbits,l,unused=s.split(',')
        j,u,l=map(int,(j,u,l))
        if j<36:
            A,B=7,20
            assert F(337,1000)+F(1,2**j) < F(A,B)
        else:
            A,B=1,2
            assert F(337,1000)+F(1,2**j)<F(A,B)
        assert (3*(l+1))**B * 2**(A*(l+1)) < 2**(B*j)
        count+=1
    assert count==108
    print('All',count,'finite-period slab inequalities verified.')
if __name__=='__main__':run()
