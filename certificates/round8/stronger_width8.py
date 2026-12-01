"""Optional unconditional refinement of the 4/3 entropy certificate to 3343/2500.
Combine with same reduced-period Padé result, sieve and full CF generator.
"""
from fractions import Fraction as Q
from pathlib import Path
import height_slab8 as h

NUM,DEN=843,2500

def main():
    assert 1+Q(NUM,DEN)==Q(3343,2500)>Q(4,3)
    h.constants(); w=h.weights(); h.BETA=Q(NUM,DEN)+Q(1,2**40)
    rows=[(r,0,Q(r+2),2*r+3,False) for r in range(1,6)]
    rows.extend([(6,0,Q('7.40'),0,False)])
    rows.extend([(7,p,p,15,True) for p in [Q('7.40'),Q(8)]])
    rows.extend([(7,0,Q('8.519'),0,False)])
    rows.extend([(8,p,p,0,True) for p in [Q('8.519'),Q('8.79')]])
    print('levels,mode,partial lower power,upper power,log2 prefactor,margin in bits')
    gaps=[]
    for args in rows:
        gap,_=h.row(*args,w);assert gap>0
        print(*args,gap.__floor__());gaps.append(gap.__floor__())
    print('Worst lower bound on tail entropy gap:',min(gaps),'bits')
    # The original CF script verifies the integer approximations. These
    # independent comparisons supply only the needed strengthened mark count.
    # Use beta+1/12/(ell+1) at short period for the exceptional rank-zero bit.
    d=Path(__file__).resolve().parent
    options=[d/'cf7.out',d/'baseline'/'cf7.out',d.parent/'round7'/'cf7.out']
    f=next(f for f in options if f.exists())
    count=0;last=14
    for line in f.read_text().splitlines():
        s=line.split(',')
        if not s[0].isdigit():continue
        j,u,_,ell,_=s;j,u,ell=map(int,(j,u,ell))
        assert j==last and 12*(ell+1)<1<<j
        # For j>=36 we may certify the larger beta 7/16 to avoid enormous integers.
        a,b=(NUM,DEN) if j<36 else (7,16)
        assert 16*NUM<=7*DEN
        B=12*b; exponent=12*a*(ell+1)+b
        assert (3*(ell+1))**B<<exponent < 1<<(B*j)
        count+=1;last=u
    assert count==108 and last==262144
    print(count,'continued-fraction width checks passed.')
if __name__=='__main__':main()
