"""Finite, two-sided-height certificate on the negative side. No uncapped orbital loops."""
from fractions import Fraction as F
from math import gcd
from pathlib import Path
from functools import lru_cache
H=1500000000
HERE=Path(__file__).resolve().parent

def theta_bounds():
    """Return dyadics bracketing log_2(3) via the atanh series."""
    def log(c):
        tail=F(2,c**141*141)/(1-F(1,c*c))
        t=2*sum(F(1,(2*i+1)*c**(2*i+1)) for i in range(70))
        return t,t+tail
    a,b=log(2);c,d=log(3)
    assert c>F(693,1000)
    assert (3-F(1,H))*c>F(207,100)
    sc=1<<72
    return (a/d*sc).__floor__(),(b/c*sc).__ceil__(),sc

def small_bound():
    p=1
    record=(0,0,0)
    for m in range(1,1<<14):
        p*=3;k=p.bit_length()-1
        row=m*p//(3*(p-(1<<k)))
        if row>record[0]:record=(row,m,k)
    assert record==(212968215,16266,25781)
    # reduced m=2: k=3.  sqrt(8)<17/6, so x_min<6; replay x=1,3,5.
    assert 8*36<17**2
    return record

def checkwidth(m,k,ell):
    """Criterion uses 11/25 = .44. A second path tests each cell for the exceptional rows."""
    n=ell+1
    assert 16*n<m
    if (2*n)**400 << (176*n+25) < m**400:
        return False
    s=k%m;h=11*m//25+1
    cuts=sorted({0,m} | {(-j*s)%m for j in range(n)} |
                {(h-j*s)%m for j in range(n)})
    assert any(b-a>1<<sum((a+j*s)%m<h for j in range(n)) for a,b in zip(cuts,cuts[1:])),(m,k,ell)
    return True

@lru_cache(maxsize=None)
def log2_dyad(x): 
    # Reduced mantissa, positive atanh series and explicit geometric tail.
    x=F(x);k=x.numerator.bit_length()-x.denominator.bit_length()
    k-=int(x<F(2)**k);u=x/F(2)**k;r=(u-1)/(u+1)
    def lg(r):
        lo=2*sum(r**(2*i+1)/(2*i+1) for i in range(15))
        return lo,lo+2*r**31/(31*(1-r*r))
    l,u=lg(r);a,b=lg(F(1,3))
    return (int((k+l/b)*10**6)//1-1,int((k+u/a)*10**6)//1+1)

def budgets(jlow,ell,individual):
    n=ell+2
    zm=log2_dyad(jlow)[0] if individual else jlow*10**6
    upper=log2_dyad(n+66)[1]
    return zm-upper-800000-320000*n-1000000,zm-upper-1082000-314000*n-1000000

def main():
    rec=small_bound()
    lo,hi,z=theta_bounds();hist=0; strong=0;maxell=(0,0,0);wide=(10**60,0);narr=wide
    print('reduced m<16384 minimum cap and record exponents',rec)
    for m in range(1<<14,1<<20):
        k=lo*m//z
        assert k*z<lo*m<=hi*m<(k+1)*z
        if gcd(k,m)>1:continue
        gaplo=m*lo-k*z
        if 100*m*z<=207*H*gaplo: continue
        hist+=1
        ell=0;c=2*69*gaplo
        while c<=100*m*z:c*=3;ell+=1
        maxell=max(maxell,(ell,m,k))
        strong+=checkwidth(m,k,ell)
        a,b=budgets(m,ell,True)
        narr=min(narr,(a,m));wide=min(wide,(b,m))
    print('individual candidate rows, exceptional width cells, (max ell,m,k)',hist,strong,maxell)
    print('individual 0.32 / 0.314 budget min millionths and affected m',narr,wide)
    assert min(narr[0],wide[0])>0
    last=20; bands=0;narr=(10**60,0);wide=narr
    for line in (HERE/'short-band-data.txt').read_text().splitlines():
        if not line or not line[0].isdigit():continue
        j,u,qbits,ell,_=line.split(',');j,u,qbits,ell=map(int,(j,u,qbits,ell))
        if j<20:continue
        assert j==last and 16*(ell+1)<1<<j
        # exact 2*3^ell>8*2^u*q checked in cf7.py even at short slabs
        assert ((2*(ell+1))**400 << (176*(ell+1)+25))<1<<(400*j)
        a,b=budgets(j,ell,False)
        narr=min(narr,(a,j));wide=min(wide,(b,j))
        last=u;bands+=1
    print('medium bands, end log2(m), min 0.32 / 0.314 millionths and bands',bands,last,narr,wide)
    assert last==262144 and min(narr[0],wide[0])>0
    margin=10**12;cnt=0
    for line in (HERE/'long-band-data.txt').read_text().splitlines()[1:]:
        j,u,qbits,ell,_=map(int,line.split())
        assert j==last and ell==((u+qbits+3)*50+78)//79
        assert 2**79<3**50
        assert 16*(ell+1)<1<<j
        cost=(44*(ell+1)+99)//100+(3*(ell+1)).bit_length()+4
        margin=min(margin,j-cost);cnt+=1;last=u
    assert last==1<<25 and margin>0
    print('long absolute-CF bands, end log2(m), minimum width information margin bits',cnt,last,margin)
if __name__=='__main__':main()
