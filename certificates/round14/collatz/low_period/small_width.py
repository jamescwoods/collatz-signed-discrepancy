from pathlib import Path
from fractions import Fraction as Q
from math import gcd
from three_inherited import log2
def main():
    theta_lo,theta_hi=log2(Q(3))
    candidates=0;strong=0;record=None;CFCUT=20
    scale=1<<70
    lower=theta_lo.numerator*scale//theta_lo.denominator
    upper=-(-theta_hi.numerator*scale//theta_hi.denominator)
    assert upper-lower<=2
    # ln 2 > 69/100 by the atanh((2-1)/(2+1)) series.
    assert 2*(Q(1,3)+Q(1,81))>Q(69,100)
    candidates=0; record=None
    for m in range(1<<14,1<<CFCUT):
        k=1+m*lower//scale
        assert (k-1)*scale<=m*lower and m*upper<k*scale
        # All larger k have k-m*theta>1, hence force x_min < m.
        if gcd(k,m)!=1:continue
        gap_times_scale=k*scale-m*upper
        # x_min <= m/(3*ln(2)*(k-m*theta)).
        if 100*m*scale <=285820186*207*gap_times_scale:continue
        candidates+=1
        # 2^(1+beta)<3 for beta<=.44. Thus x_max< 100*m*scale/(69*gap).
        ell=0;expr=2*69*gap_times_scale
        while expr<=100*m*scale:expr*=3;ell+=1
        # Even if rank zero is allowed, excess <=1/m; pay ≤1/16 bit.
        assert 16*(ell+1)<m
        # 2(ell+1) boundaries: clock wrap endpoints are cyclic 0 and shifted
        # 0; the possibly eligible arc includes 0 and ends floor(beta*m)+1.
        # Integer comparison with +1/16 rounding.
        if not ((2*(ell+1))**200<< (88*(ell+1)+13) < m**200):
            strong+=1
            # r_{j+1} = r_j - k mod m; recent mark restrictions at times -t.
            offsets=[t*k%m for t in range(ell+1)];h=(44*m)//100+1
            cuts=sorted({0,m}|{(-u)%m for u in offsets}|{(h-u)%m for u in offsets})
            # Let e=0 or 1 at eligible ranks, including rank zero for safety.
            assert any(b-a>(1<<sum((a+u)%m<h for u in offsets)) for a,b in zip(cuts,cuts[1:]))


        if record is None or ell>record[0]:record=(ell,m,k)
    print('individual rows at beta<=.44:',candidates,strong,record)
    assert 2**144<3**100
    root=Path(__file__).parent;last=20
    for line in (root/'short-band-data.txt').read_text().splitlines()[1:]:
        if not line[0].isdigit():continue
        j,u,_,ell,_=line.split(',');j,u,ell=map(int,(j,u,ell))
        if j<20:continue
        assert j==last
        assert 16*(ell+1)<1<<j
        # Ceil-to-eligible correction <=1/16, pay an extra 0.0025.
        assert (2*(ell+1))**400<<(176*(ell+1)+25)<1<<(400*j)
        last=u
    assert last==262144
    for line in (root/'long-band-data.txt').read_text().splitlines()[1:]:
        j,u,Qbits,ell,_=map(int,line.split());assert j==last
        assert ell==((u+Qbits+3)*50+78)//79
        assert (44*(ell+1)+99)//100+(3*(ell+1)).bit_length()+4<j
        last=u
    assert last==2**25
    print('banked directed CF fraction/height witnesses support span 1.440 through log2(m)=',last)
if __name__=='__main__':main()
