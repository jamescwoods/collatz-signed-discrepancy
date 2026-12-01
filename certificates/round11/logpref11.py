"""Largest homogeneous prefactor by a directed finite approximation bridge."""
from fractions import Fraction as F
from pathlib import Path
import sys
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent/'round7'))
from cf7 import log_interval

def starter():
    bits=112
    lo2,hi2=log_interval(3,bits)
    lo3,hi3=log_interval(2,bits)
    logc=2*hi2-lo3           # upper on ln(4/3), scaled by 2^bits
    assert 0<lo2<hi2<lo3<hi3<2*lo2 and logc*2<lo2 and lo3-hi2>logc
    low_gap=1<<bits
    for m in range(2,2**14):
        L=m*lo3//hi2;U=m*hi3//lo2
        assert L==U
        dist=min(m*lo3-L*hi2,(L+1)*lo2-m*hi3)
        assert dist>0 and m**4*dist>logc
        low_gap=min(low_gap,m**4*dist-logc)
    print('m=1 unique minimum at k=2; strict quartic test m=2..16383, positive integer gap >=',low_gap,'/ 2^112')
    return True

def cf_check(f,cur):
    for line in f.read_text().splitlines():
        row=line.replace(',',' ').split()
        if not row or not row[0].isdigit():continue
        j,u,qbits=map(int,row[:3])
        assert j==cur and j<u and qbits<=4*j
        cur=u
    return cur

def run(cf=None):
    starter()
    stop=cf_check(BASE.parent/'round7'/'cf7.out',14)
    assert stop==262144
    if cf is None:cf=BASE/'cfbridge11.out'
    stop=cf_check(Path(cf),stop);assert stop>=2**22
    # Psi rows, auxiliary profile degree, loss K and upper mu (billionths).
    rows=[
        (2628,4120999134),(3003,4117397822),(3851,4115599064),
        (5082,4114700160),(7200,4114400595),(8262,4114250826),
        (3832,4120824463),(4205,4117223747),(5052,4115425287),
        (6284,4114526531),(8401,4114227016),(9463,4114077271)]
    K,mu=min(rows,key=lambda z:F(z[0],stop)+F(z[1],10**9))
    # Use lpref constant ln(4/3)<1 so target = found upper mu + K/stop.
    sharp=F(mu,10**9)+F(K,stop)
    best=(sharp*10**6).__ceil__()
    print('bridge stop j, optimal available K,row exponent and ceiling exponent (millionths):',stop,K,mu,best)
    for num in (4115000,4114500,4114400,4114360,4114359):
        mu1=F(num,10**6)
        margin=(mu1-F(mu,10**9))*stop-K
        print('target',num,'tail margin bits floor',margin.__floor__())
    if stop>=2**25:
        assert best<=4114360
    return best
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else None)
