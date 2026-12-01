"""Exact intersection of the reduced-lap recovery and full-period entropy bounds."""
from fractions import Fraction as Q
from geometry9 import restrict, gains, TH, H, PM
from entropy9 import log2_bounds, costs

def charges(beta):
    lo,hi=log2_bounds(Q(3))
    a=2*lo-3; A=2*hi-3
    c=2-hi; C=2-lo
    if beta>C:
        f1=beta-C;f2=a-beta+c
        assert 0<f1 and beta-c<a and 2*A<min(beta,c)
    else:
        assert a<beta<min(c,2*a)
        f1=0;f2=beta-A
    values={h: beta*h for h in H[1:]}
    for r,n,t in [(3,7,Q('.93265')),(4,13,Q('.96232'))]:
        d1=costs(n,t,3,4)[1];d2=max(0,costs(n,t,9,8)[1])
        values[H[r]]-=f1*d1+f2*d2
    return values

def possible(beta,gamma,integer=False,display=False):
    C=charges(beta)
    assert TH<=log2_bounds(Q(3))[0]
    for lo,hi in zip(map(Q,[1,2,3,4,5]),map(Q,[2,3,4,5,PM])):
        # Coordinates are p=log_m max(m,X), v=log_m(g).
        poly=[(lo,Q(0)),(hi,Q(0)),(hi,Q(1)),(lo,Q(1))]
        if integer: poly=restrict(poly,0,1,0)
        for c,a,b,h in gains(lo,hi):
            cost=C[h]
            # Contrary hypothesis log_m b <= gamma*(1+v); V loses at most moment cost.
            poly=restrict(poly,TH*a-cost,TH*b-gamma*cost,gamma*cost-TH*c)
        if display:
            print('p range',lo,hi,'remaining vertices',len(poly))
        if poly:return True
    return False

def main():
    # These decimals are converted from strings and never used as floating point.
    for b in ['0.4288','0.4289','0.429','0.4291','0.4292','0.4293','0.43']:
        print('integer beta',b,'contradiction?',not possible(Q(b),Q(0),True))
    for g in ['1.3235','1.3238','1.324','1.3241','1.325','1.326']:
        print('denominator exponent',g,'contradiction?',not possible(Q(1,3),Q(g)))
if __name__=='__main__': main()
