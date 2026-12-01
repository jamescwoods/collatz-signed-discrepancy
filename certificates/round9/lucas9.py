"""Predict and audit the exact parity of the symmetric integral triple."""
from math import comb
from symmetric_audit9 import scaled_integrals, multiply

def main():
    # x(x) is replaced by 8X; clear exactly seven powers in the six factors.
    roots=(28,42,30,40,35,35)
    pol=[1]
    for a in roots: pol=multiply(pol,[-a,8])
    assert all(x%128==0 for x in pol)
    assert [x//128%2 for x in pol]==[1,1,0,0,0,0,0]
    for n in range(1,1000,2):
        h=1<<((2*n).bit_length()-1)
        parity=comb(n,2*n-h)%2
        assert parity==int(n==h-1)
        if n<100 or n in (127,193,255):
            vals,L=scaled_integrals(n)
            assert all(v.denominator==1 for v in vals)
            assert [v.numerator%2 for v in vals]==[0,parity,parity]
    print('500 exact Lucas checks, 53 expanded odd-n triples; both rational parts odd exactly at n+1 a power of 2.')
    print('F(8X)/128 mod 2 = 1+X. Guaranteed symmetric cancellation d_n = 2 outside odd Mersenne indices, 1 otherwise.')
if __name__=='__main__':main()
