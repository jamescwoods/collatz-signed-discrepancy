"""Symmetric endpoint prime-power filter and two all-period homogeneous refinements.
Standard library. The preceding round's independent Fraction primitive is the oracle.
"""
from fractions import Fraction as F
from math import comb, gcd, isqrt, lcm
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'round9'))
from symmetric_audit9 import scaled_integrals
from entropy9 import log2_bounds

def isprime(k):
    return k >= 2 and all(k % d for d in range(2, isqrt(k)+1))

def valuation(a,p):
    assert a
    v=0
    while a%p==0:
        v+=1
        a//=p
    return v

def polyproduct(a,b,N,mod):
    out=[0]*(N+1)
    for i,ai in enumerate(a):
        if ai:
            for j in range(min(len(b),N-i+1)):
                out[i+j]+=ai*b[j]
    return [v%mod for v in out]

def powerlinear(a,b,n,N,mod):
    return [comb(n,j)*pow(a,n-j,mod)*pow(b,j,mod)%mod for j in range(min(n,N)+1)]

def divided_coefficients(n,mod):
    """q_d at infinity and a_(h+1) at zero by series, without the exact primitive."""
    N=2*n
    at_infinity=polyproduct(powerlinear(1,-25,n,n,mod),powerlinear(1,-49,n,n,mod),n,mod)
    at_infinity=polyproduct(at_infinity,[comb(2*n+j,j)*pow(1225,j,mod)%mod for j in range(n+1)],n,mod)
    poly={2*n-2-2*j:(-at_infinity[j])%mod for j in range(n)}
    zero=[1]
    for c,mult in ((28,1),(42,1),(30,1),(40,1),(35,2)):
        zero=polyproduct(zero,powerlinear(-c,1,mult*n,N,mod),N,mod)
    inv=pow(70,-1,mod)
    zero=polyproduct(zero,[comb(2*n+j,j)*pow(inv,2*n+1+j,mod)%mod for j in range(N+1)],N,mod)
    pole={h:zero[2*n-h] for h in range(2*n+1)}
    return poly,pole

def modpair(n,p,t):
    """Scaled primitive independently at U=5,7 (the two cumulative endpoints)."""
    L=lcm(*range(1,2*n+1))
    a=valuation(L,p)
    assert 1<=t<=a and p>7
    mod=p**t
    poly,pole=divided_coefficients(n,mod)
    result=[]
    for U in (5,7):
        total=0
        for h in range(1,2*n+1):
            v=valuation(h,p)
            if a-v>=t:continue
            # All other factors in the primitive term h are p-integral.
            q=poly.get(h-1,0)*pow(U,h,mod)
            c=pole[h]*(pow(35-U,-h,mod)-pow(35+U,-h,mod))
            total+=(L//h)*(q+c)
        result.append(70*2**n*total%mod)
    return result

def small_test():
    cases=high=0; main_band=[]
    for n in range(1,82,2):
        V,L=scaled_integrals(n)
        Q,J1,J2=[int(x) for x in V]
        assert all(x.denominator==1 for x in V)
        gg=gcd(Q,J1,J2)
        for p in range(11,2*n+1):
            if not isprime(p):continue
            a=valuation(L,p)
            for t in range(1,a+1):
                cases+=1;high+=int(t>1)
                res=modpair(n,p,t);P=p**t
                assert Q%P==0 and res==[J1%P,(J1+J2)%P]
                assert (not any(res))==(gg%P==0)
            if n<p:
                B,A=divided_coefficients(n,p)
                two=(B.get(p-1,0)%p==0 and A[p]%p==0)
                assert two==(gg%p==0)
                if two:main_band.append((n,p))
                if p==2*n-1:assert B[p-1]==p-1 and not two
            r=n%p; s=2*r%p
            assert 4*r+s+(p-1-s)==4*r+p-1>=s
    print('symmetric denominator tests p>7:',cases,'including p^t for t>1:',high)
    print('p in (n,2n], vanishing at both endpoints for all odd n<=81:',main_band)
    assert (21,23) in main_band and (77,103) in main_band

def logarithm_bounds(z):
    """Positive series with rational remainder, absolute natural logarithm for z>=1."""
    w=(z-1)/(z+1)
    t=w
    total=0
    for j in range(100):
        total+=2*t/(2*j+1)
        t*=w*w
    return total,total+2*t/(201*(1-w*w))

def verify_form(L0,eps,bits,mu):
    # psi(2n) <= 2(1+g)n + A*sqrt(n) <= (2(1+g)+eps)n + A^2/(4eps).
    g=F('0.0000000193378')
    rs=F('1.42620')
    assert logarithm_bounds(L0)[0] > 2*(1+g)+eps
    assert bits*logarithm_bounds(F(2))[0] > rs**2/(2*eps)
    hi=F('0.00397448');lo=F('0.00397447'); B=F(8102)
    # Explicit analytic constants with significantly smaller denominators.
    scale=10**7
    def down(x): return F((scale*x).__floor__(),scale)
    def up(x): return F((scale*x).__ceil__(),scale)
    h=down(-log2_bounds(2*L0*hi)[1])
    j=up(log2_bounds(2*L0*B)[1]);s=up(log2_bounds(B/lo)[1])
    assert max(j/h,s/h-1)<mu
    # n < (1+bits+log2(m))/h +2. Balanced/zero-integer cases handled separately.
    K=max((F(2)+bits+2*j+(bits+1)*j/h).__ceil__(),
          (F(25)+2*s+(bits+1)*s/h).__ceil__())
    print('mu',mu,'LCM prefactor bits',bits,'h,j,s',h,j,s,'all-m form prefactor bits',K)
    return K

def upper_edge():
    # Coefficients of G_d(4z) by its logarithmic derivative, exactly in Z.
    tests=0
    for d in range(1,44,2):
        N=(d-1)//2
        coef=[1]
        for j in range(1,N+1):
            terms=sum(((2*d+2)*4900**i-d*(100**i+196**i))*coef[j-i]
                      for i in range(1,j+1))
            assert terms%(2*j)==0
            coef.append(terms//(2*j))
        assert all(x>0 for x in coef) and coef[-1]<200**d
        for p in range(max(d+2,11),199):
            if not isprime(p) or (p+d)%4!=2:continue
            n=(p+d)//2
            polynomial,_=divided_coefficients(n,p)
            assert (pow(4,N,p)*polynomial.get(p-1,0)+coef[-1])%p==0
            tests+=1
    # A genuine nontrivial d=3 example in the exclusion corridor: 4*B_3=19156.
    d,p=3,8000009
    while not (p%4==3 and isprime(p)):p+=1
    assert p>200**d
    print('upper-edge positive integer residue checks:',tests,'first tested d=3 prime beyond 200^3:',p)

def main():
    small_test()
    upper_edge()
    assert verify_form(F('7.38928'),F('0.00002995'),49100,F(33,8))<252000
    assert verify_form(F('7.38913'),F('0.0000098'),150000,F('4.12496'))<770000
    # The full-normalizer fixed analytic inputs alone do not reach 4.116201, even
    # if L^(1/n) is replaced by the ideal limiting value exp(2).
    assert logarithm_bounds(F('7.38905'))[1]<2
    h=-log2_bounds(2*F('7.38905')*F('0.00397448'))[0]
    j=log2_bounds(2*F('7.38905')*8102)[0]
    assert j/h>F('4.1249')>F('4.116201')
    print('round-9 single-integral majorants at ideal lcm growth: exponent > 4.1249')
if __name__=='__main__':
    main()
