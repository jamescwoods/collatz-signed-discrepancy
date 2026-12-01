# Independent check of the simultaneous-integral estimate for K ln 2 - M ln 3 (my own code).
from fractions import Fraction as Fr
from math import lcm, gcd, comb
import mpmath as mp
mp.mp.dps = 80
def coeffs(n, d):
    c = [1]
    for root, mult in ((2, 6*n + d), (3, 7*n), (4, 4*n)):
        for _ in range(mult):
            c = [(c[i-1] if i > 0 else 0) - root*(c[i] if i < len(c) else 0) for i in range(len(c) + 1)]
    return c
print("(a) integrality, signs and size of the two integrals, exact arithmetic plus numerical quadrature")
for n in (1, 3, 5):
    for d in (0, 1):
        c = coeffs(n, d); assert len(c) == 17*n + d + 1
        L = lcm(*range(1, 10*n + 2))
        assert all(ci != 0 and (ci > 0) == ((17*n + d - i) % 2 == 0) for i, ci in enumerate(c))          # sign pattern
        assert all(c[i] % 12**(7*n - i) == 0 for i in range(7*n))                                        # endpoint denominators
        assert max(abs(i - 7*n) for i in range(len(c))) == 10*n + d                                      # exponents covered by L
        Q = L*c[7*n]; assert (Q > 0) == (d == 0)
        def J(a, b):
            return sum(Fr(L*ci, i - 7*n)*(Fr(b)**(i - 7*n) - Fr(a)**(i - 7*n)) for i, ci in enumerate(c) if i != 7*n)
        J23, J34 = J(2, 3), J(3, 4)
        assert J23.denominator == 1 and J34.denominator == 1
        f = lambda x: L*(x - 2)**(6*n + d)*(x - 3)**(7*n)*(x - 4)**(4*n)/x**(7*n + 1)
        if n <= 3:
            mp.mp.dps = 60 + 25*n
            I23q, I34q = mp.quad(f, [2, 3]), mp.quad(f, [3, 4])
            I23 = Q*mp.log(mp.mpf(3)/2) + int(J23); I34 = Q*mp.log(mp.mpf(4)/3) + int(J34)
            assert abs(I23 - I23q) < mp.mpf(10)**-25 and abs(I34 - I34q) < mp.mpf(10)**-25
        else:
            mp.mp.dps = 400
            I23 = Q*mp.log(mp.mpf(3)/2) + int(J23); I34 = Q*mp.log(mp.mpf(4)/3) + int(J34)
        assert I23 < 0 < I34 and max(abs(I23), abs(I34)) < mp.mpf(3)/17**n
        assert abs(Q) < 12 * 2**(47*n)
        # the combination for every (M, K) in the strip with the matching sign of Lambda, M <= 60
        cnt = 0
        for M in range(2, 61):
            if 17**n < 6*M: continue
            for K in range(M + 1, 2*M):
                lam_pos = (1 << K) > 3**M
                if lam_pos != (d == 1): continue
                v, u = K - M, 2*M - K
                integer = v*int(J34) - u*int(J23)
                lam = K*mp.log(2) - M*mp.log(3)
                assert integer >= 1 and Q*lam < 0 and abs(Q*lam) >= mp.mpf(1)/2 - mp.mpf(10)**-30
                assert abs(lam) > mp.mpf(2)**-129 * mp.mpf(M)**(-11.5)
                cnt += 1
        print("    n=%d d=%d: Q has %d bits, |I_23| = %s, |I_34| = %s (cap 3/17^n = %s); %d (M,K) pairs give integer part >= 1 and |Q Lambda| >= 1/2"
              % (n, d, abs(Q).bit_length(), mp.nstr(abs(I23), 4), mp.nstr(abs(I34), 4), mp.nstr(mp.mpf(3)/17**n, 4), cnt))
mp.mp.dps = 50
B = lambda x: abs(x - 2)**6*abs(x - 3)**7*abs(x - 4)**4/x**7
N = lambda x: 10*x**3 - 41*x**2 - 30*x + 168
r1 = mp.findroot(N, 2.36); r2 = mp.findroot(N, 3.67); r3 = mp.findroot(N, -1.9)
Bmax = max(B(r1), B(r2))
print("(b) stationary points of B: %s, %s (third root %s); B there: %s, %s" % (mp.nstr(r1, 10), mp.nstr(r2, 10), mp.nstr(r3, 6), mp.nstr(B(r1), 8), mp.nstr(B(r2), 8)))
# brute-force maximum on a fine grid as a cross-check
grid_max = max(B(mp.mpf(2) + mp.mpf(k)/20000) for k in range(0, 40001))
print("    grid maximum on [2,4]: %s ; 17 (17/6)^10 max B = %s ; 25 (2.727)^10 max B = %s (both must be < 1)" %
      (mp.nstr(grid_max, 8), mp.nstr(17*(mp.mpf(17)/6)**10*Bmax, 8), mp.nstr(25*mp.mpf('2.727')**10*Bmax, 8)))
print("(c) constants")
ok = lambda name, cond: print(("    ok   " if cond else "    FAIL ") + name)
ok("1.03883 < ln(17/6) = %s" % mp.nstr(mp.log(mp.mpf(17)/6), 8), mp.mpf('1.03883') < mp.log(mp.mpf(17)/6))
ok("(17/6)^10 4^6 5^7 6^4 / 2^7 < 2^47", Fr(17, 6)**10 * 4**6 * 5**7 * 6**4 / 2**7 < 2**47)
ok("2^94 < 17^23 (so 47/log2 17 < 23/2)", 2**94 < 17**23)
ok("24 * 2^94 * 6^(23/2) < 2^129", (24 * 2**94)**2 * 6**23 < 2**258)
ok("1 + 1.93378e-8 + 1.42620/500 = %s < ln(2.727) = %s" % (mp.nstr(1 + mp.mpf('1.93378e-8') + mp.mpf('1.42620')/500, 10), mp.nstr(mp.log(mp.mpf('2.727')), 10)),
   1 + mp.mpf('1.93378e-8') + mp.mpf('1.42620')/500 < mp.log(mp.mpf('2.727')))
ok("25^25000 < 6 * 2^131072 (so n > 25000 and 10n+1 > 250000)", 25**25000 < 6 * 2**131072)
c = Fr(2727, 1000)
ok("(2.727)^10 4^6 5^7 6^4 / 2^7 < 25^10", c**10 * 4**6 * 5**7 * 6**4 / 2**7 < 25**10)
ok("24 * 6^10 * 25^20 < 2^124", 24 * 6**10 * 25**20 < 2**124)
ok("(4/3) * 2^124 < 2^125", Fr(4, 3) * 2**124 < 2**125)
growth = mp.log(mp.mpf(c)**10 * 4**6 * 5**7 * 6**4 / 2**7)/mp.log(1/(mp.mpf(c)**10*Bmax))
print("    true exponent of this construction, log(coefficient growth)/log(1/error rate) = %s (claimed 10 with the rounded rate 25)" % mp.nstr(growth, 6))
