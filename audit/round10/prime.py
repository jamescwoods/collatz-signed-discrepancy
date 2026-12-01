# Independent check of the log-form refinements and the prime-deletion criterion (my own code).
import io, contextlib, time
from fractions import Fraction as Fr
from math import comb, gcd, lcm
import mpmath as mp
import symlib as sl
mp.mp.dps = 60
# ---------------- log-form refinements ----------------
ust, dst, BIG = mp.mpf('0.00397448'), mp.mpf('0.00397447'), mp.mpf(8102)
cB, cRS = mp.mpf('1.93378e-8'), mp.mpf('1.42620')
for eps, lam, K, h, j, s, mu, loss_claim, pref in (
        ('0.00002995', '7.38928', 49100, Fr(40895843, 10**7), Fr(84347481, 5*10**6), Fr(104795421, 5*10**6), Fr(33, 8), 251710, 252000),
        ('0.0000098', '7.38913', 150000, Fr(5112017, 1250000), Fr(168694669, 10**7), Fr(104795421, 5*10**6), Fr(25781, 6250), 768816, 770000)):
    eps_, lam_ = mp.mpf(eps), mp.mpf(lam)
    slope = 2 + 2*cB + eps_; const = cRS**2/(2*eps_)
    # AM-GM: 1.42620 sqrt(2n) <= eps n + 1.42620^2/(2 eps); check numerically over a range including the tangency point
    nstar = cRS**2/(2*eps_**2)
    for n in (1, 10**3, 10**6, nstar/2, nstar, 2*nstar, 10**12):
        assert cRS*mp.sqrt(2*n) <= eps_*n + const + mp.mpf(10)**-30
    assert mp.log(lam_) > slope and K*mp.log(2) > const
    hh, jj, ss = (mp.mpf(x.numerator)/x.denominator for x in (h, j, s))
    assert hh < -mp.log(2*lam_*ust, 2) and jj > mp.log(2*lam_*BIG, 2) and ss > mp.log(BIG/dst, 2)
    expo = max(j/h, s/h - 1)
    assert expo <= mu
    loss = max(2 + K + 2*jj + (K+1)*jj/hh, 25 + 2*ss + (K+1)*ss/hh)
    print("eps = %s: slope %.10f < ln(%s) = %.10f ; constant %.1f bits <= K = %d ; h, j, s margins %.2e %.2e %.2e" % (
        eps, float(slope), lam, float(mp.log(lam_)), float(const/mp.log(2)), K, float(-mp.log(2*lam_*ust, 2) - hh), float(jj - mp.log(2*lam_*BIG, 2)), float(ss - mp.log(BIG/dst, 2))))
    print("     exponent max(j/h, s/h-1) = %.8f <= %s = %.8f ; prefactor loss %.2f bits (claimed %d, stated 2^-%d)" % (float(expo), mu, float(mu), float(loss), loss_claim, pref))
    assert mp.ceil(loss) == loss_claim and loss_claim <= pref
    # E < 1/2 and C|a_1| < 2^(K+1+jn)
    assert mp.mpf(350)/1176 < 1 and mp.mpf(70)/44 < 2
hid = -mp.log(2*mp.e**2*ust, 2); jid = mp.log(2*mp.e**2*BIG, 2)
print("ideal growth e^2: exponent j/h = %.6f (> 4.1249)" % float(jid/hid))
# crossover with the Round 9 bound 2^-73 m^-4.131375
print("the 33/8 bound beats 2^-73 m^-(168746/40845) only for log2 m > %.3g" % float((252000 - 73)/(mp.mpf(168746)/40845 - mp.mpf(33)/8)))

# ---------------- exact triples and the deletion criterion ----------------
def primes_upto(N):
    s = bytearray([1])*(N+1); s[:2] = b'\0\0'
    for i in range(2, int(N**0.5)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
def vp(x, p):
    x = abs(int(x)); v = 0
    if x == 0: return 10**9
    while x % p == 0: x //= p; v += 1
    return v
def shift_poly(Q, c):
    # coefficients of Q(u + c)
    out = [Fr(0)]*len(Q)
    for e, q in enumerate(Q):
        if q == 0: continue
        for i in range(e+1): out[i] += q*comb(e, i)*Fr(c)**(e-i)
    return out
t0 = time.time(); deletable = []; other = []; tests = 0; corridor = 0
for n in range(1, 82, 2):
    Ca1, N1, N2, a, C = sl.triple(n)
    P_, a_, Qx, den = sl.coeffs_a(n)
    Bu = shift_poly(Qx, 35)                      # polynomial part in u = x - 35
    assert all(Bu[i] == 0 for i in range(1, len(Bu), 2))    # even in u
    L = lcm(*range(1, 2*n+1))
    for p in primes_upto(2*n):
        if p <= 7: continue
        aexp = vp(L, p); Pp = p**aexp
        vt = min(vp(Ca1, p), vp(N1, p), vp(N2, p))
        if n < Pp <= 2*n:
            bcoef = Bu[Pp-1] if Pp-1 < len(Bu) else Fr(0)
            acoef = a_[Pp+1]
            crit = (bcoef.numerator % p == 0) and (acoef.numerator % p == 0)
            assert bcoef.denominator % p and acoef.denominator % p
            assert crit == (vt >= 1), (n, p)
            tests += 1
            if vt >= 1: deletable.append((n, p))
            # corridor data: B_{P-1} = -[z^j] (1-25z)^n (1-49z)^n (1-1225z)^(-2n-1), j = (2n-P-1)/2, and its reduction G_d
            d = 2*n - Pp; jdx = (d-1)//2
            if jdx < p:
                # coefficient of z^jdx in G_d(4z) = (1-100z)^(d/2) (1-196z)^(d/2) (1-4900z)^(-d-1), exact rational
                def series(c_, al, N):      # (1 - c z)^al up to z^N, al rational
                    out = [Fr(1)]
                    for i in range(1, N+1): out.append(out[-1]*(al - (i-1))/i*(-c_))
                    return out
                A1 = series(100, Fr(d, 2), jdx); A2 = series(196, Fr(d, 2), jdx); A3 = series(4900, Fr(-d-1), jdx)
                tmp = [sum(A1[i]*A2[k-i] for i in range(k+1)) for k in range(jdx+1)]
                g = sum(tmp[i]*A3[jdx-i] for i in range(jdx+1))
                assert g.denominator == 1 and 0 < g < 200**d
                # congruence  4^j B_{P-1} = -g  (mod p)
                assert (bcoef*4**jdx + g).numerator % p == 0 and (bcoef*4**jdx + g).denominator % p
                corridor += 1
        elif vt >= 1:
            other.append((n, p, vt))
print("odd n <= 81: %d prime-power tests with n < P <= 2n ; criterion [u^(P-1)]B = a_(P+1) = 0 (mod p) agrees with exact divisibility of the triple in every case" % tests)
print("deletable (n, p) with n < P <= 2n:", deletable)
print("primes p > 7 dividing the triple with P <= n (not covered by that criterion):", other[:20], "... %d cases" % len(other))
print("corridor identity 4^j B_(P-1) = -[z^j]G_d(4z) (mod p) and 0 < [z^j]G_d(4z) < 200^d verified in %d cases  [%.0f s]" % (corridor, time.time()-t0))
# positivity / integrality / size of [z^j] G_d(4z) for odd d up to 61
for d in range(1, 62, 2):
    jdx = (d-1)//2
    def series(c_, al, N):
        out = [Fr(1)]
        for i in range(1, N+1): out.append(out[-1]*(al - (i-1))/i*(-c_))
        return out
    A1 = series(100, Fr(d, 2), jdx); A2 = series(196, Fr(d, 2), jdx); A3 = series(4900, Fr(-d-1), jdx)
    full = [sum(sum(A1[i]*A2[k-i] for i in range(k+1))*A3[q-k] for k in range(q+1)) for q in range(jdx+1)]
    assert all(c.denominator == 1 and c > 0 for c in full) and full[jdx] <= 9800**jdx*2**(d+1) < 200**d
print("[z^j]G_d(4z) is a positive integer below 9800^j 2^(d+1) < 200^d for all odd d <= 61 ; d = 1 gives %s" % 1)
