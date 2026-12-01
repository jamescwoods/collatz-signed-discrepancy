# My own sieve: psi(x)/x on [128000, 2^20] and the analytic tail.
import numpy as np, math
from fractions import Fraction as Fr
N = 1 << 21
sieve = np.ones(N+1, dtype=bool); sieve[:2] = False
for p in range(2, int(N**0.5)+1):
    if sieve[p]: sieve[p*p::p] = False
primes = np.nonzero(sieve)[0]
lam = np.zeros(N+1)
for p in primes:
    lp = math.log(p); q = int(p)
    while q <= N:
        lam[q] += lp; q *= int(p)
psi = np.cumsum(lam)
x = np.arange(N+1, dtype=float)
lo, hi = 128000, 1 << 20
r = psi[lo:hi+1]/x[lo:hi+1]
i = int(np.argmax(r))
print("max psi(x)/x on [128000, 2^20] = %.10f at x = %d" % (r[i], lo+i))
print("claimed ceiling 4996059851023/4988576000000 = %.10f" % (4996059851023/4988576000000))
assert r.max() < 1.0017 - 1e-6
# also check all the way to 2^21 and the analytic tail from 2^20
r2 = psi[hi:N+1]/x[hi:N+1]
print("max psi(x)/x on [2^20, 2^21] = %.10f" % r2.max())
tail = Fr(1) + Fr(193378, 10**13) + Fr(142620, 10**5)/1024
print("tail bound 1 + 1.93378e-8 + 1.42620/sqrt(2^20) = %.13f" % float(tail))
assert tail < Fr(10017, 10**4)
# psi - theta check against RS (3.36) on the sieved range
theta = np.cumsum(np.where(sieve, np.log(np.maximum(x, 1)), 0.0))
d = (psi[1:]-theta[1:])/np.sqrt(x[1:])
print("max (psi-theta)/sqrt(x) up to 2^21 = %.6f at x = %d" % (d.max(), int(np.argmax(d))+1))
print("max theta(x)/x on [128000, 2^21] = %.8f" % (theta[lo:]/x[lo:]).max())
# ln(7.415) > 2*1.0017 : exact via atanh series lower bound for ln(7415/1000)
# ln(7415/1000) = 2*ln(2) + ln(7415/4000); use mp for a quick, then rational bracket
import mpmath as mp
mp.mp.dps = 40
print("ln 7.415 = %s ; 2*1.0017 = 2.0034 ; ratio bound psi(2n) < n ln 7.415 needs psi/x < %s" % (mp.nstr(mp.log(mp.mpf('7.415')), 15), mp.nstr(mp.log(mp.mpf('7.415'))/2, 12)))
# rational certificate: e^2.0034 < 7.415 via Taylor upper bound of exp
y = Fr(20034, 10**4); term = Fr(1); s = Fr(0)
for k in range(0, 40):
    s += term; term = term*y/(k+1)
s_up = s + term*2          # remainder bound: geometric, ratio < 1/2 at k = 40
assert s_up < Fr(7415, 1000)
print("exp(2.0034) < %.9f < 7.415 (rational Taylor bound)" % float(s_up))
