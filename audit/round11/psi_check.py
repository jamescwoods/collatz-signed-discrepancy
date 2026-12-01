# Independent Chebyshev psi table up to 2^27 (my own sieve; float64 logs with explicit fixed-point slack).
import numpy as np, math, time
t0 = time.time()
N = 2**27
sieve = np.ones(N + 1, dtype=bool); sieve[:2] = False; sieve[4::2] = False
for p in range(3, math.isqrt(N) + 1, 2):
    if sieve[p]: sieve[p*p::2*p] = False
primes = np.flatnonzero(sieve).astype(np.int64); del sieve
print('primes up to 2^27:', len(primes), '(pi(2^27) = 7603553 expected)', '%.0f s' % (time.time() - t0))
xs = [primes]; ps = [primes]
for p in primes[primes <= math.isqrt(N)].tolist():
    y = p*p; pw = []
    while y <= N: pw.append(y); y *= p
    xs.append(np.array(pw, dtype=np.int64)); ps.append(np.full(len(pw), p, dtype=np.int64))
x = np.concatenate(xs); p = np.concatenate(ps); order = np.argsort(x, kind='stable'); x = x[order]; p = p[order]
print('prime powers up to 2^27:', len(x))
S = 2**34
lg = np.log(p.astype(np.float64))
up = np.ceil(lg*S).astype(np.int64) + 2; dn = np.floor(lg*S).astype(np.int64) - 2
cu = np.cumsum(up); cd = np.cumsum(dn); assert int(cu[-1]) < 2**62
print('psi(2^27) in [%.6f, %.6f]' % (int(cd[-1])/S, int(cu[-1])/S))
def intercept(d, left=1):
    # sup over integers z in [left, N] of psi(z) - (1+1/d) z : attained at prime powers (and at z = left)
    sel = x >= left
    xx = x[sel]
    hi = cu[sel] - xx*S - (xx*S)//d                 # upper bound for the scaled value at jump points
    lo = cd[sel] - xx*S - (xx*S)//d - 1
    i = int(hi.argmax()); vhi = int(hi[i]); vlo = int(lo.max()); at = int(xx[i])
    if left > 1:
        k = int(np.searchsorted(x, left, side='right')) - 1           # psi(left) = cumulative sum through x[k] <= left
        e_hi = int(cu[k]) - left*S - (left*S)//d; e_lo = int(cd[k]) - left*S - (left*S)//d - 1
        if e_hi > vhi: vhi = e_hi; at = left
        vlo = max(vlo, e_lo)
    return vlo/S, vhi/S, at
print('all-range rows  psi(z) <= (1+1/d) z + A :')
for d, A, where in ((500, 63, 24137), (1000, 114, 59753), (2000, 229, 355111), (4000, 396, 3445943), (6000, 683, 3445943), (8000, 827, 3445943)):
    lo, hi, at = intercept(d)
    beyond = (1/d - 1.93378e-8)*math.sqrt(N) > 1.42620
    print('   d=%5d: sup in [%.4f, %.4f] at z=%d (theirs A=%d at %d) ; ok=%s ; tight=%s ; analytic step beyond 2^27: %s' % (d, lo, hi, at, A, where, hi <= A, lo > A - 1, beyond))
    assert hi <= A and beyond
print('tail rows  psi(z) <= (1+1/d) z + A  for z >= 16,000,000 :')
for d, A in ((6200, -644), (6700, -427), (7400, -173), (7500, -119), (8000, 139), (8100, 187)):
    lo, hi, at = intercept(d, 16_000_000)
    # beyond 2^27: (1/d - d0) z + |A|... need (1+d0) z + 1.4262 sqrt z <= (1+1/d) z + A for z >= N
    c = (1/d - 1.93378e-8)
    beyond = c*N + min(0, A) >= 1.42620*math.sqrt(N) and c*math.sqrt(N) >= 1.42620/2     # value ok at N and increasing after
    print('   d=%5d: sup in [%.4f, %.4f] at z=%d (theirs A=%d) ; ok=%s ; tight=%s ; beyond 2^27: %s' % (d, lo, hi, at, A, hi <= A, lo > A - 1, beyond))
    assert hi <= A and beyond
print('%.0f s' % (time.time() - t0))
