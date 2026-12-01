# Round 16 cycles/: quaternary (Span < 4) sparse-defect bounds and the unbounded-height excess bound, my own recomputation.
import mpmath as mp, time
mp.mp.dps = 40
t0 = time.time()
p = mp.mpf('33.366'); J = 2**24
assert p > 1 + mp.mpf('32.365536663') + mp.mpf(5)/2**24
nmax = p*J/mp.mpf('2.80735') + 3; r = (J - mp.log(nmax + 514, 2) - 2)/nmax
print('height cap 33.366: N <= %s; tail information rate r = %s (claimed budget 420689/5000000 = %.7f); log2 7 = %s > 2.80735: %s' % (mp.nstr(nmax, 12), mp.nstr(r, 10), 420689/5000000, mp.nstr(mp.log(7, 2), 9), mp.log(7, 2) > mp.mpf('2.80735')))
# mean of the quotient: W = 2*7^(N-1) > 14 xbar => E quotient < 1/14; geometric entropy
sgeo = mp.mpf(1)/14
print('   quotient entropy bound log2(1+s) + s log2(1+1/s) at s = 1/14: %s (< 1)' % mp.nstr(mp.log(1 + sgeo, 2) + sgeo*mp.log(1 + 1/sgeo, 2), 6))
cref = 3 - mp.log(7, 2)
def pressure(z, L, t):
    if z == 1: return mp.log(1 + t, 2)
    DEN = 10**17; c = int(mp.floor(cref*DEN))
    cuts = sorted({0, DEN} | {(-i*c) % DEN for i in range(L)})
    acc = mp.mpf(0)
    for left, right in zip(cuts, cuts[1:]):
        v = [mp.mpf(1)] + [t]*z; ph = (left + right)//2
        for _ in range(1, L):
            ph += c; d = 2 if ph >= DEN else 3; ph %= DEN
            v = [(t if y else 1)*sum(v[:y + d]) for y in range(z + 1)]
        acc += (right - left)*mp.log(sum(v), 2)
    seam = mp.log(1/(1 - z*t), 2)
    return acc/(L*DEN) + 4*(mp.mpf(2)**-64 + L*(4*mp.mpf(2)**-64 + mp.mpf(2)/DEN))*seam
claims = {1: ('.01050729', 94), 2: ('.00930751', 195), 3: ('.00929206', 195)}
for z in (1, 2, 3):
    best = max(((r - pressure(z, 128, mp.mpf(1)/i))/mp.log(i, 2), i) for i in (94, 95, 96, 97, 195, 198, 200, 202))
    wide = max(((r - pressure(z, 128, mp.mpf(1)/i))/mp.log(i, 2), i) for i in range(60, 400, 5)) if z == 1 else None
    a = best[0]; t = mp.mpf(1)/best[1]
    print('   marks 0..%d: best alpha = %s at t = 1/%d (claimed %s at 1/%d); single-site finite check log2(1+zt) + alpha log2(1/t) = %s (< .2); hbar <= 1.45 + 2(2^z - 1) alpha = %s (< 16); seam log2(1/(1-zt)) = %s (< 1)%s  [%.0f s]' %
          (z, mp.nstr(a, 9), best[1], claims[z][0], claims[z][1], mp.nstr(mp.log(1 + z*t, 2) + a*mp.log(1/t, 2), 5), mp.nstr(1.45 + 2*(2**z - 1)*a, 6), mp.nstr(mp.log(1/(1 - z*t), 2), 4),
           ('; scan t = 1/60..1/395: best %s at 1/%d' % (mp.nstr(wide[0], 9), wide[1])) if wide else '', time.time() - t0), flush=True)
fac = mp.mpf('1.00136'); assert fac**512 > 2
def norm(a, ms=512):
    return sum(mp.log(1 + t_ + t_**3/(1 - t_**4), 2) for t_ in (mp.mpf(2)**(-a*mp.mpf(2)**(mp.mpf(i)/ms)) for i in range(ms)))/ms + mp.mpf(ms)/2**64
best = None
for a in (mp.mpf(19)/4, mp.mpf(77)/16, mp.mpf(39)/8, mp.mpf(79)/16, mp.mpf(5), mp.mpf(41)/8):
    c = norm(a); A = (r - c)/(a*fac); B = r/(a*fac)
    print('   unbounded heights, a = %s: norm %s; A = (r - c)/(1.00136 a) = %s, B = r/(1.00136 a) = %s; bootstrap 1.45 + A + 300 B = %s (< 16); finite single-site 7 max(A,B) + log2(1 + 1/128 + ...) = %s (< .2)' %
          (mp.nstr(a, 6), mp.nstr(c, 9), mp.nstr(A, 9), mp.nstr(B, 9), mp.nstr(1.45 + A + 300*B, 6), mp.nstr(7*max(A, B) + mp.log(1 + mp.mpf(1)/128 + mp.mpf(1)/128**3/(1 - mp.mpf(1)/128**4), 2), 5)))
print('   claimed: Delta_h > .01386814 + .01723559 v (a = 39/8) and > .01384852 + .01768916 v (a = 19/4)')
