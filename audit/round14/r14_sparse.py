# Round 14 (and Round 12) sparse / mean-excess budgets: my own arithmetic.
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 50
def up(x, d=30): return Fr(int(mp.floor(x*mp.mpf(10)**d)) + 1, 10**d)
def q(x): return mp.mpf(x.numerator)/x.denominator
TH3 = Fr('1.5849625'); TH5 = Fr('2.32192')
g64 = up(mp.mpf(2)**(mp.mpf(1)/64)); g16k = up(mp.mpf(2)**(mp.mpf(1)/16384))
assert g64 < Fr('1.011') and g16k < Fr('1.000043')
print('guards 2^(1/64) = %.6f < 1.011, 2^(1/16384) = %.8f < 1.000043' % (float(g64), float(g16k)))
# ---- classical, first pair (A, L) = (.08428, .12423)
A, L = Fr('.08428'), Fr('.12423'); j = 2**18
p = Fr('5.05493'); lam = Fr('4.05491755'); assert 1 + lam + Fr(2, j) < p          # Round 13 optimal-prefactor exponent
N = p*(j + 1)/TH3 + 3; rate = Fr('.3135')
assert N + 16386 < 4*j and Fr('1.45') + A + 10*L < 3
tail = j - 20 - Fr('.8') - N*rate - 1
print('pair (.08428,.12423): bootstrap 1.45 + A + 10L = %.5f < 3 ; tail surplus at j = 2^18 with rate .3135: %.2f bits (claimed 16)' % (float(Fr('1.45') + A + 10*L), float(tail)))
for r, gd, name in ((Fr('.314'), Fr('1.011'), 'finite .314'), (rate, Fr('1.000043'), 'tail .3135')):
    print('    %s: intercept slack %.3e, slope slack %.3e bits per site' % (name, float(r - Fr('.100970') - Fr(5, 2)*gd*A), float(r - Fr(5, 2)*gd*L)))
    assert r - Fr('.100970') - Fr(5, 2)*gd*A > 0 and r - Fr(5, 2)*gd*L > 0
# ---- classical, second pair (.08501, .12388) with the split at v = 2.1
aa, bb, cut = Fr('.08501'), Fr('.12388'), Fr('2.1')
assert Fr('1.45') + aa + 10*bb < 3
print('pair (.08501,.12388): hbar bound at v = 2.1: 1.45 + A + 2.1 L = %.6f (needs <= 9/5 for the Round 11 .32 budget) ; at v = 10: %.5f < 3' % (float(Fr('1.45') + aa + cut*bb), float(Fr('1.45') + aa + 10*bb)))
assert Fr('1.45') + aa + cut*bb <= Fr(9, 5)
pp = Fr('5.05434'); rr = Fr('.31353'); assert 1 + Fr('4.054323765') + Fr(2, j) < pp
N2 = pp*(j + 1)/TH3 + 3; assert N2 + 16386 < 4*j
print('    tail surplus at j = 2^18, p < 5.05434, rate .31353: %.2f bits (claimed 21) ; log2(m)/N at the bridge >= %.6f' % (float(j - 20 - Fr('.8') - rr*N2 - 1), float(j/N2)))
def gap(rate, guard, v): return rate*(1 + v) - Fr('.100970') - Fr(5, 2)*guard*(aa + bb*v)
for name, rate_, gd, vs in (('finite, v <= 2.1, budget .32 (needs hbar <= 1.8)', Fr('.32'), Fr('1.011'), (0, cut)), ('finite, 2.1 <= v < 10, budget .314', Fr('.314'), Fr('1.011'), (cut, 10)), ('tail, budget .31353', rr, Fr('1.000043'), (0, 10))):
    gs = [gap(rate_, gd, Fr(v)) for v in vs]
    print('    %s: gaps at the two ends %.3e, %.3e bits per site' % (name, float(gs[0]), float(gs[1]))); assert min(gs) > 0
print('    without the split: .314 at v = 0 gives %.3e (negative), so the v <= 2.1 case really needs the .32 budget; .32 at v = 10 would need hbar <= 1.8 but hbar can reach %.3f there' % (float(gap(Fr('.314'), Fr('1.011'), Fr(0))), float(Fr('1.45') + aa + 10*bb)))
# largest admissible cut and smallest: where does the scheme break?
vlo = (Fr('.100970') + Fr(5, 2)*Fr('1.011')*aa - Fr('.314'))/(Fr('.314') - Fr(5, 2)*Fr('1.011')*bb)   # .314 budget positive for v > vlo
vhi = (Fr(9, 5) - Fr('1.45') - aa)/bb                                                                       # hbar <= 1.8 for v <= vhi
print('    admissible window for the cut: %.5f < cut <= %.5f (2.1 is inside)' % (float(vlo), float(vhi)))
# ---- multiplier five
def H2(a, m=1):
    a = q(a); return -(1 - a)*mp.log(1 - a, 2) - a*mp.log(a/m, 2)
def gibbs_rate(delta, nbin=1024):
    tot = mp.mpf(0)
    for i in range(nbin):
        s = mp.mpf(2)**(-4*mp.mpf(2)**(mp.mpf(i)/nbin))
        tot += mp.log(1 + s + s**3/(1 - s**4), 2)
    return tot/nbin + mp.mpf(1)/(8*65536) + 4*q(delta)
for label, P, lamb, extra, a2, a3, dl, claim in (('Round 12', Fr('15.5943'), Fr('14.5902'), Fr(16791 + 3, 2**22), Fr('.02133'), Fr('.01811'), Fr('.02854'), [1397]), ('Round 14', Fr('15.518737'), Fr('14.518735351'), Fr(3, 2**22), Fr('.02146'), Fr('.01822'), Fr('.02873'), [1615, 2040, 3596])):
    j5 = 2**22; assert 1 + lamb + extra < P
    rates = [H2(a2), H2(a3, 2), gibbs_rate(dl)]
    bits = [mp.floor(j5 - (q(P)*(j5 + 1)/q(TH5) + 2)*r - (8*j5).bit_length() - 13) for r in rates]
    print('%s, multiplier five, p < %s: rates %s -> tail bits %s (claimed %s)' % (label, P, [mp.nstr(r, 9) for r in rates], [int(b) for b in bits], claim))
    s = mp.mpf(1)/32; assert mp.log(1 + s + s**3/(1 - s**4), 2) + 5*q(dl) < 0.2 and max(rates[:2]) < 0.2
# limits of the method at the Round 14 cap
for nm, f, lo, hi in (('alpha2', lambda a: H2(Fr(a).limit_denominator(10**7)), 0.02, 0.03), ('alpha3', lambda a: H2(Fr(a).limit_denominator(10**7), 2), 0.015, 0.025)):
    j5 = 2**22; P = Fr('15.518737')
    for _ in range(60):
        mid = (lo + hi)/2
        if j5 - (q(P)*(j5 + 1)/q(TH5) + 2)*f(mid) - (8*j5).bit_length() - 13 > 0: lo = mid
        else: hi = mid
    print('   largest %s with a positive tail at p < 15.518737: %.6f' % (nm, lo))
