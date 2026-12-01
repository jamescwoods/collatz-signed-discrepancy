# Round 13 component 1 (cycle payoff, finite bands at width 1.44): my own recomputation.
import mpmath as mp, sys, bisect, re
from math import gcd
from fractions import Fraction as Fr
zipdir = sys.argv[1]
mp.mp.prec = 400
th = mp.log(3, 2)
SC = 1 << 200; TH = int(mp.floor(th*SC))            # floor(2^200 log2 3); k - m*theta in [k*SC - m*(TH+1), k*SC - m*TH]/SC
# --- individual rows 2^14 <= m < 2^20
cand = strong = 0; rec = None; strong_rows = []
for m in range(1 << 14, 1 << 20):
    k = m*TH//SC + 1
    if gcd(k, m) != 1: continue
    gap_lo = k*SC - m*(TH + 1)                       # lower bound of (k - m theta)*SC
    assert gap_lo > 0
    if 100*m*SC <= 285820186*207*gap_lo: continue    # minimum test (same threshold constants as the banked sieve)
    cand += 1
    ell = 0; e = 2*69*gap_lo
    while e <= 100*m*SC: e *= 3; ell += 1
    assert 16*(ell + 1) < m
    simple = (2*(ell + 1))**200 << (88*(ell + 1) + 13) < m**200
    if not simple:
        strong += 1
        offs = [t*k % m for t in range(ell + 1)]; h = (44*m)//100 + 1
        cuts = sorted({0, m} | {(-u) % m for u in offs} | {(h - u) % m for u in offs})
        best = max(((b - a) - (1 << sum((a + u) % m < h for u in offs)), a, b) for a, b in zip(cuts, cuts[1:]))
        strong_rows.append((m, k, ell, best))
        assert best[0] > 0
    if rec is None or ell > rec[0]: rec = (ell, m, k)
print('2^14 <= m < 2^20: %d coprime rows survive the minimum test (claimed 558); %d need the clock-cell argument (claimed 1); largest ell %s (claimed (26, 190537, 301994))' % (cand, strong, rec))
for m, k, ell, best in strong_rows:
    print('   strong row m=%d k=%d ell=%d: a cell [%d, %d) holds %d more ranks than its compatible histories' % (m, k, ell, best[1], best[2], best[0]))
# --- short CF bands 2^20 .. 2^262144: true convergents of log2 3
PREC = 600000
mp.mp.prec = PREC + 200
a = int(mp.floor(mp.log(3, 2)*mp.mpf(2)**PREC)); d = 1 << PREC
qs = []; q0, q1 = 1, 0; A, Bq = a, d
while q1.bit_length() <= 262300:
    t, r = divmod(A, Bq); A, Bq = Bq, r
    q0, q1 = q1, t*q1 + q0; qs.append(q1)
bits = [q.bit_length() for q in qs]
last = 20; n = ok = conv = 0
for line in open(zipdir + '/payoff/short-band-data.txt').read().splitlines()[1:]:
    if not line[0].isdigit(): continue
    j, u, qb, ell, _ = line.split(','); j, u, qb, ell = map(int, (j, u, qb, ell))
    if j < 20: continue
    assert j == last; last = u; n += 1
    T = (2*3**ell) >> (u + 3)
    i = bisect.bisect_right(bits, u)
    while qs[i] <= (1 << u): i += 1
    assert qs[i] < T                                   # a true convergent with 2^u < Q <= 2*3^ell/2^(u+3) exists
    conv += any(b == qb and q > (1 << u) for b, q in zip(bits[i:i + 12], qs[i:i + 12]))
    assert 16*(ell + 1) < 1 << j
    assert (2*(ell + 1))**400 << (176*(ell + 1) + 25) < 1 << (400*j); ok += 1
assert last == 262144
print('short bands 2^20 .. 2^262144: %d bands, contiguous; a true convergent of log2 3 supports every recorded height (recorded size is a convergent size in %d); the 0.44 inequality holds in all %d' % (n, conv, ok))
# --- long bands: compare with my own Round 11 bridge rows, re-evaluate at 0.44
mine = {}
for line in open(sys.argv[2]):                     # output of round11/bridge11.py (audit/logs/round11/bridge11.out)
    mm = re.match(r'(\d+) (\d+) (\d+) (\d+) (\d+) \|', line)
    if mm: mine[int(mm[1])] = tuple(map(int, mm.groups()[1:]))
last = 262144; n = 0; minslack = None
for line in open(zipdir + '/payoff/long-band-data.txt').read().splitlines()[1:]:
    j, u, qb, ell, sl = map(int, line.split()); assert j == last; last = u; n += 1
    assert mine[j] == (u, qb, ell, sl)
    assert ell == ((u + qb + 3)*50 + 78)//79
    cost = (44*(ell + 1) + 99)//100 + (3*(ell + 1)).bit_length() + 4
    assert cost < j; minslack = j - cost if minslack is None else min(minslack, j - cost)
assert last == 2**25
print('long bands 2^262144 .. 2^(2^25): %d bands, all identical to the rows of my own Round 11 bridge; 0.44 inequality holds, smallest slack %d bits' % (n, minslack))
