# Independent check of the all-period information budget  log2 m - log2[2(N+1)] > .3086 N + 1  (my own code).
import sys, csv
from fractions import Fraction as Fr
from math import gcd, log2
import mpmath as mp
mp.mp.dps = 40
def atanh_bounds(x, terms=120):
    s = Fr(0); p = x
    for k in range(terms):
        s += p/(2*k+1); p *= x*x
    return s, s + p/((2*terms+1)*(1-x*x))
a3 = atanh_bounds(Fr(1, 3)); a5 = atanh_bounds(Fr(1, 5))
ln2 = (2*a3[0], 2*a3[1]); ln32 = (2*a5[0], 2*a5[1])
th_lo = 1 + ln32[0]/ln2[1]; th_hi = 1 + ln32[1]/ln2[0]
SC = 1 << 100
TL = (th_lo.numerator*SC)//th_lo.denominator; TH = -((-th_hi.numerator*SC)//th_hi.denominator)
CUT = 285820186; RATE = Fr('0.3086')
# ---- 2^14 <= m < 2^20: the slopes that survive the minimum-element cutoff; span < 3 height bound ----
rows = []
for m in range(1 << 14, 1 << 20):
    k = (m*TL)//SC + 1
    assert (k-1)*SC <= m*TL and m*TH < k*SC
    if gcd(k, m) != 1: continue
    gapn = k*SC - m*TH
    if 100*m*SC <= CUT*207*gapn: continue             # x_min <= m/(3 ln2 gap) <= cutoff: no cycle at all
    # span < 3: x_max <= 2^Span m/(3 ln2 gap) < (8/3) m/(.69 gap) = 800 m / (207 gap)
    ell = 0
    while 2*3**ell*207*gapn <= 800*m*SC: ell += 1
    N = ell + 1
    # the archive instead takes N = ell_old + 2 with ell_old from the span-1.43 bound 100m/(69 gap)
    ello = 0
    while 2*3**ello*69*gapn <= 100*m*SC: ello += 1
    assert ell <= ello + 1
    Nuse = ello + 2
    mar = mp.log(m, 2) - mp.log(2*(Nuse+1), 2) - mp.mpf(RATE.numerator)/RATE.denominator*Nuse - 1
    rows.append((mar, m, k, ello, Nuse, N))
rows.sort()
print("slopes: %d ; smallest surplus %.4f bits at m = %d (old ell %d, N = %d; N actually needed %d)" % (len(rows), float(rows[0][0]), rows[0][1], rows[0][3], rows[0][4], rows[0][5]))
# ---- bands ----
body = [r for r in csv.reader(open(sys.argv[1])) if r and r[0][:1].isdigit()]
bands = [(int(r[0]), int(r[1]), int(r[2]), int(r[3])) for r in body if int(r[0]) >= 20]
assert len(bands) == 102 and bands[0][0] == 20 and bands[-1][1] == 262144 and all(bands[i][1] == bands[i+1][0] for i in range(101))
out = []
for j, u, qb, e in bands:
    # cf7: 3^e > 2^(u+2) q, so 2*3^(e+1) > 24 * 2^u q > (32/3) 2^u q > x_max for span < 3
    N = e + 2
    out.append((j - log2(2*(N+1)) - float(RATE)*N - 1, j, e, N))
out.sort()
print("bands: %d ; smallest surplus %.4f bits at j = %d (old ell %d, N = %d)" % (len(out), out[0][0], out[0][1], out[0][2], out[0][3]))
# ---- large periods ----
J0 = 262144; th0 = Fr('1.5849625'); MU = Fr(168746, 40845)
assert Fr(8, 3)*2**73 < 2**75 and 1 + MU + Fr(75, J0) < Fr('5.132')
n = Fr('5.132')*(J0+1)/th0 + 2
assert 2*(n+1) < 8*J0
sl = J0 - 21 - RATE*n - 1
print("m >= 2^262144: surplus > %.3f bits (N <= %.1f, log2(8j) = 21)" % (float(sl), float(n)))
# true rate implied by the height cap: theta/5.132
print("rate ceiling theta/5.132 = %.6f ; budget rate used .3086" % float(mp.log(3, 2)/mp.mpf('5.132')))
